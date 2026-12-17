"""Testes do autômato celular SIR (Etapa 3).

Todo teste com sorteio usa semente fixa, então o resultado é o mesmo a cada
rodada. O único teste estatístico (forma 1 - (1 - p)^k) usa 200 mil células e
aceita desvio de até 5 desvios-padrão da binomial.
"""

import numpy as np
import pytest

from ac_sir import (
    INFECTADO,
    RECUPERADO,
    SUSCETIVEL,
    contar_vizinhos_infectados,
    grade_inicial,
    passo,
    prob_infeccao,
    simular,
)

CONTORNOS = ["fixo", "periodico"]

# (L, p_inf, p_rec, passos)
CASOS = [
    pytest.param(31, 0.3, 0.2, 200, id="p=0.3,rec=0.2"),
    pytest.param(31, 0.1, 0.1, 200, id="p=0.1,rec=0.1"),
    pytest.param(31, 0.8, 0.5, 200, id="p=0.8,rec=0.5"),
    pytest.param(21, 0.05, 0.3, 200, id="p=0.05,rec=0.3"),
]


def _distancia_chebyshev(L, centro):
    lin, col = np.indices((L, L))
    return np.maximum(abs(lin - centro[0]), abs(col - centro[1]))


def _todas_as_grades(L, p_inf, p_rec, passos, semente, contorno="fixo",
                     grade0=None):
    res = simular(L, p_inf, p_rec, passos, semente=semente, grade0=grade0,
                  contorno=contorno, parar_sem_infectados=False,
                  passos_retrato=range(passos + 1))
    return res, [res.retratos[t] for t in range(passos + 1)]


# ---------------------------------------------------------------- vizinhança


@pytest.mark.parametrize("contorno", CONTORNOS)
def test_moore_uma_infectada_no_meio(contorno):
    grade = grade_inicial(7, [(3, 3)])
    k = contar_vizinhos_infectados(grade, contorno)
    esperado = np.zeros((7, 7), dtype=int)
    esperado[2:5, 2:5] = 1
    esperado[3, 3] = 0  # a célula não é vizinha dela mesma
    np.testing.assert_array_equal(k, esperado)


def test_moore_canto_contorno_fixo():
    k = contar_vizinhos_infectados(grade_inicial(5, [(0, 0)]), "fixo")
    assert set(zip(*np.nonzero(k))) == {(0, 1), (1, 0), (1, 1)}
    assert k.sum() == 3


def test_moore_canto_contorno_periodico():
    k = contar_vizinhos_infectados(grade_inicial(5, [(0, 0)]), "periodico")
    assert set(zip(*np.nonzero(k))) == {
        (0, 1), (1, 0), (1, 1), (4, 4), (4, 0), (4, 1), (0, 4), (1, 4)
    }
    assert k.sum() == 8


def test_moore_grade_toda_infectada():
    grade = np.full((6, 6), INFECTADO, dtype=np.int8)
    k_fixo = contar_vizinhos_infectados(grade, "fixo")
    assert k_fixo[2, 2] == 8  # interior
    assert k_fixo[0, 3] == 5  # borda
    assert k_fixo[0, 0] == 3  # canto
    assert (contar_vizinhos_infectados(grade, "periodico") == 8).all()


def test_recuperado_nao_conta_como_vizinho_infectado():
    grade = grade_inicial(5, [])
    grade[2, 2] = RECUPERADO
    assert (contar_vizinhos_infectados(grade) == 0).all()


# ---------------------------------------------------- forma da probabilidade


def test_prob_infeccao_formula():
    k = np.arange(9)
    for p in (0.0, 0.1, 0.5, 1.0):
        np.testing.assert_allclose(prob_infeccao(k, p), 1 - (1 - p) ** k)
    assert prob_infeccao(0, 1.0) == 0.0  # sem vizinho infectado, nada
    assert (prob_infeccao(np.arange(1, 9), 1.0) == 1.0).all()
    assert (prob_infeccao(k, 0.0) == 0.0).all()


@pytest.mark.parametrize("k_alvo", [1, 3])
def test_frequencia_de_contagio_bate_com_1_menos_1_menos_p_elevado_a_k(k_alvo):
    """Grade 2 x M: a linha 0 tem infectadas; mede quantas da linha 1 pegam.

    Com toda a linha 0 infectada, cada célula interior da linha 1 tem k = 3.
    Com uma infectada a cada 3 colunas, tem k = 1.
    """
    M, p = 200_000, 0.2
    grade = np.full((2, M), SUSCETIVEL, dtype=np.int8)
    grade[0, :: (1 if k_alvo == 3 else 3)] = INFECTADO
    # no contorno fixo a contagem e o passo aceitam grade retangular
    k = contar_vizinhos_infectados(grade, "fixo")
    assert (k[1, 1:-1] == k_alvo).all()

    rng = np.random.default_rng(12345)
    nova = passo(grade, p, 0.0, rng, "fixo")
    freq = (nova[1, 1:-1] == INFECTADO).mean()
    q = 1 - (1 - p) ** k_alvo
    desvio = np.sqrt(q * (1 - q) / (M - 2))
    assert abs(freq - q) < 5 * desvio


# ------------------------------------------------------------- conservação


@pytest.mark.parametrize("contorno", CONTORNOS)
@pytest.mark.parametrize("L, p_inf, p_rec, passos", CASOS)
def test_conservacao_do_total_em_todo_passo(L, p_inf, p_rec, passos, contorno):
    res = simular(L, p_inf, p_rec, passos, semente=7, contorno=contorno,
                  parar_sem_infectados=False)
    assert len(res.t) == passos + 1
    assert (res.S + res.I + res.R == L * L).all()
    assert res.N == L * L
    assert (res.S >= 0).all() and (res.I >= 0).all() and (res.R >= 0).all()
    np.testing.assert_allclose(res.s + res.i + res.r, 1.0, atol=1e-15)


def test_series_batem_com_as_grades():
    res, grades = _todas_as_grades(25, 0.3, 0.2, 60, semente=3)
    for t, g in enumerate(grades):
        assert res.S[t] == (g == SUSCETIVEL).sum()
        assert res.I[t] == (g == INFECTADO).sum()
        assert res.R[t] == (g == RECUPERADO).sum()


# -------------------------------------------------------- reprodutibilidade


@pytest.mark.parametrize("contorno", CONTORNOS)
def test_mesma_semente_mesmo_resultado(contorno):
    kw = dict(semente=2026, contorno=contorno, guardar_grade_final=True,
              passos_retrato=(0, 5, 10, 20))
    a = simular(41, 0.3, 0.2, 300, **kw)
    b = simular(41, 0.3, 0.2, 300, **kw)
    for serie in ("t", "S", "I", "R"):
        np.testing.assert_array_equal(getattr(a, serie), getattr(b, serie))
    np.testing.assert_array_equal(a.grade_final, b.grade_final)
    assert a.retratos.keys() == b.retratos.keys()
    for t in a.retratos:
        np.testing.assert_array_equal(a.retratos[t], b.retratos[t])


def test_semente_int_e_generator_com_a_mesma_semente_dao_o_mesmo():
    a = simular(41, 0.3, 0.2, 300, semente=99, guardar_grade_final=True)
    b = simular(41, 0.3, 0.2, 300, semente=np.random.default_rng(99),
                guardar_grade_final=True)
    np.testing.assert_array_equal(a.I, b.I)
    np.testing.assert_array_equal(a.grade_final, b.grade_final)


def test_sementes_diferentes_dao_resultados_diferentes():
    a = simular(41, 0.3, 0.2, 300, semente=1, guardar_grade_final=True)
    b = simular(41, 0.3, 0.2, 300, semente=2, guardar_grade_final=True)
    assert not np.array_equal(a.grade_final, b.grade_final)


def test_semente_none_e_recusada():
    with pytest.raises(TypeError):
        simular(11, 0.3, 0.2, 10, semente=None)


# ------------------------------------------------------------ casos limite


@pytest.mark.parametrize("contorno", CONTORNOS)
def test_sem_infectados_nada_muda(contorno):
    grade0 = grade_inicial(21, [])
    grade0[5, 5] = RECUPERADO  # um imune não muda nada
    res = simular(21, 1.0, 1.0, 50, semente=0, grade0=grade0,
                  contorno=contorno, parar_sem_infectados=False,
                  guardar_grade_final=True)
    assert (res.I == 0).all()
    assert (res.S == 21 * 21 - 1).all() and (res.R == 1).all()
    np.testing.assert_array_equal(res.grade_final, grade0)


def test_sem_infectados_para_no_passo_zero():
    res = simular(21, 0.5, 0.5, 50, semente=0, grade0=grade_inicial(21, []))
    assert res.passos_executados == 0
    assert len(res.S) == 1


@pytest.mark.parametrize("contorno", CONTORNOS)
def test_p_inf_zero_nao_espalha(contorno):
    iniciais = [(10, 10), (3, 4), (15, 2)]
    res = simular(21, 0.0, 0.3, 100, semente=5, contorno=contorno,
                  grade0=grade_inicial(21, iniciais),
                  parar_sem_infectados=False)
    assert (res.S == 21 * 21 - 3).all()  # nenhuma suscetível se infecta
    assert (np.diff(res.I) <= 0).all()
    assert (res.I + res.R == 3).all()


def test_p_rec_um_infeccao_dura_exatamente_um_passo():
    res, grades = _todas_as_grades(31, 0.4, 1.0, 40, semente=11)
    for antes, depois in zip(grades[:-1], grades[1:]):
        # toda infectada do passo t está recuperada no passo t + 1
        assert (depois[antes == INFECTADO] == RECUPERADO).all()
        # toda infectada do passo t + 1 era suscetível no passo t
        assert (antes[depois == INFECTADO] == SUSCETIVEL).all()


def test_p_rec_um_sem_contagio_a_infectada_some_em_um_passo():
    res = simular(11, 0.0, 1.0, 10, semente=0)
    assert list(res.I) == [1, 0]
    assert list(res.R) == [0, 1]


@pytest.mark.parametrize("p_rec", [0.0, 0.3, 1.0])
def test_p_inf_um_frente_anda_uma_celula_por_passo_e_forma_quadrado(p_rec):
    """Com p_inf = 1, quem já foi infectado (I ou R) no passo t é o quadrado
    de lado 2t + 1 em volta da infectada inicial (distância de Chebyshev <= t),
    enquanto a frente não chega à borda."""
    L = 41
    centro = (L // 2, L // 2)
    dist = _distancia_chebyshev(L, centro)
    _, grades = _todas_as_grades(L, 1.0, p_rec, L // 2, semente=4)
    for t, g in enumerate(grades):
        atingidas = g != SUSCETIVEL
        np.testing.assert_array_equal(atingidas, dist <= t)
        assert atingidas.sum() == (2 * t + 1) ** 2


def test_p_inf_um_e_p_rec_um_infectadas_formam_anel_e_nao_dependem_da_semente():
    L = 41
    centro = (L // 2, L // 2)
    dist = _distancia_chebyshev(L, centro)
    _, grades_a = _todas_as_grades(L, 1.0, 1.0, L // 2, semente=1)
    _, grades_b = _todas_as_grades(L, 1.0, 1.0, L // 2, semente=2)
    for t, (ga, gb) in enumerate(zip(grades_a, grades_b)):
        np.testing.assert_array_equal(ga == INFECTADO, dist == t)
        np.testing.assert_array_equal(ga, gb)  # caso determinístico


@pytest.mark.parametrize("contorno", CONTORNOS)
def test_p_inf_um_atinge_a_grade_toda(contorno):
    res = simular(25, 1.0, 0.5, 500, semente=8, contorno=contorno)
    assert res.S[-1] == 0
    assert res.I[-1] == 0 and res.R[-1] == 25 * 25


# -------------------------------------------------------- irreversibilidade


@pytest.mark.parametrize("contorno", CONTORNOS)
@pytest.mark.parametrize("L, p_inf, p_rec, passos", CASOS)
def test_R_nunca_diminui_e_S_nunca_aumenta(L, p_inf, p_rec, passos, contorno):
    res = simular(L, p_inf, p_rec, passos, semente=21, contorno=contorno,
                  parar_sem_infectados=False)
    assert (np.diff(res.R) >= 0).all()
    assert (np.diff(res.S) <= 0).all()


def test_so_existem_as_transicoes_S_para_I_e_I_para_R():
    """Célula por célula: nunca R -> S, R -> I, I -> S nem S -> R num passo."""
    rng = np.random.default_rng(0)
    grade0 = rng.choice([SUSCETIVEL, INFECTADO, RECUPERADO], size=(30, 30),
                        p=[0.8, 0.1, 0.1]).astype(np.int8)
    _, grades = _todas_as_grades(30, 0.4, 0.3, 60, semente=6, grade0=grade0)
    permitidas = {(SUSCETIVEL, SUSCETIVEL), (SUSCETIVEL, INFECTADO),
                  (INFECTADO, INFECTADO), (INFECTADO, RECUPERADO),
                  (RECUPERADO, RECUPERADO)}
    for antes, depois in zip(grades[:-1], grades[1:]):
        vistas = set(zip(antes.ravel().tolist(), depois.ravel().tolist()))
        assert vistas <= permitidas


# ------------------------------------------------- retratos e grade final


def test_grade_final_e_retratos():
    res = simular(31, 0.3, 0.2, 400, semente=10, guardar_grade_final=True,
                  passos_retrato=(0, 3, 10, 10_000))
    assert 10_000 not in res.retratos  # passo além do fim não é guardado
    np.testing.assert_array_equal(res.retratos[0], grade_inicial(31))
    assert res.retratos[3].shape == (31, 31)
    assert (res.grade_final == RECUPERADO).sum() == res.R[-1]
    assert res.I[-1] == 0  # parou porque a epidemia acabou


def test_grade_final_so_quando_pedida():
    assert simular(11, 0.3, 0.2, 20, semente=0).grade_final is None


# ------------------------------------------------------------- validação


@pytest.mark.parametrize("kw", [
    dict(p_inf=-0.1), dict(p_inf=1.1), dict(p_rec=-0.1), dict(p_rec=1.5),
    dict(contorno="aberto"), dict(passos=-1),
])
def test_parametros_invalidos(kw):
    args = dict(L=11, p_inf=0.3, p_rec=0.2, passos=10)
    args.update(kw)
    with pytest.raises(ValueError):
        simular(**args, semente=0)


def test_grade0_invalida():
    ruim = grade_inicial(11)
    ruim[0, 0] = 3
    with pytest.raises(ValueError):
        simular(11, 0.3, 0.2, 10, semente=0, grade0=ruim)
    with pytest.raises(ValueError):
        simular(12, 0.3, 0.2, 10, semente=0, grade0=grade_inicial(11))
