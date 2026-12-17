"""Testes da contagem de caixas (Etapa 5).

Casos de dimensão conhecida (segmento, quadrado, triângulo de Sierpinski),
a contagem N(eps) em figuras pequenas feitas à mão, o ajuste log-log e a
reprodutibilidade, inclusive na mancha da epidemia (src/dimensao_mancha.py,
com grade e lote pequenos).

Tolerâncias: com potências de 2 e lado 2^k a contagem é exata, então os casos
alinhados usam 1e-9. Com lado que não é potência de 2 as caixas parciais da
borda puxam D para baixo (cerca de 3 % no lado 101), então esses casos usam
0,05 para o segmento e 0,1 para o quadrado. Sierpinski gerado por outros
caminhos (Regra 90 sem reposicionar) usa 0,02 quando a caixa de lado 1 fica
fora do ajuste.
"""

import math

import numpy as np
import pytest

from ac_sir import INFECTADO, RECUPERADO, SUSCETIVEL
from dimensao import (
    D_SIERPINSKI,
    ajuste_log_log,
    contar_caixas,
    dimensao_caixas,
    quadrado,
    regra_90,
    segmento,
    sierpinski,
    sierpinski_lucas,
    tamanhos_padrao,
)
from dimensao_mancha import (
    agregar_mancha,
    mancha,
    medir_rodada,
    rodar_lote_mancha,
    salvar_resultados,
    validar_casos,
)

EXATO = 1e-9


def _mesmo(a, b):
    """Igualdade que trata nan como igual a nan (repr de floats é exato)."""
    return repr(a) == repr(b)


# --- valor de referência ----------------------------------------------------


def test_D_sierpinski_e_log3_sobre_log2():
    assert D_SIERPINSKI == pytest.approx(math.log(3) / math.log(2), abs=1e-15)
    assert D_SIERPINSKI == pytest.approx(1.5849625, abs=1e-7)


# --- contagem N(eps) -------------------------------------------------------


def test_contar_caixas_figura_feita_a_mao():
    m = np.zeros((4, 4), dtype=int)
    m[0, 0] = 1
    m[3, 3] = 1
    m[0, 3] = 1
    assert contar_caixas(m, 1) == 3
    assert contar_caixas(m, 2) == 3   # três cantos, três caixas 2 x 2
    assert contar_caixas(m, 4) == 1


def test_contar_caixas_parcial_conta_se_toca_a_figura():
    m = np.zeros((5, 5), dtype=int)
    m[4, 4] = 1                        # só a caixa parcial do canto
    assert contar_caixas(m, 2) == 1
    assert contar_caixas(m, 4) == 1
    m[0, 0] = 1
    assert contar_caixas(m, 4) == 2


def test_contar_caixas_aceita_booleano_e_inteiro():
    m = np.eye(8, dtype=bool)
    assert contar_caixas(m, 2) == contar_caixas(m.astype(np.int8) * 5, 2) == 4


@pytest.mark.parametrize("eps", [0, -1])
def test_contar_caixas_recusa_eps_invalido(eps):
    with pytest.raises(ValueError):
        contar_caixas(np.ones((4, 4)), eps)


def test_figura_invalida():
    with pytest.raises(ValueError):
        dimensao_caixas(np.zeros((8, 8)))          # sem nenhuma célula
    with pytest.raises(ValueError):
        dimensao_caixas(np.ones(8))                # não é 2D
    with pytest.raises(ValueError):
        dimensao_caixas(np.ones((8, 8)), eps=[2])  # um ponto só


def test_tamanhos_padrao():
    assert tamanhos_padrao((256, 256)).tolist() == [1, 2, 4, 8, 16, 32, 64]
    assert tamanhos_padrao((101, 101)).tolist() == [1, 2, 4, 8, 16]
    assert tamanhos_padrao((512, 1023)).tolist() == [1, 2, 4, 8, 16, 32, 64, 128]
    with pytest.raises(ValueError):
        tamanhos_padrao((3, 3))


# --- ajuste log-log -------------------------------------------------------


def test_ajuste_recupera_lei_de_potencia():
    eps = np.array([1, 2, 4, 8, 16])
    N = 1000.0 * eps ** -1.3
    D, c, R2 = ajuste_log_log(eps, N)
    assert D == pytest.approx(1.3, abs=1e-12)
    assert c == pytest.approx(math.log(1000.0), abs=1e-12)
    assert R2 == pytest.approx(1.0, abs=1e-12)


def test_resultado_traz_pontos_e_ajuste():
    r = dimensao_caixas(quadrado(16))
    assert r.pontos == [(1, 256), (2, 64), (4, 16)]
    assert r.celulas == 256
    assert np.allclose(r.log_N, r.D * r.log_inv_eps + r.intercepto)


# --- casos conhecidos: segmento e quadrado --------------------------------


@pytest.mark.parametrize("L", [16, 64, 256])
@pytest.mark.parametrize("orientacao", ["horizontal", "diagonal"])
def test_segmento_alinhado_tem_D_1(L, orientacao):
    r = dimensao_caixas(segmento(L, orientacao))
    assert r.D == pytest.approx(1.0, abs=EXATO)
    assert r.R2 == pytest.approx(1.0, abs=EXATO)


@pytest.mark.parametrize("L", [16, 64, 256])
def test_quadrado_alinhado_tem_D_2(L):
    r = dimensao_caixas(quadrado(L))
    assert r.D == pytest.approx(2.0, abs=EXATO)
    assert r.R2 == pytest.approx(1.0, abs=EXATO)


@pytest.mark.parametrize("L", [100, 101, 200])
def test_casos_nao_alinhados_ficam_perto(L):
    assert dimensao_caixas(segmento(L)).D == pytest.approx(1.0, abs=0.05)
    assert dimensao_caixas(segmento(L, "diagonal")).D == pytest.approx(1.0, abs=0.05)
    assert dimensao_caixas(quadrado(L)).D == pytest.approx(2.0, abs=0.1)


def test_segmento_e_quadrado_dentro_de_matriz_maior():
    m = np.zeros((128, 128), dtype=np.uint8)
    m[10, 0:64] = 1
    assert dimensao_caixas(m, eps=[1, 2, 4, 8]).D == pytest.approx(1.0, abs=0.05)
    m = np.zeros((128, 128), dtype=np.uint8)
    m[0:64, 0:64] = 1
    assert dimensao_caixas(m, eps=[1, 2, 4, 8, 16]).D == pytest.approx(2.0, abs=EXATO)


# --- Sierpinski -----------------------------------------------------------


def test_regra_90_primeiras_linhas():
    m = regra_90(4)
    esperado = np.array([
        [0, 0, 0, 1, 0, 0, 0],
        [0, 0, 1, 0, 1, 0, 0],
        [0, 1, 0, 0, 0, 1, 0],
        [1, 0, 1, 0, 1, 0, 1],
    ])
    assert (m == esperado).all()


@pytest.mark.parametrize("k", [0, 1, 3, 6, 9])
def test_sierpinski_da_regra_90_e_pascal_mod_2(k):
    assert (sierpinski(k) == sierpinski_lucas(k)).all()


def test_sierpinski_bate_com_binomiais():
    s = sierpinski(4)
    for i in range(16):
        for j in range(16):
            assert s[i, j] == (math.comb(i, j) % 2 if j <= i else 0)


@pytest.mark.parametrize("k", [5, 7, 9, 10])
def test_sierpinski_tem_N_igual_3_elevado(k):
    r = dimensao_caixas(sierpinski(k))
    for e, n in r.pontos:
        m = int(round(math.log2(e)))
        assert n == 3 ** (k - m)


@pytest.mark.parametrize("k", [5, 7, 9, 10])
def test_sierpinski_tem_D_log3_log2(k):
    r = dimensao_caixas(sierpinski(k))
    assert r.D == pytest.approx(D_SIERPINSKI, abs=EXATO)
    assert r.R2 == pytest.approx(1.0, abs=EXATO)


def test_regra_90_crua_sem_eps_1_fica_perto():
    m = regra_90(512)
    eps = tamanhos_padrao(m.shape)
    assert dimensao_caixas(m, eps[1:]).D == pytest.approx(D_SIERPINSKI, abs=0.02)


def test_validar_casos_registra_todos():
    casos = {c["caso"]: c for c in validar_casos(k_sierpinski=7, L_simples=64)}
    assert casos["sierpinski"]["erro"] == pytest.approx(0.0, abs=EXATO)
    assert casos["quadrado"]["erro"] == pytest.approx(0.0, abs=EXATO)
    assert casos["segmento_horizontal"]["erro"] == pytest.approx(0.0, abs=EXATO)
    assert casos["segmento_diagonal"]["erro"] == pytest.approx(0.0, abs=EXATO)
    assert casos["quadrado_L101"]["erro"] < 0       # caixas parciais puxam para baixo
    for c in casos.values():
        assert len(c["eps"]) == len(c["N"]) >= 2


# --- mancha da epidemia ---------------------------------------------------


LOTE = dict(L=32, p_rec=0.3, n_iniciais=1, p_infs=(0.1, 0.4), repeticoes=4,
            semente_base=7, passos_max=500)


def test_mancha_e_I_mais_R():
    g = np.array([[SUSCETIVEL, INFECTADO], [RECUPERADO, SUSCETIVEL]])
    assert mancha(g).tolist() == [[False, True], [True, False]]


def test_medir_rodada_reprodutivel():
    eps = tamanhos_padrao((32, 32))
    a = medir_rodada(32, 0.4, 0.3, 1, 7, 2, eps)
    b = medir_rodada(32, 0.4, 0.3, 1, 7, 2, eps)
    assert _mesmo(a, b)


def test_medir_rodada_so_mede_D_em_surto_grande():
    eps = tamanhos_padrao((32, 32))
    sem_contagio = medir_rodada(32, 0.0, 0.3, 1, 7, 0, eps)
    assert not sem_contagio["borda"]
    assert np.isnan(sem_contagio["D"])
    assert sem_contagio["N_eps1"] == 1
    cheio = medir_rodada(32, 1.0, 0.0, 1, 7, 0, eps, passos_max=40)
    assert cheio["borda"]
    assert cheio["D"] == pytest.approx(2.0, abs=EXATO)   # grade toda atingida


@pytest.fixture(scope="module")
def lote():
    return rodar_lote_mancha(**LOTE)


def test_lote_reprodutivel_com_a_mesma_semente(lote):
    outro = rodar_lote_mancha(**LOTE)
    assert _mesmo(outro["rodadas"], lote["rodadas"])


def test_lote_muda_com_outra_semente(lote):
    outro = rodar_lote_mancha(**{**LOTE, "semente_base": 8})
    assert not _mesmo(outro["rodadas"], lote["rodadas"])


def test_rodada_nao_depende_da_lista_de_p_inf(lote):
    so_um = rodar_lote_mancha(**{**LOTE, "p_infs": (0.4,)})
    alto = [r for r in lote["rodadas"] if r["p_inf"] == 0.4]
    assert _mesmo(so_um["rodadas"], alto)


def test_agregado_bate_com_as_rodadas(lote):
    for x in lote["resumo"]:
        rp = [r for r in lote["rodadas"] if r["p_inf"] == x["p_inf"]]
        s = [r for r in rp if r["borda"]]
        assert x["surtos"] == len(s)
        assert x["prob_surto"] == pytest.approx(len(s) / len(rp))
        if s:
            assert x["D_media"] == pytest.approx(np.mean([r["D"] for r in s]))


def test_agregar_sem_surtos_da_nan():
    r = {"p_inf": 0.0, "borda": False, "limite_passos": False,
         "fracao_atingida": 0.001, "D": float("nan"), "R2": float("nan"),
         "D_sem_eps1": float("nan")}
    x = agregar_mancha([r, dict(r)])
    assert x["surtos"] == 0
    assert np.isnan(x["D_media"]) and np.isnan(x["R2_min"])


def test_salvar_gera_arquivos_identicos_ao_repetir(lote, tmp_path):
    val = validar_casos(k_sierpinski=6, L_simples=32, L_nao_alinhado=21)
    a = salvar_resultados(val, lote, tmp_path / "a")
    b = salvar_resultados(val, rodar_lote_mancha(**LOTE), tmp_path / "b")
    assert [p.name for p in a] == [p.name for p in b]
    for pa, pb in zip(a, b):
        assert pa.read_bytes() == pb.read_bytes()
