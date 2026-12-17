"""Testes leves da comparação em lote (Etapa 4).

Conferem a conversão de parâmetros autômato -> EDO, o agregador, o limiar
observado e a reprodutibilidade com as sementes. Os lotes aqui são pequenos
(grade 15 x 15, poucas rodadas), para o arquivo rodar em poucos segundos.
"""

import numpy as np
import pytest

from ac_sir import INFECTADO, RECUPERADO, SUSCETIVEL
from comparacao_lote import (
    Rodada,
    agregar,
    chegou_a_borda,
    gerador_da_rodada,
    limiar_observado,
    p_inf_limiar_edo,
    parametros_edo,
    posicoes_iniciais,
    rodar_lote,
    rodar_uma,
    salvar_resultados,
    transmissibilidade,
)
from sir_edo import pico_infectados, tamanho_final

LOTE_PEQUENO = dict(L=15, p_rec=0.3, n_iniciais=1, p_infs=(0.05, 0.2, 0.6),
                    repeticoes=4, semente_base=7, passos_max=300)


# --- conversão de parâmetros ---------------------------------------------


@pytest.mark.parametrize("p_inf,p_rec,L,n0", [
    (0.1, 0.2, 101, 1), (0.05, 0.5, 21, 3), (0.0, 1.0, 11, 1), (1.0, 0.1, 5, 25),
])
def test_parametros_edo(p_inf, p_rec, L, n0):
    par = parametros_edo(p_inf, p_rec, L, n0)
    N = L * L
    assert par.N == N
    assert par.beta == pytest.approx(8 * p_inf)
    assert par.gamma == pytest.approx(p_rec)
    assert par.R0 == pytest.approx(8 * p_inf / p_rec)
    assert par.i0 == pytest.approx(n0 / N)
    assert par.s0 == pytest.approx((N - n0) / N)
    assert par.s0 + par.i0 == pytest.approx(1.0)  # R(0) = 0


@pytest.mark.parametrize("args", [
    (-0.1, 0.2, 11, 1), (1.1, 0.2, 11, 1), (0.1, 0.0, 11, 1),
    (0.1, 0.2, 11, 0), (0.1, 0.2, 3, 10),
])
def test_parametros_edo_recusa_valores_invalidos(args):
    with pytest.raises(ValueError):
        parametros_edo(*args)


def test_limiar_edo_e_onde_R0_S0_vale_1():
    p = p_inf_limiar_edo(0.2, 101, 1)
    par = parametros_edo(p, 0.2, 101, 1)
    assert par.R0 * par.s0 == pytest.approx(1.0)


@pytest.mark.parametrize("p_inf,p_rec", [(0.1, 0.2), (0.3, 0.05), (0.7, 0.9)])
def test_transmissibilidade_bate_com_a_soma_da_geometrica(p_inf, p_rec):
    d = np.arange(1, 5000)
    prob_d = (1 - p_rec) ** (d - 1) * p_rec
    esperado = 1 - np.sum(prob_d * (1 - p_inf) ** d)
    assert transmissibilidade(p_inf, p_rec) == pytest.approx(esperado, abs=1e-12)


def test_transmissibilidade_casos_limite():
    assert transmissibilidade(0.0, 0.3) == 0.0
    assert transmissibilidade(1.0, 0.3) == 1.0
    assert transmissibilidade(0.4, 1.0) == pytest.approx(0.4)  # dura 1 passo
    assert 8 * transmissibilidade(0.1, 0.2) <= 8 * 0.1 / 0.2


# --- condição inicial e borda ------------------------------------------------


def test_posicoes_iniciais_comecam_no_centro_e_sao_distintas():
    assert posicoes_iniciais(11, 1) == [(5, 5)]
    pos = posicoes_iniciais(11, 9)
    assert len(set(pos)) == 9
    assert all(max(abs(a - 5), abs(b - 5)) <= 1 for a, b in pos)


def test_condicao_inicial_do_automato_bate_com_a_das_edo():
    L, n0 = 15, 4
    _, res = rodar_uma(L, 0.2, 0.3, n0, 1, 0, passos_max=0,
                       devolver_series=True)
    par = parametros_edo(0.2, 0.3, L, n0)
    assert res.I[0] == n0
    assert res.s[0] == pytest.approx(par.s0)
    assert res.i[0] == pytest.approx(par.i0)
    assert res.r[0] == 0.0


def test_chegou_a_borda():
    g = np.full((7, 7), SUSCETIVEL, dtype=np.int8)
    g[3, 3] = RECUPERADO
    assert not chegou_a_borda(g)
    g[0, 4] = RECUPERADO
    assert chegou_a_borda(g)
    g[0, 4] = SUSCETIVEL
    g[5, 6] = INFECTADO
    assert chegou_a_borda(g)


# --- agregador e limiar -------------------------------------------------------


def _rodada(R, I, borda, t=10, passos=50):
    return Rodada("fixo", 0.1, 0, R, I, t, passos, borda, False)


def test_agregar_estatisticas():
    rods = [_rodada(0.9, 0.2, True), _rodada(0.8, 0.1, True),
            _rodada(0.01, 0.005, False), _rodada(0.02, 0.006, False)]
    a = agregar(rods)
    R = np.array([0.9, 0.8, 0.01, 0.02])
    assert a["repeticoes"] == 4 and a["n_surtos"] == 2
    assert a["prob_surto"] == 0.5
    assert a["prob_surto_ep"] == pytest.approx(np.sqrt(0.25 / 4))
    assert a["ac_R_final_media"] == pytest.approx(R.mean())
    assert a["ac_R_final_dp"] == pytest.approx(R.std(ddof=1))
    assert a["ac_R_final_p50"] == pytest.approx(np.median(R))
    assert a["ac_R_final_surtos_media"] == pytest.approx(0.85)
    assert a["ac_I_max_surtos_media"] == pytest.approx(0.15)
    assert a["n_limite_passos"] == 0


def test_agregar_sem_surtos_da_nan():
    a = agregar([_rodada(0.01, 0.01, False), _rodada(0.02, 0.01, False)])
    assert a["n_surtos"] == 0
    assert np.isnan(a["ac_R_final_surtos_media"])


def test_agregar_recusa_misturar_p_inf():
    r2 = Rodada("fixo", 0.2, 1, 0.5, 0.1, 5, 20, True, False)
    with pytest.raises(ValueError):
        agregar([_rodada(0.5, 0.1, True), r2])


def test_limiar_observado_interpola():
    p = [0.1, 0.2, 0.3, 0.4]
    assert limiar_observado(p, [0.0, 0.2, 0.6, 1.0]) == pytest.approx(0.275)
    assert limiar_observado(p, [0.0, 0.5, 0.9, 1.0]) == pytest.approx(0.2)
    assert limiar_observado(p, [0.0, 0.1, 0.2, 0.3]) is None
    assert limiar_observado(p, [0.7, 0.8, 0.9, 1.0]) == pytest.approx(0.1)
    with pytest.raises(ValueError):
        limiar_observado([0.2, 0.1], [0.0, 1.0])


# --- lote: equivalência com as EDOs e reprodutibilidade ----------------------


@pytest.fixture(scope="module")
def lote():
    return rodar_lote(**LOTE_PEQUENO)


def test_lote_usa_as_edo_equivalentes(lote):
    for x in lote["resumo"]:
        par = parametros_edo(x["p_inf"], x["p_rec"], x["L"], x["n_iniciais"])
        assert x["beta"] == pytest.approx(par.beta)
        assert x["gamma"] == pytest.approx(par.gamma)
        assert x["R0_equivalente"] == pytest.approx(par.R0)
        assert x["edo_R_final"] == pytest.approx(
            tamanho_final(par.beta, par.gamma, par.s0, par.i0))
        assert x["edo_I_max"] == pytest.approx(
            pico_infectados(par.beta, par.gamma, par.s0, par.i0))


def test_lote_agregado_bate_com_as_rodadas(lote):
    for x in lote["resumo"]:
        rods = [r for r in lote["rodadas"]
                if r.contorno == x["contorno"] and r.p_inf == x["p_inf"]]
        assert len(rods) == LOTE_PEQUENO["repeticoes"]
        assert x["ac_R_final_media"] == pytest.approx(np.mean([r.R_final for r in rods]))
        assert x["ac_I_max_media"] == pytest.approx(np.mean([r.I_max for r in rods]))


def test_lote_series_medias_terminam_no_R_final_medio(lote):
    for x in lote["resumo"]:
        s = lote["series"][(x["contorno"], x["p_inf"])]["ac_media"]
        assert s[:, -1].sum() == pytest.approx(1.0)
        assert s[2, -1] == pytest.approx(x["ac_R_final_media"])


def test_lote_reprodutivel_com_a_mesma_semente(lote):
    de_novo = rodar_lote(**LOTE_PEQUENO)
    assert de_novo["rodadas"] == lote["rodadas"]
    assert de_novo["limiares"] == lote["limiares"]


def test_lote_muda_com_outra_semente(lote):
    outro = rodar_lote(**{**LOTE_PEQUENO, "semente_base": 8})
    assert [r.R_final for r in outro["rodadas"]] != [r.R_final for r in lote["rodadas"]]


def test_rodada_nao_depende_da_lista_de_p_inf(lote):
    so_um = rodar_lote(**{**LOTE_PEQUENO, "p_infs": (0.2,), "contornos": ("fixo",)})
    esperadas = [r for r in lote["rodadas"] if r.p_inf == 0.2 and r.contorno == "fixo"]
    assert so_um["rodadas"] == esperadas


def test_gerador_da_rodada_reprodutivel():
    a = gerador_da_rodada(2026, 3).random(5)
    b = gerador_da_rodada(2026, 3).random(5)
    c = gerador_da_rodada(2026, 4).random(5)
    assert np.array_equal(a, b) and not np.array_equal(a, c)


def test_salvar_gera_arquivos_identicos_ao_repetir(lote, tmp_path):
    a = salvar_resultados(lote, tmp_path / "a")
    b = salvar_resultados(rodar_lote(**LOTE_PEQUENO), tmp_path / "b")
    for ca, cb in zip(a, b):
        if ca.suffix == ".npz":
            za, zb = np.load(ca), np.load(cb)
            assert sorted(za.files) == sorted(zb.files)
            for k in za.files:
                np.testing.assert_array_equal(za[k], zb[k])
        else:
            assert ca.read_bytes() == cb.read_bytes()
