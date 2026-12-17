"""Testes leves do script de figuras (Etapa 6).

Não geram as figuras: conferem a vírgula decimal, a escolha da rodada
ilustrativa e que a rodada refeita bate com os dados salvos da Etapa 5.
"""

import numpy as np
import pytest

import gerar_figuras as gf


def test_num_usa_virgula_decimal():
    assert gf.num(0.075) == "0,075"
    assert gf.num(0.0746, 4) == "0,0746"
    assert gf.num(2.0, 3) == "2,000"
    assert gf.num(20) == "20"


@pytest.fixture(scope="module")
def rodadas5():
    return gf.ler_csv(gf.ARQUIVOS_LIDOS["etapa5_mancha_rodadas"])


@pytest.fixture(scope="module")
def param5():
    return gf.ler_json(gf.ARQUIVOS_LIDOS["etapa5_parametros"])["parametros"]


@pytest.mark.parametrize("p", [gf.P_PERTO_LIMIAR, gf.P_ALTO])
def test_rodada_representativa_e_surto_mediano(rodadas5, p):
    linha = gf.rodada_representativa(rodadas5, p)
    assert linha["borda"] == "1"
    surtos = sorted(float(x["fracao_atingida"]) for x in rodadas5
                    if np.isclose(float(x["p_inf"]), p) and x["borda"] == "1")
    assert float(linha["fracao_atingida"]) == surtos[(len(surtos) - 1) // 2]
    # mesma escolha ao repetir
    assert gf.rodada_representativa(rodadas5, p)["rodada"] == linha["rodada"]


def test_rodada_representativa_sem_surto(rodadas5):
    with pytest.raises(ValueError):
        gf.rodada_representativa(rodadas5, 0.065)


def test_rodada_refeita_bate_com_o_csv(rodadas5, param5):
    linha = gf.rodada_representativa(rodadas5, gf.P_ALTO)
    res, t_pico = gf.refazer_rodada(param5, linha)
    assert np.count_nonzero(res.grade_final) == int(linha["atingidas"])
    assert 0 < t_pico < res.passos_executados


def test_retrato_do_pico_tem_infectadas(rodadas5, param5):
    linha = gf.rodada_representativa(rodadas5, gf.P_ALTO)
    r = gf.retratos_da_rodada(param5, linha)
    assert np.any(r["grade_pico"] == 1)          # há infectadas no pico
    assert not np.any(r["grade_fim"] == 1)       # e nenhuma no fim
