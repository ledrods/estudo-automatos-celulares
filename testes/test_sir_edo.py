"""Testes do SIR clássico em equações (Etapa 2).

O modelo é determinístico: não há sorteio, então não há semente a fixar.

Tolerâncias:
- conservação de S + I + R = 1: erro absoluto <= 1e-12 em todos os pontos;
- tamanho final e pico (numérico x teórico): erro absoluto <= 1e-8;
- limiar: "não cresce" quer dizer que I nunca passa de I(0) por mais de 1e-12
  e que nenhum passo de I sobe mais que 1e-13; "cresce" quer dizer que o pico
  numérico fica acima de I(0);
- positividade: nenhuma proporção abaixo de -1e-12. No fim da epidemia I fica
  perto de zero e oscila com amplitude da ordem de 1e-13 (ruído numérico).
"""

import numpy as np
import pytest
from scipy.special import lambertw

from sir_edo import (
    integrar_sir,
    numero_reprodutivo,
    pico_infectados,
    tamanho_final,
)

TOL_CONSERVACAO = 1e-12
TOL_TEORIA = 1e-8

# (beta, gamma, S(0), I(0)); R(0) = 1 - S(0) - I(0)
CASOS_EPIDEMIA = [
    pytest.param(0.3, 0.1, 0.999, 0.001, id="R0=3"),
    pytest.param(0.2, 0.1, 0.999, 0.001, id="R0=2"),
    pytest.param(0.12, 0.1, 0.999, 0.001, id="R0=1.2"),
    pytest.param(0.5, 0.1, 0.99, 0.01, id="R0=5"),
    pytest.param(0.2, 0.1, 0.6, 0.01, id="R0=2,R(0)=0.39"),
]

CASOS_SEM_CRESCIMENTO = [
    pytest.param(0.05, 0.1, 0.999, 0.001, id="R0=0.5"),
    pytest.param(0.1, 0.1, 0.999, 0.001, id="R0=1,S0<1"),
    pytest.param(0.3, 0.1, 0.25, 0.01, id="R0=3,R0S0=0.75"),
    pytest.param(1.0, 0.5, 0.5, 0.01, id="R0S0=1_exato"),
]

CASOS_COM_CRESCIMENTO = [
    pytest.param(0.3, 0.1, 0.999, 0.001, id="R0=3"),
    pytest.param(0.12, 0.1, 0.999, 0.001, id="R0=1.2"),
    pytest.param(0.3, 0.1, 0.35, 0.01, id="R0=3,R0S0=1.05"),
    pytest.param(1.0, 0.5, 0.51, 0.01, id="R0S0=1.02"),
]


T_MAX = 3000.0  # longo o bastante para I praticamente zerar em todos os casos
N_PONTOS = 30001  # passo de saída 0,1 unidade de tempo


def _integrar(beta, gamma, s0, i0):
    return integrar_sir(beta, gamma, s0, i0, t_max=T_MAX, n_pontos=N_PONTOS)


# Valores teóricos simples


def test_numero_reprodutivo():
    assert numero_reprodutivo(0.3, 0.1) == pytest.approx(3.0)
    assert numero_reprodutivo(0.05, 0.1) == pytest.approx(0.5)
    with pytest.raises(ValueError):
        numero_reprodutivo(0.3, 0.0)


@pytest.mark.parametrize("r0", [1.2, 2.0, 3.0, 5.0])
def test_tamanho_final_confere_com_lambert_w(r0):
    # Com R(0) = 0 e S(0) = 1 - I(0), a equação 1 - x = S(0) e^(-R0 x) tem
    # solução fechada x = 1 + W0(-R0 S(0) e^(-R0)) / R0 (ramo principal).
    # Confere o resolvedor numérico por um caminho independente.
    gamma, i0 = 0.1, 1e-3
    s0 = 1.0 - i0
    exato = 1.0 + lambertw(-r0 * s0 * np.exp(-r0)).real / r0
    assert tamanho_final(r0 * gamma, gamma, s0, i0) == pytest.approx(exato, abs=1e-12)


def test_tamanho_final_satisfaz_a_equacao_implicita():
    beta, gamma, s0, i0 = 0.3, 0.1, 0.999, 0.001
    r0 = beta / gamma
    x = tamanho_final(beta, gamma, s0, i0)
    assert 1.0 - x - s0 * np.exp(-r0 * x) == pytest.approx(0.0, abs=1e-14)
    assert 1.0 - s0 <= x < 1.0  # sempre sobram suscetíveis


def test_entradas_invalidas():
    with pytest.raises(ValueError):
        integrar_sir(0.3, 0.1, 0.8, 0.3)  # S(0) + I(0) > 1
    with pytest.raises(ValueError):
        tamanho_final(0.3, 0.1, 0.999, 0.0)  # sem infectados


# Conservação


@pytest.mark.parametrize("beta, gamma, s0, i0", CASOS_EPIDEMIA + CASOS_SEM_CRESCIMENTO)
def test_conservacao_da_populacao(beta, gamma, s0, i0):
    sol = _integrar(beta, gamma, s0, i0)
    total = sol.S + sol.I + sol.R
    assert np.max(np.abs(total - 1.0)) <= TOL_CONSERVACAO
    for curva in (sol.S, sol.I, sol.R):
        assert np.all(curva >= -TOL_CONSERVACAO)


# Numérico x teórico


@pytest.mark.parametrize("beta, gamma, s0, i0", CASOS_EPIDEMIA)
def test_tamanho_final_numerico_bate_com_teorico(beta, gamma, s0, i0):
    sol = _integrar(beta, gamma, s0, i0)
    assert sol.I[-1] < 1e-12  # a epidemia acabou dentro do tempo integrado
    teorico = tamanho_final(beta, gamma, s0, i0)
    assert abs(sol.R[-1] - teorico) <= TOL_TEORIA


@pytest.mark.parametrize("beta, gamma, s0, i0", CASOS_EPIDEMIA)
def test_pico_numerico_bate_com_teorico(beta, gamma, s0, i0):
    sol = _integrar(beta, gamma, s0, i0)
    teorico = pico_infectados(beta, gamma, s0, i0)
    r0 = beta / gamma

    # O evento acha o instante em que S = 1/R0; ali I tem de valer I_max.
    assert sol.t_pico is not None
    assert abs(sol.I_pico - teorico) <= TOL_TEORIA
    assert sol.S[np.argmax(sol.I)] == pytest.approx(1.0 / r0, abs=1e-2)

    # Nenhum ponto da curva passa do pico teórico.
    assert np.max(sol.I) <= teorico + TOL_TEORIA


# Limiar R0 S(0) = 1


@pytest.mark.parametrize("beta, gamma, s0, i0", CASOS_SEM_CRESCIMENTO)
def test_nao_cresce_quando_r0_s0_menor_ou_igual_a_1(beta, gamma, s0, i0):
    assert numero_reprodutivo(beta, gamma) * s0 <= 1.0
    sol = _integrar(beta, gamma, s0, i0)

    assert np.max(sol.I) <= i0 + 1e-12
    assert np.all(np.diff(sol.I) <= 1e-13)  # I só diminui (a menos do ruído)
    assert sol.t_pico is None
    assert pico_infectados(beta, gamma, s0, i0) == i0


@pytest.mark.parametrize("beta, gamma, s0, i0", CASOS_COM_CRESCIMENTO)
def test_cresce_quando_r0_s0_maior_que_1(beta, gamma, s0, i0):
    assert numero_reprodutivo(beta, gamma) * s0 > 1.0
    sol = _integrar(beta, gamma, s0, i0)

    assert sol.I[1] > i0  # já sobe no primeiro intervalo
    assert np.max(sol.I) > i0
    assert sol.t_pico is not None and sol.t_pico > 0
    assert pico_infectados(beta, gamma, s0, i0) > i0
