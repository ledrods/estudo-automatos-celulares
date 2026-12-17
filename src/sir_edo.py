"""SIR clássico em equações diferenciais (Etapa 2).

Modelo de Keeling e Rohani (2008, cap. 2), sem nascimentos nem mortes, em
proporções da população (S + I + R = 1):

    dS/dt = -beta S I
    dI/dt =  beta S I - gamma I
    dR/dt =  gamma I

É a régua contra a qual o autômato da Etapa 3 vai ser comparado. As fórmulas
dos valores teóricos (R0, tamanho final e pico) estão deduzidas em
`notas/fundamentos.md`, seções 3.4 a 3.6.

Como S + I + R = 1, a condição inicial é dada por S(0) e I(0), e
R(0) = 1 - S(0) - I(0). Com R(0) = 0 as fórmulas ficam exatamente as das notas;
com R(0) > 0 (parte da população já imune) elas valem com o ajuste indicado em
cada função.
"""

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


@dataclass
class SolucaoSIR:
    """Resultado de uma integração do SIR.

    t, S, I, R: tempos e proporções nos pontos pedidos.
    t_pico, I_pico: instante e valor do pico de infectados, localizados pelo
        evento S = 1/R0. Ficam como None quando I não cresce (R0 S(0) <= 1).
    """

    t: np.ndarray
    S: np.ndarray
    I: np.ndarray
    R: np.ndarray
    t_pico: float | None
    I_pico: float | None


def _validar(beta, gamma, s0, i0):
    if beta < 0:
        raise ValueError("beta precisa ser >= 0")
    if gamma <= 0:
        raise ValueError("gamma precisa ser > 0")
    if s0 < 0 or i0 < 0:
        raise ValueError("S(0) e I(0) precisam ser >= 0")
    if s0 + i0 > 1 + 1e-12:
        raise ValueError("S(0) + I(0) precisa ser <= 1")


def derivadas(t, y, beta, gamma):
    """Lado direito das três equações do SIR, na ordem (S, I, R)."""
    S, I, R = y
    infeccao = beta * S * I
    recuperacao = gamma * I
    return [-infeccao, infeccao - recuperacao, recuperacao]


def integrar_sir(beta, gamma, s0, i0, t_max=1000.0, n_pontos=2001,
                 rtol=1e-10, atol=1e-14):
    """Integra o SIR de t = 0 a t = t_max com scipy.integrate.solve_ivp.

    Usa o método DOP853 (Runge-Kutta de ordem 8) com tolerâncias apertadas,
    porque a solução serve de referência. R(0) = 1 - s0 - i0. Com atol = 1e-14,
    quando I já está perto de zero no fim da epidemia ele oscila em torno de
    zero com amplitude da ordem de 1e-13 (ruído numérico, não dinâmica).

    Devolve uma SolucaoSIR com as curvas em n_pontos tempos igualmente
    espaçados e o pico localizado pelo evento S = 1/R0 (é quando dI/dt = 0).
    """
    _validar(beta, gamma, s0, i0)
    y0 = [s0, i0, 1.0 - s0 - i0]
    t_eval = np.linspace(0.0, t_max, n_pontos)

    limiar_s = gamma / beta if beta > 0 else np.inf

    def evento_pico(t, y, beta, gamma):
        return y[0] - limiar_s

    evento_pico.direction = -1  # S cai e atravessa 1/R0: I passa pelo máximo

    sol = solve_ivp(
        derivadas, (0.0, t_max), y0, method="DOP853", t_eval=t_eval,
        args=(beta, gamma), events=evento_pico, rtol=rtol, atol=atol,
    )
    if not sol.success:
        raise RuntimeError(f"solve_ivp falhou: {sol.message}")

    # Um evento em t = 0 só acontece com R0 S(0) = 1 exato: I não cresce.
    t_pico = I_pico = None
    eventos = [k for k, te in enumerate(sol.t_events[0]) if te > 0]
    if eventos:
        k = eventos[0]
        t_pico = float(sol.t_events[0][k])
        I_pico = float(sol.y_events[0][k][1])

    S, I, R = sol.y
    return SolucaoSIR(t=sol.t, S=S, I=I, R=R, t_pico=t_pico, I_pico=I_pico)


def numero_reprodutivo(beta, gamma):
    """R0 = beta / gamma (notas/fundamentos.md, seção 3.4)."""
    if gamma <= 0:
        raise ValueError("gamma precisa ser > 0")
    return beta / gamma


def tamanho_final(beta, gamma, s0, i0):
    """Tamanho final R(infinito), resolvendo a equação implícita numericamente.

    Das notas (seção 3.5), com R(0) = 0 e I(infinito) = 0:

        1 - R(inf) - S(0) exp(-R0 R(inf)) = 0.

    Com R(0) = 1 - S(0) - I(0) > 0, a mesma dedução (dS/dR = -R0 S) dá
    S(inf) = S(0) exp(-R0 (R(inf) - R(0))), e a equação vira

        1 - R(inf) - S(0) exp(-R0 (R(inf) - R(0))) = 0.

    A raiz fica no intervalo [1 - S(0), 1]: no fim, todo mundo que começou
    infectado ou recuperado está em R. Nesse intervalo a função começa >= 0,
    termina < 0 e é côncava, então a raiz é única. Resolvida com brentq.

    Devolve R(inf), a proporção total de recuperados no fim (inclui R(0)).
    """
    _validar(beta, gamma, s0, i0)
    if i0 <= 0:
        raise ValueError("Sem infectados no início não há epidemia: I(0) precisa ser > 0")
    r0 = numero_reprodutivo(beta, gamma)
    rec0 = 1.0 - s0 - i0
    if s0 == 0:
        return 1.0

    def f(x):
        return 1.0 - x - s0 * np.exp(-r0 * (x - rec0))

    a, b = 1.0 - s0, 1.0
    if f(a) == 0.0:  # i0 tão pequeno que some no arredondamento
        return a
    return brentq(f, a, b, xtol=1e-15, rtol=4 * np.finfo(float).eps, maxiter=200)


def pico_infectados(beta, gamma, s0, i0):
    """Pico de infectados I_max (notas/fundamentos.md, seção 3.6).

    Ao longo da solução, I + S - (1/R0) ln S é constante (não depende de R,
    então vale também com R(0) > 0). Se R0 S(0) > 1, o pico ocorre quando
    S = 1/R0 e vale

        I_max = I(0) + S(0) - (1/R0) (1 + ln(R0 S(0))).

    Se R0 S(0) <= 1, I só diminui e o máximo é o próprio I(0).
    """
    _validar(beta, gamma, s0, i0)
    r0 = numero_reprodutivo(beta, gamma)
    if r0 * s0 <= 1.0:
        return float(i0)
    return i0 + s0 - (1.0 + np.log(r0 * s0)) / r0
