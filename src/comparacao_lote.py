"""Comparação em lote: autômato SIR x SIR de equações (Etapa 4).

Roda muitas repetições do autômato (src/ac_sir.py) para cada probabilidade de
contágio p_inf, com p_rec, lado da grade L e número de infectadas iniciais
fixos e explícitos, e compara com a solução do SIR de equações
(src/sir_edo.py) com os parâmetros equivalentes.

Correspondência de parâmetros (autômato -> EDO), com 1 passo do autômato como
unidade de tempo:

- beta = 8 * p_inf. Em mistura total, uma suscetível teria em média 8 * I
  vizinhos infectados (I = proporção de infectados), e com p_inf pequeno
  1 - (1 - p_inf)^k ~ k * p_inf. A taxa de novas infecções fica
  ~ 8 * p_inf * S * I, que é o termo beta * S * I das EDOs. Para p_inf grande
  a aproximação piora, porque 1 - (1 - p_inf)^k < k * p_inf.
- gamma = p_rec. No autômato o tempo infectado é geométrico com média
  1/p_rec passos; nas EDOs o período infeccioso médio é 1/gamma
  (notas/fundamentos.md, seções 1.2 e 3.3).
- R0 equivalente = beta / gamma = 8 * p_inf / p_rec.

Condição inicial: o autômato começa com n_iniciais infectadas numa grade de
N = L * L células, o resto suscetível. As EDOs usam as mesmas proporções:
S(0) = (N - n_iniciais) / N, I(0) = n_iniciais / N, R(0) = 0. Usar I(0) = 0
ou S(0) = 1 daria uma EDO sem epidemia, e um I(0) maior que o do autômato
adiantaria o pico. O tamanho final das EDOs, R(inf), inclui as infectadas
iniciais, como o R final do autômato.

Também vai para as saídas a transmissibilidade T: a chance de uma infectada
contagiar um vizinho suscetível antes de se recuperar, se ninguém mais o
contagiar. Com o tempo infectado D geométrico,

    T = 1 - E[(1 - p_inf)^D] = p_inf / (1 - (1 - p_inf) (1 - p_rec)),

e 8 * T é o número esperado de vizinhos que uma infectada contagia numa
vizinhança toda suscetível. 8 * T <= R0 equivalente, porque um vizinho só
pode ser infectado uma vez.

Surto grande e limiar observado: uma rodada é um "surto grande" quando a
mancha (células que foram infectadas) chega à borda da grade, isto é, a
alguma célula da primeira ou da última linha ou coluna. Com uma infectada no
centro isso quer dizer que a epidemia andou L // 2 células. O limiar
observado é o p_inf em que a fração de surtos grandes cruza 1/2, por
interpolação linear entre os p_inf da lista. É o critério de uma mancha que
atravessa meia grade; não depende de um corte arbitrário no tamanho final.
As estatísticas saem para todas as rodadas e só para os surtos grandes: as
EDOs não têm extinção ao acaso, então a comparação justa do tamanho de uma
epidemia que pegou é com os surtos grandes.

Sementes: a rodada r usa numpy.random.default_rng([semente_base, r]), a mesma
para todos os p_inf e os dois contornos (números aleatórios comuns). Assim a
diferença entre dois p_inf, ou entre contorno fixo e periódico, não vem de
sorteios diferentes, e o resultado de um p_inf não muda quando a lista de
p_inf muda.

Uso (a partir da raiz do repositório):

    python src/comparacao_lote.py
    python src/comparacao_lote.py --L 101 --p-rec 0.2 --n-iniciais 1 \
        --repeticoes 200 --semente-base 2026

Os arquivos saem em resultados/ (ver salvar_resultados). Eles não têm data
nem tempo de execução, então rodar de novo com os mesmos parâmetros dá
arquivos idênticos.
"""

import argparse
import csv
import json
import platform
import sys
import time
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import scipy

sys.path.insert(0, str(Path(__file__).resolve().parent))

from ac_sir import SUSCETIVEL, grade_inicial, simular  # noqa: E402
from sir_edo import (  # noqa: E402
    integrar_sir,
    numero_reprodutivo,
    pico_infectados,
    tamanho_final,
)

VIZINHOS_MOORE = 8

# Padrões da rodada principal. A lista de p_inf é mais densa entre 0,02 e
# 0,10, onde ficam o limiar das EDOs (p_inf = p_rec / 8 = 0,025) e a subida
# da fração de surtos grandes do autômato vista numa varredura rápida.
L_PADRAO = 101
P_REC_PADRAO = 0.2
N_INICIAIS_PADRAO = 1
REPETICOES_PADRAO = 200
SEMENTE_BASE_PADRAO = 2026
PASSOS_MAX_PADRAO = 5000
P_INF_PADRAO = (
    0.01, 0.02, 0.025, 0.03, 0.04, 0.05, 0.055, 0.06, 0.065, 0.07, 0.075,
    0.08, 0.09, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50,
)
CONTORNOS_PADRAO = ("fixo", "periodico")
NIVEL_LIMIAR = 0.5

CORRESPONDENCIA = {
    "unidade_de_tempo": "1 passo do autômato = 1 unidade de tempo das EDOs",
    "beta": "8 * p_inf (8 vizinhos de Moore; 1 - (1 - p_inf)^k ~ k p_inf com p_inf pequeno)",
    "gamma": "p_rec (tempo infectado geométrico, média 1/p_rec, como 1/gamma)",
    "R0_equivalente": "beta / gamma = 8 * p_inf / p_rec",
    "S0": "(N - n_iniciais) / N, com N = L * L",
    "I0": "n_iniciais / N",
    "R0_inicial": "0",
    "transmissibilidade_T": "p_inf / (1 - (1 - p_inf) * (1 - p_rec))",
    "R0_vizinhanca": "8 * T (vizinhos contagiados numa vizinhança toda suscetível)",
    "surto_grande": "a mancha chega à borda da grade (linha ou coluna 0 ou L - 1)",
    "limiar_observado": "p_inf em que a fração de surtos grandes cruza 1/2 (interpolação linear)",
    "limiar_edo": "R0 equivalente * S(0) = 1, ou seja p_inf = p_rec / (8 * S(0))",
}


# ---------------------------------------------------------------------------
# Correspondência de parâmetros


@dataclass(frozen=True)
class ParametrosEDO:
    """Parâmetros do SIR de equações equivalentes a um autômato."""

    beta: float
    gamma: float
    R0: float
    s0: float
    i0: float
    N: int
    n_iniciais: int


def parametros_edo(p_inf, p_rec, L, n_iniciais):
    """Converte (p_inf, p_rec, L, n_iniciais) do autômato para as EDOs.

    beta = 8 p_inf, gamma = p_rec, R0 = beta / gamma,
    S(0) = (N - n_iniciais) / N, I(0) = n_iniciais / N, com N = L * L.
    """
    if not 0.0 <= p_inf <= 1.0:
        raise ValueError("p_inf precisa estar em [0, 1]")
    if not 0.0 < p_rec <= 1.0:
        raise ValueError("p_rec precisa estar em (0, 1]: com p_rec = 0 não há gamma")
    if L < 1:
        raise ValueError("L precisa ser >= 1")
    N = L * L
    if not 1 <= n_iniciais <= N:
        raise ValueError("n_iniciais precisa estar entre 1 e L * L")
    beta = VIZINHOS_MOORE * p_inf
    gamma = p_rec
    return ParametrosEDO(
        beta=beta,
        gamma=gamma,
        R0=numero_reprodutivo(beta, gamma),
        s0=(N - n_iniciais) / N,
        i0=n_iniciais / N,
        N=N,
        n_iniciais=n_iniciais,
    )


def transmissibilidade(p_inf, p_rec):
    """Chance T de uma infectada contagiar um vizinho antes de se recuperar.

    Com o tempo infectado D geométrico (P(D = d) = (1 - p_rec)^(d - 1) p_rec),
    T = 1 - E[(1 - p_inf)^D] = p_inf / (1 - (1 - p_inf) (1 - p_rec)).
    """
    if not 0.0 <= p_inf <= 1.0:
        raise ValueError("p_inf precisa estar em [0, 1]")
    if not 0.0 < p_rec <= 1.0:
        raise ValueError("p_rec precisa estar em (0, 1]")
    return p_inf / (1.0 - (1.0 - p_inf) * (1.0 - p_rec))


def p_inf_limiar_edo(p_rec, L, n_iniciais):
    """p_inf em que R0 equivalente * S(0) = 1 (limiar das EDOs)."""
    par = parametros_edo(0.0, p_rec, L, n_iniciais)
    return p_rec / (VIZINHOS_MOORE * par.s0)


# ---------------------------------------------------------------------------
# Uma rodada do autômato


def posicoes_iniciais(L, n_iniciais):
    """As n_iniciais células mais perto do centro (L // 2, L // 2).

    Ordem: distância de Chebyshev ao centro, depois linha, depois coluna. Com
    n_iniciais = 1 é só o centro, como em ac_sir.grade_inicial.
    """
    if not 1 <= n_iniciais <= L * L:
        raise ValueError("n_iniciais precisa estar entre 1 e L * L")
    c = L // 2
    celulas = sorted(
        ((lin, col) for lin in range(L) for col in range(L)),
        key=lambda lc: (max(abs(lc[0] - c), abs(lc[1] - c)), lc[0], lc[1]),
    )
    return celulas[:n_iniciais]


def gerador_da_rodada(semente_base, rodada):
    """Gerador da rodada: default_rng([semente_base, rodada])."""
    return np.random.default_rng([int(semente_base), int(rodada)])


def chegou_a_borda(grade):
    """True se alguma célula da moldura da grade foi infectada (não é S)."""
    grade = np.asarray(grade)
    moldura = np.concatenate(
        [grade[0, :], grade[-1, :], grade[1:-1, 0], grade[1:-1, -1]]
    )
    return bool((moldura != SUSCETIVEL).any())


@dataclass
class Rodada:
    """Resumo de uma rodada do autômato (proporções em relação a N)."""

    contorno: str
    p_inf: float
    rodada: int
    R_final: float
    I_max: float
    t_pico: int
    passos: int
    borda: bool
    limite_passos: bool


def rodar_uma(L, p_inf, p_rec, n_iniciais, semente_base, rodada,
              contorno="fixo", passos_max=PASSOS_MAX_PADRAO,
              devolver_series=False):
    """Roda o autômato uma vez e devolve uma Rodada (e as séries, se pedido).

    R_final: proporção de recuperadas no último passo. Se a rodada parou no
    limite de passos com infectadas ainda vivas, limite_passos fica True e
    R_final não é o tamanho final de fato.
    """
    grade0 = grade_inicial(L, posicoes_iniciais(L, n_iniciais))
    res = simular(
        L, p_inf, p_rec, passos_max,
        semente=gerador_da_rodada(semente_base, rodada),
        grade0=grade0, contorno=contorno, guardar_grade_final=True,
    )
    k_pico = int(np.argmax(res.I))
    r = Rodada(
        contorno=contorno,
        p_inf=float(p_inf),
        rodada=int(rodada),
        R_final=float(res.r[-1]),
        I_max=float(res.i[k_pico]),
        t_pico=int(res.t[k_pico]),
        passos=res.passos_executados,
        borda=chegou_a_borda(res.grade_final),
        limite_passos=bool(res.I[-1] > 0),
    )
    if devolver_series:
        return r, res
    return r


# ---------------------------------------------------------------------------
# Agregação


def _estatisticas(valores, prefixo):
    """Média, desvio-padrão amostral, percentis 5, 50 e 95 de uma lista."""
    v = np.asarray(valores, dtype=float)
    chaves = ("media", "dp", "p05", "p50", "p95")
    if v.size == 0:
        return {f"{prefixo}_{k}": float("nan") for k in chaves}
    dp = float(v.std(ddof=1)) if v.size > 1 else float("nan")
    p05, p50, p95 = np.percentile(v, [5, 50, 95])
    return {
        f"{prefixo}_media": float(v.mean()),
        f"{prefixo}_dp": dp,
        f"{prefixo}_p05": float(p05),
        f"{prefixo}_p50": float(p50),
        f"{prefixo}_p95": float(p95),
    }


def agregar(rodadas):
    """Junta as rodadas de um mesmo (contorno, p_inf) num dicionário.

    Estatísticas de R_final, I_max e t_pico para todas as rodadas e só para
    os surtos grandes (borda = True), fração de surtos grandes com seu erro
    padrão, duração média e quantas rodadas pararam no limite de passos.
    """
    if not rodadas:
        raise ValueError("lista de rodadas vazia")
    chaves = {(r.contorno, r.p_inf) for r in rodadas}
    if len(chaves) != 1:
        raise ValueError("agregar recebe rodadas de um só (contorno, p_inf)")
    n = len(rodadas)
    surtos = [r for r in rodadas if r.borda]
    prob = len(surtos) / n
    out = {"repeticoes": n, "n_surtos": len(surtos), "prob_surto": prob,
           "prob_surto_ep": float(np.sqrt(prob * (1 - prob) / n))}
    out.update(_estatisticas([r.R_final for r in rodadas], "ac_R_final"))
    out.update(_estatisticas([r.I_max for r in rodadas], "ac_I_max"))
    out.update(_estatisticas([r.t_pico for r in rodadas], "ac_t_pico"))
    out.update(_estatisticas([r.R_final for r in surtos], "ac_R_final_surtos"))
    out.update(_estatisticas([r.I_max for r in surtos], "ac_I_max_surtos"))
    out.update(_estatisticas([r.t_pico for r in surtos], "ac_t_pico_surtos"))
    out["ac_duracao_media"] = float(np.mean([r.passos for r in rodadas]))
    out["n_limite_passos"] = sum(r.limite_passos for r in rodadas)
    return out


def limiar_observado(p_valores, prob_surto, nivel=NIVEL_LIMIAR):
    """Primeiro p_inf em que prob_surto cruza `nivel`, por interpolação linear.

    p_valores precisa estar em ordem crescente. Devolve None se a curva não
    cruza o nível dentro da lista; se o primeiro ponto já está no nível ou
    acima, devolve o primeiro p_inf (o limiar está nele ou abaixo dele).
    """
    p = np.asarray(p_valores, dtype=float)
    f = np.asarray(prob_surto, dtype=float)
    if p.shape != f.shape or p.size == 0:
        raise ValueError("p_valores e prob_surto precisam ter o mesmo tamanho")
    if np.any(np.diff(p) <= 0):
        raise ValueError("p_valores precisa ser crescente")
    if f[0] >= nivel:
        return float(p[0])
    for k in range(1, p.size):
        if f[k] >= nivel:
            return float(p[k - 1] + (nivel - f[k - 1]) * (p[k] - p[k - 1])
                         / (f[k] - f[k - 1]))
    return None


def resumo_edo(par, t_max):
    """Tamanho final, pico e instante do pico das EDOs equivalentes.

    R_final e I_max vêm das fórmulas de sir_edo (tamanho_final e
    pico_infectados); t_pico e as curvas vêm da integração em passos
    inteiros de 0 a t_max.
    """
    sol = integrar_sir(par.beta, par.gamma, par.s0, par.i0,
                       t_max=float(t_max), n_pontos=int(t_max) + 1)
    return {
        "edo_R_final": float(tamanho_final(par.beta, par.gamma, par.s0, par.i0)),
        "edo_I_max": float(pico_infectados(par.beta, par.gamma, par.s0, par.i0)),
        "edo_t_pico": sol.t_pico,
    }, sol


# ---------------------------------------------------------------------------
# Lote


def rodar_lote(L=L_PADRAO, p_rec=P_REC_PADRAO, n_iniciais=N_INICIAIS_PADRAO,
               p_infs=P_INF_PADRAO, repeticoes=REPETICOES_PADRAO,
               semente_base=SEMENTE_BASE_PADRAO, contornos=CONTORNOS_PADRAO,
               passos_max=PASSOS_MAX_PADRAO, guardar_series=True):
    """Roda o lote inteiro e devolve um dicionário com tudo o que é salvo.

    Chaves: "parametros", "correspondencia", "rodadas" (lista de Rodada),
    "resumo" (uma linha por contorno e p_inf), "limiares" e, se
    guardar_series, "series" (curvas médias do autômato e curvas das EDOs).
    """
    p_infs = tuple(float(p) for p in p_infs)
    if list(p_infs) != sorted(set(p_infs)):
        raise ValueError("p_infs precisa ser crescente e sem repetição")
    if repeticoes < 2:
        raise ValueError("repeticoes precisa ser >= 2 (desvio-padrão)")

    parametros = {
        "L": int(L), "N": int(L * L), "p_rec": float(p_rec),
        "n_iniciais": int(n_iniciais), "repeticoes": int(repeticoes),
        "semente_base": int(semente_base), "passos_max": int(passos_max),
        "p_inf": list(p_infs), "contornos": list(contornos),
        "vizinhanca": "Moore (8)", "nivel_limiar": NIVEL_LIMIAR,
        "posicoes_iniciais": [list(x) for x in posicoes_iniciais(L, n_iniciais)],
    }

    rodadas, resumo = [], []
    series = {}
    edo_cache = {}
    for contorno in contornos:
        for p_inf in p_infs:
            par = parametros_edo(p_inf, p_rec, L, n_iniciais)
            if p_inf not in edo_cache:
                edo_cache[p_inf] = resumo_edo(par, passos_max)
            edo, sol = edo_cache[p_inf]

            soma = np.zeros((3, passos_max + 1))
            soma_surto = np.zeros((3, passos_max + 1))
            dur_max = 0
            grupo = []
            for r in range(repeticoes):
                rod, res = rodar_uma(L, p_inf, p_rec, n_iniciais, semente_base,
                                     r, contorno, passos_max,
                                     devolver_series=True)
                grupo.append(rod)
                if guardar_series:
                    # depois de I = 0 a grade não muda: completa com o último valor
                    n_t = res.t.size
                    bloco = np.empty((3, passos_max + 1))
                    for j, serie in enumerate((res.s, res.i, res.r)):
                        bloco[j, :n_t] = serie
                        bloco[j, n_t:] = serie[-1]
                    soma += bloco
                    if rod.borda:
                        soma_surto += bloco
                    dur_max = max(dur_max, n_t)
            rodadas.extend(grupo)

            linha = {
                "contorno": contorno, "p_inf": p_inf, "p_rec": float(p_rec),
                "L": int(L), "N": par.N, "n_iniciais": int(n_iniciais),
                "beta": par.beta, "gamma": par.gamma, "R0_equivalente": par.R0,
                "S0": par.s0, "I0": par.i0,
                "transmissibilidade_T": transmissibilidade(p_inf, p_rec),
                "R0_vizinhanca": VIZINHOS_MOORE * transmissibilidade(p_inf, p_rec),
            }
            linha.update(edo)
            linha.update(agregar(grupo))
            resumo.append(linha)

            if guardar_series:
                n_s = linha["n_surtos"]
                series[(contorno, p_inf)] = {
                    "ac_media": soma[:, :dur_max] / repeticoes,
                    "ac_media_surtos": (soma_surto[:, :dur_max] / n_s
                                        if n_s else np.full((3, dur_max), np.nan)),
                    "edo": np.vstack([sol.S, sol.I, sol.R])[:, :dur_max],
                }

    limiares = {
        "edo_p_inf": p_inf_limiar_edo(p_rec, L, n_iniciais),
        "edo_R0_equivalente": 1.0 / parametros_edo(0.0, p_rec, L, n_iniciais).s0,
    }
    for contorno in contornos:
        linhas = [x for x in resumo if x["contorno"] == contorno]
        p_lim = limiar_observado([x["p_inf"] for x in linhas],
                                 [x["prob_surto"] for x in linhas])
        limiares[contorno] = {
            "p_inf": p_lim,
            "R0_equivalente": (None if p_lim is None
                               else VIZINHOS_MOORE * p_lim / p_rec),
            "transmissibilidade_T": (None if p_lim is None
                                     else transmissibilidade(p_lim, p_rec)),
        }

    saida = {"parametros": parametros, "correspondencia": CORRESPONDENCIA,
             "rodadas": rodadas, "resumo": resumo, "limiares": limiares}
    if guardar_series:
        saida["series"] = series
    return saida


def efeito_de_borda(resumo, a="fixo", b="periodico"):
    """Diferenças (b - a) por p_inf nas médias de R_final, I_max e prob_surto."""
    por = {(x["contorno"], x["p_inf"]): x for x in resumo}
    out = []
    for (c, p), xa in sorted(por.items(), key=lambda kv: kv[0][1]):
        if c != a or (b, p) not in por:
            continue
        xb = por[(b, p)]
        out.append({
            "p_inf": p,
            "dif_R_final_media": xb["ac_R_final_media"] - xa["ac_R_final_media"],
            "dif_R_final_surtos": (xb["ac_R_final_surtos_media"]
                                   - xa["ac_R_final_surtos_media"]),
            "dif_I_max_media": xb["ac_I_max_media"] - xa["ac_I_max_media"],
            "dif_prob_surto": xb["prob_surto"] - xa["prob_surto"],
        })
    return out


# ---------------------------------------------------------------------------
# Saídas


def _fmt(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "1" if v else "0"
    if isinstance(v, float):
        return "nan" if np.isnan(v) else f"{v:.10g}"
    return str(v)


def _escrever_csv(caminho, linhas, colunas):
    with open(caminho, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(colunas)
        for linha in linhas:
            w.writerow([_fmt(linha[c]) for c in colunas])


def _json_limpo(obj):
    if isinstance(obj, dict):
        return {k: _json_limpo(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_limpo(v) for v in obj]
    if isinstance(obj, float) and np.isnan(obj):
        return None
    if isinstance(obj, np.generic):
        return obj.item()
    return obj


def _tabela_md(resumo, contorno):
    linhas = [x for x in resumo if x["contorno"] == contorno]
    cab = ("| p_inf | R0 equiv. | T | EDO R(∞) | AC R(∞) média ± dp | "
           "AC R(∞) surtos | EDO I_max | AC I_max média ± dp | AC I_max surtos | "
           "P(surto) |")
    sep = "|" + "---|" * 10
    corpo = []
    for x in linhas:
        corpo.append(
            f"| {x['p_inf']:.3f} | {x['R0_equivalente']:.2f} | "
            f"{x['transmissibilidade_T']:.3f} | {x['edo_R_final']:.4f} | "
            f"{x['ac_R_final_media']:.4f} ± {x['ac_R_final_dp']:.4f} | "
            f"{_f4(x['ac_R_final_surtos_media'])} | {x['edo_I_max']:.4f} | "
            f"{x['ac_I_max_media']:.4f} ± {x['ac_I_max_dp']:.4f} | "
            f"{_f4(x['ac_I_max_surtos_media'])} | {x['prob_surto']:.3f} |"
        )
    return "\n".join([cab, sep, *corpo])


def _f4(v):
    return "" if v is None or np.isnan(v) else f"{v:.4f}"


def _resumo_md(saida, borda):
    par, lim = saida["parametros"], saida["limiares"]
    partes = [
        "# Etapa 4: autômato SIR x SIR de equações (gerado por src/comparacao_lote.py)",
        "",
        "Arquivo gerado automaticamente. Proporções em relação a N = L x L.",
        "",
        "## Parâmetros",
        "",
        "| Parâmetro | Valor |",
        "|---|---|",
        f"| L (lado da grade) | {par['L']} (N = {par['N']}) |",
        f"| p_rec | {par['p_rec']} |",
        f"| Infectadas iniciais | {par['n_iniciais']} em {par['posicoes_iniciais']} |",
        f"| Repetições por p_inf | {par['repeticoes']} |",
        f"| Semente base | {par['semente_base']} (rodada r: default_rng([{par['semente_base']}, r])) |",
        f"| Limite de passos | {par['passos_max']} |",
        f"| Contornos | {', '.join(par['contornos'])} |",
        "",
        "## Correspondência autômato -> EDO",
        "",
        "| Item | Regra |",
        "|---|---|",
        *[f"| {k} | {v} |" for k, v in saida["correspondencia"].items()],
        "",
        "## Limiar",
        "",
        "| | p_inf | R0 equiv. | T |",
        "|---|---|---|---|",
        f"| EDO (R0 S(0) = 1) | {lim['edo_p_inf']:.5f} | {lim['edo_R0_equivalente']:.5f} | |",
    ]
    for c in par["contornos"]:
        x = lim[c]
        if x["p_inf"] is None:
            partes.append(f"| Autômato, {c} (P(surto) = 1/2) | não cruzou | | |")
        else:
            partes.append(
                f"| Autômato, {c} (P(surto) = 1/2) | {x['p_inf']:.4f} | "
                f"{x['R0_equivalente']:.3f} | {x['transmissibilidade_T']:.4f} |")
    for c in par["contornos"]:
        partes += ["", f"## Resumo por p_inf, contorno {c}", "",
                   _tabela_md(saida["resumo"], c)]
    if borda:
        partes += ["", "## Contorno periódico menos fixo", "",
                   "| p_inf | dif. R(∞) média | dif. R(∞) surtos | dif. I_max média | dif. P(surto) |",
                   "|---|---|---|---|---|"]
        for x in borda:
            partes.append(
                f"| {x['p_inf']:.3f} | {x['dif_R_final_media']:+.4f} | "
                f"{_f4s(x['dif_R_final_surtos'])} | {x['dif_I_max_media']:+.4f} | "
                f"{x['dif_prob_surto']:+.3f} |")
    n_lim = sum(x["n_limite_passos"] for x in saida["resumo"])
    partes += ["", f"Rodadas que pararam no limite de passos: {n_lim}.", ""]
    return "\n".join(partes)


def _f4s(v):
    return "" if v is None or np.isnan(v) else f"{v:+.4f}"


COLUNAS_RODADAS = ["contorno", "p_inf", "rodada", "R_final", "I_max", "t_pico",
                   "passos", "borda", "limite_passos"]


def salvar_resultados(saida, pasta, prefixo="etapa4"):
    """Grava em `pasta`:

    - {prefixo}_resumo.csv: uma linha por contorno e p_inf (parâmetros,
      equivalentes das EDOs e estatísticas do autômato);
    - {prefixo}_rodadas.csv: uma linha por rodada;
    - {prefixo}_parametros.json: parâmetros, correspondência, limiares,
      efeito de borda e versões;
    - {prefixo}_series.npz: curvas médias S, I, R do autômato (todas as
      rodadas e só surtos) e das EDOs, por passo;
    - {prefixo}_resumo.md: as mesmas tabelas para leitura.

    Devolve a lista de caminhos gravados.
    """
    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    caminhos = []

    resumo = saida["resumo"]
    colunas = list(resumo[0].keys())
    c = pasta / f"{prefixo}_resumo.csv"
    _escrever_csv(c, resumo, colunas)
    caminhos.append(c)

    c = pasta / f"{prefixo}_rodadas.csv"
    _escrever_csv(c, [asdict(r) for r in saida["rodadas"]], COLUNAS_RODADAS)
    caminhos.append(c)

    borda = (efeito_de_borda(resumo)
             if {"fixo", "periodico"} <= set(saida["parametros"]["contornos"])
             else [])
    meta = {
        "parametros": saida["parametros"],
        "correspondencia": saida["correspondencia"],
        "limiares": saida["limiares"],
        "efeito_de_borda_periodico_menos_fixo": borda,
        "versoes": {"python": platform.python_version(),
                    "numpy": np.__version__, "scipy": scipy.__version__},
    }
    c = pasta / f"{prefixo}_parametros.json"
    c.write_text(json.dumps(_json_limpo(meta), ensure_ascii=False, indent=2)
                 + "\n", encoding="utf-8")
    caminhos.append(c)

    if "series" in saida:
        arrays = {}
        for (cont, p), s in saida["series"].items():
            chave = f"{cont}_p{p:.4f}"
            arrays[f"{chave}_ac_media"] = s["ac_media"]
            arrays[f"{chave}_ac_media_surtos"] = s["ac_media_surtos"]
            arrays[f"{chave}_edo"] = s["edo"]
        c = pasta / f"{prefixo}_series.npz"
        np.savez_compressed(c, **arrays)
        caminhos.append(c)

    c = pasta / f"{prefixo}_resumo.md"
    c.write_text(_resumo_md(saida, borda), encoding="utf-8")
    caminhos.append(c)
    return caminhos


# ---------------------------------------------------------------------------
# Linha de comando


def _args(argv):
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("--L", type=int, default=L_PADRAO)
    a.add_argument("--p-rec", type=float, default=P_REC_PADRAO)
    a.add_argument("--n-iniciais", type=int, default=N_INICIAIS_PADRAO)
    a.add_argument("--repeticoes", type=int, default=REPETICOES_PADRAO)
    a.add_argument("--semente-base", type=int, default=SEMENTE_BASE_PADRAO)
    a.add_argument("--passos-max", type=int, default=PASSOS_MAX_PADRAO)
    a.add_argument("--p-inf", type=float, nargs="+", default=list(P_INF_PADRAO))
    a.add_argument("--contornos", nargs="+", default=list(CONTORNOS_PADRAO))
    a.add_argument("--saida", default=str(Path(__file__).resolve().parent.parent
                                          / "resultados"))
    a.add_argument("--prefixo", default="etapa4")
    return a.parse_args(argv)


def main(argv=None):
    args = _args(argv)
    inicio = time.perf_counter()
    saida = rodar_lote(
        L=args.L, p_rec=args.p_rec, n_iniciais=args.n_iniciais,
        p_infs=args.p_inf, repeticoes=args.repeticoes,
        semente_base=args.semente_base, contornos=args.contornos,
        passos_max=args.passos_max,
    )
    caminhos = salvar_resultados(saida, args.saida, args.prefixo)
    print(f"Lote concluído em {time.perf_counter() - inicio:.1f} s")
    for c in caminhos:
        print(f"  {c}")
    lim = saida["limiares"]
    print(f"Limiar EDO: p_inf = {lim['edo_p_inf']:.5f}")
    for c in args.contornos:
        print(f"Limiar autômato ({c}): p_inf = {lim[c]['p_inf']}")


if __name__ == "__main__":
    main()
