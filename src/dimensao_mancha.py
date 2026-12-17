"""Dimensão da mancha da epidemia e validação da contagem de caixas (Etapa 5).

Duas partes, as duas gravadas em resultados/etapa5_*:

1. Validação de src/dimensao.py em figuras de dimensão conhecida: triângulo
   de Sierpinski (Regra 90 reposicionada, D = log 3 / log 2), segmento
   horizontal e diagonal (D = 1) e quadrado cheio (D = 2). Entram também a
   Regra 90 sem reposicionar e um segmento e um quadrado de lado 101, para
   registrar o erro que vem da forma de desenhar e das caixas parciais.

2. Mancha da epidemia: muitas rodadas do autômato (src/ac_sir.py) com
   contorno fixo, para vários p_inf, e a dimensão por contagem de caixas da
   mancha final de cada rodada.

Mancha: células atingidas = células que foram infectadas em algum momento,
ou seja, I ou R na grade final (grade != S). A rodada vai até não sobrar
infectada (ou até o limite de passos), então na prática a mancha é a de R;
usar I + R só garante que uma rodada cortada no limite de passos não perde
as infectadas ainda vivas. Contorno fixo, como pedido para esta etapa (com o
periódico a mancha que chega à borda reaparece do outro lado).

Quais rodadas entram na média de D: só os surtos grandes, o mesmo critério
da Etapa 4 (a mancha chega à borda da grade). Abaixo disso a mancha morre
com poucas células e a reta de log N contra log(1/ε) não tem escala para
existir. A fração de surtos e o tamanho da mancha vão para as saídas junto.

Tamanhos de caixa: potências de 2 de 1 até L / 4, sobre a grade L x L
inteira, com as caixas começando no canto (0, 0). A faixa é a mesma para
todas as rodadas e todos os p_inf, para os valores serem comparáveis. O L
padrão é 256 (potência de 2): assim nenhuma caixa é parcial e uma mancha
que cobre a grade inteira mede exatamente D = 2. Com L = 101 (o da Etapa 4)
o quadrado cheio já mede cerca de 1,935 por causa das caixas parciais na
borda (ver a validação). Também sai D sem a caixa de lado 1 (ε de 2 a
L / 4), como verificação de quanto o resultado depende da menor escala.

Sementes: a rodada r usa numpy.random.default_rng([semente_base, r]), como
na Etapa 4 (src/comparacao_lote.py), a mesma para todos os p_inf.

Uso (a partir da raiz do repositório):

    python src/dimensao_mancha.py
    python src/dimensao_mancha.py --L 256 --p-rec 0.2 --n-iniciais 1 \
        --repeticoes 100 --semente-base 2026

Os arquivos não têm data nem tempo de execução: rodar de novo com os mesmos
parâmetros dá arquivos idênticos.
"""

import argparse
import json
import platform
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from ac_sir import SUSCETIVEL  # noqa: E402
from comparacao_lote import (  # noqa: E402
    _escrever_csv,
    _estatisticas,
    _json_limpo,
    limiar_observado,
    posicoes_iniciais,
    rodar_uma,
)
from dimensao import (  # noqa: E402
    D_SIERPINSKI,
    dimensao_caixas,
    quadrado,
    regra_90,
    segmento,
    sierpinski,
    tamanhos_padrao,
)

L_PADRAO = 256
P_REC_PADRAO = 0.2
N_INICIAIS_PADRAO = 1
REPETICOES_PADRAO = 100
SEMENTE_BASE_PADRAO = 2026
PASSOS_MAX_PADRAO = 5000
# Mais denso perto do limiar observado na Etapa 4 (p_inf ~ 0,075 com
# L = 101), depois valores altos, em que a mancha fica compacta.
P_INF_PADRAO = (
    0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.10, 0.12, 0.15, 0.20, 0.30, 0.50,
)
K_SIERPINSKI_PADRAO = 9          # triângulo de lado 2^9 = 512
L_CASOS_SIMPLES = 256
L_NAO_ALINHADO = 101

CRITERIOS = {
    "mancha": "células com estado I ou R na grade final (grade != S), contorno fixo",
    "rodadas_medidas": "só surtos grandes: a mancha chega à borda da grade (critério da Etapa 4)",
    "caixas": "potências de 2 de 1 até L/4, grade L x L inteira, caixas a partir do canto (0, 0)",
    "ajuste": "mínimos quadrados de log N(eps) contra log(1/eps); D é a inclinação",
    "D_sem_eps1": "mesmo ajuste sem a caixa de lado 1 (eps de 2 a L/4)",
    "sementes": "rodada r: numpy.random.default_rng([semente_base, r]), igual para todos os p_inf",
}


# ---------------------------------------------------------------------------
# Validação


def _linha_validacao(caso, construcao, D_exato, res):
    return {
        "caso": caso,
        "construcao": construcao,
        "lado": None,
        "D_exato": D_exato,
        "D": res.D,
        "erro": res.D - D_exato,
        "erro_relativo": (res.D - D_exato) / D_exato,
        "R2": res.R2,
        "celulas": res.celulas,
        "eps": [int(e) for e in res.eps],
        "N": [int(n) for n in res.N],
    }


def validar_casos(k_sierpinski=K_SIERPINSKI_PADRAO, L_simples=L_CASOS_SIMPLES,
                  L_nao_alinhado=L_NAO_ALINHADO):
    """Contagem de caixas nas figuras de dimensão conhecida. Lista de dicts."""
    n = 2 ** k_sierpinski
    casos = []

    def add(caso, construcao, D_exato, figura, eps=None):
        linha = _linha_validacao(caso, construcao, D_exato,
                                 dimensao_caixas(figura, eps))
        linha["lado"] = "x".join(str(s) for s in np.asarray(figura).shape)
        casos.append(linha)

    add("sierpinski", f"Regra 90 por {n} passos, reposicionada (Pascal mod 2)",
        D_SIERPINSKI, sierpinski(k_sierpinski))
    r90 = regra_90(n)
    eps_r90 = tamanhos_padrao(r90.shape)
    add("regra_90_crua", f"Regra 90 por {n} passos, sem reposicionar, eps desde 1",
        D_SIERPINSKI, r90, eps_r90)
    add("regra_90_crua_sem_eps1",
        f"Regra 90 por {n} passos, sem reposicionar, eps desde 2",
        D_SIERPINSKI, r90, eps_r90[1:])
    add("segmento_horizontal", f"linha do meio de uma matriz {L_simples} x {L_simples}",
        1.0, segmento(L_simples, "horizontal"))
    add("segmento_diagonal", f"diagonal de uma matriz {L_simples} x {L_simples}",
        1.0, segmento(L_simples, "diagonal"))
    add("quadrado", f"matriz {L_simples} x {L_simples} cheia", 2.0,
        quadrado(L_simples))
    add("segmento_horizontal_L101",
        f"linha do meio de uma matriz {L_nao_alinhado} x {L_nao_alinhado} (caixas parciais)",
        1.0, segmento(L_nao_alinhado, "horizontal"))
    add("quadrado_L101",
        f"matriz {L_nao_alinhado} x {L_nao_alinhado} cheia (caixas parciais)",
        2.0, quadrado(L_nao_alinhado))
    return casos


# ---------------------------------------------------------------------------
# Mancha da epidemia


def mancha(grade):
    """Matriz booleana das células atingidas (I ou R): grade != S."""
    return np.asarray(grade) != SUSCETIVEL


def medir_rodada(L, p_inf, p_rec, n_iniciais, semente_base, rodada, eps,
                 passos_max=PASSOS_MAX_PADRAO):
    """Roda o autômato (contorno fixo) e mede a mancha final. Devolve um dict.

    N(eps) sai para todas as rodadas. D, R2 e D_sem_eps1 só para surtos
    grandes (borda=True); nas outras ficam nan.
    """
    eps = np.asarray(eps, dtype=np.int64)
    ro, res = rodar_uma(L, p_inf, p_rec, n_iniciais, semente_base, rodada,
                        contorno="fixo", passos_max=passos_max,
                        devolver_series=True)
    m = mancha(res.grade_final)
    linha = {
        "p_inf": float(p_inf),
        "rodada": int(rodada),
        "atingidas": int(m.sum()),
        "fracao_atingida": float(m.mean()),
        "passos": ro.passos,
        "borda": ro.borda,
        "limite_passos": ro.limite_passos,
        "D": float("nan"),
        "R2": float("nan"),
        "D_sem_eps1": float("nan"),
        "R2_sem_eps1": float("nan"),
    }
    cx = dimensao_caixas(m, eps)
    for e, n in zip(cx.eps, cx.N):
        linha[f"N_eps{int(e)}"] = int(n)
    if ro.borda:
        linha["D"], linha["R2"] = cx.D, cx.R2
        if eps.size >= 3:
            cx2 = dimensao_caixas(m, eps[1:])
            linha["D_sem_eps1"], linha["R2_sem_eps1"] = cx2.D, cx2.R2
    return linha


def agregar_mancha(rodadas):
    """Resumo de um p_inf: fração de surtos, tamanho da mancha e D."""
    p = rodadas[0]["p_inf"]
    surtos = [r for r in rodadas if r["borda"]]
    out = {
        "p_inf": p,
        "rodadas": len(rodadas),
        "surtos": len(surtos),
        "prob_surto": len(surtos) / len(rodadas),
        "n_limite_passos": sum(r["limite_passos"] for r in rodadas),
    }
    out.update(_estatisticas([r["fracao_atingida"] for r in surtos],
                             "fracao_atingida_surtos"))
    out.update(_estatisticas([r["D"] for r in surtos], "D"))
    out["R2_min"] = (float(min(r["R2"] for r in surtos)) if surtos
                     else float("nan"))
    out["R2_media"] = (float(np.mean([r["R2"] for r in surtos])) if surtos
                       else float("nan"))
    out.update(_estatisticas([r["D_sem_eps1"] for r in surtos], "D_sem_eps1"))
    return out


def rodar_lote_mancha(L=L_PADRAO, p_rec=P_REC_PADRAO,
                      n_iniciais=N_INICIAIS_PADRAO, p_infs=P_INF_PADRAO,
                      repeticoes=REPETICOES_PADRAO,
                      semente_base=SEMENTE_BASE_PADRAO,
                      passos_max=PASSOS_MAX_PADRAO, eps=None,
                      progresso=False):
    """Mede a mancha de `repeticoes` rodadas para cada p_inf. Devolve um dict."""
    eps = tamanhos_padrao((L, L)) if eps is None else np.asarray(eps)
    eps = np.array(sorted(set(int(e) for e in eps)), dtype=np.int64)
    rodadas, resumo = [], []
    for p in p_infs:
        rp = [medir_rodada(L, p, p_rec, n_iniciais, semente_base, r, eps,
                           passos_max)
              for r in range(repeticoes)]
        rodadas.extend(rp)
        resumo.append(agregar_mancha(rp))
        if progresso:
            x = resumo[-1]
            print(f"  p_inf={p:.3f} surtos={x['surtos']}/{repeticoes} "
                  f"D={x['D_media']:.4f} ± {x['D_dp']:.4f}", flush=True)
    lim = limiar_observado([x["p_inf"] for x in resumo],
                           [x["prob_surto"] for x in resumo])
    parametros = {
        "L": L,
        "N": L * L,
        "p_rec": p_rec,
        "n_iniciais": n_iniciais,
        "posicoes_iniciais": [list(c) for c in posicoes_iniciais(L, n_iniciais)],
        "repeticoes": repeticoes,
        "semente_base": semente_base,
        "passos_max": passos_max,
        "p_inf": [float(p) for p in p_infs],
        "contorno": "fixo",
        "vizinhanca": "Moore (8)",
        "eps": [int(e) for e in eps],
    }
    return {"parametros": parametros, "criterios": CRITERIOS,
            "rodadas": rodadas, "resumo": resumo,
            "limiar_p_inf": lim}


# ---------------------------------------------------------------------------
# Saídas


def _f(v, casas=4, sinal=False):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    return f"{v:+.{casas}f}" if sinal else f"{v:.{casas}f}"


def _resumo_md(validacao, saida):
    par = saida["parametros"]
    partes = [
        "# Etapa 5: dimensão por contagem de caixas (gerado por src/dimensao_mancha.py)",
        "",
        "Arquivo gerado automaticamente.",
        "",
        "## Validação em figuras de dimensão conhecida",
        "",
        "| Caso | Construção | Lado | D exato | D medido | Erro | R² | eps |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for c in validacao:
        partes.append(
            f"| {c['caso']} | {c['construcao']} | {c['lado']} | "
            f"{c['D_exato']:.6f} | {c['D']:.6f} | {c['erro']:+.2e} | "
            f"{c['R2']:.6f} | {c['eps'][0]} a {c['eps'][-1]} |")
    partes += [
        "",
        "Pontos (eps, N(eps)) de cada caso: etapa5_parametros.json, chave validacao.",
        "",
        "## Mancha da epidemia: parâmetros e critérios",
        "",
        "| Parâmetro | Valor |",
        "|---|---|",
        f"| L (lado da grade) | {par['L']} (N = {par['N']}) |",
        f"| p_rec | {par['p_rec']} |",
        f"| Infectadas iniciais | {par['n_iniciais']} em {par['posicoes_iniciais']} |",
        f"| Repetições por p_inf | {par['repeticoes']} |",
        f"| Semente base | {par['semente_base']} (rodada r: default_rng([{par['semente_base']}, r])) |",
        f"| Limite de passos | {par['passos_max']} |",
        f"| Contorno | {par['contorno']} |",
        f"| Tamanhos de caixa | {', '.join(str(e) for e in par['eps'])} |",
        *[f"| {k} | {v} |" for k, v in saida["criterios"].items()],
        "",
    ]
    lim = saida["limiar_p_inf"]
    partes.append(
        f"Limiar observado com este L (P(surto) = 1/2, interpolação linear): "
        f"p_inf = {lim:.4f}." if lim is not None else
        "Limiar observado com este L: a fração de surtos não cruzou 1/2 na lista de p_inf.")
    partes += [
        "",
        "## Dimensão da mancha por p_inf (só surtos grandes)",
        "",
        "| p_inf | surtos | P(surto) | fração atingida (média) | D média ± dp | D p05 a p95 | R² mín. | D sem eps=1, média ± dp |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for x in saida["resumo"]:
        if x["surtos"] == 0:
            partes.append(
                f"| {x['p_inf']:.3f} | 0/{x['rodadas']} | 0.000 | "
                "sem surtos | sem surtos | | | |")
            continue
        partes.append(
            f"| {x['p_inf']:.3f} | {x['surtos']}/{x['rodadas']} | "
            f"{x['prob_surto']:.3f} | {_f(x['fracao_atingida_surtos_media'])} | "
            f"{_f(x['D_media'])} ± {_f(x['D_dp'])} | "
            f"{_f(x['D_p05'])} a {_f(x['D_p95'])} | {_f(x['R2_min'])} | "
            f"{_f(x['D_sem_eps1_media'])} ± {_f(x['D_sem_eps1_dp'])} |")
    n_lim = sum(x["n_limite_passos"] for x in saida["resumo"])
    partes += ["", f"Rodadas que pararam no limite de passos: {n_lim}.", ""]
    return "\n".join(partes)


def salvar_resultados(validacao, saida, pasta, prefixo="etapa5"):
    """Grava em `pasta`:

    - {prefixo}_validacao.csv: um caso de dimensão conhecida por linha;
    - {prefixo}_mancha_rodadas.csv: uma rodada por linha, com N(eps), D e R²;
    - {prefixo}_mancha_resumo.csv: um p_inf por linha;
    - {prefixo}_parametros.json: parâmetros, critérios, validação com os
      pontos (eps, N(eps)), limiar com este L e versões;
    - {prefixo}_resumo.md: as mesmas tabelas para leitura.

    Devolve a lista de caminhos gravados.
    """
    pasta = Path(pasta)
    pasta.mkdir(parents=True, exist_ok=True)
    caminhos = []

    colunas = ["caso", "construcao", "lado", "D_exato", "D", "erro",
               "erro_relativo", "R2", "celulas"]
    c = pasta / f"{prefixo}_validacao.csv"
    _escrever_csv(c, validacao, colunas)
    caminhos.append(c)

    c = pasta / f"{prefixo}_mancha_rodadas.csv"
    _escrever_csv(c, saida["rodadas"], list(saida["rodadas"][0].keys()))
    caminhos.append(c)

    c = pasta / f"{prefixo}_mancha_resumo.csv"
    _escrever_csv(c, saida["resumo"], list(saida["resumo"][0].keys()))
    caminhos.append(c)

    meta = {
        "parametros": saida["parametros"],
        "criterios": saida["criterios"],
        "limiar_p_inf_este_L": saida["limiar_p_inf"],
        "validacao": validacao,
        "versoes": {"python": platform.python_version(),
                    "numpy": np.__version__},
    }
    c = pasta / f"{prefixo}_parametros.json"
    c.write_text(json.dumps(_json_limpo(meta), ensure_ascii=False, indent=2)
                 + "\n", encoding="utf-8")
    caminhos.append(c)

    c = pasta / f"{prefixo}_resumo.md"
    c.write_text(_resumo_md(validacao, saida), encoding="utf-8")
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
    a.add_argument("--k-sierpinski", type=int, default=K_SIERPINSKI_PADRAO)
    a.add_argument("--saida", default=str(Path(__file__).resolve().parent.parent
                                          / "resultados"))
    a.add_argument("--prefixo", default="etapa5")
    return a.parse_args(argv)


def main(argv=None):
    args = _args(argv)
    inicio = time.perf_counter()
    validacao = validar_casos(args.k_sierpinski)
    for c in validacao:
        print(f"{c['caso']:28s} D = {c['D']:.6f} (exato {c['D_exato']:.6f}, "
              f"erro {c['erro']:+.2e}, R2 {c['R2']:.6f})")
    saida = rodar_lote_mancha(
        L=args.L, p_rec=args.p_rec, n_iniciais=args.n_iniciais,
        p_infs=args.p_inf, repeticoes=args.repeticoes,
        semente_base=args.semente_base, passos_max=args.passos_max,
        progresso=True,
    )
    caminhos = salvar_resultados(validacao, saida, args.saida, args.prefixo)
    print(f"Concluído em {time.perf_counter() - inicio:.1f} s")
    for c in caminhos:
        print(f"  {c}")


if __name__ == "__main__":
    main()
