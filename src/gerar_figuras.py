"""Figuras finais do artigo (Etapa 6).

Lê só os dados já salvos em resultados/ pelas Etapas 4 e 5 e grava três
figuras em figuras/, cada uma em PNG (300 dpi) e PDF vetorial:

- figura1_ac_x_edo: tamanho final R(inf), pico I_max e probabilidade de surto
  grande em função de p_inf (eixo de cima: R0 equivalente), autômato com
  contorno fixo e periódico contra o SIR de equações, com os dois limiares.
  Dados: resultados/etapa4_resumo.csv e etapa4_parametros.json.
- figura2_retratos_curvas: retratos da grade de duas rodadas ilustrativas
  (perto do limiar e com p_inf alto, no pico de I e no fim) e as curvas
  I(t) e R(t) médias dos surtos grandes contra as EDOs.
  Dados: resultados/etapa5_mancha_rodadas.csv (escolha da rodada e D_K),
  etapa5_parametros.json e etapa4_series.npz. Os retratos são a única parte
  que simula: cada um refaz uma única rodada da Etapa 5 com a mesma semente
  (default_rng([2026, r])), e o script confere que ela atinge o mesmo número
  de células registrado no CSV.
- figura3_dimensao: validação da contagem de caixas (Sierpinski, segmento e
  quadrado em log-log) e D_K da mancha em função de p_inf, com a faixa
  p05 a p95, a conferência com semente base 2027 e a faixa de saturação.
  Dados: resultados/etapa5_parametros.json, etapa5_mancha_resumo.csv e
  etapa5_semente2027_mancha_resumo.csv. O desenho do triângulo no detalhe
  vem de dimensao.sierpinski (construção determinística, sem sorteio).

Também grava resultados/figuras_indice.md, com a origem de cada figura.

Uso (da raiz do repositório):

    python src/gerar_figuras.py

Os arquivos não têm data: rodar de novo dá PNG e PDF idênticos.
"""

import csv
import hashlib
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))

from ac_sir import SUSCETIVEL  # noqa: E402
from comparacao_lote import rodar_uma  # noqa: E402
from dimensao import D_SIERPINSKI, sierpinski  # noqa: E402

RAIZ = Path(__file__).resolve().parent.parent
RESULTADOS = RAIZ / "resultados"
FIGURAS = RAIZ / "figuras"

# ---------------------------------------------------------------------------
# Estilo
#
# Cor por papel, igual nas três figuras: preto = SIR de equações, azul =
# autômato com contorno fixo, laranja = autômato com contorno periódico (ou
# conferência com outra semente). Cada série tem também marcador e traço
# próprios, para a figura continuar legível em preto e branco e para quem
# não distingue cores.

COR_EDO = "#191919"
COR_FIXO = "#257de0"
COR_PERIODICO = "#f47230"
COR_CINZA = "#7a7a7a"
COR_FAIXA = "#e6e6e6"

LARGURA_DUPLA = 7.2   # polegadas, largura de duas colunas (183 mm)
DPI = 300

# Retratos: S branco, I preto, R cinza
CMAP_GRADE = ListedColormap(["#ffffff", "#000000", "#a6a6a6"])

ARQUIVOS_LIDOS = {
    "etapa4_resumo": RESULTADOS / "etapa4_resumo.csv",
    "etapa4_parametros": RESULTADOS / "etapa4_parametros.json",
    "etapa4_series": RESULTADOS / "etapa4_series.npz",
    "etapa5_parametros": RESULTADOS / "etapa5_parametros.json",
    "etapa5_mancha_resumo": RESULTADOS / "etapa5_mancha_resumo.csv",
    "etapa5_mancha_rodadas": RESULTADOS / "etapa5_mancha_rodadas.csv",
    "etapa5_semente2027_mancha_resumo":
        RESULTADOS / "etapa5_semente2027_mancha_resumo.csv",
}

# Valores de p_inf dos exemplos da figura 2: um perto do limiar do autômato
# (p_inf ~ 0,0746) e um alto, os dois medidos nas Etapas 4 e 5.
P_PERTO_LIMIAR = 0.075
P_ALTO = 0.3

# Início da faixa de saturação de D_K (nota da Etapa 5, validada).
P_SATURACAO = 0.15


def estilo():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 7.5,
        "axes.titlesize": 7.5,
        "axes.labelsize": 7.5,
        "legend.fontsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "lines.linewidth": 1.2,
        "lines.markersize": 4,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "savefig.dpi": DPI,
        "pdf.fonttype": 42,
        "svg.hashsalt": "etapa6",
        "mathtext.default": "it",
    })


# ---------------------------------------------------------------------------
# Números com vírgula decimal


def num(x, casas=None):
    """Número com vírgula decimal. casas=None usa a forma mais curta."""
    if casas is None:
        texto = f"{x:g}"
    else:
        texto = f"{x:.{casas}f}"
    return texto.replace(".", ",")


def _formatador_virgula(casas=None):
    return FuncFormatter(lambda v, _pos: num(v, casas))


def eixo_p_log(ax, ticks, xlim):
    """Eixo x em p_inf, escala log, marcas fixas e vírgula decimal."""
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(_formatador_virgula())
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r"probabilidade de contágio $p_{\mathrm{inf}}$")


def eixo_r0(ax, p_rec, ticks):
    """Eixo de cima com o R0 equivalente, R0 = 8 p_inf / p_rec."""
    k = 8.0 / p_rec
    sec = ax.secondary_xaxis("top", functions=(lambda p: k * p,
                                               lambda r: r / k))
    sec.xaxis.set_major_locator(FixedLocator(ticks))
    sec.xaxis.set_major_formatter(_formatador_virgula())
    sec.xaxis.set_minor_locator(NullLocator())
    sec.set_xlabel(r"$R_0$ equivalente", labelpad=2)
    sec.spines["top"].set_visible(True)
    return sec


def letra(ax, texto, x=-0.16, y=1.0):
    ax.text(x, y, texto, transform=ax.transAxes, fontweight="bold",
            fontsize=9, va="bottom", ha="left")


# ---------------------------------------------------------------------------
# Leitura dos dados salvos


def _float(v):
    return float("nan") if v in ("", "nan", None) else float(v)


def ler_csv(caminho):
    with open(caminho, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def ler_json(caminho):
    with open(caminho, encoding="utf-8") as f:
        return json.load(f)


def coluna(linhas, nome):
    return np.array([_float(x[nome]) for x in linhas])


def chave_serie(contorno, p_inf, tipo):
    """Chave do etapa4_series.npz, ex.: fixo_p0.0750_ac_media_surtos."""
    return f"{contorno}_p{p_inf:.4f}_{tipo}"


def rodada_representativa(rodadas_csv, p_inf):
    """Rodada de surto grande com a fração atingida mediana para este p_inf.

    Entre os surtos grandes (borda = 1) da Etapa 5, ordena pela fração
    atingida e pega a do meio (a de baixo quando o número é par). Devolve a
    linha do CSV. A escolha só depende do arquivo, então é sempre a mesma.
    """
    surtos = [x for x in rodadas_csv
              if np.isclose(float(x["p_inf"]), p_inf) and x["borda"] == "1"]
    if not surtos:
        raise ValueError(f"nenhum surto grande para p_inf = {p_inf}")
    surtos.sort(key=lambda x: (float(x["fracao_atingida"]), int(x["rodada"])))
    return surtos[(len(surtos) - 1) // 2]


def refazer_rodada(param5, linha):
    """Refaz uma rodada da Etapa 5 e confere com o CSV. Devolve (res, t_pico)."""
    _rod, res = rodar_uma(
        param5["L"], float(linha["p_inf"]), param5["p_rec"],
        param5["n_iniciais"], param5["semente_base"], int(linha["rodada"]),
        contorno=param5["contorno"], passos_max=param5["passos_max"],
        devolver_series=True,
    )
    atingidas = int(np.count_nonzero(res.grade_final != SUSCETIVEL))
    if atingidas != int(linha["atingidas"]) or res.passos_executados != int(linha["passos"]):
        raise RuntimeError(
            "a rodada refeita não bate com etapa5_mancha_rodadas.csv "
            f"(p_inf = {linha['p_inf']}, rodada {linha['rodada']})")
    return res, int(np.argmax(res.I))


def retratos_da_rodada(param5, linha):
    """Grade no pico de I e grade final da rodada (simula uma vez só)."""
    res, t_pico = refazer_rodada(param5, linha)
    _rod, res2 = rodar_uma(
        param5["L"], float(linha["p_inf"]), param5["p_rec"],
        param5["n_iniciais"], param5["semente_base"], int(linha["rodada"]),
        contorno=param5["contorno"], passos_max=t_pico,
        devolver_series=True,
    )
    # a segunda chamada para no passo do pico: sua grade final é o retrato
    return {"t_pico": t_pico, "grade_pico": res2.grade_final,
            "t_fim": res.passos_executados, "grade_fim": res.grade_final}


# ---------------------------------------------------------------------------
# Figura 1: autômato x equações


def figura1(resumo4, param4):
    p_rec = param4["parametros"]["p_rec"]
    lim = param4["limiares"]
    p_lim_edo = lim["edo_p_inf"]
    p_lim_ac = lim["fixo"]["p_inf"]

    fixo = [x for x in resumo4 if x["contorno"] == "fixo"]
    peri = [x for x in resumo4 if x["contorno"] == "periodico"]
    p = coluna(fixo, "p_inf")
    assert np.allclose(p, coluna(peri, "p_inf"))

    fig, axs = plt.subplots(1, 3, figsize=(LARGURA_DUPLA, 2.45),
                            constrained_layout=True)
    ticks_p = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
    xlim = (0.009, 0.56)

    paineis = [
        ("R_final", r"tamanho final $R(\infty)$"),
        ("I_max", r"pico $I_{\max}$"),
    ]
    for ax, (q, rotulo) in zip(axs[:2], paineis):
        ax.plot(p, coluna(fixo, f"edo_{q}"), color=COR_EDO, ls="-",
                lw=1.2, label="SIR de equações", zorder=3)
        ax.fill_between(p, coluna(fixo, f"ac_{q}_surtos_p05"),
                        coluna(fixo, f"ac_{q}_surtos_p95"),
                        color=COR_FIXO, alpha=0.15, lw=0,
                        label="autômato, fixo, surtos: p05 a p95")
        ax.plot(p, coluna(fixo, f"ac_{q}_media"), color=COR_FIXO,
                ls=":", lw=0.9, marker="v", ms=2.8,
                label="autômato, fixo, todas as rodadas", zorder=3)
        ax.plot(p, coluna(fixo, f"ac_{q}_surtos_media"), color=COR_FIXO,
                ls="-", marker="o", ms=3.5,
                label="autômato, fixo, só surtos grandes", zorder=4)
        ax.plot(p, coluna(peri, f"ac_{q}_surtos_media"), color=COR_PERIODICO,
                ls="--", marker="s", ms=3.5, mfc="white", mew=0.9,
                label="autômato, periódico, só surtos grandes", zorder=5)
        ax.set_ylabel(rotulo + " (fração de N)")
        ax.set_ylim(-0.02, 1.02)
        ax.yaxis.set_major_formatter(_formatador_virgula())

    ax = axs[2]
    ax.plot(p, coluna(fixo, "prob_surto"), color=COR_FIXO, ls="-",
            marker="o", ms=3.5, zorder=4)
    ax.plot(p, coluna(peri, "prob_surto"), color=COR_PERIODICO, ls="--",
            marker="s", ms=3.5, mfc="white", mew=0.9, zorder=5)
    ax.axhline(0.5, color=COR_CINZA, lw=0.6, ls=":")
    ax.set_ylabel("probabilidade de surto grande")
    ax.set_ylim(-0.02, 1.02)
    ax.yaxis.set_major_formatter(_formatador_virgula())

    for ax in axs:
        eixo_p_log(ax, ticks_p, xlim)
        eixo_r0(ax, p_rec, [0.5, 1, 2, 5, 10, 20])
        ax.axvline(p_lim_edo, color=COR_EDO, lw=0.7, ls=":", zorder=1)
        ax.axvline(p_lim_ac, color=COR_CINZA, lw=0.7, ls="-.", zorder=1)

    axs[2].annotate(f"limiar das\nequações\n{num(p_lim_edo, 3)}",
                    xy=(p_lim_edo, 0.8), xytext=(0.0268, 0.8),
                    fontsize=6.5, va="center", ha="left")
    axs[2].annotate(f"limiar do\nautômato\n{num(p_lim_ac, 4)}",
                    xy=(p_lim_ac, 0.25), xytext=(0.079, 0.25),
                    fontsize=6.5, va="center", ha="left")

    for ax, l in zip(axs, "abc"):
        letra(ax, l, x=-0.30, y=1.13)

    mao, rot = axs[0].get_legend_handles_labels()
    # ordem da legenda: equações, depois as séries do autômato
    ordem = [0, 2, 3, 1, 4]
    fig.legend([mao[i] for i in ordem], [rot[i] for i in ordem],
               loc="outside lower center", ncol=3,
               handlelength=2.4, columnspacing=1.4)
    return fig


# ---------------------------------------------------------------------------
# Figura 2: retratos da grade e curvas temporais


def _grade(ax, grade, titulo):
    ax.imshow(grade, cmap=CMAP_GRADE, vmin=0, vmax=2,
              interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True)
        s.set_linewidth(0.5)
    ax.set_title(titulo, fontsize=7, pad=3)


def figura2(param5, rodadas5, series4, resumo4):
    linhas = {p: rodada_representativa(rodadas5, p)
              for p in (P_PERTO_LIMIAR, P_ALTO)}
    retratos = {p: retratos_da_rodada(param5, linhas[p]) for p in linhas}

    fig = plt.figure(figsize=(LARGURA_DUPLA, 4.6), constrained_layout=True)
    sub = fig.subfigures(2, 1, height_ratios=[1.05, 1.0])
    topo = sub[0].subplots(1, 4)
    baixo = sub[1].subplots(1, 2)

    k = 0
    for p in (P_PERTO_LIMIAR, P_ALTO):
        r = retratos[p]
        d = float(linhas[p]["D"])
        ptxt = num(p)
        _grade(topo[k], r["grade_pico"],
               rf"$p_{{\mathrm{{inf}}}}$ = {ptxt}, $t$ = {r['t_pico']} (pico de $I$)")
        _grade(topo[k + 1], r["grade_fim"],
               rf"$p_{{\mathrm{{inf}}}}$ = {ptxt}, $t$ = {r['t_fim']} (fim)")
        topo[k + 1].text(0.03, 0.03, rf"$D_K$ = {num(d, 3)}",
                         transform=topo[k + 1].transAxes, fontsize=7,
                         ha="left", va="bottom",
                         bbox=dict(boxstyle="round,pad=0.2", fc="white",
                                   ec="none", alpha=0.85))
        k += 2
    for ax, l in zip(topo, "abcd"):
        ax.text(0.03, 0.97, l, transform=ax.transAxes, fontweight="bold",
                fontsize=9, va="top", ha="left",
                bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))
    sub[0].legend(
        handles=[Patch(fc="#ffffff", ec="black", lw=0.5, label="S (suscetível)"),
                 Patch(fc="#000000", ec="black", lw=0.5, label="I (infectada)"),
                 Patch(fc="#a6a6a6", ec="black", lw=0.5, label="R (recuperada)")],
        loc="outside lower center", ncol=3, handlelength=1.2,
        handleheight=1.0)

    estilos_p = {P_PERTO_LIMIAR: dict(ls="-"), P_ALTO: dict(ls="--")}
    t_max = {"I": 0, "R": 0}
    for j, (estado, rotulo) in enumerate(
            [("I", r"infectados $I(t)$, fração de $N$"),
             ("R", r"recuperados $R(t)$, fração de $N$")]):
        ax = baixo[j]
        for p in (P_PERTO_LIMIAR, P_ALTO):
            ac = series4[chave_serie("fixo", p, "ac_media_surtos")][j + 1]
            edo = series4[chave_serie("fixo", p, "edo")][j + 1]
            ptxt = num(p)
            ax.plot(np.arange(edo.size), edo, color=COR_EDO,
                    label=rf"equações, $p_{{\mathrm{{inf}}}}$ = {ptxt}",
                    lw=1.0, **estilos_p[p])
            ax.plot(np.arange(ac.size), ac, color=COR_FIXO,
                    label=rf"autômato, $p_{{\mathrm{{inf}}}}$ = {ptxt}",
                    lw=1.4, **estilos_p[p])
            # até o autômato chegar a 99% do seu R final
            r_ac = series4[chave_serie("fixo", p, "ac_media_surtos")][2]
            t_max[estado] = max(t_max[estado],
                                int(np.argmax(r_ac >= 0.99 * r_ac[-1])))
        ax.set_ylabel(rotulo)
        ax.set_xlabel("passo $t$")
        ax.yaxis.set_major_formatter(_formatador_virgula())
        ax.set_xlim(0, 1.05 * max(t_max.values()))
    baixo[0].set_yscale("log")
    baixo[0].set_ylim(5e-5, 1.0)
    baixo[0].yaxis.set_major_formatter(_formatador_virgula())
    baixo[1].set_ylim(-0.02, 1.02)
    for ax, l in zip(baixo, "ef"):
        letra(ax, l, x=-0.17, y=1.0)
    mao, rot = baixo[0].get_legend_handles_labels()
    sub[1].legend(mao, rot, loc="outside lower center", ncol=4,
                  handlelength=2.6, columnspacing=1.2)

    # para o índice
    l4 = param4_resumo_L(resumo4)
    origem = {p: {"rodada": int(linhas[p]["rodada"]),
                  "atingidas": int(linhas[p]["atingidas"]),
                  "fracao": float(linhas[p]["fracao_atingida"]),
                  "D": float(linhas[p]["D"]),
                  "t_pico": retratos[p]["t_pico"],
                  "t_fim": retratos[p]["t_fim"]} for p in linhas}
    return fig, {"retratos": origem, "L_curvas": l4}


def param4_resumo_L(resumo4):
    return int(float(resumo4[0]["L"]))


# ---------------------------------------------------------------------------
# Figura 3: dimensão por contagem de caixas


def figura3(param5, resumo5, resumo5_2027):
    val = {x["caso"]: x for x in param5["validacao"]}

    fig, axs = plt.subplots(1, 2, figsize=(LARGURA_DUPLA, 2.75),
                            constrained_layout=True,
                            gridspec_kw={"width_ratios": [1, 1.15]})

    # (a) validação em log-log
    ax = axs[0]
    casos = [
        ("quadrado", "quadrado 256 × 256", "s", "white", COR_CINZA, 2.0),
        ("sierpinski", "Sierpinski 512 × 512", "o", COR_EDO, COR_EDO,
         D_SIERPINSKI),
        ("segmento_horizontal", "segmento de 256 células", "^", "white",
         COR_CINZA, 1.0),
    ]
    for caso, nome, marc, mfc, cor, d_exato in casos:
        v = val[caso]
        eps = np.array(v["eps"], dtype=float)
        n = np.array(v["N"], dtype=float)
        x = 1.0 / eps
        # reta ajustada: log N = D log(1/eps) + b
        b = np.mean(np.log(n) - v["D"] * np.log(x))
        xx = np.array([x.min(), x.max()])
        ax.plot(xx, np.exp(b) * xx ** v["D"], color=cor, lw=0.8,
                ls="-" if caso == "sierpinski" else "--", zorder=2)
        exato = ("log 3 / log 2" if caso == "sierpinski"
                 else num(d_exato))
        ax.plot(x, n, ls="-" if caso == "sierpinski" else "--", lw=0,
                marker=marc, mfc=mfc, mec=cor, mew=0.9, ms=4.5, zorder=3,
                label=f"{nome}: " + rf"$D_K$ = {num(v['D'], 3)}"
                      + f"\n(exato: {exato})")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log", base=10)
    ax.set_xlim(1 / 180, 1.4)
    ax.set_ylim(2.5, 5e6)
    ax.xaxis.set_major_locator(FixedLocator([1 / 64, 1 / 16, 1 / 4, 1]))
    ax.xaxis.set_major_formatter(FuncFormatter(
        lambda v, _p: "1" if np.isclose(v, 1) else f"1/{int(round(1 / v))}"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlabel(r"$1/\varepsilon$ (inverso do lado da caixa)")
    ax.set_ylabel(r"caixas ocupadas $N(\varepsilon)$")
    ax.legend(loc="upper left", handlelength=1.0, labelspacing=0.6,
              borderaxespad=0.2)
    # detalhe: o triângulo
    det = ax.inset_axes([0.75, 0.02, 0.22, 0.21])
    det.imshow(sierpinski(9), cmap=ListedColormap(["#ffffff", "#000000"]),
               interpolation="antialiased", origin="upper")
    det.set_xticks([])
    det.set_yticks([])
    for s in det.spines.values():
        s.set_visible(True)
        s.set_linewidth(0.5)

    # (b) D_K da mancha por p_inf
    ax = axs[1]
    p = coluna(resumo5, "p_inf")
    d = coluna(resumo5, "D_media")
    ok = ~np.isnan(d)
    ax.axvspan(P_SATURACAO, 0.56, color=COR_FAIXA, lw=0, zorder=0)
    ax.text(0.29, 1.595, "saturação " + r"($D_K$ ≥ 1,998)",
            fontsize=6.5, ha="center", va="bottom", color=COR_EDO)
    ax.axhline(2.0, color=COR_CINZA, lw=0.6, ls="--", zorder=1)
    ax.text(0.53, 1.993, "plano cheio, $D$ = 2", fontsize=6.5,
            ha="right", va="top", color=COR_EDO)
    p_lim = param5["limiar_p_inf_este_L"]
    ax.axvline(p_lim, color=COR_CINZA, lw=0.7, ls="-.", zorder=1)
    ax.text(p_lim * 1.02, 1.62, f"limiar\n{num(p_lim, 4)}", fontsize=6.5,
            ha="left", va="bottom", color=COR_EDO)
    ax.fill_between(p[ok], coluna(resumo5, "D_p05")[ok],
                    coluna(resumo5, "D_p95")[ok], color=COR_FIXO, alpha=0.15,
                    lw=0, label="semente 2026: p05 a p95", zorder=2)
    ax.plot(p[ok], d[ok], color=COR_FIXO, marker="o", ms=4, zorder=4,
            label="semente 2026: média (100 rodadas por $p_{\\mathrm{inf}}$)")
    p27 = coluna(resumo5_2027, "p_inf")
    d27 = coluna(resumo5_2027, "D_media")
    ok27 = ~np.isnan(d27)
    ax.plot(p27[ok27], d27[ok27], color=COR_PERIODICO, ls="none",
            marker="D", ms=3.8, mfc="white", mew=0.9, zorder=5,
            label="semente 2027: média (conferência)")
    eixo_p_log(ax, [0.07, 0.1, 0.15, 0.2, 0.3, 0.5], (0.06, 0.56))
    eixo_r0(ax, param5["parametros"]["p_rec"], [3, 4, 6, 10, 20])
    ax.set_ylim(1.58, 2.03)
    ax.yaxis.set_major_formatter(_formatador_virgula(2))
    ax.set_ylabel(r"dimensão da mancha $D_K$ (só surtos grandes)")
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.42))

    letra(axs[0], "a", x=-0.2, y=1.0)
    letra(axs[1], "b", x=-0.16, y=1.13)
    return fig


# ---------------------------------------------------------------------------
# Saída


def salvar(fig, nome):
    FIGURAS.mkdir(exist_ok=True)
    caminhos = []
    for ext, meta in (("png", {"Software": None}),
                      ("pdf", {"CreationDate": None, "Producer": None,
                               "Creator": None})):
        caminho = FIGURAS / f"{nome}.{ext}"
        fig.savefig(caminho, dpi=DPI, metadata=meta)
        caminhos.append(caminho)
    plt.close(fig)
    return caminhos


def _sha(caminho):
    return hashlib.sha256(Path(caminho).read_bytes()).hexdigest()[:12]


def _rel(caminho):
    return Path(caminho).relative_to(RAIZ).as_posix()


def escrever_indice(registros, extra2):
    linhas = [
        "# Índice das figuras finais (gerado por src/gerar_figuras.py)",
        "",
        "Arquivo gerado automaticamente. Para refazer tudo, da raiz do "
        "repositório: `python src/gerar_figuras.py`. O script só lê os dados "
        "salvos das Etapas 4 e 5; nenhum lote é rodado de novo.",
        "",
        "| Figura | Arquivos | Função | Dados lidos | O que mostra |",
        "|---|---|---|---|---|",
    ]
    for r in registros:
        arqs = "<br>".join(f"`{_rel(c)}` ({_sha(c)})" for c in r["arquivos"])
        dados = "<br>".join(f"`{d}`" for d in r["dados"])
        linhas.append(f"| {r['numero']} | {arqs} | `{r['funcao']}` | "
                      f"{dados} | {r['mostra']} |")
    linhas += [
        "",
        "Entre parênteses, o começo do SHA-256 de cada arquivo, para conferir "
        "se uma nova execução deu arquivos idênticos.",
        "",
        "## Rodadas refeitas para os retratos da figura 2",
        "",
        "Única parte que simula. Cada retrato refaz uma rodada da Etapa 5 "
        "(L = 256, p_rec = 0,2, contorno fixo, uma infectada no centro, "
        "semente `default_rng([2026, r])`). A rodada é a de fração atingida "
        "mediana entre os surtos grandes daquele p_inf, lida de "
        "`resultados/etapa5_mancha_rodadas.csv`, e o script confere que a "
        "rodada refeita atinge o mesmo número de células e dura o mesmo "
        "número de passos registrados no CSV.",
        "",
        "| p_inf | Rodada r | Células atingidas | Fração | D_K (do CSV) | "
        "Passo do pico de I | Último passo |",
        "|---|---|---|---|---|---|---|",
    ]
    for p, o in sorted(extra2["retratos"].items()):
        linhas.append(f"| {num(p)} | {o['rodada']} | {o['atingidas']} | "
                      f"{num(o['fracao'], 4)} | {num(o['D'], 4)} | "
                      f"{o['t_pico']} | {o['t_fim']} |")
    linhas += [
        "",
        f"As curvas I(t) e R(t) da figura 2 vêm da Etapa 4 (L = "
        f"{extra2['L_curvas']}, 200 rodadas por p_inf, média só das rodadas "
        "de surto grande, contorno fixo; depois de I = 0 cada rodada fica com "
        "o último valor).",
        "",
    ]
    (RESULTADOS / "figuras_indice.md").write_text("\n".join(linhas),
                                                   encoding="utf-8")


def main():
    for nome, caminho in ARQUIVOS_LIDOS.items():
        if not caminho.exists():
            raise FileNotFoundError(f"falta {caminho} ({nome}); rode as "
                                    "Etapas 4 e 5 antes")
    estilo()
    resumo4 = ler_csv(ARQUIVOS_LIDOS["etapa4_resumo"])
    param4 = ler_json(ARQUIVOS_LIDOS["etapa4_parametros"])
    series4 = dict(np.load(ARQUIVOS_LIDOS["etapa4_series"]))
    param5_json = ler_json(ARQUIVOS_LIDOS["etapa5_parametros"])
    resumo5 = ler_csv(ARQUIVOS_LIDOS["etapa5_mancha_resumo"])
    rodadas5 = ler_csv(ARQUIVOS_LIDOS["etapa5_mancha_rodadas"])
    resumo5_2027 = ler_csv(ARQUIVOS_LIDOS["etapa5_semente2027_mancha_resumo"])
    param5 = param5_json["parametros"]

    registros = []
    arq = salvar(figura1(resumo4, param4), "figura1_ac_x_edo")
    registros.append({
        "numero": 1, "arquivos": arq, "funcao": "figura1",
        "dados": ["resultados/etapa4_resumo.csv",
                  "resultados/etapa4_parametros.json"],
        "mostra": "R(∞), I_max (média e p05 a p95 dos surtos grandes) e "
                  "probabilidade de surto por p_inf e R0 equivalente; "
                  "autômato fixo e periódico (L = 101, 200 rodadas) contra "
                  "as EDOs; limiares das EDOs e do autômato",
    })
    fig2, extra2 = figura2(param5, rodadas5, series4, resumo4)
    arq = salvar(fig2, "figura2_retratos_curvas")
    registros.append({
        "numero": 2, "arquivos": arq, "funcao": "figura2",
        "dados": ["resultados/etapa5_mancha_rodadas.csv",
                  "resultados/etapa5_parametros.json",
                  "resultados/etapa4_series.npz",
                  "resultados/etapa4_resumo.csv"],
        "mostra": "retratos da grade (L = 256) perto do limiar e com p_inf "
                  "alto, no pico de I e no fim, com o D_K da mancha; curvas "
                  "I(t) e R(t) do autômato (média dos surtos, L = 101) "
                  "contra as EDOs",
    })
    arq = salvar(figura3(param5_json, resumo5, resumo5_2027),
                 "figura3_dimensao")
    registros.append({
        "numero": 3, "arquivos": arq, "funcao": "figura3",
        "dados": ["resultados/etapa5_parametros.json (chave validacao)",
                  "resultados/etapa5_mancha_resumo.csv",
                  "resultados/etapa5_semente2027_mancha_resumo.csv"],
        "mostra": "validação da contagem de caixas em log-log (Sierpinski, "
                  "segmento, quadrado) e D_K da mancha por p_inf (L = 256, "
                  "só surtos grandes), com p05 a p95, semente 2027 e a faixa "
                  "de saturação a partir de p_inf = 0,15",
    })
    escrever_indice(registros, extra2)
    for r in registros:
        for c in r["arquivos"]:
            print(f"figura {r['numero']}: {_rel(c)}")
    print("índice: resultados/figuras_indice.md")


if __name__ == "__main__":
    main()
