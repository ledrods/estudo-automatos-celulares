# estudo-automatos-celulares

Trabalho final da disciplina de Autômatos Celulares (UFRPE), de Leandro Cesar.

**Título do artigo:** *Limiar epidêmico e dimensão por contagem de caixas em um autômato celular SIR comparado ao modelo clássico em EDOs*

- Artigo em PDF: [`artigo/artigo.pdf`](artigo/artigo.pdf) (6 páginas, ordem da *Scientific Reports*)
- Registro de prompts de IA: [`prompts/PROMPTS.md`](prompts/PROMPTS.md)

## O que é o trabalho

O modelo SIR clássico (Keeling e Rohani, 2008) supõe mistura total: qualquer pessoa pode encontrar qualquer outra. Este trabalho troca essa hipótese por contato só entre vizinhos, com um autômato celular SIR numa grade 2D com vizinhança de Moore, e compara os dois modelos pela correspondência β = 8·p_inf e γ = p_rec. Depois mede a forma da mancha que a epidemia deixa na grade pela dimensão por contagem de caixas (Schiff, 2008), validada antes no triângulo de Sierpinski gerado pela Regra 90.

Resultados principais, todos tirados de `resultados/`:

| O que | Valor |
|---|---|
| Limiar epidêmico nas equações | p_inf = 0,025 (R0 = 1) |
| Limiar epidêmico no autômato | p_inf = 0,0746 (R0 equivalente de cerca de 2,98) |
| Contagem de caixas no Sierpinski | D_K = 1,584963 (log 3 / log 2) |
| Dimensão da mancha | de 1,702 ± 0,047 em p_inf = 0,07 até 2,000 a partir de p_inf = 0,3 |

## Estrutura das pastas

| Pasta ou arquivo | O que tem |
|---|---|
| `PLANO.md` | Plano do trabalho por etapas (0 a 9), exigências da disciplina e regras de texto |
| `CLAUDE.md` | Regras do projeto para o uso de IA neste repositório |
| `notas/fundamentos.md` | Fundamentos tirados de Schiff e de Keeling e Rohani, com a lista de páginas a conferir |
| `src/sir_edo.py` | SIR clássico em equações diferenciais (Etapa 2) |
| `src/ac_sir.py` | Autômato celular SIR em grade 2D, vizinhança de Moore, atualização síncrona (Etapa 3) |
| `src/comparacao_lote.py` | Lote autômato contra equações: tamanho final, pico e limiar (Etapa 4) |
| `src/dimensao.py` | Contagem de caixas, Regra 90 e figuras de dimensão conhecida (Etapa 5) |
| `src/dimensao_mancha.py` | Validação da contagem de caixas e dimensão da mancha da epidemia (Etapa 5) |
| `src/gerar_figuras.py` | As três figuras do artigo, lidas só de `resultados/` (Etapa 6) |
| `testes/` | 172 testes automatizados (pytest) das regras do modelo, da medida e das figuras |
| `resultados/` | Dados gerados pelos scripts: CSV, JSON, NPZ e resumos em Markdown (`etapa4_*`, `etapa5_*`, `etapa5_semente2027_*`, `figuras_indice.md`) |
| `figuras/` | Figuras 1, 2 e 3 do artigo, em PNG (300 dpi) e PDF |
| `artigo/` | `artigo.tex`, `referencias.bib`, estilo `unsrt-pt.bst` e o PDF final `artigo.pdf` |
| `prompts/PROMPTS.md` | Todos os pedidos feitos à IA neste trabalho, copiados literalmente, com data e o que foi feito |

## Como rodar

Python 3.13. Da raiz do repositório:

```
python -m venv .venv
source .venv/bin/activate        # no Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

### Testes

```
python -m pytest
```

Devem passar os 172 testes.

### Refazer os resultados e as figuras

Os comandos abaixo regravam os arquivos de `resultados/` e `figuras/`. Todas as rodadas usam semente fixa (`numpy.random.default_rng([semente_base, r])`), então os arquivos saem iguais aos do repositório.

```
python src/comparacao_lote.py
python src/dimensao_mancha.py
python src/dimensao_mancha.py --semente-base 2027 --prefixo etapa5_semente2027
python src/gerar_figuras.py
```

| Comando | O que grava | Tempo aproximado |
|---|---|---|
| `comparacao_lote.py` | `resultados/etapa4_*` (L = 101, 21 valores de p_inf, 200 rodadas cada, contornos fixo e periódico) | 4 min |
| `dimensao_mancha.py` | `resultados/etapa5_*` (validação e mancha com L = 256, 12 valores de p_inf, 100 rodadas cada) | 11 min |
| `dimensao_mancha.py --semente-base 2027 ...` | `resultados/etapa5_semente2027_*` (conferência com outra semente) | 11 min |
| `gerar_figuras.py` | `figuras/figura1_*`, `figura2_*`, `figura3_*` e `resultados/figuras_indice.md` | menos de 1 min |

A rodada com a semente 2027 também grava `etapa5_semente2027_validacao.csv`, igual a `etapa5_validacao.csv` (a validação não depende da semente), e por isso esse arquivo não está no repositório.

### Recompilar o artigo

Com uma distribuição LaTeX instalada, da pasta `artigo/` (as figuras são lidas de `../figuras/`):

```
pdflatex artigo && bibtex artigo && pdflatex artigo && pdflatex artigo
```

## Uso de IA

O trabalho usou IA generativa (Claude, da Anthropic) para organizar o repositório, implementar os scripts e os testes, gerar as figuras e redigir a versão inicial do texto, a partir da linha de raciocínio e das decisões do autor, com revisão e validação humana do código, dos resultados e do texto. A declaração completa está no fim do artigo, e cada pedido feito à IA está em [`prompts/PROMPTS.md`](prompts/PROMPTS.md).

## Licença

MIT, ver `LICENSE`.
