# Artigo

Esqueleto do artigo (Etapa 7 do `PLANO.md`), só em tópicos. A redação é do Leandro na Etapa 8.

| Arquivo | O que tem |
|---|---|
| `artigo.tex` | Seções na ordem da *Scientific Reports*, cada uma com tópicos, orçamento, o que fecha e o que não antecipa; cada número com a marca `[fonte: arquivo]` e cada página não conferida com `[página a conferir no PDF: item n]` |
| `referencias.bib` | Schiff (2008), Keeling e Rohani (2008), repositório e registro de prompts |

Compilar (da pasta `artigo/`; as figuras são lidas de `../figuras/`):

```
pdflatex artigo && bibtex artigo && pdflatex artigo && pdflatex artigo
```

## Orçamento

| Seção | Páginas | Palavras |
|---|---|---|
| Título e resumo | 0,5 | até 200 |
| Introdução | 0,75 | cerca de 400 |
| Resultados (Figuras 1, 2 e 3) | 2,25 | cerca de 700 |
| Discussão | 0,75 | cerca de 400 |
| Métodos | 1,0 | cerca de 500 |
| Disponibilidade de dados, Referências e declarações | 0,75 | |
| **Total** | **6** | **cerca de 2.200** |

O PDF do esqueleto passa de 6 páginas por causa das caixas, dos avisos e das marcas de fonte, que saem na Etapa 8.
