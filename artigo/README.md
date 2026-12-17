# Artigo

Artigo em texto corrido (Etapa 8 do `PLANO.md`), escrito a partir da linha de raciocínio do Leandro (Prompt 11 em `prompts/PROMPTS.md`) sobre o esqueleto da Etapa 7, e fechado na Etapa 9 (Prompt 12) com a declaração de uso de IA, o e-mail de contato e a data de acesso das referências. O PDF final está em `artigo.pdf` (6 páginas).

| Arquivo | O que tem |
|---|---|
| `artigo.tex` | Seções na ordem da *Scientific Reports*. A origem de cada número fica em comentários `% fonte:` e cada trecho que depende de uma página ainda não conferida leva o comentário `% PÁGINA A CONFERIR: item n` (12 itens de `notas/fundamentos.md`, seção 4). Nada disso aparece no PDF |
| `referencias.bib` | Schiff (2008), Keeling e Rohani (2008), repositório e registro de prompts |
| `artigo.pdf` | PDF final compilado (6 páginas) |
| `unsrt-pt.bst` | Cópia do estilo `unsrt` padrão com "e" no lugar de "and" entre os autores |

Compilar (da pasta `artigo/`; as figuras são lidas de `../figuras/`):

```
pdflatex artigo && bibtex artigo && pdflatex artigo && pdflatex artigo
```

Os 12 itens de página seguem como comentários `% PÁGINA A CONFERIR` em `artigo.tex`, para conferência no PDF dos livros antes da versão final. Eles não aparecem no PDF.

## Orçamento

| Seção | Páginas | Palavras previstas |
|---|---|---|
| Título e resumo | 0,5 | até 200 |
| Introdução | 0,75 | cerca de 400 |
| Resultados (Figuras 1, 2 e 3) | 2,25 | cerca de 700 |
| Discussão | 0,75 | cerca de 400 |
| Métodos | 1,0 | cerca de 500 |
| Disponibilidade de dados, Referências e declarações | 0,75 | |
| **Total** | **6** | **cerca de 2.200** |
