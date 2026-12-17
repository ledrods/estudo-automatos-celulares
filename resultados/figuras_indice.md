# Índice das figuras finais (gerado por src/gerar_figuras.py)

Arquivo gerado automaticamente. Para refazer tudo, da raiz do repositório: `python src/gerar_figuras.py`. O script só lê os dados salvos das Etapas 4 e 5; nenhum lote é rodado de novo.

| Figura | Arquivos | Função | Dados lidos | O que mostra |
|---|---|---|---|---|
| 1 | `figuras/figura1_ac_x_edo.png` (04cd2f77a6b1)<br>`figuras/figura1_ac_x_edo.pdf` (96a6eb3cc222) | `figura1` | `resultados/etapa4_resumo.csv`<br>`resultados/etapa4_parametros.json` | R(∞), I_max (média e p05 a p95 dos surtos grandes) e probabilidade de surto por p_inf e R0 equivalente; autômato fixo e periódico (L = 101, 200 rodadas) contra as EDOs; limiares das EDOs e do autômato |
| 2 | `figuras/figura2_retratos_curvas.png` (123f59fb30ef)<br>`figuras/figura2_retratos_curvas.pdf` (349147327094) | `figura2` | `resultados/etapa5_mancha_rodadas.csv`<br>`resultados/etapa5_parametros.json`<br>`resultados/etapa4_series.npz`<br>`resultados/etapa4_resumo.csv` | retratos da grade (L = 256) perto do limiar e com p_inf alto, no pico de I e no fim, com o D_K da mancha; curvas I(t) e R(t) do autômato (média dos surtos, L = 101) contra as EDOs |
| 3 | `figuras/figura3_dimensao.png` (ee02a5f789de)<br>`figuras/figura3_dimensao.pdf` (e7e1ccbc78fb) | `figura3` | `resultados/etapa5_parametros.json (chave validacao)`<br>`resultados/etapa5_mancha_resumo.csv`<br>`resultados/etapa5_semente2027_mancha_resumo.csv` | validação da contagem de caixas em log-log (Sierpinski, segmento, quadrado) e D_K da mancha por p_inf (L = 256, só surtos grandes), com p05 a p95, semente 2027 e a faixa de saturação a partir de p_inf = 0,15 |

Entre parênteses, o começo do SHA-256 de cada arquivo, para conferir se uma nova execução deu arquivos idênticos.

## Rodadas refeitas para os retratos da figura 2

Única parte que simula. Cada retrato refaz uma rodada da Etapa 5 (L = 256, p_rec = 0,2, contorno fixo, uma infectada no centro, semente `default_rng([2026, r])`). A rodada é a de fração atingida mediana entre os surtos grandes daquele p_inf, lida de `resultados/etapa5_mancha_rodadas.csv`, e o script confere que a rodada refeita atinge o mesmo número de células e dura o mesmo número de passos registrados no CSV.

| p_inf | Rodada r | Células atingidas | Fração | D_K (do CSV) | Passo do pico de I | Último passo |
|---|---|---|---|---|---|---|
| 0,075 | 77 | 37754 | 0,5761 | 1,8889 | 515 | 1057 |
| 0,3 | 21 | 65525 | 0,9998 | 2,0000 | 145 | 230 |

As curvas I(t) e R(t) da figura 2 vêm da Etapa 4 (L = 101, 200 rodadas por p_inf, média só das rodadas de surto grande, contorno fixo; depois de I = 0 cada rodada fica com o último valor).
