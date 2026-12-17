# Registro de prompts de IA

A disciplina de Autômatos Celulares pede o texto dos prompts usados. Este arquivo registra, em ordem e com data, cada pedido feito ao Claude (Anthropic) neste trabalho, copiado literalmente, com uma linha sobre o que foi feito.

## Prompt 1 (17/12/2026)

> Agora, vamos começar o planejamento para a disciplina de automatos, quero partir do 0, o que nós precisamos fazer?
> Pegar um tema, o que vamos fazer, salvar os prompts e etc...

O que foi feito: levantamento das exigências da disciplina (prazo, formato *Scientific Reports* ou *Science*, 2 a 6 páginas, GitHub e prompts) e proposta de tema: autômato celular epidêmico com dimensão de similaridade.

## Prompt 2 (17/12/2026)

> Não vamos seguir esse cronograma assim não, vamos por etapas. Sem datas.
> Pode ser um automato epidemico com dimensão de similaridade sim, vai ser só para a disciplina de automatos. Monte o cronograma, o que estamos fazendo e para o que e com base nisso vou elaborar os prompts para cada etapa para irmos trabalhando com o que for gerado a cada etapa.
> Eu irei trocar de chat também.https://github.com/ledrods/estudo-automatos-celulares.git
> lembre do tamanho do paper, daquela questão de linha de pesquisa/raciocinio para não adiantar as coisas, as regras de texto que eu mandei e etc...

O que foi feito: plano por etapas, sem datas, em `PLANO.md`; regras do projeto em `CLAUDE.md`; este registro de prompts.

## Prompt 3 (17/12/2026)

> https://github.com/ledrods/estudo-automatos-celulares.git
>
> Etapa 0 do PLANO.md.
>
> Vamos concluir a base do repositório antes de partir para o código dos modelos. Por favor:
>
> Leia o CLAUDE.md, o PLANO.md e o prompts/PROMPTS.md para garantir que está alinhado com as regras.
>
> Crie a estrutura de pastas prevista no plano (separando o que é código, testes, dados/saídas, figuras e texto/artigo).
>
> Crie o requirements.txt apenas com as dependências essenciais do projeto (sem pacotes extras que não vamos usar agora).
>
> Configure/valide o ambiente Python local.
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Não avance para a Etapa 1 ainda, não escreva texto de artigo nem código de simulação. Ao terminar, me mostre a árvore de diretórios e o que foi feito para eu validar antes de seguirmos.
>
> Quero fazer a entrega para a disciplina de automatos celulares
> https://docs.google.com/spreadsheets/d/1sknWWiWxjLatCxgavyoqs6H8Kow0Qj1joz2oIvO-kGQ/edit?gid=0#gid=0

O que foi feito: Etapa 0. Pastas `src/`, `testes/`, `figuras/`, `resultados/`, `notas/` e `artigo/`; `requirements.txt` com numpy, scipy, matplotlib e pytest em versões fixas; `.gitignore` do ambiente local; ambiente validado com Python 3.13 (`pip install -r requirements.txt` sem erro e importação de cada pacote).

## Prompt 4 (17/12/2026)

> Etapa 1 do PLANO.md.Antes de começar os fundamentos: pode fazer o merge da etapa-0-base na main (ou abrir o branch da etapa 1 a partir dela) e confirmar no PLANO.md que o prazo oficial pelo e-mail do professor Jones é 28/12/2026 às 23:59:59 (a data de 22/07/2026 na planilha é antiga).Agora vamos fechar os fundamentos teóricos em notas/, usando só o que o trabalho realmente precisa:Schiff (cap. 1, primeiras ~24 páginas) — Cellular Automata: A Discrete View of the World: definição formal de autômato celular (grade, estados, vizinhança, regra de transição) e dimensão de similaridade / contagem de caixas, com foco no que vamos validar no triângulo de Sierpinski (≈ 1,585) e aplicar à mancha da epidemia.Keeling e Rohani (caps. 1 e 2) — Modeling Infectious Diseases in Humans and Animals: formulação do modelo SIR clássico em equações diferenciais, parâmetros ($\beta$, $\gamma$), número básico de reprodução ($R_0$) e relação de tamanho final da epidemia.Para cada fórmula e definição, indique a fonte e a página conferidas (sem inventar página se não tiver acesso ao PDF — se faltar algum trecho, deixe marcado para eu conferir).Registre este prompt literalmente em prompts/PROMPTS.md. Não avance para a Etapa 2 ainda, não escreva código de simulação nem texto do artigo. Ao terminar, me mostre o resumo do que ficou em notas/ para eu validar.

O que foi feito: merge de `etapa-0-base` na `main` e branch `etapa-1-fundamentos` aberto a partir dela; prazo oficial corrigido no `PLANO.md`; `notas/fundamentos.md` com autômato celular, dimensão de similaridade, contagem de caixas, Sierpinski, SIR, R0, limiar, tamanho final e pico, cada item com fonte e página (ou marcado "a conferir"), e as entradas do `.bib`.

## Prompt 5 (17/12/2026)

> Etapa 2 do PLANO.md.A Etapa 1 está validada (vou conferir os 12 itens de página no PDF depois). Pode fazer o merge da etapa-1-fundamentos na main (para trazer também a correção do prazo no PLANO.md) e abrir o branch da Etapa 2 a partir dela.Agora vamos implementar o modelo SIR clássico em equações diferenciais, que vai servir de régua de comparação para o autômato:Implemente em src/ o módulo do SIR clássico em proporções (S, I, R), usando scipy.integrate.solve_ivp (sem misturar com o código do autômato ainda).Inclua funções auxiliares para calcular os valores teóricos já anotados em notas/fundamentos.md: $R_0 = \beta/\gamma$, tamanho final $R(\infty)$ (resolvendo a equação implícita numericamente) e pico $I_{\max}$.Crie testes em testes/ validando:conservação de $S + I + R = 1$ ao longo da integração;concordância entre a solução numérica e os valores teóricos de tamanho final e pico;comportamento no limiar (não cresce quando $R_0 \cdot S(0) \le 1$, cresce quando $R_0 \cdot S(0) > 1$).Registre este prompt literalmente em prompts/PROMPTS.md.Não avance para a Etapa 3 (autômato) ainda, não gere figuras finais nem escreva texto do artigo. Ao terminar, me mostre os arquivos criados, o resultado dos testes e o que ficou pronto para eu validar.

O que foi feito: merge (fast-forward) de `etapa-1-fundamentos` na `main` e branch `etapa-2-sir-edo` aberto a partir dela; `src/sir_edo.py` com o SIR em proporções integrado por `solve_ivp` (DOP853), R0, tamanho final R(∞) por `brentq` e pico I_max; `testes/test_sir_edo.py` (34 testes: conservação, numérico x teórico, limiar) e `testes/conftest.py`; todos passando.

## Prompt 6 (17/12/2026)

> Etapa 3 do PLANO.md.
>
> A Etapa 2 está validada (os 34 testes e o ajuste de R(∞) − R(0) estão certos). Pode fazer o merge da etapa-2-sir-edo na main e abrir o branch da Etapa 3 a partir dela.
>
> Agora vamos implementar o modelo central do trabalho: o autômato celular SIR em grade 2D.
>
> Implemente em src/ o módulo do autômato SIR (separado do sir_edo.py), usando:
>
> grade 2D com estados S, I e R;
>
> vizinhança de Moore (8 vizinhos);
>
> atualização síncrona com regras probabilísticas (probabilidade de contágio por vizinho infectado e probabilidade de recuperação);
>
> condição de contorno clara (por exemplo, periódica ou fixa — escolha a mais adequada para o estudo e justifique em comentário/retorno);
>
> controle de semente (seed) via numpy.random.Generator para reprodutibilidade.
>
> O módulo deve devolver as séries temporais de S, I e R e, quando solicitado, a grade final (ou snapshots), porque vamos precisar dela na Etapa 5 (mancha da epidemia).
>
> Crie testes em testes/ validando:
>
> conservação do total de células S + I + R = N em todo passo;
>
> reprodutibilidade exata com a mesma semente;
>
> casos limite (sem infectados, p_inf = 0, p_rec = 1, p_inf = 1);
>
> irreversibilidade (R nunca diminui e S nunca aumenta).
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Não avance para a Etapa 4 (comparação em lote com as EDOs) ainda, não gere figuras finais nem escreva texto do artigo. Ao terminar, me mostre os arquivos criados, o resultado dos testes e as escolhas de implementação para eu validar.

O que foi feito: merge (fast-forward) de `etapa-2-sir-edo` na `main` e branch `etapa-3-ac-sir` aberto a partir dela; `src/ac_sir.py` com o autômato SIR em grade L x L (vizinhança de Moore, atualização síncrona, contágio com probabilidade 1 − (1 − p_inf)^k, recuperação com probabilidade p_rec, contorno fixo por padrão e periódico como opção, semente por `numpy.random.Generator`, séries de S, I e R, grade final e retratos); `testes/test_ac_sir.py` (54 testes); os 88 testes do projeto passando.

## Prompt 7 (17/12/2026)

> Etapa 4 do PLANO.md.
>
> A Etapa 3 está validada: pode trocar τ por p_rec no PLANO.md e em notas/fundamentos.md (fazendo o paralelo com γ do SIR de equações), fazer o merge da etapa-3-ac-sir na main e abrir o branch da Etapa 4 a partir dela.
>
> Agora vamos rodar a comparação em lote entre o autômato SIR e o SIR de equações, para ver o que o contato só entre vizinhos muda:
>
> Crie um script em src/ que rode múltiplas repetições do autômato variando a probabilidade de contágio p_inf (mantendo p_rec fixo, tamanho de grade e número de sementes explícitos) e compare com a solução equivalente do sir_edo.py.
>
> Deixe explícita no código e nas saídas a correspondência de parâmetros usada entre o autômato e as EDOs (ex.: β ≈ 8·p_inf, γ = p_rec, e o R0 equivalente) e o cuidado com a condição inicial (S(0), I(0)).
>
> Salve os dados consolidados em resultados/ (média e dispersão do tamanho final R(∞), pico I_max e curva em função de p_inf / R0, além do limiar epidêmico observado). Se fizer sentido, inclua uma comparação rápida entre contorno fixo e periódico para medir o efeito de borda.
>
> Adicione testes leves em testes/ para garantir que o agregador/conversão de parâmetros está certo e reprodutível com as sementes.
>
> pode trocar τ por p_rec
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Não avance para a Etapa 5 (dimensão de similaridade) ainda, não gere figuras finais nem escreva texto do artigo. Ao terminar, me mostre os arquivos criados, os principais números encontrados em resultados/ e o resultado dos testes.

O que foi feito: recuperação depois de τ passos trocada por recuperação com probabilidade p_rec no `PLANO.md` e em `notas/fundamentos.md` (tempo infectado geométrico com média 1/p_rec, paralelo de 1/γ); merge (fast-forward) de `etapa-3-ac-sir` na `main` e branch `etapa-4-ac-x-edo` aberto a partir dela; `src/comparacao_lote.py` com a comparação em lote autômato x EDO (β = 8·p_inf, γ = p_rec, R0 = 8·p_inf/p_rec, S(0) e I(0) iguais às proporções iniciais do autômato, contorno fixo e periódico, sementes por rodada); dados em `resultados/etapa4_*`; `testes/test_comparacao_lote.py` (29 testes); os 117 testes do projeto passando.

## Prompt 8 (17/12/2026)

> Etapa 5 do PLANO.md.
>
> A Etapa 4 está validada (os números, os 117 testes e o uso de --n-iniciais como infectadas iniciais estão certos). Pode fazer o merge da etapa-4-ac-x-edo na main e abrir o branch da Etapa 5 a partir dela.
>
> Agora vamos implementar a dimensão de similaridade por contagem de caixas (Schiff, cap. 1, seção 1.5.1), validar no triângulo de Sierpinski e aplicar à mancha da epidemia:
>
> Implemente em src/ o módulo de contagem de caixas (recebendo uma matriz binária 2D, variando o tamanho da caixa ε e estimando a dimensão D_K pela inclinação da reta em log–log, retornando também os pontos (ε, N(ε)) e o ajuste/R²).
>
> Valide o método no triângulo de Sierpinski (pode gerar pela Regra 90 ou construção recursiva — escolha a mais limpa e documente), conferindo a aproximação de log(3)/log(2) ≈ 1,585, além dos casos simples (segmento D ≈ 1 e quadrado cheio D ≈ 2).
>
> Aplique à mancha da epidemia do ac_sir.py (células atingidas: R ou I + R em contorno fixo), salvando os resultados em resultados/ — por exemplo, comparando a dimensão perto do limiar (onde a mancha é mais irregular/ramificada) com p_inf mais alto (onde ela fica compacta).
>
> Adicione testes em testes/ validando os casos conhecidos (linha, quadrado e Sierpinski dentro de uma tolerância razoável) e a reprodutibilidade.
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Não avance para a Etapa 6 (figuras finais consolidadas) ainda, não escreva texto do artigo. Ao terminar, me mostre os arquivos criados, os valores de D_K obtidos (Sierpinski e epidemia) e o resultado dos testes.

O que foi feito: merge (fast-forward) de `etapa-4-ac-x-edo` na `main` e branch `etapa-5-dimensao` aberto a partir dela; `src/dimensao.py` com a contagem de caixas (matriz binária 2D, caixas de lado ε em potências de 2 a partir do canto, D_K pela inclinação de log N(ε) contra log(1/ε), pontos (ε, N(ε)) e R²) e as figuras de dimensão conhecida (Sierpinski pela Regra 90 reposicionada como triângulo de Pascal módulo 2, segmento e quadrado); `src/dimensao_mancha.py` com a validação e a dimensão da mancha da epidemia (células I ou R na grade final, contorno fixo, só surtos grandes, L = 256); dados em `resultados/etapa5_*` (lote repetido com a mesma semente deu arquivos idênticos; conferência com semente base 2027 em `resultados/etapa5_semente2027_*`); `testes/test_dimensao.py` (49 testes); os 166 testes do projeto passando.

## Prompt 9 (17/12/2026)

> Etapa 6 do PLANO.md.
>
> A Etapa 5 está validada (os 166 testes, o uso de L = 256, o reposicionamento da Regra 90 e a nota sobre saturação a partir de p_inf = 0,15 estão certos). Pode fazer o merge da etapa-5-dimensao na main e abrir o branch da Etapa 6 a partir dela.
>
> Agora vamos consolidar as saídas e gerar as figuras finais do artigo (até 4 figuras, e um script que refaz tudo de forma reprodutível):
>
> Crie um script em src/ (por exemplo, gerar_figuras.py) que leia apenas os dados já salvos em resultados/ das Etapas 4 e 5 (sem precisar rodar os lotes de novo, a menos que seja um retrato ilustrativo único com semente fixa) e salve as figuras finais em figuras/.
>
> Proponha e gere até 4 figuras enxutas e legíveis para o limite de 6 páginas da Scientific Reports, cobrindo:
>
> a comparação das curvas / tamanho final R(∞) e pico I_max entre o autômato SIR e o SIR de equações em função de p_inf / R0 (com marcação do limiar e efeito de borda);
>
> exemplos visuais da mancha da epidemia (perto do limiar × p_inf alto) e/ou curvas temporais representativas;
>
> a validação da contagem de caixas (Sierpinski em log–log com a inclinação ≈ 1,585) e a dimensão D_K da mancha em função de p_inf (deixando visível a faixa de saturação).
>
> Use resolução adequada para publicação (ex.: 300 dpi em PNG e/ou PDF vetorial), rótulos claros em português (mesmo padrão do artigo) e estilo consistente.
>
> Registre em resultados/ (ou em um índice simples) de qual arquivo e script saiu cada figura e confirme que o script roda do zero sem erro.
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Não avance para a Etapa 7 (esqueleto do artigo) ainda e não escreva texto do artigo. Ao terminar, me mostre quais figuras foram geradas, o que cada uma mostra e o comando para refazê-las.

O que foi feito: merge (fast-forward) de `etapa-5-dimensao` na `main` e branch `etapa-6-figuras` aberto a partir dela; `src/gerar_figuras.py`, que lê só os dados salvos das Etapas 4 e 5 e grava três figuras em `figuras/` (PNG 300 dpi e PDF vetorial): autômato x equações por p_inf e R0 com limiares e efeito de borda, retratos da grade e curvas I(t) e R(t), e validação da contagem de caixas com D_K da mancha por p_inf; a única simulação é refazer duas rodadas da Etapa 5 com a mesma semente para os retratos, conferidas contra o CSV; índice das figuras em `resultados/figuras_indice.md`; `testes/test_gerar_figuras.py` (6 testes); os 172 testes do projeto passando.

## Prompt 10 (17/12/2026)

> Etapa 7 do PLANO.md.
>
> A Etapa 6 está validada (as 3 figuras, os 172 testes e o src/gerar_figuras.py ficaram ótimos; pode seguir sem criar o reproduzir.py agora, deixamos a consolidação final para a Etapa 9 se precisar). Pode fazer o merge da etapa-6-figuras na main e abrir o branch da Etapa 7 a partir dela.
>
> Agora vamos montar o esqueleto do artigo em artigo/ no formato Scientific Reports, apenas em tópicos (sem redigir os parágrafos finais, porque a redação é minha na Etapa 8):
>
> Título definido: Limiar epidêmico e dimensão por contagem de caixas em um autômato celular SIR comparado ao modelo clássico em EDOs
>
> Orçamento de páginas e palavras (máx. 6 páginas, ~2.200 palavras):
>
> Resumo: 0,5 pág. (até 200 palavras)
>
> Introdução: 0,75 pág. (sem antecipar resultados)
>
> Resultados: 2,25 pág. (relatar os números e apontar as Figuras 1, 2 e 3, sem interpretar além do dado)
>
> Discussão: 0,75 pág. (interpretar o deslocamento do limiar, o efeito de borda, a saturação de D_K em p_inf ≥ 0,15 e as limitações)
>
> Métodos: 1,0 pág. (EDOs, autômato SIR, conversão β = 8·p_inf / γ = p_rec, contagem de caixas e validação no Sierpinski, sementes e reprodutibilidade)
>
> Referências: 0,75 pág. (Schiff, Keeling & Rohani, mais os links obrigatórios de repositório/prompts)
>
> Para cada tópico do esqueleto, aponte exatamente de qual arquivo em resultados/, figuras/ ou notas/ vem o número ou a referência (mantendo o aviso dos 12 itens de página ainda a conferir no PDF).
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Não redija o texto corrido do artigo ainda (Etapa 8). Ao terminar, me mostre o resumo do esqueleto e o orçamento por seção para eu validar.

O que foi feito: merge (fast-forward) de `etapa-6-figuras` na `main` e branch `etapa-7-esqueleto` aberto a partir dela; `artigo/artigo.tex` com o esqueleto em tópicos na ordem da *Scientific Reports* (título definido, resumo, Introdução, Resultados com um bloco por figura, Discussão, Métodos, disponibilidade de dados, declarações e Referências), cada seção com orçamento de páginas e palavras, o que fecha e o que não antecipa, cada número com o arquivo de origem e o aviso dos 12 itens de página a conferir; `artigo/referencias.bib` com Schiff, Keeling e Rohani, repositório e registro de prompts; `artigo/README.md` com o orçamento e o comando para compilar; sem texto corrido do artigo.

## Prompt 11 (17/12/2026)

> Etapa 8 do PLANO.md.
>
> A Etapa 7 está validada. Pode fazer o merge da etapa-7-esqueleto na main e abrir o branch da Etapa 8 a partir dela. Pode manter a classe article mesmo (não precisa migrar pro template da Springer Nature agora), só cuide pro PDF final fechar no máximo em 6 páginas depois que tirarmos as caixas de aviso e as marcas de [fonte: ...].
>
> Agora vamos transformar o esqueleto em texto corrido em artigo/artigo.tex, seguindo essa linha de raciocínio que eu montei aqui pra não ficar um texto solto que começa num lugar e só explica as coisas lá na frente. A ideia é cada seção fechar o seu assunto e puxar o gancho certo pra próxima:
>
> Resumo (até 200 palavras): Começo situando o problema em uma frase: o SIR clássico assume mistura total, onde todo mundo encontra todo mundo, e aqui a gente quer ver o que acontece quando o contágio fica preso só aos vizinhos numa grade 2D. Depois falo o que eu fiz (autômato celular SIR com vizinhança de Moore comparado às EDOs via β = 8·p_inf e γ = p_rec, mais a contagem de caixas validada no Sierpinski). Em seguida já jogo os três números principais: o limiar sobe de p_inf = 0,025 (R0 = 1) nas EDOs pra 0,0746 (R0 equivalente ≈ 2,98) no autômato; o Sierpinski valida o método dando D_K = 1,584963; e a dimensão da mancha vai de 1,702 ± 0,047 em 0,07 até 2,000 a partir de 0,3, saturando em p_inf = 0,15. Fecho com uma frase seca sobre o que isso mostra, sem enfeite.
>
> Introdução (~400 palavras, sem antecipar resultado nenhum): Abro apresentando o modelo SIR clássico de Keeling e Rohani em proporções S, I e R, deixando claro que ele supõe mistura homogênea. Explico o que é o R0 e o limiar epidêmico (R0·S(0) > 1) e a ideia de tamanho final (S(∞) = S(0)·e^(−R0·R(∞))). Daí faço a ponte pro espaço: na vida real o contato é local, e é aí que entra o autômato celular de Schiff (grade, estados, vizinhança de Moore com 8 vizinhos e regra probabilística síncrona). Em seguida apresento a dimensão de similaridade e a contagem de caixas pra medir a forma irregular da mancha da epidemia, citando o triângulo de Sierpinski (log 3 / log 2 ≈ 1,585, via Regra 90) como o nosso caso de validação. Termino a introdução fechando a pergunta do trabalho: o que muda no limiar e no tamanho da epidemia quando a gente troca mistura total por contato local, e como a forma da mancha varia com p_inf.
>
> Resultados (~700 palavras, só relatar os números e apontar as Figuras 1, 2 e 3, sem interpretar):
>
> Bloco da Figura 1: começo direto com os parâmetros do lote (L = 101, p_rec = 0,2, 1 infectada no centro, 200 rodadas por p_inf, 21 valores de 0,01 a 0,5). Mostro o limiar das EDOs em 0,025 contra 0,0746 no autômato (R0 equiv. ≈ 2,98, T ≈ 0,287), lembrando que os primeiros surtos grandes aparecem em 0,06 (3/200). Mostro o contraste em p_inf = 0,05 (onde as EDOs já dão 0,797 e o autômato dá 0,003 ± 0,006), perto do limiar em 0,075 (R(∞) de 0,941 contra 0,512 e pico de 0,300 contra 0,0141) e longe dele em 0,3. E fecho esse bloco com o efeito de borda: o contorno periódico sobe o R(∞) dos surtos em +0,198 em 0,075 (0,709 vs. 0,512), mas essa diferença cai pra menos de 0,003 a partir de 0,15.
>
> Bloco da Figura 2: apresento os retratos medianos na grade L = 256 em p_inf = 0,075 (rodada 77, D_K = 1,8889, pico em 515, fim em 1057) e em 0,3 (rodada 21, D_K = 2,0000, pico em 145, fim em 230). Junto comparo o tempo até o pico na média dos surtos (L = 101) contra as EDOs (230 vs. 25 passos em 0,075; 58 vs. 5,4 em 0,3), deixando claro na legenda e no texto que os retratos e as curvas vêm de grades de tamanhos diferentes.
>
> Bloco da Figura 3: começo pela validação da contagem de caixas — Sierpinski 512×512 deu 1,584963 (erro 2,2e-16, R² = 1), segmento 1,00000 e quadrado 2,00000. Daí vou pra mancha da epidemia: D_K = 1,702 ± 0,047 em 0,07 (17/100 surtos), subindo pra 1,867 ± 0,042 em 0,075, 1,952 ± 0,008 em 0,08 e 1,990 ± 0,001 em 0,1. Destaco a saturação a partir de 0,15 (D_K ≥ 1,9986 com fração atingida ≥ 0,991) e a conferência com a semente 2027, que bateu bem próximo.
>
> Discussão (~400 palavras, sem subtítulos): Aqui sim eu interpreto os resultados. Primeiro o deslocamento do limiar de 0,025 pra 0,0746: o contato local atrasa e dificulta a propagação porque a célula infectada esgota os próprios vizinhos rápido, diferente da mistura total. Vale usar o dado de apoio que a gente já tem (8T ≈ 2,30 no limiar observado). Segundo, o efeito de borda: ele pesa mais perto do limiar porque a mancha é irregular e chega na borda com muita área ainda suscetível, e some quando p_inf é alto porque quase tudo já foi atingido antes. Terceiro, a saturação de D_K em p_inf ≥ 0,15: não dá pra achar que a epidemia virou um "plano perfeito" por uma propriedade profunda, é porque ela cobriu 99% da grade. A faixa realmente informativa de D_K fica ali entre 0,07 e 0,1, justamente onde menos rodadas viram surto grande. Fecho com as limitações (grade finita, uma infectada inicial, só vizinhança de Moore, aproximação β = 8·p_inf melhor pra p_inf pequeno, critério de borda pro surto, 7 tamanhos de caixa) e um próximo passo curto (testar grades maiores ou outra vizinhança).
>
> Métodos (~500 palavras, com subtítulos): Explico de forma direta e reproduzível tudo que está nos scripts: as equações do SIR e o solve_ivp/brentq, as regras do autômato síncrono com contorno fixo e periódico, a correspondência β = 8·p_inf e γ = p_rec, o lote da Etapa 4 e o critério de surto grande, a contagem de caixas em potências de 2 com a explicação do porquê de usar L = 256 (com 101 as caixas parciais puxavam o quadrado pra 1,935) e a Regra 90 reposicionada pro Sierpinski, mais as sementes (default_rng([2026, r]) e 2027), versões das bibliotecas e os comandos pra refazer tudo.
>
> Final e Referências: Deixa as declarações de disponibilidade de dados/código, contribuição do autor, conflito de interesses e o espaço da declaração de IA (que fechamos na Etapa 9). Traduz o "and" nas referências pro português se for fácil no estilo.
>
> Regras importantes:
>
> Não invente nenhum número além dos que já estão em resultados/ e artigo/artigo.tex do esqueleto.
>
> Mantenha os avisos de página a conferir comentados no código .tex (para não aparecer no PDF nem me fazer esquecer dos 12 itens antes da entrega).
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Ao terminar, compile o PDF, confira se ficou em no máximo 6 páginas e me diga a contagem de palavras por seção e o que ainda ficou pendente pra Etapa 9.

O que foi feito: merge (fast-forward) de `etapa-7-esqueleto` na `main` e branch `etapa-8-redacao` aberto a partir dela; `artigo/artigo.tex` em texto corrido seguindo a linha de raciocínio do prompt (resumo, Introdução, Resultados em três blocos com as Figuras 1, 2 e 3, Discussão sem subtítulos, Métodos com subtítulos, disponibilidade de dados, espaço da declaração de IA, contribuição do autor e conflito de interesses), só com números de `resultados/` e do esqueleto; caixas de aviso e marcas [fonte: ...] fora do PDF, com a origem de cada número e os 12 itens de página a conferir mantidos como comentários no `.tex`; `artigo/unsrt-pt.bst` (unsrt com "e" no lugar de "and"); `artigo/README.md` atualizado; PDF compilado com 6 páginas, mantendo a classe article.

## Prompt 12 (17/12/2026)

> Etapa 9 do PLANO.md (fechamento e entrega).
>
> A Etapa 8 está validada: o PDF ficou muito bom, fechou certinho em 6 páginas e os números estão batendo. Pode fazer o merge da etapa-8-redacao na main e abrir o branch da Etapa 9 (ou fechar direto na etapa-9-fechamento para eu dar o ok final).
>
> Vamos resolver os itens finais de fechamento:
>
> Declaração de uso de IA em artigo/artigo.tex: escreva de forma clara e transparente que o uso de IA (Claude) apoiou a organização do repositório, a implementação dos scripts e testes, a geração das figuras e a redação inicial do texto a partir da linha de raciocínio e das decisões definidas por mim, com revisão e validação humana de código, resultados e texto, apontando o registro completo em prompts/PROMPTS.md.
>
> Metadados finais do artigo: substitua [e-mail de contato] por leandro5bomb@gmail.com e [data da entrega] nas referências pela data de hoje (17 de dezembro de 2026). Mantenha as linhas de contribuição do autor e conflito de interesses como estão.
>
> Comando da semente 2027 em Métodos: rode rapidamente python src/dimensao_mancha.py --help (ou confira as flags exatas no código) só para garantir que o comando escrito no texto está 100% correto.
>
> 12 itens de página (% PÁGINA A CONFERIR): como eu ainda vou conferir no PDF dos livros antes de subir a versão final (se precisar ajustar algum número de página), liste esses 12 itens em um bloco curto no seu retorno para ficar fácil de checar depois.
>
> Atualização do README.md na raiz: deixe um README limpo e completo explicando o que é o trabalho, o título final, a estrutura de pastas, como rodar os testes e refazer as figuras/resultados, e o link direto para o PDF do artigo e para prompts/PROMPTS.md.
>
> Recompilação e conferência final: recompile artigo/artigo.tex e confirme que continua com no máximo 6 páginas, sem nenhum placeholder [...] sobrando no PDF.
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Ao terminar, me mostre o resumo do que foi atualizado, confirme o número de páginas do PDF final e me passe o texto pronto (título, link do GitHub, link do PDF e observação se houver) para eu colar na planilha da disciplina.

O que foi feito: merge (fast-forward) de `etapa-8-redacao` na `main` e branch `etapa-9-fechamento` aberto a partir dela; declaração de uso de IA escrita em `artigo/artigo.tex`, apontando para este registro; e-mail de contato no cabeçalho e data de acesso (17 de dezembro de 2026) nas duas referências do repositório em `artigo/referencias.bib`; contribuição do autor e conflito de interesses mantidos; comando da semente 2027 em Métodos conferido com `python src/dimensao_mancha.py --help` (flags `--semente-base` e `--prefixo` corretas); os 12 itens de página seguem como comentários `% PÁGINA A CONFERIR` no `.tex`, para o Leandro conferir no PDF dos livros; `README.md` da raiz reescrito (trabalho, título, pastas, testes, como refazer resultados e figuras, links para o PDF e para este registro); `artigo/README.md` atualizado; PDF recompilado e versionado em `artigo/artigo.pdf`, com 6 páginas e sem placeholders; 172 testes passando.
