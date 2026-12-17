# Plano do trabalho de Autômatos Celulares

Trabalho final da disciplina de Autômatos Celulares (UFRPE), entrega só desta disciplina.
Tema: **um autômato celular epidêmico (SIR em grade) e a dimensão de similaridade das manchas de infecção.**

O plano é por etapas, sem datas. Cada etapa tem um objetivo, um motivo, o que sai dela e um critério de pronto. A etapa seguinte só começa quando a anterior está pronta e o Leandro aprovou o que saiu.

## 1. O que a disciplina pede

| Item | Exigência |
|---|---|
| Prazo | 28/12/2026 (segunda), 23:59:59. Prazo oficial pelo e-mail do professor Jones; a data de 22/07/2026 na planilha é antiga |
| Formato | Artigo no modelo da *Scientific Reports* (ou *Science*), de 2 a 6 páginas |
| Entrega | Link deste repositório na planilha do professor, com os prompts de IA usados |
| Linguagem | Python para o código, português do Brasil para o artigo |

Base teórica escolhida para o tema:

- Schiff, *Cellular Automata: A Discrete View of the World*, capítulo 1: autossimilaridade e dimensão de similaridade (o livro está no Drive do Leandro).
- Keeling e Rohani, *Modeling Infectious Diseases in Humans and Animals*, capítulos 1 e 2: modelo SIR, número de reprodução, limiar epidêmico e tamanho final.

## 2. A pergunta do trabalho

Quando a transmissão só acontece entre vizinhos numa grade, o que muda em relação ao SIR clássico, em que todos se misturam? E que forma tem a mancha que a epidemia deixa na grade, medida pela dimensão de similaridade?

A linha de raciocínio do artigo é uma só, nesta ordem:

1. O SIR clássico supõe mistura total (Keeling e Rohani).
2. O autômato troca a mistura total por contato só com vizinhos.
3. Comparar os dois mostra o que o espaço muda na epidemia.
4. A mancha que sobra na grade tem forma própria, e a dimensão de similaridade (Schiff) mede essa forma.
5. Antes de medir a mancha, a medida é validada num caso de valor conhecido (Regra 90, triângulo de Sierpinski, dimensão log 3 / log 2 ≈ 1,585).

## 3. Etapas

### Etapa 0: base do projeto

| | |
|---|---|
| O que é | Estrutura de pastas, ambiente Python (`requirements.txt`), registro de prompts e regras do projeto |
| Para quê | Tudo o que vier depois cai num lugar previsto, e o registro de prompts começa desde o primeiro pedido |
| Sai | `src/`, `testes/`, `figuras/`, `resultados/`, `notas/`, `artigo/`, `prompts/PROMPTS.md`, `requirements.txt` |
| Pronto quando | `pip install -r requirements.txt` roda e o repositório tem a estrutura |
| Ainda não | Nenhum código de modelo |

Já feito em 17/12: `PLANO.md`, `CLAUDE.md` e `prompts/PROMPTS.md`.

### Etapa 1: fundamentos

| | |
|---|---|
| O que é | Leitura dirigida de Schiff (cap. 1) e Keeling e Rohani (cap. 1 e 2), tirando só o que o trabalho usa |
| Para quê | Toda definição e fórmula do artigo ter fonte aberta e conferida, com página |
| Sai | `notas/fundamentos.md` com: dimensão de similaridade (D = log N / log(1/r)) e o exemplo de Sierpinski; SIR, R0, limiar e relação do tamanho final; e as entradas do `.bib` conferidas |
| Pronto quando | Cada fórmula tem livro, capítulo e página, e o Leandro conferiu no PDF |
| Ainda não | Código e texto do artigo |

### Etapa 2: SIR de referência (equações)

| | |
|---|---|
| O que é | O SIR clássico de Keeling e Rohani, em `src/sir_edo.py` |
| Para quê | Ser a régua: é contra ele que o autômato vai ser comparado |
| Sai | Curvas S, I e R para os parâmetros escolhidos e o tamanho final |
| Pronto quando | S + I + R fica constante e o tamanho final bate com a relação do capítulo 2 |
| Ainda não | Autômato e figuras finais |

### Etapa 3: o autômato SIR

| | |
|---|---|
| O que é | Grade L × L, cada célula S, I ou R, vizinhança de Moore (8 vizinhos). Uma suscetível com k vizinhos infectados se infecta com probabilidade 1 − (1 − p)^k. Uma infectada vira recuperada com probabilidade p_rec a cada passo, então fica infectada em média 1/p_rec passos (o paralelo de γ no SIR de equações, em que o período infeccioso médio é 1/γ). Começa com uma infectada no centro. Em `src/ac_sir.py` |
| Para quê | É o modelo central do trabalho |
| Sai | Retratos da grade em alguns passos, curvas S, I e R do autômato e, se ajudar, uma animação |
| Pronto quando | Os testes passam: o total de células se mantém; com p = 0 nada se espalha; com p = 1 a frente avança uma célula por passo e forma um quadrado; a mesma semente dá o mesmo resultado |
| Ainda não | Comparação com as equações e dimensão |

### Etapa 4: autômato × equações

| | |
|---|---|
| O que é | Muitas rodadas do autômato para cada p (média e faixa) contra o SIR de equações. Tamanho final e pico em função de p. Limiar do autômato (o p abaixo do qual a epidemia morre cedo) |
| Para quê | Primeira parte dos resultados: o que o contato só entre vizinhos muda (por exemplo, onda como frente que anda, crescimento mais lento, limiar diferente) |
| Sai | Gráficos e uma tabela de números, em `resultados/` |
| Pronto quando | Os números se repetem ao rodar de novo e o Leandro aprovou o que eles mostram |
| Ainda não | Interpretação escrita e dimensão |

### Etapa 5: dimensão de similaridade

| | |
|---|---|
| O que é | Contagem de caixas em `src/dimensao.py`. Primeiro validada na Regra 90 (Sierpinski, valor exato ≈ 1,585). Depois aplicada à mancha final de recuperados, para vários p |
| Para quê | Segunda parte dos resultados e o requisito do capítulo 1 de Schiff: medir se a mancha é "cheia" (perto de 2) ou "rendada" (menor que 2), principalmente perto do limiar |
| Sai | Dimensão medida no Sierpinski com o erro em relação ao valor exato, e a curva dimensão × p |
| Pronto quando | O erro no Sierpinski é pequeno e está registrado, e a curva se repete com outras sementes |
| Ainda não | Texto do artigo |

### Etapa 6: resultados consolidados

| | |
|---|---|
| O que é | No máximo 4 figuras finais, uma tabela de números e um script `reproduzir.py` que gera tudo do zero |
| Para quê | O artigo só usa o que sai daqui, e qualquer pessoa consegue refazer |
| Sai | `figuras/` finais e `resultados/numeros.md` |
| Pronto quando | Rodar `reproduzir.py` do zero dá as mesmas figuras e números |
| Ainda não | Texto do artigo |

Figuras previstas: (1) retratos da grade e curvas do autômato contra as equações; (2) tamanho final e limiar em função de p; (3) validação da contagem de caixas no Sierpinski; (4) dimensão da mancha em função de p. A 3 pode virar um painel da 4 se faltar espaço.

### Etapa 7: esqueleto do artigo

| | |
|---|---|
| O que é | Modelo da *Scientific Reports* no Overleaf, com cada seção em tópicos: o que ela diz, qual figura usa, onde termina e o que não antecipa. Orçamento de páginas por seção |
| Para quê | O Leandro redigir sabendo o que entra em cada parte e sem passar de 6 páginas |
| Sai | `artigo/` com o `.tex` em tópicos e o `.bib` conferido |
| Pronto quando | Cada seção tem seus tópicos e o orçamento fecha em 6 páginas ou menos |
| Ainda não | Redação: o texto é do Leandro |

### Etapa 8: redação e correção

| | |
|---|---|
| O que é | O Leandro redige seção por seção. A IA corrige pelas regras (seção 5), sem acrescentar conteúdo |
| Para quê | Texto com autoria dele, como diz a declaração de uso de IA |
| Sai | Seções do `.tex` revisadas, uma por vez |
| Pronto quando | Todas as seções passaram pela lista de revisão e o PDF tem de 2 a 6 páginas |

### Etapa 9: fechamento

| | |
|---|---|
| O que é | Declaração de uso de IA, `prompts/PROMPTS.md` completo, README (como rodar e o que tem em cada pasta), PDF final |
| Para quê | Entregar tudo o que a disciplina pede |
| Pronto quando | O link está na planilha do professor |

## 4. O artigo: tamanho e ordem

O modelo da *Scientific Reports* tem esta ordem: título (até 20 palavras), resumo (até 200 palavras, sem citações), Introdução, Resultados (pode ter subtítulos), Discussão (sem subtítulos), Métodos, Referências. A revista aceita até 4.500 palavras, mas a disciplina limita a **6 páginas**, então o orçamento é este:

| Seção | Páginas | Palavras (aprox.) | O que fecha | O que não antecipa |
|---|---|---|---|---|
| Título e resumo | 0,5 | até 200 | O trabalho inteiro em um parágrafo | |
| Introdução | 0,75 | 400 | O problema e a pergunta | Nenhum resultado |
| Resultados | 2,25 | 700 + 3 a 4 figuras | O que os números mostram, um bloco por figura | A interpretação |
| Discussão | 0,75 | 400 | O que os resultados querem dizer, limitações e próximo passo | |
| Métodos | 1 | 500 | Como repetir: regras do autômato, parâmetros, contagem de caixas, rodadas | |
| Referências, código e declaração de IA | 0,75 | | | |
| **Total** | **6** | **cerca de 2.200** | | |

## 5. Regras que valem em todas as etapas

**Linha de raciocínio (não adiantar as coisas)**

- Cada etapa faz só o seu escopo. Nada de texto do artigo antes da Etapa 7, nada de figura final antes da 6, nada de interpretar resultado antes de vê-lo.
- No artigo, cada seção fecha o próprio assunto e antecipa no máximo a seção seguinte. A Introdução não traz resultado; os Resultados relatam; a Discussão interpreta.

**Autoria**

- O texto do artigo é do Leandro. A IA entrega código, números, figuras e o esqueleto em tópicos, e depois só corrige o texto, sem complementar.

**Os 6 vícios do texto escrito com IA (lista de revisão)**

| # | Vício | O que fazer |
|---|---|---|
| 1 | Frases do mesmo tamanho | Ler em voz alta, alternar frases curtas e longas |
| 2 | Vocabulário de enfeite ("crucial", "robusto", "inovador", "desempenha um papel importante") | Trocar por um dado, um nome ou um exemplo |
| 3 | Certeza demais ("comprova", "certamente") | Ajustar a certeza ao tamanho da evidência ("os resultados sugerem") |
| 4 | Conectivos no piloto automático ("Além disso", "Vale ressaltar que", "Dessa forma") | Cortar e ver se a frase continua clara |
| 5 | Citações inventadas ou imprecisas | Abrir cada fonte e conferir autor, ano, página e a frase atribuída |
| 6 | Estrutura de molde (listas e subtítulos demais, parágrafos iguais) | Organizar pelo argumento, preferir parágrafos a listas |

**Estilo**

- Português do Brasil. Sem travessão: usar vírgula, dois-pontos ou frase nova.
- "Recife" e "Pernambuco" sem artigo ("em Recife", nunca "no Recife"). Nomes oficiais ficam como são.
- Número só entra se vier do código deste repositório ou de fonte aberta e conferida.

**Repositório**

- Commits em nome do Leandro, sem linhas `Co-Authored-By` ou `Claude-Session`: o Claude não aparece como colaborador.
- Todo pedido feito à IA neste trabalho vai para `prompts/PROMPTS.md`, copiado literalmente, com data e uma linha sobre o que foi feito.
