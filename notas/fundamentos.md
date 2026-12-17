# Fundamentos (Etapa 1)

Notas de leitura com só o que o trabalho usa. Cada definição e fórmula tem fonte e página. A coluna "Situação" diz como a página foi obtida:

- **conferida (amostra)**: vista na amostra oficial do livro (capítulo de amostra da editora);
- **conferida (site dos autores)**: vista no site do livro mantido pelos autores;
- **pelo sumário**: a seção e a página inicial vêm do sumário do livro, mas o trecho em si não foi lido;
- **a conferir**: sem acesso ao trecho; o Leandro confere no PDF e anota a página.

Nenhuma página foi inventada. Onde está "a conferir", o número da página fica em branco até a conferência.

Fontes:

- Schiff, J. L. (2008). *Cellular Automata: A Discrete View of the World*. Hoboken, NJ: John Wiley & Sons. ISBN 978-0-470-16879-0.
- Keeling, M. J.; Rohani, P. (2008). *Modeling Infectious Diseases in Humans and Animals*. Princeton, NJ: Princeton University Press. ISBN 978-0-691-11617-4.

## 1. Autômato celular (Schiff)

### 1.1 Onde está no livro

O capítulo 1 de Schiff ("Preliminaries") não traz a definição formal de autômato celular. Pelo sumário, ele tem: 1.1 Self-Replicating Machines (p. 1), 1.2 Grand Turing Machines (p. 4), 1.3 Register Machines (p. 9), 1.4 Logic Gates (p. 11), 1.5 Dimension (p. 12), 1.5.1 Kolmogorov Dimension (p. 18), 1.6 Information and Entropy (p. 20) e 1.7 Randomness (p. 23). As primeiras ~24 páginas que o trabalho usa são, na prática, a seção 1.5.

A definição formal aparece na seção 3.1, "The Cellular Automaton" (p. 39, pelo sumário). Na seção 1.1, o autor só descreve o autômato de von Neumann (grade bidimensional, 29 estados por célula, vizinhança de 5 células) e diz que estados e dimensão serão tratados depois.

### 1.2 Definição usada no trabalho

Um autômato celular tem quatro partes:

| Parte | O que é | No nosso modelo (Etapa 3) |
|---|---|---|
| Grade | Conjunto regular de células, aqui uma grade quadrada L × L | Grade L × L |
| Estados | Conjunto finito de valores que cada célula pode ter | {S, I, R} |
| Vizinhança | Conjunto de células cujo estado entra na atualização de uma célula | Moore (8 vizinhos) |
| Regra de transição | Função local que dá o novo estado de cada célula a partir do estado dela e dos vizinhos; todas as células se atualizam juntas, a cada passo de tempo | Infecção com probabilidade 1 − (1 − p)^k; recuperação com probabilidade p_rec a cada passo |

Em notação: se $s_t(x)$ é o estado da célula $x$ no passo $t$ e $N(x)$ é sua vizinhança, a regra é
$$s_{t+1}(x) = \varphi\big(s_t(x),\ \{s_t(y) : y \in N(x)\}\big).$$

A recuperação no autômato é sorteada a cada passo com probabilidade p_rec. Então o número de passos que uma célula fica infectada segue uma distribuição geométrica, P(D = d) = (1 − p_rec)^(d − 1) p_rec para d = 1, 2, ..., com média 1/p_rec passos. É o paralelo de γ no SIR de equações (seção 3.3): lá a recuperação acontece à taxa γ e o período infeccioso médio é 1/γ. Por isso a comparação da Etapa 4 usa γ = p_rec, com um passo do autômato como unidade de tempo.

A regra do nosso autômato é probabilística (usa sorteio), o que é uma variante do autômato determinístico da definição clássica. A fonte dessa variante no livro fica a conferir.

| Item | Fonte | Página | Situação |
|---|---|---|---|
| Autômato de von Neumann: grade 2D, 29 estados, vizinhança de 5 células | Schiff, seção 1.1 | entre p. 1 e p. 4 (seção 1.1) | conferida (amostra); página exata a conferir |
| Definição formal (grade, estados, vizinhança, regra, atualização simultânea) | Schiff, seção 3.1 | p. 39 em diante | pelo sumário; trecho a conferir |
| Vizinhança de Moore (8 vizinhos) e de von Neumann (4 vizinhos) em grade 2D | Schiff, fora do cap. 1 | | a conferir (localizar no livro) |
| Autômato probabilístico (regra com sorteio) | Schiff | | a conferir (localizar no livro) |

## 2. Dimensão de similaridade e contagem de caixas (Schiff, seção 1.5)

### 2.1 Dimensão de similaridade

Uma figura autossimilar é formada por N cópias de si mesma, cada uma reduzida pelo fator r (0 < r < 1). A dimensão de similaridade D é o número que satisfaz
$$N\, r^{D} = 1 \quad\Longleftrightarrow\quad D = \frac{\log N}{\log(1/r)}.$$

Conferência com figuras comuns (D sai igual à dimensão de sempre):

| Figura | N | r | D |
|---|---|---|---|
| Segmento | 2 | 1/2 | 1 |
| Quadrado cheio | 4 | 1/2 | 2 |

### 2.2 Triângulo de Sierpinski

O triângulo de Sierpinski é formado por 3 cópias de si mesmo, cada uma com metade do lado. Então N = 3 e r = 1/2:
$$D = \frac{\log 3}{\log 2} \approx 1{,}585 \quad (1{,}5849625\ldots).$$

Esse é o valor de referência da Etapa 5. A Regra 90 (autômato elementar) começando de uma única célula ativa desenha o triângulo de Pascal módulo 2, que é um triângulo de Sierpinski. Por isso ela serve para validar a contagem de caixas antes de aplicá-la à epidemia.

### 2.3 Dimensão por contagem de caixas (Kolmogorov)

Para uma figura que não é autossimilar exata, como a mancha da epidemia, usa-se a contagem de caixas. Cobre-se a figura com uma grade de caixas de lado ε e conta-se N(ε), o número de caixas que tocam a figura. A dimensão é
$$D_K = \lim_{\varepsilon \to 0} \frac{\log N(\varepsilon)}{\log(1/\varepsilon)}.$$

Na prática, numa grade finita, não dá para fazer ε → 0. Mede-se N(ε) para vários tamanhos de caixa e D é a inclinação da reta de log N(ε) contra log(1/ε). Para figuras autossimilares, D_K coincide com a dimensão de similaridade.

### 2.4 Aplicação à mancha da epidemia

A "mancha" é o conjunto de células que foram infectadas em algum momento (as recuperadas ao fim da epidemia). Na grade 2D, a dimensão da mancha fica entre 1 e 2: perto de 2 quer dizer mancha cheia, abaixo de 2 quer dizer mancha com buracos e bordas recortadas. O valor medido só será interpretado na Etapa 5.

Cuidados que vêm da própria definição: os tamanhos de caixa vão de poucas células até uma fração do lado L (a grade é finita); a mancha precisa ser grande o bastante para a reta ter vários pontos.

### 2.5 Fontes desta seção

| Item | Fonte | Página | Situação |
|---|---|---|---|
| Seção "Dimension" | Schiff, seção 1.5 | p. 12 a p. 20 | pelo sumário |
| Definição de dimensão de similaridade, D = log N / log(1/r) | Schiff, seção 1.5 | | a conferir (dentro de pp. 12 a 18) |
| Triângulo de Sierpinski, D = log 3 / log 2 ≈ 1,585 | Schiff, seção 1.5 | | a conferir (dentro de pp. 12 a 18) |
| Dimensão de Kolmogorov (contagem de caixas), D_K = lim log N(ε) / log(1/ε) | Schiff, seção 1.5.1 | p. 18 em diante | pelo sumário; fórmula a conferir |
| Regra 90 e triângulo de Pascal módulo 2 | Schiff, cap. 3 (3.5 Some Elementary Cellular Automata, p. 49, ou 3.6 Additivity, p. 59) | | a conferir |
| Valor 1,5849625 | Cálculo direto de log 3 / log 2 | | conferido (conta) |

## 3. Modelo SIR clássico (Keeling e Rohani)

### 3.1 Onde está no livro

O capítulo 1 ("Introduction") vai da p. 1 à p. 14 e não tem equações. Ele define R0 em palavras (p. 5) e diz que o SIR vem do SEIR quando se junta a fase latente (p. 4). As equações estão no capítulo 2. O site do livro coloca o Programa 2.1, "Simple SIR (without births and deaths)", na p. 19, então o SIR sem nascimentos e mortes é apresentado por volta dessa página.

### 3.2 Equações

S, I e R são as proporções da população suscetível, infectada (e infecciosa) e recuperada, com S + I + R = 1. Sem nascimentos nem mortes:
$$\frac{dS}{dt} = -\beta S I, \qquad \frac{dI}{dt} = \beta S I - \gamma I, \qquad \frac{dR}{dt} = \gamma I.$$

Somando as três, d(S + I + R)/dt = 0: a população total se conserva. É o critério de pronto da Etapa 2.

### 3.3 Parâmetros

| Parâmetro | Significado |
|---|---|
| β | Taxa de transmissão: junta a taxa de encontros entre suscetíveis e infectados e a chance de um encontro transmitir |
| γ | Taxa de recuperação (ou remoção) |
| 1/γ | Duração média do período infeccioso |
| S(0), I(0) | Proporções iniciais de suscetíveis e infectados, com S(0) + I(0) ≤ 1 |

### 3.4 Número básico de reprodução e limiar

R0 é o número médio de casos novos que um infectado típico gera numa população toda suscetível. No SIR sem nascimentos, cada infectado transmite à taxa β durante, em média, 1/γ unidades de tempo:
$$R_0 = \frac{\beta}{\gamma}.$$

Limiar: pela segunda equação, dI/dt > 0 só se βS − γ > 0, ou seja, S > γ/β = 1/R0. A epidemia cresce no início só se
$$R_0\, S(0) > 1.$$
Com quase todos suscetíveis (S(0) ≈ 1), a condição vira R0 > 1.

### 3.5 Tamanho final

Dividindo dS/dt por dR/dt: dS/dR = −(β/γ) S = −R0 S. Integrando de t = 0 a t → ∞, com R(0) = 0:
$$S(\infty) = S(0)\, e^{-R_0 R(\infty)}.$$
No fim não há infectados (I(∞) = 0), então S(∞) = 1 − R(∞), e o tamanho final R(∞) é a raiz de
$$1 - R(\infty) - S(0)\, e^{-R_0 R(\infty)} = 0.$$

Essa equação não tem solução em forma fechada simples e é resolvida numericamente (na Etapa 2). Para R0 > 1 e S(0) ≈ 1, ela tem uma raiz positiva e a epidemia nunca atinge todo mundo: sempre sobram suscetíveis.

### 3.6 Pico (usado na Etapa 4)

Dividindo dI/dt por dS/dt: dI/dS = −1 + 1/(R0 S). Integrando, I + S − (1/R0) ln S é constante. O pico acontece quando S = 1/R0, e vale
$$I_{\max} = I(0) + S(0) - \frac{1}{R_0}\Big(1 + \ln\big(R_0 S(0)\big)\Big).$$

### 3.7 Fontes desta seção

| Item | Fonte | Página | Situação |
|---|---|---|---|
| R0 em palavras: casos secundários de um caso típico numa população toda suscetível | Keeling e Rohani, cap. 1 | p. 5 | conferida (amostra) |
| SIR como simplificação do SEIR | Keeling e Rohani, cap. 1 | p. 4 | conferida (amostra) |
| Escala de tempo dada pelo período infeccioso | Keeling e Rohani, cap. 1 | p. 5 | conferida (amostra) |
| Equações do SIR sem nascimentos e mortes (proporções S, I, R) | Keeling e Rohani, cap. 2 | perto da p. 19 (Programa 2.1) | conferida (site dos autores); equações e página exata a conferir no PDF |
| β = taxa de transmissão; γ = taxa de recuperação; 1/γ = período infeccioso médio; S(0) + I(0) ≤ 1 | Keeling e Rohani, site do livro, Programa 2.1 | | conferida (site dos autores); página do livro a conferir |
| R0 = β/γ | Keeling e Rohani, cap. 2 | | a conferir |
| Limiar S(0) > γ/β (R0 S(0) > 1) | Keeling e Rohani, cap. 2 | | a conferir |
| Tamanho final S(∞) = S(0) e^(−R0 R(∞)) | Keeling e Rohani, cap. 2 | | a conferir; a dedução acima pode ser refeita à mão |
| Pico I_max | Keeling e Rohani, cap. 2 | | a conferir; se não estiver no livro, fica como dedução própria |

## 4. Lista do que falta conferir no PDF

| # | O que conferir | Onde procurar |
|---|---|---|
| 1 | Página exata da descrição do autômato de von Neumann | Schiff, seção 1.1, pp. 1 a 4 |
| 2 | Definição formal de autômato celular | Schiff, seção 3.1, a partir da p. 39 |
| 3 | Vizinhanças de Moore e de von Neumann | Schiff, capítulo sobre autômatos 2D |
| 4 | Autômato probabilístico | Schiff (localizar) |
| 5 | Fórmula da dimensão de similaridade e forma em que o autor a escreve | Schiff, seção 1.5, pp. 12 a 18 |
| 6 | Exemplo do Sierpinski com log 3 / log 2 | Schiff, seção 1.5, pp. 12 a 18 |
| 7 | Fórmula da dimensão de Kolmogorov (contagem de caixas) | Schiff, seção 1.5.1, pp. 18 a 20 |
| 8 | Regra 90 e triângulo de Pascal módulo 2 | Schiff, seções 3.5 (p. 49) ou 3.6 (p. 59) |
| 9 | Equações do SIR, numeração e página | Keeling e Rohani, cap. 2, perto da p. 19 |
| 10 | R0 = β/γ e limiar | Keeling e Rohani, cap. 2 |
| 11 | Relação do tamanho final | Keeling e Rohani, cap. 2 |
| 12 | Fórmula do pico | Keeling e Rohani, cap. 2 (pode não estar) |

## 5. Entradas para o `.bib`

Dados conferidos na página de direitos autorais da amostra de Schiff e na página do livro na Princeton University Press. O `.bib` em si só é montado na Etapa 7.

```bibtex
@book{schiff2008,
  author    = {Schiff, Joel L.},
  title     = {Cellular Automata: A Discrete View of the World},
  publisher = {John Wiley \& Sons},
  address   = {Hoboken, NJ},
  year      = {2008},
  isbn      = {978-0-470-16879-0}
}

@book{keeling2008,
  author    = {Keeling, Matt J. and Rohani, Pejman},
  title     = {Modeling Infectious Diseases in Humans and Animals},
  publisher = {Princeton University Press},
  address   = {Princeton, NJ},
  year      = {2008},
  isbn      = {978-0-691-11617-4}
}
```

Fontes on-line usadas para conferir:

- Amostra de Schiff (sumário, prefácio e pp. 1 a 10): https://content.e-bookshelf.de/media/reading/L-588679-ffe3a41063.pdf
- Capítulo 1 de Keeling e Rohani (Princeton University Press): https://assets.press.princeton.edu/chapters/s8459.pdf
- Site do livro de Keeling e Rohani, capítulo 2: https://warwick.ac.uk/fac/cross_fac/zeeman_institute/staffv2/keeling/mid/chapter2
- Programa 2.1 (SIR simples): https://warwick.ac.uk/fac/cross_fac/zeeman_institute/staffv2/keeling/mid/chapter2/program_2_1
