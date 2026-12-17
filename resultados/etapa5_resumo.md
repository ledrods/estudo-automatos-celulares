# Etapa 5: dimensão por contagem de caixas (gerado por src/dimensao_mancha.py)

Arquivo gerado automaticamente.

## Validação em figuras de dimensão conhecida

| Caso | Construção | Lado | D exato | D medido | Erro | R² | eps |
|---|---|---|---|---|---|---|---|
| sierpinski | Regra 90 por 512 passos, reposicionada (Pascal mod 2) | 512x512 | 1.584963 | 1.584963 | +2.22e-16 | 1.000000 | 1 a 128 |
| regra_90_crua | Regra 90 por 512 passos, sem reposicionar, eps desde 1 | 512x1023 | 1.584963 | 1.501629 | -8.33e-02 | 0.993878 | 1 a 128 |
| regra_90_crua_sem_eps1 | Regra 90 por 512 passos, sem reposicionar, eps desde 2 | 512x1023 | 1.584963 | 1.584963 | -1.33e-15 | 1.000000 | 2 a 128 |
| segmento_horizontal | linha do meio de uma matriz 256 x 256 | 256x256 | 1.000000 | 1.000000 | +4.44e-16 | 1.000000 | 1 a 64 |
| segmento_diagonal | diagonal de uma matriz 256 x 256 | 256x256 | 1.000000 | 1.000000 | +4.44e-16 | 1.000000 | 1 a 64 |
| quadrado | matriz 256 x 256 cheia | 256x256 | 2.000000 | 2.000000 | +8.88e-16 | 1.000000 | 1 a 64 |
| segmento_horizontal_L101 | linha do meio de uma matriz 101 x 101 (caixas parciais) | 101x101 | 1.000000 | 0.967370 | -3.26e-02 | 0.999671 | 1 a 16 |
| quadrado_L101 | matriz 101 x 101 cheia (caixas parciais) | 101x101 | 2.000000 | 1.934740 | -6.53e-02 | 0.999671 | 1 a 16 |

Pontos (eps, N(eps)) de cada caso: etapa5_parametros.json, chave validacao.

## Mancha da epidemia: parâmetros e critérios

| Parâmetro | Valor |
|---|---|
| L (lado da grade) | 256 (N = 65536) |
| p_rec | 0.2 |
| Infectadas iniciais | 1 em [[128, 128]] |
| Repetições por p_inf | 100 |
| Semente base | 2026 (rodada r: default_rng([2026, r])) |
| Limite de passos | 5000 |
| Contorno | fixo |
| Tamanhos de caixa | 1, 2, 4, 8, 16, 32, 64 |
| mancha | células com estado I ou R na grade final (grade != S), contorno fixo |
| rodadas_medidas | só surtos grandes: a mancha chega à borda da grade (critério da Etapa 4) |
| caixas | potências de 2 de 1 até L/4, grade L x L inteira, caixas a partir do canto (0, 0) |
| ajuste | mínimos quadrados de log N(eps) contra log(1/eps); D é a inclinação |
| D_sem_eps1 | mesmo ajuste sem a caixa de lado 1 (eps de 2 a L/4) |
| sementes | rodada r: numpy.random.default_rng([semente_base, r]), igual para todos os p_inf |

Limiar observado com este L (P(surto) = 1/2, interpolação linear): p_inf = 0.0746.

## Dimensão da mancha por p_inf (só surtos grandes)

| p_inf | surtos | P(surto) | fração atingida (média) | D média ± dp | D p05 a p95 | R² mín. | D sem eps=1, média ± dp |
|---|---|---|---|---|---|---|---|
| 0.065 | 0/100 | 0.000 | sem surtos | sem surtos | | | |
| 0.070 | 17/100 | 0.170 | 0.1797 | 1.7019 ± 0.0469 | 1.6339 a 1.7767 | 0.9940 | 1.6897 ± 0.0569 |
| 0.075 | 53/100 | 0.530 | 0.5301 | 1.8669 ± 0.0420 | 1.7960 a 1.9094 | 0.9984 | 1.8802 ± 0.0510 |
| 0.080 | 69/100 | 0.690 | 0.7932 | 1.9516 ± 0.0080 | 1.9371 a 1.9596 | 0.9997 | 1.9719 ± 0.0091 |
| 0.085 | 72/100 | 0.720 | 0.8649 | 1.9724 ± 0.0026 | 1.9675 a 1.9756 | 0.9998 | 1.9890 ± 0.0026 |
| 0.090 | 73/100 | 0.730 | 0.9040 | 1.9820 ± 0.0013 | 1.9799 a 1.9840 | 0.9999 | 1.9950 ± 0.0011 |
| 0.100 | 78/100 | 0.780 | 0.9416 | 1.9899 ± 0.0008 | 1.9883 a 1.9909 | 1.0000 | 1.9983 ± 0.0007 |
| 0.120 | 85/100 | 0.850 | 0.9748 | 1.9959 ± 0.0002 | 1.9955 a 1.9962 | 1.0000 | 1.9997 ± 0.0001 |
| 0.150 | 90/100 | 0.900 | 0.9911 | 1.9986 ± 0.0001 | 1.9984 a 1.9987 | 1.0000 | 2.0000 ± 0.0000 |
| 0.200 | 96/100 | 0.960 | 0.9979 | 1.9997 ± 0.0000 | 1.9996 a 1.9997 | 1.0000 | 2.0000 ± 0.0000 |
| 0.300 | 99/100 | 0.990 | 0.9998 | 2.0000 ± 0.0000 | 2.0000 a 2.0000 | 1.0000 | 2.0000 ± 0.0000 |
| 0.500 | 100/100 | 1.000 | 1.0000 | 2.0000 ± 0.0000 | 2.0000 a 2.0000 | 1.0000 | 2.0000 ± 0.0000 |

Rodadas que pararam no limite de passos: 0.
