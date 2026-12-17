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
| Semente base | 2027 (rodada r: default_rng([2027, r])) |
| Limite de passos | 5000 |
| Contorno | fixo |
| Tamanhos de caixa | 1, 2, 4, 8, 16, 32, 64 |
| mancha | células com estado I ou R na grade final (grade != S), contorno fixo |
| rodadas_medidas | só surtos grandes: a mancha chega à borda da grade (critério da Etapa 4) |
| caixas | potências de 2 de 1 até L/4, grade L x L inteira, caixas a partir do canto (0, 0) |
| ajuste | mínimos quadrados de log N(eps) contra log(1/eps); D é a inclinação |
| D_sem_eps1 | mesmo ajuste sem a caixa de lado 1 (eps de 2 a L/4) |
| sementes | rodada r: numpy.random.default_rng([semente_base, r]), igual para todos os p_inf |

Limiar observado com este L (P(surto) = 1/2, interpolação linear): p_inf = 0.0747.

## Dimensão da mancha por p_inf (só surtos grandes)

| p_inf | surtos | P(surto) | fração atingida (média) | D média ± dp | D p05 a p95 | R² mín. | D sem eps=1, média ± dp |
|---|---|---|---|---|---|---|---|
| 0.065 | 0/100 | 0.000 | sem surtos | sem surtos | | | |
| 0.070 | 19/100 | 0.190 | 0.1713 | 1.6998 ± 0.0714 | 1.5937 a 1.7970 | 0.9948 | 1.6875 ± 0.0854 |
| 0.075 | 52/100 | 0.520 | 0.5526 | 1.8719 ± 0.0472 | 1.7810 a 1.9191 | 0.9975 | 1.8865 ± 0.0574 |
| 0.080 | 61/100 | 0.610 | 0.7900 | 1.9506 ± 0.0076 | 1.9348 a 1.9601 | 0.9997 | 1.9708 ± 0.0087 |
| 0.085 | 65/100 | 0.650 | 0.8655 | 1.9726 ± 0.0038 | 1.9687 a 1.9765 | 0.9998 | 1.9890 ± 0.0042 |
| 0.090 | 71/100 | 0.710 | 0.9011 | 1.9812 ± 0.0019 | 1.9771 a 1.9834 | 0.9999 | 1.9944 ± 0.0018 |
| 0.100 | 76/100 | 0.760 | 0.9421 | 1.9900 ± 0.0005 | 1.9893 a 1.9908 | 1.0000 | 1.9984 ± 0.0003 |
| 0.120 | 87/100 | 0.870 | 0.9748 | 1.9959 ± 0.0002 | 1.9954 a 1.9962 | 1.0000 | 1.9997 ± 0.0001 |
| 0.150 | 92/100 | 0.920 | 0.9910 | 1.9986 ± 0.0001 | 1.9984 a 1.9987 | 1.0000 | 2.0000 ± 0.0000 |
| 0.200 | 96/100 | 0.960 | 0.9979 | 1.9997 ± 0.0000 | 1.9996 a 1.9997 | 1.0000 | 2.0000 ± 0.0000 |
| 0.300 | 99/100 | 0.990 | 0.9998 | 2.0000 ± 0.0000 | 2.0000 a 2.0000 | 1.0000 | 2.0000 ± 0.0000 |
| 0.500 | 100/100 | 1.000 | 1.0000 | 2.0000 ± 0.0000 | 2.0000 a 2.0000 | 1.0000 | 2.0000 ± 0.0000 |

Rodadas que pararam no limite de passos: 0.
