"""Dimensão por contagem de caixas (Etapa 5).

Schiff, cap. 1, seção 1.5.1 (notas/fundamentos.md, seção 2.3). Cobre-se a
figura com uma grade de caixas quadradas de lado ε (em células) e conta-se
N(ε), o número de caixas que têm pelo menos uma célula da figura. A dimensão
D_K é a inclinação da reta de log N(ε) contra log(1/ε), ajustada por mínimos
quadrados nos ε escolhidos.

Convenções deste módulo:

- A figura é uma matriz 2D; célula diferente de zero (ou True) é figura.
- As caixas começam no canto (0, 0) da matriz. Se o lado da matriz não é
  múltiplo de ε, a última linha ou coluna de caixas fica parcial (a matriz é
  completada com zeros) e ainda conta se tocar a figura.
- Tamanhos de caixa padrão: potências de 2, de 1 até o maior valor que não
  passa de lado / 4, em que lado é o menor lado da matriz. Com isso a maior
  caixa ainda cabe 4 vezes em cada direção e a reta tem vários pontos. Com
  potências de 2 e uma matriz de lado 2^k, as caixas de um tamanho são
  exatamente a união de 4 caixas do tamanho anterior, sem caixas parciais.
- O logaritmo é natural; a inclinação não depende da base.

Validação (testes/test_dimensao.py e src/etapa5_dimensao.py): segmento
(D = 1), quadrado cheio (D = 2) e triângulo de Sierpinski
(D = log 3 / log 2 ~ 1,585).

Triângulo de Sierpinski: gerado pela Regra 90 a partir de uma única célula,
como em notas/fundamentos.md (seção 2.2). A Regra 90 desenha o triângulo de
Pascal módulo 2, mas inclinado: na linha t só as posições com a mesma
paridade de t podem estar ativas, e o desenho tem buracos de uma célula em
xadrez. Para a contagem de caixas isso é um defeito da forma de desenhar,
não da figura. Então `sierpinski` roda a Regra 90 e reposiciona cada linha
t (coluna j = (x + t) / 2, em que x é a posição em relação à célula
inicial), o que dá o triângulo de Pascal módulo 2 com ângulo reto: célula
(i, j) ativa se e só se C(i, j) é ímpar, ou seja, se i & j == j (teorema de
Lucas). Numa matriz de lado 2^k ele tem exatamente N(2^m) = 3^(k - m),
então a contagem com potências de 2 dá log 3 / log 2 sem erro de
discretização. A figura da Regra 90 sem reposicionar também fica disponível
(`regra_90`), para comparar.
"""

from dataclasses import dataclass

import numpy as np


@dataclass
class ResultadoCaixas:
    """Resultado de uma contagem de caixas.

    eps: tamanhos de caixa usados (em células), em ordem crescente.
    N: número de caixas que tocam a figura, para cada eps.
    D: dimensão estimada, inclinação de log N contra log(1/eps).
    intercepto: termo constante do ajuste (log N = D log(1/eps) + intercepto).
    R2: coeficiente de determinação do ajuste linear.
    celulas: número de células da figura.
    """

    eps: np.ndarray
    N: np.ndarray
    D: float
    intercepto: float
    R2: float
    celulas: int

    @property
    def pontos(self):
        """Lista de pares (eps, N(eps))."""
        return [(int(e), int(n)) for e, n in zip(self.eps, self.N)]

    @property
    def log_inv_eps(self):
        return np.log(1.0 / self.eps)

    @property
    def log_N(self):
        return np.log(self.N)


def _como_binaria(figura):
    figura = np.asarray(figura)
    if figura.ndim != 2:
        raise ValueError("a figura precisa ser uma matriz 2D")
    if figura.size == 0:
        raise ValueError("a figura não pode ser vazia")
    return figura != 0


def tamanhos_padrao(forma, fracao_max=4):
    """Potências de 2 de 1 até o maior valor <= menor lado / fracao_max."""
    lado = min(forma)
    eps_max = lado / fracao_max
    if eps_max < 1:
        raise ValueError("a matriz é pequena demais para a contagem de caixas")
    tamanhos = [1]
    while tamanhos[-1] * 2 <= eps_max:
        tamanhos.append(tamanhos[-1] * 2)
    return np.array(tamanhos, dtype=np.int64)


def contar_caixas(figura, eps):
    """N(eps): caixas de lado eps, a partir de (0, 0), que tocam a figura."""
    b = _como_binaria(figura)
    eps = int(eps)
    if eps < 1:
        raise ValueError("eps precisa ser >= 1")
    n_lin = -(-b.shape[0] // eps)
    n_col = -(-b.shape[1] // eps)
    completa = np.zeros((n_lin * eps, n_col * eps), dtype=bool)
    completa[:b.shape[0], :b.shape[1]] = b
    caixas = completa.reshape(n_lin, eps, n_col, eps).any(axis=(1, 3))
    return int(caixas.sum())


def ajuste_log_log(eps, N):
    """Reta log N = D log(1/eps) + c por mínimos quadrados. Devolve (D, c, R2)."""
    x = np.log(1.0 / np.asarray(eps, dtype=float))
    y = np.log(np.asarray(N, dtype=float))
    if x.size < 2:
        raise ValueError("o ajuste precisa de pelo menos 2 tamanhos de caixa")
    D, c = np.polyfit(x, y, 1)
    resid = y - (D * x + c)
    ss_tot = float(((y - y.mean()) ** 2).sum())
    R2 = 1.0 - float((resid ** 2).sum()) / ss_tot if ss_tot > 0 else float("nan")
    return float(D), float(c), R2


def dimensao_caixas(figura, eps=None, fracao_max=4):
    """Conta caixas em vários eps e estima D_K. Devolve um ResultadoCaixas.

    figura: matriz 2D binária (diferente de zero = figura).
    eps: tamanhos de caixa; sem eles, tamanhos_padrao(figura.shape,
        fracao_max).
    """
    b = _como_binaria(figura)
    if not b.any():
        raise ValueError("a figura não tem nenhuma célula")
    eps = tamanhos_padrao(b.shape, fracao_max) if eps is None else np.asarray(eps)
    eps = np.array(sorted(set(int(e) for e in eps)), dtype=np.int64)
    if eps.size < 2:
        raise ValueError("são precisos pelo menos 2 tamanhos de caixa")
    N = np.array([contar_caixas(b, e) for e in eps], dtype=np.int64)
    D, c, R2 = ajuste_log_log(eps, N)
    return ResultadoCaixas(eps=eps, N=N, D=D, intercepto=c, R2=R2,
                           celulas=int(b.sum()))


# ---------------------------------------------------------------------------
# Figuras de dimensão conhecida


D_SIERPINSKI = float(np.log(3) / np.log(2))


def regra_90(passos):
    """Regra 90 a partir de uma célula: matriz passos x (2 passos - 1).

    Linha t é o estado no passo t. A célula inicial está na coluna
    passos - 1. Cada célula nova é o XOR (soma módulo 2) das duas vizinhas do
    passo anterior; fora da faixa as células valem 0, e a faixa é larga o
    bastante para o desenho nunca chegar à borda.
    """
    if passos < 1:
        raise ValueError("passos precisa ser >= 1")
    largura = 2 * passos - 1
    m = np.zeros((passos, largura), dtype=np.uint8)
    m[0, passos - 1] = 1
    for t in range(1, passos):
        ant = m[t - 1]
        m[t, 1:-1] = ant[:-2] ^ ant[2:]
        m[t, 0] = ant[1]
        m[t, -1] = ant[-2]
    return m


def sierpinski(k):
    """Triângulo de Sierpinski de lado 2^k, pela Regra 90 reposicionada.

    Roda a Regra 90 por 2^k passos e leva a célula da linha t, posição x em
    relação à inicial, para a coluna j = (x + t) / 2 da linha t. O resultado
    é o triângulo de Pascal módulo 2 com ângulo reto (ver o docstring do
    módulo). Matriz 2^k x 2^k de uint8.
    """
    if k < 0:
        raise ValueError("k precisa ser >= 0")
    n = 2 ** k
    r90 = regra_90(n)
    tri = np.zeros((n, n), dtype=np.uint8)
    centro = n - 1
    for t in range(n):
        j = np.arange(t + 1)
        x = 2 * j - t
        tri[t, j] = r90[t, centro + x]
    return tri


def sierpinski_lucas(k):
    """O mesmo triângulo por fórmula: (i, j) ativa se i & j == j."""
    n = 2 ** k
    i, j = np.indices((n, n))
    return ((i & j) == j).astype(np.uint8)


def segmento(L, orientacao="horizontal"):
    """Matriz L x L com um segmento de lado a lado (D = 1).

    orientacao: "horizontal" (linha do meio) ou "diagonal" (diagonal
    principal).
    """
    m = np.zeros((L, L), dtype=np.uint8)
    if orientacao == "horizontal":
        m[L // 2, :] = 1
    elif orientacao == "diagonal":
        np.fill_diagonal(m, 1)
    else:
        raise ValueError("orientacao precisa ser 'horizontal' ou 'diagonal'")
    return m


def quadrado(L):
    """Matriz L x L toda preenchida (D = 2)."""
    return np.ones((L, L), dtype=np.uint8)
