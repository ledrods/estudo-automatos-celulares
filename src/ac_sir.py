"""Autômato celular SIR em grade 2D (Etapa 3).

Modelo central do trabalho. Cada célula de uma grade L x L está em um de três
estados: suscetível (S), infectada (I) ou recuperada (R). A vizinhança é a de
Moore (as 8 células ao redor). A cada passo todas as células se atualizam
juntas (atualização síncrona), olhando só para a grade do passo anterior:

- uma suscetível com k vizinhos infectados vira infectada com probabilidade
  1 - (1 - p_inf)^k. É o mesmo que cada vizinho infectado tentar o contágio
  de forma independente, com probabilidade p_inf, e bastar um sucesso;
- uma infectada vira recuperada com probabilidade p_rec;
- uma recuperada fica recuperada para sempre.

As duas regras usam a grade do passo t, então uma célula que se infecta no
passo t + 1 só pode se recuperar a partir do passo t + 2: toda infecção dura
pelo menos um passo. Com p_rec = 1 ela dura exatamente um passo.

Contorno: o padrão é o fixo. As células de fora da grade não existem para o
contágio (contam como nunca infectadas), então uma célula de borda tem 5
vizinhos e uma de canto tem 3. A escolha é por causa da Etapa 5: a mancha
final de recuperados é medida por contagem de caixas, e com contorno periódico
uma mancha que chega à borda reaparece do outro lado e vira uma figura
cortada e colada, que não existe no plano. Com o contorno fixo ela só é
truncada na borda, e o efeito some quando a grade é grande em relação à
mancha. O contorno periódico (todas as células com 8 vizinhos, sem borda)
fica disponível para medir, na Etapa 4, quanto a borda pesa nas curvas.

Sorteio: um numpy.random.Generator por simulação. A cada passo é sorteado um
número uniforme em [0, 1) para cada célula, sempre na mesma ordem, mesmo
quando nada pode mudar. Assim a mesma semente dá exatamente o mesmo resultado.
"""

from dataclasses import dataclass, field

import numpy as np

SUSCETIVEL = 0
INFECTADO = 1
RECUPERADO = 2

CONTORNOS = ("fixo", "periodico")

# deslocamentos (linha, coluna) dos 8 vizinhos de Moore
VIZINHANCA_MOORE = tuple(
    (dl, dc) for dl in (-1, 0, 1) for dc in (-1, 0, 1) if (dl, dc) != (0, 0)
)


@dataclass
class ResultadoAC:
    """Resultado de uma simulação do autômato.

    t: passos simulados, de 0 a passos_executados.
    S, I, R: número de células em cada estado em cada passo (inteiros).
    N: total de células (L * L).
    grade_final: grade no último passo, só quando guardar_grade_final=True.
    retratos: grades nos passos pedidos em passos_retrato ({passo: grade}).
        Só entram os passos que foram de fato simulados.
    """

    t: np.ndarray
    S: np.ndarray
    I: np.ndarray
    R: np.ndarray
    N: int
    grade_final: np.ndarray | None = None
    retratos: dict[int, np.ndarray] = field(default_factory=dict)

    @property
    def passos_executados(self) -> int:
        return int(self.t[-1])

    @property
    def s(self) -> np.ndarray:
        """Proporção de suscetíveis, S / N (escala do SIR de equações)."""
        return self.S / self.N

    @property
    def i(self) -> np.ndarray:
        """Proporção de infectados, I / N."""
        return self.I / self.N

    @property
    def r(self) -> np.ndarray:
        """Proporção de recuperados, R / N."""
        return self.R / self.N


def _validar_prob(nome, p):
    if not 0.0 <= p <= 1.0:
        raise ValueError(f"{nome} precisa estar em [0, 1]")


def _validar_contorno(contorno, L):
    if contorno not in CONTORNOS:
        raise ValueError(f"contorno precisa ser um de {CONTORNOS}")
    if contorno == "periodico" and L < 3:
        # com L < 3 uma célula seria vizinha dela mesma ou do mesmo vizinho
        # duas vezes
        raise ValueError("contorno periódico precisa de L >= 3")


def _validar_grade(grade):
    grade = np.asarray(grade)
    if grade.ndim != 2 or grade.shape[0] != grade.shape[1]:
        raise ValueError("a grade precisa ser quadrada (L x L)")
    if not np.isin(grade, (SUSCETIVEL, INFECTADO, RECUPERADO)).all():
        raise ValueError("a grade só pode ter os estados 0 (S), 1 (I) e 2 (R)")
    return grade.astype(np.int8, copy=True)


def _gerador(semente):
    if isinstance(semente, np.random.Generator):
        return semente
    if isinstance(semente, (int, np.integer)) and not isinstance(semente, bool):
        return np.random.default_rng(int(semente))
    raise TypeError(
        "semente precisa ser um int ou um numpy.random.Generator "
        "(None não é aceito, para o resultado ser reprodutível)"
    )


def grade_inicial(L, infectados=None):
    """Grade L x L toda suscetível, com infectados nas posições dadas.

    infectados: lista de pares (linha, coluna). Sem ela, uma única infectada
    no centro, na posição (L // 2, L // 2). Com L par não há centro exato e
    essa posição fica meia célula abaixo e à direita dele.
    """
    if L < 1:
        raise ValueError("L precisa ser >= 1")
    grade = np.full((L, L), SUSCETIVEL, dtype=np.int8)
    if infectados is None:
        infectados = [(L // 2, L // 2)]
    for lin, col in infectados:
        grade[lin, col] = INFECTADO
    return grade


def contar_vizinhos_infectados(grade, contorno="fixo"):
    """Número de vizinhos de Moore infectados de cada célula (0 a 8)."""
    grade = np.asarray(grade)
    _validar_contorno(contorno, grade.shape[0])
    infectada = (grade == INFECTADO).astype(np.int8)
    if contorno == "periodico":
        k = np.zeros_like(infectada)
        for dl, dc in VIZINHANCA_MOORE:
            k += np.roll(infectada, shift=(dl, dc), axis=(0, 1))
        return k
    # fixo: moldura de zeros em volta (fora da grade ninguém está infectado)
    L_lin, L_col = infectada.shape
    moldura = np.pad(infectada, 1)
    k = np.zeros_like(infectada)
    for dl, dc in VIZINHANCA_MOORE:
        k += moldura[1 + dl:1 + dl + L_lin, 1 + dc:1 + dc + L_col]
    return k


def prob_infeccao(k, p_inf):
    """Probabilidade de uma suscetível com k vizinhos infectados se infectar.

    1 - (1 - p_inf)^k. Com k = 0 dá 0 para qualquer p_inf, inclusive p_inf = 1.
    """
    _validar_prob("p_inf", p_inf)
    return 1.0 - (1.0 - p_inf) ** np.asarray(k, dtype=float)


def passo(grade, p_inf, p_rec, rng, contorno="fixo"):
    """Um passo síncrono do autômato. Devolve uma grade nova.

    Ordem dentro do passo: (1) conta os vizinhos infectados na grade atual;
    (2) sorteia um uniforme u em [0, 1) por célula; (3) aplica as duas regras
    sobre a grade atual: S vira I se u < 1 - (1 - p_inf)^k, e I vira R se
    u < p_rec. Como cada célula está em um só estado, o mesmo u serve para a
    regra dela sem misturar as duas.
    """
    _validar_prob("p_inf", p_inf)
    _validar_prob("p_rec", p_rec)
    k = contar_vizinhos_infectados(grade, contorno)
    u = rng.random(grade.shape)
    nova = grade.copy()
    nova[(grade == SUSCETIVEL) & (u < prob_infeccao(k, p_inf))] = INFECTADO
    nova[(grade == INFECTADO) & (u < p_rec)] = RECUPERADO
    return nova


def _contar(grade):
    return np.bincount(grade.ravel(), minlength=3)[:3]


def simular(L, p_inf, p_rec, passos, *, semente, grade0=None,
            contorno="fixo", parar_sem_infectados=True,
            guardar_grade_final=False, passos_retrato=()):
    """Roda o autômato por até `passos` passos e devolve um ResultadoAC.

    L: lado da grade.
    p_inf: probabilidade de contágio por vizinho infectado, em cada passo.
    p_rec: probabilidade de uma infectada se recuperar, em cada passo.
    semente: int ou numpy.random.Generator (obrigatória).
    grade0: grade inicial L x L com estados 0, 1, 2. Sem ela, grade_inicial(L)
        (uma infectada no centro).
    contorno: "fixo" (padrão) ou "periodico".
    parar_sem_infectados: se True, para quando I chega a 0, porque a partir
        daí a grade não muda mais. As séries então têm menos de passos + 1
        pontos.
    guardar_grade_final: se True, devolve a grade do último passo.
    passos_retrato: passos em que guardar uma cópia da grade (0 é a inicial).
    """
    _validar_prob("p_inf", p_inf)
    _validar_prob("p_rec", p_rec)
    if passos < 0:
        raise ValueError("passos precisa ser >= 0")
    rng = _gerador(semente)
    grade = grade_inicial(L) if grade0 is None else _validar_grade(grade0)
    if grade.shape != (L, L):
        raise ValueError("grade0 precisa ter forma (L, L)")
    _validar_contorno(contorno, L)

    retratar = set(int(p) for p in passos_retrato)
    retratos = {}
    contagens = [_contar(grade)]
    if 0 in retratar:
        retratos[0] = grade.copy()

    for t in range(1, passos + 1):
        if parar_sem_infectados and contagens[-1][INFECTADO] == 0:
            break
        grade = passo(grade, p_inf, p_rec, rng, contorno)
        contagens.append(_contar(grade))
        if t in retratar:
            retratos[t] = grade.copy()

    contagens = np.array(contagens, dtype=np.int64)
    return ResultadoAC(
        t=np.arange(len(contagens)),
        S=contagens[:, SUSCETIVEL],
        I=contagens[:, INFECTADO],
        R=contagens[:, RECUPERADO],
        N=L * L,
        grade_final=grade.copy() if guardar_grade_final else None,
        retratos=retratos,
    )
