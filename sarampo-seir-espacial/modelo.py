"""Sarampo em uma grade de bairros. SEIR determinístico e cadeia de Markov.

A ordem nos arrays é sempre S, E, I, R. R inclui a imunidade prévia.
Os bairros são numerados em ordem de leitura, desde 0, na matriz 4 x 4.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from math import sqrt

import numpy as np
from scipy.integrate import solve_ivp

LADO = 4
B = LADO**2
N = 500  # residentes por bairro
CENARIOS = ("uniforme", "separado", "bloco")
ROTULOS = {"uniforme": "Uniforme", "separado": "Separados", "bloco": "Bloco"}


@dataclass(frozen=True)
class Parametros:
    r0: float = 15.0
    m: float = 0.60
    latencia: float = 8.0
    infeccioso: float = 5.0

    def __post_init__(self):
        if not 0 <= self.m <= 1:
            raise ValueError("m deve estar entre 0 e 1")
        if not (self.r0 >= 0 and self.latencia > 0 and self.infeccioso > 0
                and np.isfinite([self.r0, self.latencia, self.infeccioso]).all()):
            raise ValueError("R0 deve ser finito e não negativo, e os tempos positivos e finitos")

    @property
    def sigma(self):
        return 1 / self.latencia

    @property
    def gamma(self):
        return 1 / self.infeccioso

    @property
    def beta(self):
        return self.r0 * self.gamma


def adjacencia():
    """Quatro vizinhos laterais por bairro, com bordas periódicas."""
    ids = np.arange(B).reshape(LADO, LADO)
    a = np.zeros((B, B), dtype=int)
    for eixo in (0, 1):
        for passo in (-1, 1):
            a[ids, np.roll(ids, passo, axis=eixo)] = 1
    return a


def contatos(m):
    if not 0 <= m <= 1:
        raise ValueError("m fora de [0, 1]")
    return (1 - m) * np.eye(B) + (m / 4) * adjacencia()


def suscetiveis(cenario):
    """Contagens ANTES da introdução do caso inicial. Total de 400."""
    if cenario == "uniforme":
        return np.full(B, 25, dtype=int)
    focos = {"separado": [0, 2, 8, 10], "bloco": [5, 6, 9, 10]}
    if cenario not in focos:
        raise ValueError(f"Cenário desconhecido: {cenario}")
    s = np.full(B, 10, dtype=int)
    s[focos[cenario]] = 70
    return s


def numero_reprodutivo(s, p):
    """Raio espectral de R0 diag(S/N) C. Aceita um ou muitos mapas."""
    # A forma simétrica tem o mesmo espectro e permite o uso de eigvalsh.
    raiz = np.sqrt(np.asarray(s, dtype=float) / N)
    simetrica = raiz[..., :, None] * contatos(p.m) * raiz[..., None, :]
    return p.r0 * np.linalg.eigvalsh(simetrica)[..., -1]


def todos_mapas(p):
    """Enumera as C(16,4) configurações rotuladas e conta pares adjacentes."""
    indices = np.array(list(combinations(range(B), 4)))
    altos = np.zeros((len(indices), B), dtype=int)
    altos[np.arange(len(indices))[:, None], indices] = 1
    pares = ((altos @ adjacencia()) * altos).sum(axis=1) // 2
    mapas = 10 + 60 * altos
    return indices, pares, numero_reprodutivo(mapas, p)


def estado_inicial(s, origem):
    """Cada linha tem um caso inicial, sorteado entre os suscetíveis."""
    origens = np.atleast_1d(origem)
    s = np.asarray(s)
    if s.shape != (B,) or np.any((s < 0) | (s > N)) or np.any(s != s.astype(int)):
        raise ValueError("Vetor de suscetíveis inválido")
    if np.any((origens < 0) | (origens >= B)) or np.any(s[origens] < 1):
        raise ValueError("É preciso haver um suscetível no bairro de origem")
    y = np.zeros((len(origens), 4, B), dtype=np.int64)
    y[:, 0, :] = s
    y[:, 3, :] = N - s
    y[np.arange(len(origens)), 0, origens] -= 1
    y[np.arange(len(origens)), 2, origens] = 1
    return y


def taxas(y, c, p):
    """Taxas dos eventos S→E, E→I e I→R por bairro e por réplica."""
    s, e, i = y[:, 0], y[:, 1], y[:, 2]
    infeccoes = p.beta * s * (i @ c.T) / N
    return infeccoes, p.sigma * e, p.gamma * i


def derivada(y, c, p):
    a, b, d = taxas(y, c, p)
    return np.stack((-a, a - b, b - d, d), axis=1)


def deterministico(s, p, dias=365):
    """Resolve 16 condições iniciais e pondera por S_j/soma(S).

    Retorna uma matriz (dias+1, 4) com totais urbanos médios entre
    origens. Esta solução não é a esperança do processo estocástico.
    """
    origens = np.flatnonzero(s)
    if len(origens) == 0 or dias < 1:
        raise ValueError("A população suscetível e o horizonte devem ser positivos")
    pesos = s[origens] / s.sum()
    y0 = estado_inicial(s, origens)
    c = contatos(p.m)

    def rhs(t, vetor):
        return derivada(vetor.reshape(y0.shape), c, p).ravel()

    sol = solve_ivp(rhs, (0, dias), y0.ravel(), method="DOP853",
                    t_eval=np.arange(dias + 1), rtol=1e-9, atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    valores = sol.y.T.reshape((-1,) + y0.shape)
    if valores.min() < -1e-7 or not np.allclose(valores.sum(axis=2), N, atol=1e-7, rtol=0):
        raise ArithmeticError("Falha na conservação ou na positividade das EDOs")
    return np.einsum("a,tacb->tc", pesos, valores)


def prob_so_indice(s, p):
    """Probabilidade exata de recuperação antes de qualquer transmissão."""
    origens = np.flatnonzero(s)
    y = estado_inicial(s, origens)
    risco = taxas(y, contatos(p.m), p)[0].sum(axis=1)
    return float((s[origens] / s.sum()) @ (p.gamma / (p.gamma + risco)))


def estocastico(s, p, n, semente):
    """Método direto de Gillespie, vetorizado entre réplicas independentes.

    As réplicas possuem relógios próprios e terminam quando E + I = 0.
    Não há discretização do tempo, truncamento ou descarte de extinções.
    """
    if n < 1 or s.sum() < 1:
        raise ValueError("É preciso haver réplicas e suscetíveis")
    rng = np.random.default_rng(semente)
    origem = rng.choice(B, size=n, p=s/s.sum())
    y = estado_inicial(s, origem)
    c = contatos(p.m)
    ativos = np.arange(n)
    tempos = np.zeros(n)
    picos = np.ones(n, dtype=int)
    while ativos.size:
        estado = y[ativos]
        acumulada = np.cumsum(np.concatenate(taxas(estado, c, p), axis=1), axis=1)
        total = acumulada[:, -1]
        tempos[ativos] += rng.exponential(size=len(ativos)) / total
        # O primeiro limite estritamente maior que o sorteio escolhe o evento.
        u = np.minimum(rng.random(len(ativos)) * total, np.nextafter(total, 0.))
        evento = (acumulada <= u[:, None]).sum(axis=1)
        etapa, bairro = np.divmod(evento, B)
        y[ativos, etapa, bairro] -= 1
        y[ativos, etapa + 1, bairro] += 1
        expostos = y[ativos, 1].sum(axis=1)
        infecciosos = y[ativos, 2].sum(axis=1)
        picos[ativos] = np.maximum(picos[ativos], infecciosos)
        ativos = ativos[(expostos + infecciosos) > 0]
    if np.any(y < 0) or np.any(y.sum(axis=1) != N) or np.any(y[:, 1:3]):
        raise ArithmeticError("Estado final inválido")
    casos = s.sum() - y[:, 0].sum(axis=1)  # inclui o caso inicial
    return {"origem": origem, "casos": casos, "pico_I": picos, "duracao_dias": tempos}


def wilson(k, n, z=1.959963984540054):
    """Intervalo binomial de Wilson para a incerteza de Monte Carlo."""
    if not 0 <= k <= n or n <= 0:
        raise ValueError("Esperado 0 <= k <= n com n positivo")
    f = k / n
    a = 1 + z*z/n
    centro = (f + z*z/(2*n)) / a
    semi = z * sqrt(f*(1-f)/n + z*z/(4*n*n)) / a
    return max(0., centro - semi), min(1., centro + semi)
