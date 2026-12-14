"""FunSearch reconstruido: evolucao de CONSTRUCOES, nao de respostas.

O QUE EVOLUI
------------
Um genoma aqui e um vetor de pesos sobre FEATURES de um vertice. Dado um
grafo, o programa escolhe qual vertice inicia a proxima clique; a escolha
dele determina toda a construcao dual. Entao o genoma e um PROGRAMA (uma
funcao de decisao), e o espaco de programas e grande: 5 pesos reais sobre
5 features, com desempates e ordem de clique.

Por que isso e a arquitetura certa: o gerador nunca diz "alpha = 5". Ele
diz "use estes pesos". Quem decide se a construcao vale alguma coisa e o
verificador exato da camada 2, e a verdade (alpha_exact) entra so no
calculo de FITNESS -- nunca no certificado.

ILHAS
-----
Ilhas com taxas de mutacao diferentes, cada uma rodando `gens` geracoes,
com migracao dos melhores a cada `migrate_every` geracoes. Isso e o que
evita convergencia prematura: uma ilha agressiva explora, uma conservadora
refina.

HONESTIDADE DO SCORE
--------------------
fitness = -sum_gap - penalidade_por_nao_fechar. O gap vem do certificado
VERIFICADO, nao de uma estimativa interna. Se o verificador disser
INVALID, o individuo morre com fitness -infinito: nao ha como um programa
invalido sobreviver por ter "boa aparencia".
"""

from __future__ import annotations

import random
from dataclasses import dataclass, field
from fractions import Fraction

from .certify import CERTIFIED, INVALID, adjacency, verify
from .search import alpha_exact, dual_cover

FEATURES = ("resid", "degree", "nondeg", "cliquesize", "centrality")


@dataclass
class Genome:
    w: list[float]

    def picker(self):
        """Devolve a funcao `pick` que `dual_cover` espera."""
        w = self.w

        def pick(resid, adj, n):
            best, best_s = None, None
            for v in range(n):
                if resid[v] <= 0:
                    continue
                s = (
                    w[0] * float(resid[v])
                    + w[1] * len(adj[v]) / max(1, n)
                    + w[2] * (n - len(adj[v])) / max(1, n)
                    + w[3] * _clique_size(adj, v, n) / max(1, n)
                    + w[4] * (len(adj[v]) * len(adj[v])) / max(1, n * n)
                )
                if best_s is None or s > best_s:
                    best, best_s = v, s
            return best

        return pick

    def mutated(self, rng: random.Random, rate: float) -> "Genome":
        w = list(self.w)
        for i in range(len(w)):
            if rng.random() < rate:
                w[i] += rng.gauss(0.0, 0.35)
                w[i] = max(-3.0, min(3.0, w[i]))
        return Genome(w)

    def key(self) -> tuple:
        return tuple(round(x, 6) for x in self.w)


def _clique_size(adj: list[set[int]], v: int, n: int) -> int:
    """Tamanho de uma clique gulosa por v -- feature barata, deterministica."""
    clique = [v]
    cand = set(adj[v])
    while cand:
        u = max(cand, key=lambda x: len(adj[x] & cand))
        clique.append(u)
        cand &= adj[u]
    return len(clique)


@dataclass
class Instance:
    name: str
    n: int
    edges: list[tuple[int, int]]
    truth: int
    adj: list[set[int]] = field(init=False)

    def __post_init__(self):
        self.adj = adjacency(self.n, self.edges)


def evaluate(g: Genome, insts: list[Instance], truth_only: bool = False):
    """Fitness = -(soma dos gaps) - 5*(nao fechados). Certificado verificado."""
    gap_sum = 0.0
    closed = 0
    for it in insts:
        cliques, weights = dual_cover(it.n, it.adj, g.picker())
        # primal honesto: reconstruo por guloso, e o verificador julga
        primal = _greedy_independent(it.n, it.adj)
        cert = {"primal": primal, "cliques": cliques, "weights": weights}
        v = verify(it.n, it.edges, cert)
        if v.status == INVALID:
            return float("-inf"), 0, 0
        up = float(v.upper) if v.upper is not None else float("inf")
        low = float(v.lower)
        gap = max(0.0, up - low)
        gap_sum += gap
        if v.status == CERTIFIED:
            closed += 1
    return -gap_sum - 5.0 * (len(insts) - closed), closed, gap_sum


def _greedy_independent(n: int, adj: list[set[int]]) -> list[int]:
    alive = set(range(n))
    out: list[int] = []
    while alive:
        v = min(alive, key=lambda x: (len(adj[x] & alive), x))
        out.append(v)
        alive -= {v} | adj[v]
    return sorted(out)


@dataclass
class Island:
    name: str
    rate: float
    pop: list[Genome] = field(default_factory=list)
    best: tuple | None = None

    def best_genome(self) -> Genome:
        return self.pop[0] if self.pop else Genome([0.0] * len(FEATURES))


def run(battery: list[Instance], islands: int = 4, pop_size: int = 12,
        gens: int = 12, migrate_every: int = 4, seed: int = 0,
        verbose: bool = True) -> tuple[Genome, list[dict]]:
    rng = random.Random(seed)
    isls = [
        Island(f"ilha{i}", rate=[0.15, 0.35, 0.60, 0.90][i % 4])
        for i in range(islands)
    ]
    for isl in isls:
        isl.pop = [Genome([rng.uniform(-1, 1) for _ in FEATURES])
                   for _ in range(pop_size)]

    history: list[dict] = []

    def score_isl(isl: Island) -> None:
        scored = []
        for g in isl.pop:
            f, c, gs = evaluate(g, battery)
            scored.append((f, c, gs, g))
        scored.sort(key=lambda t: -t[0])
        isl.pop = [t[3] for t in scored]
        isl.best = (scored[0][0], scored[0][1], scored[0][2])

    for isl in isls:
        score_isl(isl)

    for gen in range(gens):
        for isl in isls:
            elite = isl.pop[: max(1, pop_size // 4)]
            children = elite[:]
            while len(children) < pop_size:
                parent = rng.choice(elite)
                children.append(parent.mutated(rng, isl.rate))
            isl.pop = children
            score_isl(isl)

        if migrate_every and (gen + 1) % migrate_every == 0:
            bests = sorted(isls, key=lambda i: -i.best[0])
            champ = bests[0].best_genome()
            for isl in bests[1:]:
                isl.pop[-1] = Genome(list(champ.w))
                score_isl(isl)

        row = {
            "gen": gen + 1,
            "global_best": max(i.best[0] for i in isls),
            "per_island": [round(i.best[0], 3) for i in isls],
            "closed": max(i.best[1] for i in isls),
        }
        history.append(row)
        if verbose:
            print(f"  gen {gen+1:2d}  fitness={row['global_best']:8.3f}"
                  f"  fechados={row['closed']}/{len(battery)}"
                  f"  ilhas={row['per_island']}")

    champ_isl = max(isls, key=lambda i: i.best[0])
    return champ_isl.best_genome(), history


def baseline(battery: list[Instance]) -> tuple[float, int, float]:
    """O `pick` escrito a mao do search.py -- a linha de base honesta."""
    def hand(pick_resid, adj, n):
        remaining = [v for v in range(n) if pick_resid[v] > 0]
        return max(remaining, key=lambda v: (pick_resid[v], len(adj[v]), -v))

    gap_sum = 0.0
    closed = 0
    for it in battery:
        cliques, weights = dual_cover(it.n, it.adj, hand)
        primal = _greedy_independent(it.n, it.adj)
        v = verify(it.n, it.edges,
                   {"primal": primal, "cliques": cliques, "weights": weights})
        up = float(v.upper) if v.upper is not None else float("inf")
        gap_sum += max(0.0, up - float(v.lower))
        if v.status == CERTIFIED:
            closed += 1
    return -gap_sum - 5.0 * (len(battery) - closed), closed, gap_sum
