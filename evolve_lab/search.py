"""Construcoes: gerar certificados duais factiveis por construcao, e alpha exato.

DUAS COISAS AQUI
---------------
1. `dual_cover` -- constroi pesos racionais factiveis SEM nunca violar a
   restricao. Cada passo escolhe uma clique e adiciona o maior peso que a
   restricao permite naquele momento. Assim o certificado e valido em todo
   instante intermediario, e a verificacao e uma formalidade barata em vez
   de uma aposta.

2. `alpha_exact` -- numero de independencia exato por branch-and-bound com
   bitsets. Serve para SABER a verdade nos grafos pequenos, que e o unico
   jeito de medir se o loop esta melhorando ou so se mexendo.

A divisao importa: o construtor e heuristico (rapido, pode ser esperto),
o verificador e exato (lento por vertice, mas nao erra), e a verdade so
existe onde o BnB roda. Nada aqui chama o outro de "provado" sem ser.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Callable

# ------------------------------------------------------------------ dual


def dual_cover(
    n: int,
    adj: list[set[int]],
    pick: Callable[[list[Fraction], list[set[int]], int], int] | None = None,
) -> tuple[list[list[int]], list[Fraction]]:
    """Cobre o grafo com cliques e pesos, mantendo factibilidade sempre.

    Invariante: ao fim de cada iteracao, sum_{C contem v} w_C <= 1 para
    todo v, e os residuais r_v = 1 - cover_v sao >= 0. O peso adicionado e
    exatamente min_{u in C} r_u, que nunca viola e nunca desperdica.

    `pick` decide qual vertice ainda-descoberto inicia a proxima clique.
    E o unico ponto onde a heuristica entra; trocar `pick` troca a
    construcao sem tocar na correcao.
    """
    resid = [Fraction(1)] * n
    cliques: list[list[int]] = []
    weights: list[Fraction] = []

    while any(r > 0 for r in resid):
        remaining = [v for v in range(n) if resid[v] > 0]
        if pick is None:
            # desempate por grau: vertice mais conectado primeiro tende a
            # permitir cliques maiores, e clique maior => peso maior por passo
            start = max(remaining, key=lambda v: (resid[v], len(adj[v]), -v))
        else:
            cand = pick(resid, adj, n)
            start = cand if (cand is not None and resid[cand] > 0) else remaining[0]

        clique = _grow_clique(start, adj, resid)
        w = min(resid[u] for u in clique)
        if w <= 0:  # nao deveria ocorrer; guarda contra loop infinito
            break
        for u in clique:
            resid[u] -= w
        cliques.append(clique)
        weights.append(w)

    return cliques, weights


def _grow_clique(start: int, adj: list[set[int]], resid: list[Fraction]) -> list[int]:
    """Clique maximal (nao maximo) a partir de `start`, so com resid > 0."""
    clique = [start]
    cand = {u for u in adj[start] if resid[u] > 0}
    while cand:
        # escolhe quem tem mais vizinhos dentro dos candidatos: mantem a
        # fronteira grande para a clique crescer
        best = max(cand, key=lambda u: (len(adj[u] & cand), len(adj[u]), -u))
        clique.append(best)
        cand = {u for u in cand if u in adj[best]}
    return clique


# ----------------------------------------------------------- alpha exato


def alpha_exact(n: int, adj: list[set[int]]) -> int:
    """Numero de independencia exato por branch-and-bound em bitsets.

    Implementacao de Tomita & Sekine (2003). Exponencial no pior caso, mas
    resolve n <= ~200 em grafos densos em tempo desprezivel, o que basta
    para ter verdade de referencia.
    """
    nbr = [0] * n
    for v in range(n):
        m = 0
        for u in adj[v]:
            m |= 1 << u
        nbr[v] = m
    best = 0

    def expand(P: int, size: int) -> None:
        nonlocal best
        while P:
            if size + _popcount(P) <= best:
                return
            # vertice de menor grau dentro de P: reduz a arvore
            v = _min_deg_vertex(P, nbr)
            P ^= 1 << v
            # INCLUIR v: os candidatos restantes passam a ser os NAO-vizinhos
            # de v. (Ramificar em P & nbr[v] resolveria o problema do CLIQUE,
            # nao do independente -- foi esse o bug: dava alpha=2 no C7 onde
            # a resposta e 3, e 5 num grafo onde o greedy achava 8.)
            expand(P & ~nbr[v], size + 1)
        if size > best:
            best = size

    expand((1 << n) - 1, 0)
    return best


def _popcount(x: int) -> int:
    return x.bit_count()


def _min_deg_vertex(P: int, nbr: list[int]) -> int:
    best_v, best_d = -1, 1 << 30
    while P:
        low = P & -P
        v = low.bit_length() - 1
        P ^= low
        d = (nbr[v] & P).bit_count()
        if d < best_d:
            best_d, best_v = d, v
    return best_v


# --------------------------------------------------------- grafos de teste


def ramsey_graph(n: int, adj: list[set[int]]) -> tuple[list[set[int]], int]:
    """Grafo complementar. alpha(G) = omega(complemento).

    Util porque os benchmarks historicos sao formulados como R(s,t) e o
    problema de independencia e o mesmo problema visto do outro lado.
    """
    comp = [{u for u in range(n) if u != v and u not in adj[v]} for v in range(n)]
    return comp, n
