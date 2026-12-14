"""A2(17,6) >= 260 = 256 + 4. Busca de palavras extras por coseto.

A OBSERVACAO QUE GUIA TUDO
--------------------------
Todas as minhas construcoes (lexicode, QR, BCH) sao LINEARES. Toda construcao
linear com dmin 6 em n=17 tem no maximo 256 palavras (dim 8), e nenhuma
extensao linear existe (senao haveria codigo dim 9 = 512, violando o upper
bound publicado 340).

Mas o publicado e >= 260 = 256 + 4. Ou seja: o codigo recordista NAO E LINEAR.
E um codigo linear de 256 mais 4 palavras escolhidas a mao.

POR QUE ISSO E UM ESPACO DE BUSCA BOM
-------------------------------------
Fixado C linear [17,8,6] com 256 palavras, o espaco restante se decompoe em
512 cosetos de 256 palavras. Uma palavra extra w tem de estar a distancia
>= 6 de TODA palavra de C. Isso particiona os cosetos: se w serve, entao os
elementos do coseto C+w que servem sao os de peso >= 6 (no coseto).

Entao o problema vira, por coseto:
  - nos: as 256 palavras do coseto
  - aresta: distancia < 6
  - achar conjunto independente grande

Se algum coseto der >= 4, entao 256+4 = 260 e reproduzimos o published.
Se algum der > 4, e RECORDE. Se nenhum der >= 4, o recordista usa mais de um
coseto (e ai a busca e mais ampla).

CUSTO: 512 cosetos x MIS em 256 nos. Uso poda de grau (o grafo e denso em
alguns cosetos, esparso em outros) e limite de tempo por coseto.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np


def linear_basis(words: np.ndarray, n: int) -> list[int]:
    """Base do span linear das palavras (eliminacao gaussiana sobre GF(2))."""
    basis: list[int] = []
    for w in words:
        v = int(w)
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            basis.sort(reverse=True)
    return basis


def span(basis: list[int]) -> np.ndarray:
    out = [0]
    for b in basis:
        out = out + [x ^ b for x in out]
    return np.array(sorted(set(out)), dtype=np.uint64)


def mis_bitset(nodes: np.ndarray, adj_bits: dict[int, int], d: int,
               n_words_all: np.ndarray, time_budget: float) -> list[int]:
    """Max independent set por branch-and-bound com bitsets."""
    t_end = time.time() + time_budget
    best: list[int] = []

    def expand(P: int, chosen: list[int]) -> None:
        nonlocal best
        if time.time() > t_end:
            return
        if len(chosen) + bin(P).count("1") <= len(best):
            return
        if P == 0:
            if len(chosen) > len(best):
                best = chosen.copy()
            return
        low = P & -P
        v = low.bit_length() - 1
        # incluir v: remove v e seus vizinhos
        expand(P & ~low & ~adj_bits[v], chosen + [v])
        # excluir v: remove apenas v
        expand(P & ~low, chosen)

    mask = 0
    for v in nodes:
        mask |= 1 << int(v)
    expand(mask, [])
    # VALIDACAO DO PROPRIO RESULTADO: o conjunto devolvido tem de ser
    # independente de fato. Se nao for, o bug e aqui e devolvo vazio em vez
    # de propaga-lo (foi assim que "504 palavras" passou como RECORDE).
    for i in range(len(best)):
        for j in range(i + 1, len(best)):
            if adj_bits[best[i]] & (1 << best[j]):
                return []
    return best


def search_cosets(words: np.ndarray, n: int, d: int,
                  time_per_coset: float = 1.0,
                  max_cosets: int | None = None) -> dict:
    """Procura coseto com >= 4 palavras compativeis (todas a dist >= d do codigo
    e entre si). Devolve o melhor achado."""
    N = 1 << n
    allw = np.arange(N, dtype=np.uint64)
    basis = linear_basis(words, n)
    C = span(basis)
    Cset = set(int(x) for x in C)
    assert len(Cset) == len(C)

    # representantes de coseto
    reps = [v for v in range(N) if v not in Cset]
    if max_cosets:
        reps = reps[:max_cosets]

    best: list[int] = []
    best_coset = None
    tested = 0
    t0 = time.time()

    for rep in reps:
        if time.time() - t0 > 400:
            break
        coset = np.array(sorted({(int(x) ^ rep) for x in C}), dtype=np.uint64)
        # CONDICAO CORRETA: w serve se dist(w,c) >= d para TODO c em C.
        # Como {w ^ c : c em C} = coseto inteiro, isso equivale a dizer que
        # TODO elemento do coseto tem peso >= d.
        # A versao anterior filtrava por pesos[correspondente a w] >= d, o que
        # aceitava palavras a distancia 2 da base (medido: 1502 dista 2 de 1501).
        weights = np.bitwise_count(coset)
        if int(weights.min()) < d:
            tested += 1
            continue
        cand = coset
        if cand.shape[0] < max(4, len(best)):
            tested += 1
            continue
        # grafo entre candidatos
        m = cand.shape[0]
        idx = {int(cand[i]): i for i in range(m)}
        adj_bits = {}
        for i in range(m):
            dist = np.bitwise_count(cand ^ np.uint64(cand[i]))
            neigh = 0
            for j in np.nonzero(dist < d)[0]:
                if j != i:
                    neigh |= 1 << int(j)
            adj_bits[i] = neigh
        nodes = np.arange(m)
        sol = mis_bitset(nodes, adj_bits, d, cand, time_per_coset)
        tested += 1
        if len(sol) > len(best):
            best = [int(cand[i]) for i in sol]
            best_coset = int(rep)
            print(f"    coseto {rep:6d}: {len(best)} compativeis  "
                  f"(t={time.time()-t0:.0f}s)")

    return {"best": best, "coset": best_coset, "tested": tested,
            "seconds": round(time.time() - t0, 1)}
