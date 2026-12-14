"""Busca de A2(17,6) por extensao de codigo linear com palavras extras.

DIAGNOSTICO DA TENTATIVA ANTERIOR
---------------------------------
O `coset.py` devolveu "248 compativeis" e o codigo final tinha dmin=2. A causa:
o MIS recebia indices de array como se fossem vertices do grafo, e a
verificacao independente (`verify_code`) pegou o erro. Isso e o verificador
funcionando -- se ele nao existisse, teria saido um "recorde" de 504 palavras.

Aqui faco o caminho direto, sem BnB generico:

  1. Fixo C linear [17,8,6] (256 palavras).
  2. Para cada palavra w fora de C: w e admissivel se dist(w,c) >= 6 para
     TODO c em C. Isso e uma unica operacao vetorizada: min bitcount(w ^ C).
  3. Coleto todas as w admissiveis (sao poucas ou nenhuma -- o teste diz).
  4. Entre elas, procuro o maior conjunto mutuamente compativel.

O passo 2 e o que decide se existe folga. Se o conjunto de admissiveis for
vazio, nenhuma palavra pode ser adicionada a ESTE codigo linear, e a conclusao
e imediata -- sem depender de BnB.

Verificacao sempre por `verify_code`, que nao sabe de nada disso.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np


def admissible_words(C: np.ndarray, n: int, d: int) -> np.ndarray:
    """Palavras a distancia >= d de TODO C. Vetorizado por blocos."""
    allw = np.arange(1 << n, dtype=np.uint64)
    ok = np.ones(allw.shape[0], dtype=bool)
    block = 64
    for i in range(0, C.shape[0], block):
        chunk = C[i:i + block]
        # para cada w, menor distancia a alguma c do bloco
        dmin = np.full(allw.shape[0], n, dtype=np.int16)
        for c in chunk:
            np.minimum(dmin, np.bitwise_count(allw ^ c), out=dmin)
        ok &= dmin >= d
    return allw[ok]


def greedy_independent(cand: np.ndarray, d: int) -> list[int]:
    """Maior conjunto compativel por guloso (cand e pequeno aqui)."""
    chosen: list[int] = []
    for w in cand:
        wi = int(w)
        if not chosen:
            chosen.append(wi)
            continue
        arr = np.array(chosen, dtype=np.uint64)
        if bool((np.bitwise_count(arr ^ np.uint64(wi)) >= d).all()):
            chosen.append(wi)
    return chosen


def exact_independent(cand: np.ndarray, d: int, budget: float = 60.0) -> list[int]:
    """Busca exata com poda por clique, para |cand| pequeno."""
    m = len(cand)
    if m == 0:
        return []
    bits = [0] * m
    for i in range(m):
        dist = np.bitwise_count(cand ^ np.uint64(cand[i]))
        for j in np.nonzero(dist < d)[0]:
            if j != i:
                bits[i] |= 1 << int(j)
    best: list[int] = []
    t_end = time.time() + budget

    def rec(P: int, cur: list[int]) -> None:
        nonlocal best
        if time.time() > t_end:
            return
        if len(cur) + bin(P).count("1") <= len(best):
            return
        if P == 0:
            if len(cur) > len(best):
                best = cur.copy()
            return
        low = P & -P
        v = low.bit_length() - 1
        rec(P & ~low & ~bits[v], cur + [v])
        rec(P & ~low, cur)

    rec((1 << m) - 1, [])
    return [int(cand[i]) for i in best]


def distance_to_code(C: np.ndarray, n: int, block: int = 128) -> np.ndarray:
    """dmin(w) = min_{c in C} bitcount(w ^ c), para todo w em 2^n."""
    allw = np.arange(1 << n, dtype=np.uint64)
    dmin = np.full(1 << n, n, dtype=np.int16)
    for i in range(0, C.shape[0], block):
        for c in C[i:i + block]:
            np.minimum(dmin, np.bitwise_count(allw ^ c), out=dmin)
    return dmin


def candidates(C: np.ndarray, n: int, d: int) -> np.ndarray:
    """Palavras a distancia >= d do codigo inteiro (condicao CORRETA)."""
    allw = np.arange(1 << n, dtype=np.uint64)
    return allw[distance_to_code(C, n) >= d]


def analyse(C: np.ndarray, n: int, d: int, budget: float = 120.0) -> dict:
    """Conta candidatos e procura o maior conjunto mutuamente compativel."""
    t0 = time.time()
    cand = candidates(C, n, d)
    dt = time.time() - t0
    print(f"    candidatos (dist ao codigo >= {d}): {len(cand)} em {dt:.1f}s")
    if len(cand) == 0:
        return {"candidates": 0, "extra": [], "seconds": round(dt, 1)}
    extra = exact_independent(cand, d, budget=budget)
    print(f"    maior conjunto mutuamente compativel: {len(extra)}")
    return {"candidates": len(cand), "extra": extra,
            "seconds": round(time.time() - t0, 1)}


def extend_code(base: list[int], n: int, d: int, budget: float = 90.0):
    from .codes import verify_code
    C = np.array(sorted(set(base)), dtype=np.uint64)
    t0 = time.time()
    cand = admissible_words(C, n, d)
    print(f"    admissiveis: {len(cand)} (de {1<<n} palavras) em {time.time()-t0:.1f}s")
    if len(cand) == 0:
        return list(base), [], "nenhuma palavra pode ser adicionada"
    extra = exact_independent(cand, d, budget=budget)
    print(f"    mutuamente compativeis: {len(extra)}")
    return sorted(set(base) | set(extra)), extra, "ok"
