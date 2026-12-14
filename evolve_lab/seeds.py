"""Construcoes de partida independentes para A2(n,d).

POR QUE VARIAS CONSTRUCOES
--------------------------
No exp05, o tabu partindo do QR nao achou nada acima de 512. Mas isso so mede
a vizinhanca do QR. Existem outras estruturas -- lexicodigos, BCH encurtado,
codigos de paridade -- que podem cair em bacia diferente e chegar a outro
otimo local.

Nao e "tentar ate dar certo": e cobrir o espaco de construcoes conhecidas
para que a ausencia de melhora tenha significado. Se cinco construcoes
independentes todas param no mesmo valor, o valor e estrutural. Se uma
sobe, achamos algo.

CONSTRUCOES AQUI
----------------
1. lexicode      -- guloso na ordem natural dos inteiros (Conway & Sloane).
                    Classico: lexicodigos binarios sao lineares e frequentemente
                    otimos ou perto.
2. lexicode_gray -- guloso na ordem Gray, bacia diferente.
3. qr            -- o codigo QR que ja construimos (17 -> 9 dim).
4. bch_shortened -- BCH de comprimento 2^m-1, encurtado ate n.
5. parity        -- todos os vetores de peso par (dmin 2), extendido.

Todos devolvem conjuntos de palavras; a verificacao e sempre `verify_code`.
"""

from __future__ import annotations

import numpy as np


def lexicode(n: int, d: int, order: np.ndarray | None = None) -> np.ndarray:
    """Guloso na ordem dada (padrao: inteiros crescentes). Vetorizado."""
    words = np.arange(1 << n, dtype=np.uint64)
    if order is None:
        order = np.arange(1 << n)
    free = np.ones(1 << n, dtype=bool)
    chosen: list[int] = []
    for idx in order:
        if not free[idx]:
            continue
        v = int(words[idx])
        chosen.append(v)
        free &= ~(np.bitwise_count(words ^ np.uint64(v)) < d)
    return np.array(sorted(chosen), dtype=np.uint64)


def gray_order(n: int) -> np.ndarray:
    """Ordem Gray refletida: bacia de busca diferente da natural."""
    N = 1 << n
    g = np.arange(N, dtype=np.uint64)
    gray = g ^ (g >> np.uint64(1))
    return np.argsort(gray)


def bch_params(m: int) -> list[tuple[int, int, int]]:
    """Tabela BCH binaria: (n, k, d) para comprimentos 2^m-1."""
    table = {
        3: [(7, 4, 3), (7, 1, 7)],
        4: [(15, 11, 3), (15, 7, 5), (15, 5, 7), (15, 1, 15)],
        5: [(31, 26, 3), (31, 21, 5), (31, 16, 7), (31, 11, 11),
            (31, 6, 15)],
    }
    return table.get(m, [])


def shorten(words: np.ndarray, positions: list[int], n: int) -> np.ndarray:
    """Encurta: mantem palavras com zeros nas posicoes e remove esses bits."""
    keep_mask = (1 << n) - 1
    for p in positions:
        keep_mask &= ~(1 << p)
    out = []
    for w in words:
        wi = int(w)
        if all((wi >> p) & 1 == 0 for p in positions):
            # remove os bits, preservando ordem
            new = 0
            shift = 0
            for b in range(n):
                if b in positions:
                    continue
                if (wi >> b) & 1:
                    new |= 1 << shift
                shift += 1
            out.append(new)
    return np.array(sorted(set(out)), dtype=np.uint64)


def build_bch(m: int, k: int, d: int) -> np.ndarray:
    """BCH binario via matriz de paridade de Hamming generalizada.

    Construo o codigo como o nucleo de uma matriz H cujas colunas sao
    avaliacoes em GF(2) dos expoentes -- mas sem GF(2^m) explicito, uso a
    definicao ciclica: o codigo BCH de distancia d tem gerador
    g = mmc dos polinomios minimais de alpha^1..alpha^(d-1).

    Para evitar aritmetica em GF(2^m), construo pelo polinomio gerador
    primitivo tabelado -- aqui so os casos clssicos, com geradores
    explicitos em octal (referencia: MacWilliams & Sloane, Apendice A).
    """
    gens = {
        (3, 4): 0o13,      # [7,4,3]
        (3, 1): 0o177,     # [7,1,7]
        (4, 11): 0o23,     # [15,11,3]
        (4, 7): 0o721,     # [15,7,5]
        (4, 5): 0o2467,    # [15,5,7]
        (5, 26): 0o45,     # [31,26,3]
        (5, 21): 0o3551,   # [31,21,5]
    }
    g = gens.get((m, k))
    if g is None:
        return np.array([], dtype=np.uint64)
    n = (1 << m) - 1
    words = set()
    for msg in range(1 << k):
        w = 0
        for i in range(k):
            if (msg >> i) & 1:
                w ^= g << i
        words.add(w)
    return np.array(sorted(words), dtype=np.uint64)


def parity_code(n: int) -> np.ndarray:
    """Todos os vetores de peso par (dmin 2). Base de partida para estender."""
    return np.array(sorted(w for w in range(1 << n)
                           if (w.bit_count() % 2) == 0), dtype=np.uint64)


def build_all(n: int, d: int) -> dict[str, np.ndarray]:
    """Todas as construcoes aplicaveis a (n,d)."""
    from .qr import code_from_generator, qr_generator
    from .qr_fix import find_extension

    out: dict[str, np.ndarray] = {}

    out["lexicode"] = lexicode(n, d)
    out["lexicode_gray"] = lexicode(n, d, gray_order(n))

    # QR serve para n=17,18
    if n in (17, 18):
        g, k, Q = qr_generator(17)
        sub = np.array(sorted(code_from_generator(g, 17)), dtype=np.uint64)
        ext = find_extension(sub, 17, 5)
        if ext is not None:
            if n == 17:
                out["qr"] = np.array(sorted({int(w) for w in ext}),
                                     dtype=np.uint64)
            else:
                out["qr"] = np.array(sorted(
                    {int((int(w) << 1) | (int(w).bit_count() & 1))
                     for w in ext}), dtype=np.uint64)

    # BCH encurtado ate caber em n
    for m in (3, 4, 5):
        for (nn, kk, dd) in bch_params(m):
            if nn < n or dd < d:
                continue
            code = build_bch(m, kk, dd)
            if code.size == 0:
                continue
            # encurta os ultimos (nn-n) bits
            pos = list(range(n, nn))
            sh = shorten(code, pos, nn)
            if sh.size == 0:
                continue
            # verifica dmin real
            from .codes import verify_code
            v = verify_code([int(w) for w in sh], n, 1)
            if v.status == "VALID" and v.min_distance >= d:
                out[f"bch{m}_{dd}_short"] = sh

    # paridade estendida (dmin 2 -> nao atinge d>=4; so para controle)
    return out
