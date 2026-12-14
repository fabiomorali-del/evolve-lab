"""Hill-climbing sobre matrizes geradoras para maximizar a distancia minima.

Por que isso e necessario: busca aleatoria em [I_k|A] deu [17,8,5] onde existe
[17,8,6]. Para k=8 e n=17, o espaco tem 2^72 matrizes, mas as boas ficam
perto umas das outras -- entao subir a colina funciona onde sortear nao.

REPRESENTACAO VETORIZADA
------------------------
O custo dominante e recalcular dmin a cada movimento. Faco assim:
  - codebook como array numpy de inteiros
  - dmin = min popcount(codebook XOR codebook)  (produto externo por blocos)
Com k=8 sao 256 palavras: 65536 XORs por avaliacao. Numpy faz isso em ~1 ms.
Entao milhares de avaliacoes cabem em segundos.

A busca e honesta: aceita movimento so se d NAO PIORA, e guarda o melhor.
Nao ha ajuste de parametro que "faca aparecer" resultado -- o numero final
passa por `verify_code` (que recalcula tudo par a par, sem saber de algebra).
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .codes import BROUWER, verify_code


def codebook_arr(gen_rows: list[int], k: int) -> np.ndarray:
    words = np.zeros(1 << k, dtype=np.uint64)
    for m in range(1, 1 << k):
        low = m & -m
        i = low.bit_length() - 1
        words[m] = words[m ^ low] ^ np.uint64(gen_rows[i])
    return words


def dmin_arr(words: np.ndarray, n: int, upper_bound: int | None = None) -> int:
    """Menor peso nao nulo. `upper_bound` permite parar cedo."""
    m = words.shape[0]
    best = 1 << 30
    block = 128
    for i in range(0, m, block):
        chunk = words[i:i + block]
        dist = np.bitwise_count(chunk[:, None] ^ words[None, :])
        # diagonal e mesmo indice sao distancia 0; mascarar
        for r in range(chunk.shape[0]):
            dist[r, i + r] = n
        v = int(dist.min())
        if v < best:
            best = v
            if v <= (upper_bound or 0):
                return v
    return best


def systematic_from_bits(bits: np.ndarray, k: int, n: int) -> list[int]:
    r = n - k
    rows = []
    for i in range(k):
        row = 1 << i
        for j in range(r):
            if bits[i * r + j]:
                row |= 1 << (k + j)
        rows.append(row)
    return rows


def climb(n: int, k: int, restarts: int = 6, max_steps: int = 400,
          seed: int = 0, target_d: int | None = None) -> tuple[int, list[int]]:
    rng = np.random.default_rng(seed)
    r = n - k
    nbits = k * r
    best_d, best_rows = 0, None

    for restart in range(restarts):
        bits = rng.integers(0, 2, size=nbits)
        rows = systematic_from_bits(bits, k, n)
        cur_d = dmin_arr(codebook_arr(rows, k), n)
        improved = True
        steps = 0
        while improved and steps < max_steps:
            improved = False
            order = rng.permutation(nbits)
            for b in order:
                steps += 1
                if steps >= max_steps:
                    break
                bits[b] ^= 1
                rows2 = systematic_from_bits(bits, k, n)
                d2 = dmin_arr(codebook_arr(rows2, k), n)
                if d2 >= cur_d:  # aceita empate (platô) para escapar
                    cur_d = d2
                    improved = True
                else:
                    bits[b] ^= 1  # desfaz
            if cur_d > best_d:
                best_d, best_rows = cur_d, systematic_from_bits(bits, k, n)
            if target_d is not None and best_d >= target_d:
                return best_d, best_rows
        if cur_d > best_d:
            best_d, best_rows = cur_d, systematic_from_bits(bits, k, n)
    return best_d, best_rows or []


def main() -> int:
    import sys
    import time

    print("=" * 78)
    print("Hill-climbing em codigos lineares [n,k,d] sobre GF(2)")
    print("=" * 78)

    targets = [(17, 8, 6), (18, 9, 6), (16, 8, 4), (20, 10, 6)]
    if len(sys.argv) > 3:
        targets = [(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))]

    results = []
    for (n, k, want) in targets:
        t0 = time.time()
        d, rows = climb(n, k, restarts=4, seed=11, target_d=want)
        dt = time.time() - t0
        words = codebook_arr(rows, k) if rows else np.zeros(1, dtype=np.uint64)
        arr_words = sorted(int(w) for w in words)
        size = len(arr_words)

        v = verify_code(arr_words, n, d) if d else None
        print(f"--- n={n} k={k} (alvo d={want}) ---")
        print(f"  busca {dt:.1f}s -> dmin={d}  tamanho={size}")
        if v:
            print(f"  verificado por pares: {v.status} dmin={v.min_distance}")
            agree = v.status == "VALID" and v.min_distance == d
            print(f"  independentes concordam: {'SIM' if agree else 'NAO'}")
        # comparacao com a tabela
        entry = BROUWER.get((n, d))
        cmp_txt = "sem entrada na tabela"
        if entry:
            lo = entry[0]
            cmp_txt = (f"Brouwer A2({n},{d}) = {entry} -> "
                       + ("RECORDE" if size > lo else "empata" if size == lo
                          else f"abaixo ({size} < {lo})"))
        print(f"  {cmp_txt}")
        print()
        results.append({"n": n, "k": k, "d": d, "size": size,
                        "brouwer": entry, "seconds": round(dt, 1),
                        "gen_rows": [int(x) for x in rows]})

    out = Path(__file__).resolve().parent.parent / "results" / "codes_climb.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(results, indent=2))
    print(f"resultados: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
