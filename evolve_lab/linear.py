"""Busca de codigos lineares [n,k,d] sobre GF(2) com verificacao exata.

POR QUE ESTE MODULO EXISTE
--------------------------
A busca gulosa de `codes.py` achou 139 palavras onde o otimo conhecido e 260.
O motivo nao e o problema: e que os codigos bons sao LINEARES, e a busca
aleatoria uniforme nunca cai numa estrutura algebrica (probabilidade ~0).

Aqui o espaco de construcoes e o conjunto de matrizes geradoras k x n sobre
GF(2), na forma sistematica [I_k | A]. Isso tem 2^(k(n-k)) elementos -- para
[17,8] sao 2^72, grande o bastante para busca e pequeno o bastante para que
exista estrutura a ser achada.

A distancia minima de um codigo LINEAR e o menor peso de uma palavra NAO
NULA (propriedade algebrica, nao estatistica). Entao:
  - gerar codigo: 2^k palavras, via combinacao das linhas
  - verificar d:   min popcount das nao nulas -- EXATO, sem amostrar
  - conferir de novo com `verify_code` de codes.py (verificador independente)

O segundo verificador e o ponto: `verify_code` nao sabe que o codigo e
linear. Ele calcula todos os pares. Se os dois concordarem, ha duas
implementacoes independentes dizendo a mesma coisa.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from .codes import BROUWER, verify_code


def codebook(gen_rows: list[int], n: int) -> list[int]:
    """Todas as 2^k palavras do codigo gerado pelas linhas (GF(2))."""
    k = len(gen_rows)
    words = [0] * (1 << k)
    for m in range(1, 1 << k):
        low = m & -m
        i = low.bit_length() - 1
        words[m] = words[m ^ low] ^ gen_rows[i]
    return words


def systematic_random(k: int, n: int, rng: np.random.Generator) -> list[int]:
    """[I_k | A] com A aleatoria k x (n-k)."""
    r = n - k
    rows = []
    for i in range(k):
        row = 1 << i
        for j in range(r):
            if rng.integers(0, 2):
                row |= 1 << (k + j)
        rows.append(row)
    return rows


def min_weight(words: list[int]) -> int:
    """Menor peso entre as palavras nao nulas = distancia minima (linear)."""
    best = 1 << 30
    for w in words[1:]:
        pc = w.bit_count()
        if pc and pc < best:
            best = pc
            if best == 1:
                return 1
    return best


def search_linear(n: int, k: int, trials: int = 3000, seed: int = 0,
                  target_d: int | None = None) -> tuple[int, list[int]]:
    """Busca a matriz geradora com maior distancia minima."""
    rng = np.random.default_rng(seed)
    best_d, best_rows = 0, None
    for t in range(trials):
        rows = systematic_random(k, n, rng)
        words = codebook(rows, n)
        d = min_weight(words)
        if d > best_d:
            best_d, best_rows = d, rows
        if target_d is not None and best_d >= target_d:
            break
    return best_d, best_rows or []


def main() -> int:
    import sys
    import time

    print("=" * 78)
    print("Codigos LINEARES [n,k,d] sobre GF(2): busca + dupla verificacao")
    print("=" * 78)
    print("Espaco de construcao: matrizes geradoras sistematicas [I_k|A].")
    print("dmin de codigo linear = menor peso nao nulo (exato, nao amostrado).\n")

    # (n, k) alvos: procuramos d e comparamos 2^k com os bounds de Brouwer
    targets = [(16, 11, 4), (15, 10, 4), (17, 8, 6), (18, 9, 6)]
    if len(sys.argv) > 3:
        targets = [(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))]

    results = []
    for (n, k, want_d) in targets:
        t0 = time.time()
        d, rows = search_linear(n, k, trials=2000, seed=7, target_d=want_d)
        dt = time.time() - t0
        words = codebook(rows, n)
        size = len(words)

        # verificacao independente: codes.verify_code recalcula tudo par a par
        v = verify_code(words, n, max(1, d))

        print(f"--- n={n} k={k} ---")
        print(f"  busca {dt:.1f}s: dmin={d}  tamanho=2^{k}={size}")
        print(f"  verify_code (pares): {v.status} dmin={v.min_distance}")
        agree = (v.status == "VALID" and v.min_distance == d)
        print(f"  duas implementacoes concordam: {'SIM' if agree else 'NAO'}")

        lo = BROUWER.get((n, d), (None, None))[0] if d else None
        note = ""
        if lo is not None:
            note = ("RECORDE (supera bound publicado)" if size > lo
                    else "empata bound publicado" if size == lo
                    else f"abaixo do bound publicado ({lo})")
        print(f"  comparacao com Brouwer A2({n},{d})={BROUWER.get((n,d))}: {note or 'sem entrada'}")
        print()
        results.append({"n": n, "k": k, "d": d, "size": size,
                        "valid": agree, "brouwer": BROUWER.get((n, d)),
                        "seconds": round(dt, 1),
                        "gen_rows": [int(r) for r in rows]})

    out = Path(__file__).resolve().parent.parent / "results" / "codes_linear.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(results, indent=2))
    print(f"resultados: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
