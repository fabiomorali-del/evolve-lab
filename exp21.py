"""EXP21: alpha exato por ILP (sem orcamento) -- a lei vale mesmo com c4>=2?

LACUNA ENCONTRADA NA PROVA DO exp20
-----------------------------------
exp20 provou: {w : dist(w, A) >= 5} contem C(x) = {x} uniao esfera-1 (17 pontos,
diametro 2) para cada x removido.

Mas palavras com c4(w) >= 2 (dentro de 4 de DOIS codewords) tambem sao
candidatas quando seus codewords proximos estao todos em R. E o exp18 media
alpha com BnB de 10s de orcamento -- podia subestimar.

Este script resolve alpha EXATAMENTE por ILP (scipy.optimize.milp, HiGHS):
  max sum x_i  s.a.  x_i + x_j <= 1  para todo par com dist < 6,
                    x_i em {0,1}.
Sem orcamento, sem heuristica. Se alpha > r em algum caso, a lei cai e ha
recorde a cacar. Se alpha == r em todos, a lei ganha o caso c4>=2.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

ALLW = np.arange(1 << 16, dtype=np.uint64)


def dist_to(C: np.ndarray) -> np.ndarray:
    d = np.full(1 << 16, 16, dtype=np.int16)
    for c in C:
        np.minimum(d, np.bitwise_count(ALLW ^ c), out=d)
    return d


def alpha_ilp(cand: list[int], d: int = 6) -> int:
    m = len(cand)
    if m == 0:
        return 0
    A = np.array(cand, dtype=np.uint64)
    D = np.bitwise_count(A[:, None] ^ A[None, :])
    pairs = [(i, j) for i in range(m) for j in range(i + 1, m) if D[i, j] < d]
    if not pairs:
        return m
    M = lil_matrix((len(pairs), m))
    for r, (i, j) in enumerate(pairs):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(c=-np.ones(m), integrality=np.ones(m),
               bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(),
                                            -np.inf, np.ones(len(pairs))))
    if not res.success:
        return -1
    return int(round(-res.fun))


def main() -> int:
    print("=" * 76)
    print("EXP21 -- alpha EXATO por ILP; a lei sobrevive ao caso c4>=2?")
    print("=" * 76)
    P = np.array(json.loads(
        (Path(__file__).resolve().parent / "results" / "preparata16.json").read_text()
    )["words"], dtype=np.uint64)
    rng = random.Random(20261214)
    bad = 0
    rows = []
    for r in (1, 2, 3, 4, 6, 8, 12, 16, 20, 24, 32, 48, 64):
        for _ in range(3):
            drop = rng.sample(range(len(P)), r)
            A = np.delete(P, drop)
            d = dist_to(A)
            cand = [int(w) for w in ALLW[d >= 5]]
            al = alpha_ilp(cand, 6)
            rows.append({"r": r, "cands": len(cand), "alpha": al})
            flag = "  <-- LEI CAIU" if al > r else ""
            if al > r:
                bad += 1
            print(f"  r={r:2d} |A|={256-r:3d}  candidatos={len(cand):4d}  "
                  f"alpha_ILP={al:2d}{flag}")

    v = verdict({"alpha == r em todos os casos (lei)": bad == 0},
                {"casos": len(rows), "violacoes": bad,
                 "r_medidos": sorted(set(x["r"] for x in rows))})
    print()
    print(v.render())
    out = Path(__file__).resolve().parent / "results" / "alpha_ilp.json"
    out.write_text(json.dumps({"violacoes": bad, "rows": rows}, indent=1))
    print(f"resultados: {out}")
    return 0 if bad == 0 else 2


if __name__ == "__main__":
    raise SystemExit(main())
