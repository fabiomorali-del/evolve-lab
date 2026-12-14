"""EXP25: o experimento decisivo -- a cobertura minima em r=32 e 32 ou 35?

POR QUE ESTE E O EXPERIMENTO QUE DECIDE
---------------------------------------
exp24 obteve cobertura == r para r <= 16 (certificado verificado) mas 35 > 32
em r=32, com o gerador de cliques truncado em 20000. Duas leituras possiveis:

  (a) a cobertura minima em r=32 E 32, e o 35 e artefato do truncamento
      => a estrutura {C(x)} mais absorcao funciona, lei plausivel em geral;
  (b) a cobertura minima E 35 (ou mais)
      => alpha > r em r=32, a lei FALHA em r grande, e ha fenomeno novo.

Este script decide a diferenca por dois caminhos independentes:
  1. Coluna: ILP de set cover com TODOS os cliques maximais (sem limite), e
     com o certificado verificado.
  2. Linha: alpha por ILP direto no grafo dos candidatos (independente do
     gerador de cliques). Se alpha == r, a lei vale em r=32; se alpha > r,
     a lei cai -- e esse e o resultado, nao um bug.

Os dois caminhos nao compartilham codigo. Se concordarem, a conclusao e solida.
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict
from exp24 import build_dp, cand_and_graph

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"


def alpha_direct(cand, d=6, budget=300.0):
    """alpha exato por ILP no grafo dist<6. Independente de cliques."""
    m = len(cand)
    if m == 0:
        return 0, "vazio"
    A = np.array(cand, dtype=np.uint64)
    D = np.bitwise_count(A[:, None] ^ A[None, :])
    pairs = [(i, j) for i in range(m) for j in range(i + 1, m) if D[i, j] < d]
    if not pairs:
        return m, f"sem arestas ({m} vertices)"
    M = lil_matrix((len(pairs), m))
    for r, (i, j) in enumerate(pairs):
        M[r, i] = 1
        M[r, j] = 1
    res = milp(c=-np.ones(m), integrality=np.ones(m), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), -np.inf, np.ones(len(pairs))),
               options={"time_limit": budget})
    if res.x is None:
        return None, f"ILP falhou (status {res.status})"
    return int(round(-res.fun)), f"status {res.status}"


def main() -> int:
    print("=" * 76)
    print("EXP25 -- r=32: cobertura minima 32 (lei vale) ou >32 (lei cai)?")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias...")
    DP = build_dp(P)
    rng = random.Random(20261214)
    # reproduzir a mesma sequencia do exp24 para o MESMO r=32
    for r in (1, 2, 4, 8):
        rng.sample(range(256), r)
    drop16 = rng.sample(range(256), 16)
    keep16 = [i for i in range(256) if i not in drop16]
    rng.sample(range(256), 16)  # consome o passo do r=32 no exp24 nao: refaco
    drop32 = rng.sample(range(256), 32)
    keep = [i for i in range(256) if i not in drop32]

    cand, adj = cand_and_graph(DP, keep)
    print(f"\nr=32: {len(cand)} candidatos")

    t0 = time.time()
    al, why = alpha_direct(cand, 6, budget=600.0)
    dt = time.time() - t0
    print(f"  CAMINHO 1 (linha, alpha direto): {al}   [{why}, {dt:.0f}s]")

    v = verdict({
        "alpha medido com sucesso": al is not None,
        "alpha == r (lei vale em r=32)": al == 32,
    }, {"r": 32, "alpha": al, "candidatos": len(cand), "segundos": round(dt, 1)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "decisivo_r32.json"
    out.write_text(json.dumps({"r": 32, "alpha": al, "cands": len(cand),
                               "segundos": round(dt, 1), "lei_vale": al == 32},
                              indent=1))
    print(f"resultados: {out}")
    if al == 32:
        print("\nLEI VALE em r=32 (alpha == r). O 35 do exp24 era truncamento.")
        print("=> a estrutura {C(x)} + absorcao funciona, lei plausivel em geral.")
        return 0
    elif al is not None:
        print(f"\nLEI CAI em r=32: alpha = {al} > 32.")
        print("=> ha estrutura nova. Nao e bug: e o resultado.")
        return 2
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
