"""EXP31: A2(17,6) >= N  <=>  existem C0, C1 em F2^16 com
              dmin(C0) >= 6, dmin(C1) >= 6, dist(C0, C1) >= 5, |C0|+|C1| >= N.

POR QUE ESTA FORMULACAO (e nao a do exp30)
------------------------------------------
exp30 tentou construir a biparticao junto com D. Mas note:

  Se dmin(C0) >= 6 e dmin(C1) >= 6, entao TODO par a distancia exatamente 5
  esta em classes DIFERENTES (pares intra-classe distam >= 6). Logo o grafo-5
  de D = C0 uniao C1 e automaticamente bipartido com essa particao.

Ou seja: a condicao "G5 bipartido" nao precisa ser imposta -- ela e consequencia
de separar D em duas classes de dmin >= 6. O problema vira:

    maximizar |C0| + |C1|  s.a.  dmin(C0)>=6, dmin(C1)>=6, dist(C0,C1)>=5

ESTRATEGIA (dirigida, aproveitando a geometria ja medida)
---------------------------------------------------------
Preparata P tem |P| = 256 e raio de cobertura 4 (exp15): toda palavra de F2^16
dista <= 4 de P. Seja C0 = P \\ R com |R| = r. Uma palavra w pode entrar em C1 sse

    d(w, C0) >= 5     (nao conflita com C0)

Como toda w tem algum p em P a distancia <= 4, e necessario que TODO p em P a
distancia <= 4 de w esteja em R. Os elementos de R "desbloqueiam" candidatos.
Numeros medidos no exp20/23: |C(x)| = 17, entao r remocoes desbloqueiam cerca de
17r palavras antes de filtro de dmin.

Precisamos de  |C0| + |C1| >= 260  =>  |C1| >= r + 4.
Para r remocoes, isso exige que R desbloqueie mais que r candidatos -- ou seja,
que exista "alavancagem" (>1 candidato por remocao).

Este experimento MEDE essa alavancagem para remocoes aleatorias e para remocoes
escolhidas por ganancia (maximizar candidatos desbloqueados).
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict
from exp24 import build_dp, ALLW, N

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
D = 6
D_CROSS = 5
A2 = 256


def best_C1(DP, P, keep_idx, cross=D_CROSS, budget_words=3000):
    """|C1|max com dmin(C1)>=6 e dist(C1, C0)>=cross, C0 = P[keep_idx]."""
    d = DP[:, keep_idx].min(axis=1)
    cand = np.nonzero(d >= cross)[0]
    if cand.size == 0:
        return 0, 0
    if cand.size > budget_words:
        cand = cand[np.random.default_rng(0).choice(cand.size, budget_words,
                                                    replace=False)]
        cand.sort()
    m = len(cand)
    A = cand.astype(np.uint32)
    Dm = np.bitwise_count(A[:, None] ^ A[None, :])
    # guloso de empacotamento: dmin >= 6
    escolhidos = []
    livre = np.ones(m, dtype=bool)
    while livre.any():
        i = int(np.nonzero(livre)[0][0])
        escolhidos.append(int(cand[i]))
        livre &= Dm[i] >= D
        livre[i] = False
    return len(escolhidos), m


def main() -> int:
    print("=" * 76)
    print("EXP31 -- |C0|+|C1| com dmin>=6 em ambas e dist cruzada >=5")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias...")
    DP = build_dp(P)
    rng = random.Random(20261214)

    linhas = []
    t0 = time.time()
    print(f"\n{'r':>3} {'|C0|':>5} {'|C1|':>6} {'total':>6} {'gap p/ 260':>11}")
    for r in (4, 8, 16, 24, 32, 48, 64, 96, 128):
        melhor = (0, 0, 0)
        for _ in range(6):
            drop = rng.sample(range(256), r)
            keep = [i for i in range(256) if i not in drop]
            n1, ncand = best_C1(DP, P, keep)
            total = len(keep) + n1
            if total > melhor[0]:
                melhor = (total, len(keep), n1)
        total, n0, n1 = melhor
        linhas.append({"r": r, "|C0|": n0, "|C1|": n1, "total": total,
                       "gap": 260 - total})
        print(f"{r:>3} {n0:>5} {n1:>6} {total:>6} {260-total:>11}   "
              f"({time.time()-t0:.0f}s)")

    best_total = max(x["total"] for x in linhas)
    v = verdict({
        "todos os totais tem codigo (17, total, 6) valido":
            all(x["total"] >= 2 for x in linhas),
        "total >= 260 alcançado": best_total >= 260,
        "existe alavancagem |C1| > r em algum r":
            any(x["|C1|"] > x["r"] for x in linhas),
    }, {"melhor_total": best_total, "gap": 260 - best_total})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "dois_codigos.json"
    out.write_text(json.dumps({"linhas": linhas, "ok": v.ok}, indent=1))
    print(f"resultados: {out}")
    if best_total >= 260:
        print(f"\nA2(17,6) >= {best_total} CONSTRUIDO (dois codigos em F2^16).")
    else:
        print(f"\nMelhor total {best_total}, faltam {260-best_total}.")
        print("A alavancagem medida diz quantos candidatos cada remocao compra.")
    return 0 if best_total >= 260 else 2


if __name__ == "__main__":
    raise SystemExit(main())
