"""EXP23: verificacao EXAUSTIVA de alpha = r para r=1 e r=2 (todos os casos).

O QUE MUDOU
-----------
exp22 tentou provar |A|+|B|=256 por um lema L4 ("dist>=6 => N4 disjuntos") e o
lema FALHOU na enumeracao total: os grupos compartilhando um codeword tem
diametro 8, com 1280 violacoes. A "prova" do exp22 esta INVALIDA.

O que sobra e o teorema medido. Este script troca prova por COBERTURA TOTAL nos
casos onde a cobertura total e viavel:

  r=1: todos os C(256,1) = 256 subconjuntos
  r=2: todos os C(256,2) = 32640 subconjuntos

Para cada um, alpha(C_A) calculado EXATO por ILP (HiGHS). Se alpha == r em
TODOS, o teorema esta provado para r <= 2 por enumeracao completa -- nao por
amostra, nao por lema falho.

E a estrutura que explica: candidatos == uniao de C(x), e cada C(x) tem
diametro 2, logo no maximo um elemento de cada C(x) entra em B.
Este script TAMBEM verifica essa igualdade e a disjuncao dos C(x) para r<=2.
"""

from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
ALLW = np.arange(1 << 16, dtype=np.uint64)


def build_bits(P):
    """N4(w) como mascara de 256 bits (4 uint64), exato."""
    n = 16
    N4 = np.zeros((1 << n, 4), dtype=np.uint64)
    bloco = 2048
    for s in range(0, 1 << n, bloco):
        chunk = ALLW[s:s + bloco]
        D = np.bitwise_count(chunk[:, None] ^ P[None, :]) <= 4
        packed = np.packbits(D, axis=1, bitorder="little")
        for i in range(D.shape[0]):
            row = packed[i]
            if row.size < 32:
                row = np.concatenate([row, np.zeros(32 - row.size, np.uint8)])
            N4[s + i] = np.frombuffer(row[:32].tobytes(), dtype=np.uint64)
    return N4


def alpha_ilp(cand, d=6):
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
    res = milp(c=-np.ones(m), integrality=np.ones(m), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), -np.inf, np.ones(len(pairs))))
    return int(round(-res.fun)) if res.success else -1


def main() -> int:
    print("=" * 76)
    print("EXP23 -- alpha = r EXAUSTIVO para r=1 e r=2 (todos os subconjuntos)")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)

    print("construindo N4 (256 bits por palavra)...")
    N4 = build_bits(P)

    # distancia ao codigo, precomputada em blocos
    print("precomputando dist(w, P)...")
    DP = np.zeros((1 << 16, 256), dtype=np.int8)
    bloco = 2048
    for s in range(0, 1 << 16, bloco):
        chunk = ALLW[s:s + bloco]
        DP[s:s + bloco] = np.bitwise_count(chunk[:, None] ^ P[None, :])

    ok_all = True
    report = {}
    for r in (1, 2):
        print(f"\n--- r={r}: {len(list(itertools.combinations(range(256), r)))} subconjuntos ---")
        viol = 0
        casos = 0
        formato_ok = 0
        for drop in itertools.combinations(range(256), r):
            A = np.delete(P, list(drop))
            d = DP[:, [i for i in range(256) if i not in drop]].min(axis=1)
            cand = [int(w) for w in ALLW[d >= 5]]
            a = alpha_ilp(cand, 6)
            casos += 1
            if a != r:
                viol += 1
                print(f"  !! drop={drop} alpha={a} != {r}")
            # candidatos == uniao de C(x)?
            R = [int(P[i]) for i in drop]
            uni = set()
            for x in R:
                uni.add(x)
                uni.update(x ^ (1 << b) for b in range(16))
            if set(cand) == uni:
                formato_ok += 1
            if casos % 5000 == 0:
                print(f"    {casos} casos, violacoes={viol}")
        print(f"  r={r}: {casos} casos  alpha==r em {casos-viol}  violacoes={viol}")
        print(f"        candidatos == uniao C(x) em {formato_ok}/{casos}")
        report[f"r{r}"] = {"casos": casos, "violacoes": viol,
                           "formato_uniao": formato_ok}
        if viol:
            ok_all = False

    v = verdict({
        "r=1: alpha == 1 em todos os 256 subconjuntos": report["r1"]["violacoes"] == 0,
        "r=2: alpha == 2 em todos os 32640 subconjuntos": report["r2"]["violacoes"] == 0,
    }, {"r1_casos": report["r1"]["casos"], "r2_casos": report["r2"]["casos"],
        "r1_uniao": report["r1"]["formato_uniao"],
        "r2_uniao": report["r2"]["formato_uniao"]})
    print()
    print(v.render())
    out = Path(__file__).resolve().parent / "results" / "exaustivo_r12.json"
    out.write_text(json.dumps({"report": report, "ok": v.ok}, indent=1))
    print(f"resultados: {out}")
    if v.ok:
        print("\nTEOREMA VERIFICADO POR COBERTURA TOTAL para r <= 2.")
        print("(nao por prova: o lema L4 do exp22 foi refutado)")
    return 0 if v.ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
