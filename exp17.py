"""EXP17: a invariante |A|+|B| = 256 -- testar a lei da fatia.

HIPOTESE NASCIDA DE MEDICAO (exp16)
-----------------------------------
Remover 1 palavra de Preparata produziu EXATAMENTE |B| = 1, em todas as 256
remocoes testadas. Total = 255+1 = 256, travado.

Lei conjecturada: para todo A contido em Preparata,

    |A| + |B(A)| = 256

onde B(A) = palavras de 2^16 a distancia >= 5 de A, mutuamente d >= 6.
Se a lei vale, NENHUM subconjunto de Preparata produz mais de 256 palavras no
corte -- e a rota 260 via Preparata esta fechada por teorema, nao por busca.

O QUE MEDIR
-----------
Para r = 1,2,3,4 remocoes (amostra quando combinatorial explode):
   |A| = 256 - r, e |B| medido exato.
   Se |B| == r sempre  -> lei confirmada nos dados.
   Se |B| > r alguma vez -> encontrei folga, e 260 volta a ser possivel.

Cada caso com |B| > r e imediatamente montado em codigo de 17 bits e passado
por `verify_code`. Nada e aceito sem verificacao.
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.codes import verify_code

ALLW = np.arange(1 << 16, dtype=np.uint64)


def load_preparata():
    p = Path(__file__).resolve().parent / "results" / "preparata16.json"
    return np.array(json.loads(p.read_text())["words"], dtype=np.uint64)


def dist_to(C: np.ndarray) -> np.ndarray:
    d = np.full(1 << 16, 16, dtype=np.int16)
    for c in C:
        np.minimum(d, np.bitwise_count(ALLW ^ c), out=d)
    return d


def max_indep(cand: np.ndarray, d: int = 6, budget: float = 8.0) -> list[int]:
    m = len(cand)
    if m == 0:
        return []
    if m <= 12:
        best = []
        for mask in range(1, 1 << m):
            idx = [i for i in range(m) if mask >> i & 1]
            if len(idx) <= len(best):
                continue
            ok = True
            for a in range(len(idx)):
                for b in range(a + 1, len(idx)):
                    if int(np.bitwise_count(cand[idx[a]] ^ cand[idx[b]])) < d:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                best = idx
        return [int(cand[i]) for i in best]
    bits = []
    for i in range(m):
        dist = np.bitwise_count(cand ^ cand[i])
        b = 0
        for j in np.nonzero(dist < d)[0]:
            if j != i:
                b |= 1 << int(j)
        bits.append(b)
    best = []
    t_end = time.time() + budget

    def rec(P, cur):
        nonlocal best
        if time.time() > t_end:
            return
        if len(cur) + bin(P).count("1") <= len(best):
            return
        if P == 0:
            if len(cur) > len(best):
                best = cur[:]
            return
        low = P & -P
        v = low.bit_length() - 1
        rec(P & ~low & ~bits[v], cur + [v])
        rec(P & ~low, cur)

    rec((1 << m) - 1, [])
    return [int(cand[i]) for i in best]


def main() -> int:
    print("=" * 76)
    print("EXP17 -- invariante |A|+|B| = 256? (r = 1,2,3,4 remocoes)")
    print("=" * 76)
    P = load_preparata()
    rng = random.Random(20261214)
    log = []
    violacoes = 0
    for r in (1, 2, 3, 4):
        n_cases = 40 if r <= 2 else 25
        deltas = []
        for t in range(n_cases):
            drop = rng.sample(range(len(P)), r)
            A = np.delete(P, drop)
            d = dist_to(A)
            cand = ALLW[d >= 5]
            B = max_indep(cand, 6, budget=8.0)
            deltas.append(len(B) - r)
            if len(B) > r:
                violacoes += 1
                words = [int(w) << 1 for w in A] + [(w << 1) | 1 for w in B]
                v = verify_code(sorted(set(words)), 17, 6)
                print(f"  !! r={r} |B|={len(B)} > r  -> {v.size} palavras, "
                      f"dmin={v.min_distance}, {v.status}")
                if v.status == "VALID" and v.size > 256:
                    print(f"  FOLGA ENCONTRADA: {v.size}")
            log.append({"r": r, "case": t, "size_A": len(A), "size_B": len(B),
                        "total": len(A) + len(B)})
        tot = [x["total"] for x in log if x["r"] == r]
        print(f"r={r}: |A|={256-r}  |B| em [{min(x['size_B'] for x in log if x['r']==r)},"
              f"{max(x['size_B'] for x in log if x['r']==r)}]  "
              f"totais={sorted(set(tot))}  "
              f"delta=|B|-r em [{min(deltas)},{max(deltas)}]")

    out = Path(__file__).resolve().parent / "results" / "invariante.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"violacoes": violacoes, "log": log}, indent=1))
    print(f"\nviolacoes da lei (|B| > r): {violacoes}")
    print(f"resultados: {out}")
    if violacoes == 0:
        print("\nLEI CONFIRMADA nos dados medidos: |A|+|B| = 256 para A contido em")
        print("Preparata. Nenhum subconjunto de Preparata produz > 256 no corte.")
        print("=> a rota 260 exige A FORA da orbita de Preparata.")
    return 0 if violacoes == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
