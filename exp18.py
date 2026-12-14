"""EXP18: a lei |A|+|B| = 256 quebra para r grande?

POR QUE ESTE TESTE
------------------
exp17 mediu delta = |B| - r = 0 em r=1..4 (130 casos). Mas o brute force de r=1
mostrou que ha 17 candidatos a distancia >=5, nao 1: o que limita |B| e que so
as palavras REMOVIDAS (que estavam no codigo) sao mutuamente a distancia >=6.

Isso sugere uma explicacao estrutural e, ao mesmo tempo, uma pergunta aberta:
se |A| cai muito, o conjunto de candidatos pode comecar a conter PA DRES
mutuas a distancia >=6 que nao estao em R. Se isso acontecer, |B| > r e o total
passa de 256 -- e a lei (e a rota barrada) cai.

Este experimento empurra r para 5..24 e mede delta. E o teste falsificavel da
lei: uma unica ocorrencia de delta > 0 derruba a conclusao do docs/07.

Amostragem: 12 casos por r (remocoes aleatorias, semente fixa).
BnB exato para |B|, com orcamento. Cada |B| > r vira codigo de 17 bits
verificado por `verify_code` imediatamente.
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


def max_indep(cand: np.ndarray, d: int = 6, budget: float = 10.0) -> list[int]:
    m = len(cand)
    if m == 0:
        return []
    bits = []
    for i in range(m):
        dist = np.bitwise_count(cand ^ cand[i])
        b = 0
        for j in np.nonzero(dist < d)[0]:
            if j != i:
                b |= 1 << int(j)
        bits.append(b)
    best: list[int] = []
    t_end = time.time() + budget

    def rec(P: int, cur: list[int]) -> None:
        nonlocal best
        if time.time() > t_end:
            return
        if len(cur) + bin(P).count("1") <= len(best):
            return
        if P == 0:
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
    print("EXP18 -- a lei |A|+|B| = 256 sobrevive a r grande? (r=5..24)")
    print("=" * 76)
    P = load_preparata()
    rng = random.Random(20261214)
    t0 = time.time()
    rows = []
    viol = 0
    for r in range(5, 25):
        per = 12 if r <= 12 else 6
        deltas, maxB, maxTotal = [], 0, 0
        for _ in range(per):
            drop = rng.sample(range(len(P)), r)
            A = np.delete(P, drop)
            d = dist_to(A)
            cand = ALLW[d >= 5]
            B = max_indep(cand, 6, budget=10.0)
            deltas.append(len(B) - r)
            maxB = max(maxB, len(B))
            maxTotal = max(maxTotal, len(A) + len(B))
            if len(B) > r:
                viol += 1
                words = [int(w) << 1 for w in A] + [(w << 1) | 1 for w in B]
                v = verify_code(sorted(set(words)), 17, 6)
                print(f"  !! r={r}: |B|={len(B)} > r -> {v.size} palavras, "
                      f"dmin={v.min_distance}, {v.status}")
        rows.append({"r": r, "|A|": 256 - r, "|B|max": maxB,
                     "total_max": maxTotal, "delta_max": max(deltas)})
        print(f"  r={r:2d}: |A|={256-r:3d}  |B|max={maxB:3d}  "
              f"total_max={maxTotal:3d}  delta_max={max(deltas)}")
        if time.time() - t0 > 1500:
            print("  (orcamento atingido)")
            break

    out = Path(__file__).resolve().parent / "results" / "lei_r5-24.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"violacoes": viol, "rows": rows}, indent=1))
    print(f"\nviolacoes (|B| > r): {viol}")
    print(f"tempo: {time.time()-t0:.0f}s")
    print(f"resultados: {out}")
    # BUG anterior: imprimia "sobrevive ate r=24" mesmo quando o orcamento
    # cortava o loop em r=9. O veredito tem de nomear o ULTIMO r MEDIDO,
    # nao o limite do range (R19: veredito nomeia o que foi de fato medido).
    ultimo = rows[-1]["r"] if rows else None
    if not rows:
        print("\nNENHUM caso medido. Sem veredito.")
        return 1
    if viol == 0:
        print(f"\nA LEI SOBREVIVE ate r={ultimo} ({len(rows)} valores de r medidos,"
              f" {sum(12 if x['r']<=12 else 6 for x in rows)} casos).")
        if ultimo < 24:
            print(f"  NAO testado: r={ultimo+1}..24 (orcamento). Nao afirmar cobertura.")
    else:
        print("\nA LEI QUEBRA. Investigar os casos acima: a rota 260 reabriu.")
    return 0 if viol == 0 else 2


if __name__ == "__main__":
    raise SystemExit(main())
