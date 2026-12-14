"""EXP15: a fatia certa -- A=Preparata(256), B=4 palavras com cruzada>=5.

POR QUE ESTA E A ROTA DA REGRA 16
---------------------------------
O corte na ultima coordenada troca a condicao:
  dentro de A: d >= 6      (A = Preparata, ja fechado em exp13)
  dentro de B: d >= 6
  CRUZADA:     d >= 5      <-- UM A MENOS. E exatamente a folga que o corte
                                comprou: o bit da ultima coordenada contribui 1.

O exp14 testou 256+256 (cruzada 5 entre dois codigos de 256). Deu 4 -- barrado.
Mas 260 = 256 + 4 nao precisa de dois lados de 256. Precisa de:

    A = Preparata (256 palavras, d>=6)
    B = 4 palavras, d>=6 entre si, d>=5 de TODO A

Essa e uma condicao MAIS FRACA que a do exp08 (que pedia d>=6 de todo A, e deu
zero). Vale medir: o corte reduz a exigencia de 6 para 5 justamente para abrir
esta porta.

Medicao exata: calcular dist(w, A) para todo w em 2^16, filtrar >= 5, e procurar
4 palavras mutuamente a distancia >= 6 (conjunto independente exato por BnB).
Veredito final SEMPRE por `verify_code` no codigo de 17 bits montado.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.codes import verify_code


def load_preparata():
    p = Path(__file__).resolve().parent / "results" / "preparata16.json"
    return np.array(json.loads(p.read_text())["words"], dtype=np.uint64)


def distance_to_code(C: np.ndarray, n: int = 16) -> np.ndarray:
    allw = np.arange(1 << n, dtype=np.uint64)
    dmin = np.full(1 << n, n, dtype=np.int16)
    for c in C:
        np.minimum(dmin, np.bitwise_count(allw ^ c), out=dmin)
    return dmin


def max_independent(cand: np.ndarray, d: int = 6, budget: float = 120.0):
    m = len(cand)
    if m == 0:
        return []
    bits = []
    for i in range(m):
        dist = np.bitwise_count(cand ^ np.uint64(cand[i]))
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
    for i in range(len(best)):
        for j in range(i + 1, len(best)):
            if bits[best[i]] & (1 << best[j]):
                return []
    return [int(cand[i]) for i in best]


def main() -> int:
    print("=" * 76)
    print("EXP15 -- fatia por coordenada: A=Preparata, B com cruzada>=5")
    print("=" * 76)
    P = load_preparata()
    v0 = verify_code(P, 16, 6)
    print(f"A = Preparata: {v0.size} palavras, dmin={v0.min_distance}, {v0.status}")
    if v0.status != "VALID":
        return 1

    t0 = time.time()
    dA = distance_to_code(P)
    allw = np.arange(1 << 16, dtype=np.uint64)
    for cross in (5,):
        cand = allw[dA >= cross]
        print(f"\ncruzada >= {cross}: {len(cand)} candidatos em {time.time()-t0:.1f}s")
        if len(cand) == 0:
            print("  nenhum candidato: a rota esta barrada")
            continue
        extra = max_independent(cand, 6, budget=90.0)
        print(f"  maior conjunto interno d>=6: {len(extra)}")
        if not extra:
            continue
        # montar o codigo de 17 bits: A com ultimo bit 0, B com ultimo bit 1
        words = [int(w) << 1 for w in P] + [(w << 1) | 1 for w in extra]
        words = sorted(set(words))
        v = verify_code(words, 17, 6)
        print(f"  codigo 17 bits: {v.size} palavras, dmin={v.min_distance}, {v.status}")
        tag = ("RECORDE! supera 260" if v.status == "VALID" and v.size > 260
               else f"empata {260}" if v.status == "VALID" and v.size == 260
               else f"abaixo ({v.size} < 260)" if v.status == "VALID"
               else f"DESCARTADO ({v.reason})")
        print(f"  :: {tag}")
        out = Path(__file__).resolve().parent / "results" / "fatia17b.json"
        out.parent.mkdir(exist_ok=True)
        out.write_text(json.dumps({"cross": cross, "candidates": len(cand),
                                   "extra": extra, "size": v.size,
                                   "dmin": v.min_distance, "status": v.status,
                                   "verdict": tag}, indent=1))
        print(f"  resultados: {out}")
        if v.status == "VALID" and v.size >= 260:
            print("\nA FATIA PRODUZIU 260+ VERIFICADO.")
            return 0
    print("\nA fatia nao produziu 260. Reportar como negativo com custo.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
