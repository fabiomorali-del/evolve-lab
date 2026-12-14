"""EXP16: remover palavras de Preparata para ABRIR buracos a distancia >= 5.

O QUE O exp15 PROVOU
--------------------
Com A = Preparata [16,256,6], existem ZERO palavras de 2^16 a distancia >= 5 de A.
Ou seja: o raio de cobertura de Preparata e <= 4. Todas as 65536 palavras estao
a distancia <= 4 de alguma palavra do codigo.

Consequencia: se |A| = 256, entao |B| = 0 no corte, e |C| = 256 < 260. A fatia
com A intacto esta BARRADA -- nao por falta de busca, por saturacao do espaco.

A ROTA QUE SOBRA (e ela existe por construcao)
----------------------------------------------
Se remover palavras de A, o raio de cobertura piora (aumenta) e abrem-se
buracos: palavras que ficam a distancia >= 5 do A reduzido. Entao:

    |A| = 256 - r    e    |B| = numero de admissiveis (>= 5 do A reduzido,
                                               d>=6 entre si)

Para bater 260 preciso |B| >= r + 4.

Medicao: para cada uma das 256 remocoes simples (r=1), contar admissiveis e o
maior conjunto mutuamente d>=6. Depois remocoes de 2, se preciso.
Custo: distance_to_code e O(65536 * |A|) vetorizado -- segundos.

Veredito SEMPRE por verify_code no codigo de 17 bits.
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


ALLW = np.arange(1 << 16, dtype=np.uint64)


def dist_to(C: np.ndarray) -> np.ndarray:
    d = np.full(1 << 16, 16, dtype=np.int16)
    for c in C:
        np.minimum(d, np.bitwise_count(ALLW ^ c), out=d)
    return d


def max_independent(cand: np.ndarray, d: int = 6, need: int = 5,
                    budget: float = 40.0):
    """Procura conjunto de ate `need` palavras mutuamente a distancia >= d."""
    m = len(cand)
    if m == 0:
        return []
    if m <= need:
        # testar tudo
        for i in range(m):
            for j in range(i + 1, m):
                if int(np.bitwise_count(cand[i] ^ cand[j])) < d:
                    return []
        return [int(x) for x in cand]
    bits = []
    for i in range(m):
        dist = np.bitwise_count(cand ^ cand[i])
        b = 0
        for j in np.nonzero(dist < d)[0]:
            if j != i:
                b |= 1 << int(j)
        bits.append(b)
    found: list[int] = []
    t_end = time.time() + budget

    def rec(P: int, cur: list[int]) -> bool:
        if time.time() > t_end:
            return False
        if len(cur) >= need:
            found.clear()
            found.extend(cur)
            return True
        if P == 0:
            if len(cur) > len(found):
                found.clear()
                found.extend(cur)
            return False
        low = P & -P
        v = low.bit_length() - 1
        if rec(P & ~low & ~bits[v], cur + [v]):
            return True
        return rec(P & ~low, cur)

    rec((1 << m) - 1, [])
    return [int(cand[i]) for i in found]


def build_and_check(A: np.ndarray, B: list[int], label: str):
    words = [int(w) << 1 for w in A] + [(w << 1) | 1 for w in B]
    words = sorted(set(words))
    v = verify_code(words, 17, 6)
    tag = ("RECORDE! supera 260" if v.status == "VALID" and v.size > 260
           else "empata 260" if v.status == "VALID" and v.size == 260
           else f"abaixo ({v.size})" if v.status == "VALID"
           else f"DESCARTADO ({v.reason})")
    print(f"  {label}: |A|={len(A)} |B|={len(B)} -> {v.size} palavras, "
          f"dmin={v.min_distance}, {v.status} :: {tag}")
    return {"label": label, "size_A": len(A), "size_B": len(B),
            "total": v.size, "dmin": v.min_distance, "status": v.status,
            "verdict": tag, "B": B}


def main() -> int:
    print("=" * 76)
    print("EXP16 -- abrir buracos em Preparata: |A|<256 com |B| compensando")
    print("=" * 76)
    P = load_preparata()
    d_full = dist_to(P)
    print(f"Preparata: {len(P)} palavras")
    print(f"raio de cobertura medido: {int(d_full.max())}  "
          f"(max sobre 2^16 da distancia minima ao codigo)")
    print(f"admissiveis com d>=5: {int((d_full >= 5).sum())}")

    results = []
    best = None
    t0 = time.time()
    for i in range(len(P)):
        A = np.delete(P, i)
        d = dist_to(A)
        cand = ALLW[d >= 5]
        if len(cand) == 0:
            continue
        extra = max_independent(cand, 6, need=5, budget=6.0)
        if len(extra) >= 1:
            r = build_and_check(A, extra, f"removida {int(P[i])}")
            results.append(r)
            if best is None or r["total"] > best["total"]:
                best = r
        if time.time() - t0 > 300:
            print("  (orcamento de tempo atingido)")
            break

    print(f"\ntempo: {time.time()-t0:.0f}s")
    out = Path(__file__).resolve().parent / "results" / "buracos17.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"cover_radius": int(d_full.max()),
                               "results": results}, indent=1))
    print(f"resultados: {out}")
    if best:
        print(f"\nmelhor: {best['total']} palavras ({best['verdict']})")
        if best["status"] == "VALID" and best["total"] >= 260:
            print("ALVO ALCANCADO E VERIFICADO.")
            return 0
    print("\nRemocao simples nao alcanca 260. Reportar negativo com custo.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
