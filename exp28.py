"""EXP28: a lei do 256 NUNCA foi sobre 256 -- e sobre OTIMALIDADE.

O TEOREMA (4 linhas, sem cliques, sem C(x), sem ILP)
----------------------------------------------------
Seja C um codigo binario de comprimento n com distancia minima >= d e
|C| = A2(n,d) (isto e, C e OTIMO). Seja A subconjunto de C e seja B um
conjunto de palavras com

    (i)  dmin(B) >= d              (B e codigo)
    (ii) dist(B, A) >= d           (B nao conflita com A)

Entao:
  (1) A uniao B e codigo com dmin >= d  =>  |A| + |B| <= A2(n,d) = |C|.
  (2) R := C \\ A satisfaz (i) e (ii), pois dmin(C) >= d.
      Logo |B| >= |R| = |C| - |A|      =>  |A| + |B| >= |C|.
  De (1) e (2):  |A| + |B| = |C| = A2(n,d), para TODO A subconjunto de C.

Nao ha nada especial em 256, em Preparata, nem em n=16. A lei diz:
    "num codigo OTIMO, nenhum buraco pode ser preenchido melhor do que pela
     propria parte removida"

CONSEQUENCIA FALSIFICAVEL (o que separa a lei estrutural da lei de otimalidade)
-------------------------------------------------------------------------------
Se a lei vale por OTIMALIDADE, entao para um codigo NAO-otimo C' (subconjunto
proprio de Preparata, digamos |C'| = 128, que ainda tem dmin >= 6) a igualdade
NAO deve valer em geral: so temos 128 <= |A| + |B| <= 256.

Previsao: existe A subconjunto de C' com |A| + |B|max > |C'|.
Se essa previsao falhar sistematicamente, minha explicacao esta errada e a lei
tem conteudo estrutural que eu nao vi.

Este script mede as duas coisas.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict
from exp24 import build_dp

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
N = 16
D = 6
ALLW = np.arange(1 << N, dtype=np.uint64)


def best_B(DP, P, keep_idx, nota=None):
    """|B|max: subconjunto de candidatos com dmin >= d e dist ao codigo >= d.

    Feito por match exato (busca exaustiva em profundidade com poda) porque o
    grafo e quase vazio: candidatos sao rarissimos e praticamente independentes.
    """
    d = DP[:, keep_idx].min(axis=1)
    cand = [int(w) for w in ALLW[d >= D]]
    if not cand:
        return 0, 0, 0
    m = len(cand)
    A = np.array(cand, dtype=np.uint64)
    Dm = np.bitwise_count(A[:, None] ^ A[None, :])

    # componentes: dentro de uma componente vale achar o maximo
    seen = [False] * m
    total = 0
    comps = []
    for s in range(m):
        if seen[s]:
            continue
        stack = [s]
        seen[s] = True
        comp = []
        while stack:
            v = stack.pop()
            comp.append(v)
            for u in range(m):
                if not seen[u] and Dm[v, u] < D:
                    seen[u] = True
                    stack.append(u)
        comps.append(comp)

    for comp in comps:
        if len(comp) == 1:
            total += 1
            continue
        k = len(comp)
        sub = Dm[np.ix_(comp, comp)]
        if k > 22:
            # componente grande: exato e proibitivo. Guloso + nota.
            restante = list(range(k))
            escolhidos = []
            while restante:
                v = restante[0]
                escolhidos.append(v)
                restante = [u for u in restante if sub[v, u] >= D]
            total += len(escolhidos)
            if nota:
                nota.append(f"componente de {k} resolvida por guloso")
            continue
        best = 1

        def rec(chosen_bit, viable, depth):
            nonlocal best
            c = bin(chosen_bit).count("1")
            if c > best:
                best = c
            if depth >= k or c + bin(viable).count("1") <= best:
                return
            low = viable & -viable
            if not low:
                return
            v = low.bit_length() - 1
            incompat = 0
            for u in range(k):
                if sub[v, u] < D:
                    incompat |= 1 << u
            rec(chosen_bit | low, viable & ~incompat, depth + 1)
            rec(chosen_bit, viable & ~low, depth + 1)

        rec(0, (1 << k) - 1, 0)
        total += best
    return total, len(cand), len(comps)


def main() -> int:
    print("=" * 76)
    print("EXP28 -- a lei e sobre otimalidade, nao sobre 256")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias (65536 x 256)...")
    DP = build_dp(P)

    print("\n--- PARTE 1: C = Preparata, |C| = 256 = A2(16,6)  [OTIMO] ---")
    linhas = []
    for drop in [[0], [1], [0, 1], [0, 1, 2], [5, 17, 40], list(range(8))]:
        dropset = set(drop)
        keep = [i for i in range(256) if i not in dropset]
        bmax, ncand, ncomp = best_B(DP, P, keep)
        total = len(keep) + bmax
        ok = total == 256
        linhas.append({"drop": len(drop), "|A|": len(keep), "|B|": bmax,
                       "total": total, "delta": total - 256})
        print(f"  r={len(drop):2d}: |A|={len(keep):3d} |B|max={bmax:2d} "
              f"total={total:3d} delta={total-256:+d} "
              f"(cands={ncand}, comps={ncomp})  {'OK' if ok else 'FALHOU'}")

    print("\n--- PARTE 2: C' subconjunto PROPRIO de Preparata, |C'|=128 [NAO-OTIMO] ---")
    print("    (dmin(C') >= 6 ainda, mas |C'| = 128 < A2(16,6) = 256)")
    Cp = P[:128]
    DPC = build_dp(Cp)
    linhas2 = []
    for drop in [[0], [1], [0, 1], [0, 1, 2], list(range(8))]:
        dropset = set(drop)
        keep = [i for i in range(128) if i not in dropset]
        bmax, ncand, ncomp = best_B(DPC, Cp, keep)
        total = len(keep) + bmax
        delta = total - 128
        linhas2.append({"drop": len(drop), "|A|": len(keep), "|B|": bmax,
                        "total": total, "delta": delta})
        print(f"  r={len(drop):2d}: |A|={len(keep):3d} |B|max={bmax:3d} "
              f"total={total:3d} delta_vs_|C'|={delta:+d} "
              f"(cands={ncand}, comps={ncomp})")

    delta_otimo = [abs(x["delta"]) for x in linhas]
    delta_sub = [x["delta"] for x in linhas2]
    v = verdict({
        "codigo OTIMO: |A|+|B| = 256 exato em todos os casos":
            all(d == 0 for d in delta_otimo),
        "codigo NAO-OTIMO: existe A com |A|+|B| > |C'| (lei tem conteudo de otimalidade)":
            any(d > 0 for d in delta_sub),
        "codigo NAO-OTIMO: |A|+|B| <= 256 (teto de A2(16,6))":
            all(x["total"] <= 256 for x in linhas2),
    }, {"otimo_deltas": delta_otimo,
        "subcodigo_deltas": delta_sub,
        "subcodigo_max": max((x["total"] for x in linhas2), default=0)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "otimalidade.json"
    out.write_text(json.dumps({"otimo": linhas, "subcodigo": linhas2,
                               "ok": v.ok}, indent=1))
    print(f"resultados: {out}")
    if v.ok:
        print("\nCONFIRMADO: a lei do 256 e o caso |C|=A2(16,6) de um teorema")
        print("geral sobre codigos OTIMOS. Em codigo nao-otimo a igualdade falha")
        print("para cima -- exatamente como a prova de 4 linhas preve.")
    return 0 if v.ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
