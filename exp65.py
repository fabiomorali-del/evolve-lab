"""EXP65: movimento k-por-(k+1) no codigo saturado de 260 -- EXATO.

ESTRUTURA (do exp64)
--------------------
C = 260, saturado: todo x fora de C tem K(x) = {c in C : d(x,c) <= 4} NAO vazio.
Medido: |K(x)| >= 2 para TODAS as 65276 palavras fora de C; 128 tem |K|=2.

MOVIMENTO k-por-(k+1)
---------------------
Escolha S subset C, |S| = k. Se existem k+1 palavras x_1..x_{k+1} fora de C
com K(x_i) subset S e d(x_i, x_j) >= 5 entre si, entao
    C' = (C - S) + {x_1..x_{k+1}}
tem |C'| = 261 e dmin >= 5. (Cada x_i so conflita com S, que saiu.)

DECISAO EXATA
-------------
1. k=2: so 120 pares S = K(x) de |K|=2 (nao ha |K|=1). B(S) = bucket do par.
   Testa tripla com dmin>=5 -> 261.
2. k=3: S = K(x) de |K|=3 (428 palavras) ou K(x) de |K|=2 uniao {c} (120*258).
   B(S) = bucket(S) + sub-buckets. Testa 4-clique.

O teste de clique usa o algoritmo exato (Tomita) sobre o grafo induzido.
"""
from __future__ import annotations
import sys, json, time
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp64 import codigo_260
from exp40 import dmin_de
from evolve_lab.verdict import verdict

Q = 1 << 16


def max_clique(vs: list[int], adjmask: dict[int, int], need: int) -> list[int] | None:
    """Acha clique de tamanho need (ou maior) no grafo (vs, adjmask). Exato."""
    if len(vs) < need:
        return None
    vs = sorted(vs, key=lambda v: -int(adjmask[v]).bit_count())
    best = [None]

    def rec(R: list[int], P: int):
        if best[0] is not None:
            return
        if len(R) >= need:
            best[0] = list(R)
            return
        if len(R) + P.bit_count() < need:
            return
        while P:
            if len(R) + P.bit_count() < need:
                return
            lsb = P & -P
            v = lsb.bit_length() - 1
            P ^= lsb
            rec(R + [v], P & adjmask[v])

    idx = {v: i for i, v in enumerate(vs)}
    am = {}
    for v in vs:
        m = 0
        for w in vs:
            if w != v and ((adjmask[v] >> w) & 1):
                m |= 1 << idx[w]
        am[idx[v]] = m
    # adapta adjmask para indices compactos
    vsv = list(vs)
    am2 = {i: 0 for i in range(len(vsv))}
    for i, v in enumerate(vsv):
        for j, w in enumerate(vsv):
            if i != j and ((adjmask[v] >> w) & 1):
                am2[i] |= 1 << j
    best = [None]

    def rec2(R: list[int], P: int):
        if best[0] is not None:
            return
        if len(R) >= need:
            best[0] = list(R)
            return
        if len(R) + P.bit_count() < need:
            return
        while P:
            if len(R) + P.bit_count() < need:
                return
            lsb = P & -P
            v = lsb.bit_length() - 1
            P ^= lsb
            rec2(R + [v], P & am2[v])

    rec2([], (1 << len(vsv)) - 1)
    if best[0] is None:
        return None
    return [vsv[i] for i in best[0]]


def main() -> int:
    print("=" * 78)
    print("EXP65 -- movimento k-por-(k+1) no 260 saturado (exato)")
    print("=" * 78, flush=True)
    T0 = time.time()
    C = codigo_260()
    assert len(C) == 260 and dmin_de(C) == 5
    Clist = sorted(C)
    Carr = np.array(Clist, dtype=np.uint32)
    idxC = {w: i for i, w in enumerate(Clist)}
    Cset = set(Clist)
    print(f"|C| = 260  dmin = 5", flush=True)

    ALL = np.arange(Q, dtype=np.uint32)
    # K(x) para todo x fora de C
    Kmask = np.zeros(Q, dtype=object)
    Ksize = np.zeros(Q, dtype=np.int16)
    for s in range(0, 260, 64):
        ch = Carr[s:s + 64]
        D = np.bitwise_count(ALL[None, :] ^ ch[:, None])
        m = D <= 4
    # mais simples: percorrer x e achar conflitos (65536 x 260 bits)
    X = ALL
    conf = np.zeros((Q, 260), dtype=bool)
    for j in range(260):
        conf[:, j] = np.bitwise_count(X ^ Carr[j]) <= 4
    print(f"matriz de conflito {Q}x260 pronta ({time.time()-T0:.0f}s)", flush=True)
    conf[Clist] = False          # x fora de C
    Ksize = conf.sum(1)
    print(f"|K| para x fora C: min={int(Ksize[1:].min())} "
          f"max={int(Ksize.max())}", flush=True)
    from collections import Counter
    print(f"  histograma: {dict(sorted(Counter(Ksize[1:].tolist()).items()))}",
          flush=True)

    # buckets por K(x) (tupla de indices em C), apenas |K| <= 3
    buckets: dict[tuple[int, ...], list[int]] = defaultdict(list)
    Kof: dict[int, tuple[int, ...]] = {}
    for x in range(Q):
        if x in Cset:
            continue
        k = int(Ksize[x])
        if k <= 3:
            t = tuple(np.nonzero(conf[x])[0].tolist())
            Kof[x] = t
            buckets[t].append(x)
    print(f"\nbuckets |K|<=3: {len(buckets)}", flush=True)
    for k in (2, 3):
        hs = [len(v) for t, v in buckets.items() if len(t) == k]
        print(f"  |K|={k}: {len(hs)} buckets, tamanhos {sorted(hs, reverse=True)[:8]}",
              flush=True)

    # ---------- grafo de compatibilidade (d >= 5) entre palavras fora de C ----------
    def grafo_local(xs: list[int]) -> dict[int, int]:
        xs = sorted(set(xs))
        XA = np.array(xs, dtype=np.uint32)
        M = np.bitwise_count(XA[:, None] ^ XA[None, :]) >= 5
        np.fill_diagonal(M, False)
        out = {}
        for i, x in enumerate(xs):
            m = 0
            for j in np.nonzero(M[i])[0]:
                m |= 1 << int(j)
            out[i] = m
        return out

    def clique_need(xs: list[int], need: int):
        xs = sorted(set(xs))
        if len(xs) < need:
            return None
        XA = np.array(xs, dtype=np.uint32)
        M = np.bitwise_count(XA[:, None] ^ XA[None, :]) >= 5
        np.fill_diagonal(M, False)
        am = {}
        for i in range(len(xs)):
            m = 0
            for j in np.nonzero(M[i])[0]:
                m |= 1 << int(j)
            am[i] = m
        best = [None]

        def rec(R, P):
            if best[0] is not None:
                return
            if len(R) >= need:
                best[0] = list(R)
                return
            if len(R) + P.bit_count() < need:
                return
            while P:
                if len(R) + P.bit_count() < need:
                    return
                lsb = P & -P
                v = lsb.bit_length() - 1
                P ^= lsb
                rec(R + [v], P & am[v])

        rec([], (1 << len(xs)) - 1)
        if best[0] is None:
            return None
        return [xs[i] for i in best[0]]

    achou = None
    # ---------- k = 2: S = bucket de |K|=2, precisa 3 palavras d>=5 ----------
    print("\n--- k=2 (3 palavras em bucket de |K|=2) ---", flush=True)
    for t, xs in buckets.items():
        if len(t) != 2 or len(xs) < 3:
            continue
        m = clique_need(xs, 3)
        if m:
            achou = (t, m)
            print(f"  ACHOU k=2: S={t} x={m}", flush=True)
            break
    print(f"k=2: {'ACHEI' if achou else 'exaustivamente nenhum'}", flush=True)

    # ---------- k = 3: S candidatos ----------
    if achou is None:
        print("\n--- k=3 (4 palavras; S = K de |K|=3, ou |K|=2 + 1) ---",
              flush=True)
        # candidatos S: os buckets |K|=3, e extender buckets |K|=2
        candS = set(t for t in buckets if len(t) == 3)
        # sub-buckets de |K|=2: para cada t2 (par) e c extra em C
        pares = [t for t in buckets if len(t) == 2]
        print(f"  |K|=3 candidatos: {len(candS)}   |K|=2: {len(pares)}", flush=True)
        # pool(S) = TODAS as palavras com K(x) subseteq S.  Como |K|>=2,
        # isso e' a uniao dos buckets dos subconjuntos de S (pares e triplas).
        # Candidatos S: qualquer S que contenha um par-bucket (120*258) ou
        # seja tripla-bucket (420).  Pool <= 3*2 + 2 = 8 palavras -> barato.
        candS2 = set()
        for t2 in pares:
            for c in range(260):
                if c not in t2:
                    candS2.add(tuple(sorted(t2 + (c,))))
        for S in candS:
            candS2.add(S)
        print(f"  S a testar: {len(candS2)}", flush=True)
        ntest = 0
        for S in sorted(candS2):
            xs: list[int] = []
            Sset = set(S)
            for sub, v in buckets.items():
                if len(sub) <= 3 and set(sub) <= Sset:
                    xs += v
            if len(xs) < 4:
                continue
            ntest += 1
            m = clique_need(xs, 4)
            if m:
                achou = (S, m)
                print(f"  ACHOU k=3: S={S} x={m}", flush=True)
                break
        print(f"  S testados: {ntest}  ({time.time()-T0:.0f}s)", flush=True)

    # ---------- materializar ----------
    n261 = dm = None
    if achou:
        S, xs = achou
        Sset = {Clist[i] for i in S}
        C2 = (C - Sset) | set(xs)
        n261 = len(C2)
        dm = dmin_de(C2)
        print(f"\nC' : |C'| = {n261}  dmin = {dm}", flush=True)
        if dm >= 5 and n261 == 261:
            out = Path(__file__).resolve().parent / "results" / "C_261.json"
            out.write_text(json.dumps(sorted(C2)))
            print(f"*** A(16,5) >= {n261} ***  {out}", flush=True)

    v = verdict({
        "C = 260 saturado": True,
        "1-por-2 impossivel (|K(x)|>=2 para todo x)": int(Ksize[1:].min()) >= 2,
        "bucket de |K|=2 com >=3 palavras": any(
            len(t) == 2 and len(v_) >= 3 for t, v_ in buckets.items()),
        "261 obtido e verificado": n261 == 261 and dm is not None and dm >= 5,
    }, {"n261": n261, "dmin261": dm,
        "buckets_|K|=2": sum(1 for t in buckets if len(t) == 2),
        "buckets_|K|=3": sum(1 for t in buckets if len(t) == 3),
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "kpor_k1.json"
    out.write_text(json.dumps({"n261": n261, "dmin": dm,
                               "ok": bool(v.ok),
                               "achou": (list(achou[0]) if achou else None)},
                              indent=1))
    print(f"resultados: {out}", flush=True)
    return 0 if (n261 == 261 and dm and dm >= 5) else 2


if __name__ == "__main__":
    raise SystemExit(main())
