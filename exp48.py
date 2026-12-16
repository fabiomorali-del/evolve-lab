"""EXP48: deleted ancestors com o solver VALIDADO (exp44.min_conflicts).

Por que nao breakout: exp47 implementou breakout do zero e falhou o controle
(NAO_CONVERGIU em 180s). min-conflicts (exp44) resolveu o mesmo controle em
68.8s com 600k passos. Regra: nao troque um solver validado por um novo na
mesma rodada; use o validado com deadline.

A UNICA diferenca conceitual em relacao ao exp46/47:
  A = {u : dominio[u] vazio}  (provado pela condicao 2, sem busca)
  falha de busca => status NAO_CONVERGIU (transparente), nunca deleta

|C| = |N| - |A| + |D|
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from exp40 import constroi_N, dmin_de, FULL
from exp44 import computa_E4, dominios, kernel_tr
from evolve_lab.verdict import verdict


def resolve_minc(Elist, Dlist, rng, deadline_s=200.0):
    """min-conflicts com deadline. Devolve (fmap, A, status)."""
    dom = dominios(Elist, Dlist)
    A = {u for u, d in dom.items() if not d}
    E = [u for u in Elist if u not in A]
    if not E:
        return {}, A, "TRIVIAL"
    n = len(E)
    Earr = np.array(E, dtype=np.uint32)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
    ii, jj = np.nonzero(np.triu(De == 6, 1))
    supp = (Earr[ii] ^ Earr[jj]).astype(np.uint32)
    P = len(ii)
    domlist = [sorted(dom[u]) for u in E]
    adj = [[] for _ in range(n)]
    for k in range(P):
        i, j = int(ii[k]), int(jj[k])
        adj[i].append((j, int(supp[k])))
        adj[j].append((i, int(supp[k])))

    t0 = time.time()

    def conflitos(f):
        ci = np.array([f[i] for i in ii])
        cj = np.array([f[j] for j in jj])
        return (((supp >> ci) & 1) & ((supp >> cj) & 1) & (ci != cj))

    while time.time() - t0 < deadline_s:
        f = [domlist[i][rng.randrange(len(domlist[i]))] for i in range(n)]
        for _steps in range(25_000):
            v = conflitos(f)
            if not v.any():
                return {E[i]: f[i] for i in range(n)}, A, "SAT"
            idx = np.nonzero(v)[0]
            k = int(idx[rng.randrange(len(idx))])
            var = int(ii[k]) if rng.random() < 0.5 else int(jj[k])
            if rng.random() < 0.25:
                f[var] = domlist[var][rng.randrange(len(domlist[var]))]
            else:
                best_c, best_v = None, None
                for c in domlist[var]:
                    vv = 0
                    for (j, s) in adj[var]:
                        cj = f[j]
                        if cj != c and ((s >> c) & 1) and ((s >> cj) & 1):
                            vv += 1
                    if best_v is None or vv < best_v:
                        best_v, best_c = vv, c
                f[var] = best_c
            if time.time() - t0 >= deadline_s:
                break
    return None, A, "NAO_CONVERGIU"


def constroi_geral(Nlist, Elist, Dlist, fmap, A):
    Es = set(Elist)
    C = set(w for w in Nlist if w not in Es and w not in A)
    for u, c in fmap.items():
        C.add(u ^ (1 << c))
    C |= set(Dlist)
    return C


def main() -> int:
    print("=" * 78)
    print("EXP48 -- deleted ancestors |C| = |N| - |A| + |D| (min-conflicts)")
    print("=" * 78, flush=True)
    T0 = time.time()
    rng = random.Random(20261214)
    Ngeo, L = constroi_N()
    Nlist = sorted(Ngeo)
    print(f"|N| = {len(Nlist)}  dmin = {dmin_de(Nlist)}", flush=True)

    h = sum(1 << p for p in range(16) if (p >> 2) in (0, 1))
    Dpaper = [0, h, FULL ^ h, FULL]
    E0 = computa_E4(Nlist, Dpaper)
    t1 = time.time()
    f0, A0, st0 = resolve_minc(E0, Dpaper, rng, deadline_s=240)
    print(f"\nCONTROLE: {st0} |A|={len(A0)} ({time.time()-t1:.0f}s)", flush=True)
    ok_ctrl = False
    if f0 is not None:
        C0 = constroi_geral(Nlist, E0, Dpaper, f0, A0)
        dm0 = dmin_de(C0)
        print(f"  |C| = {len(C0)}  dmin = {dm0}", flush=True)
        ok_ctrl = (len(C0) == 260 and dm0 >= 5)
        print(f"  CONTROLE: {'OK (260)' if ok_ctrl else 'FALHOU'}", flush=True)
    if not ok_ctrl:
        print("controle falhou -- nao extrapolo.", flush=True)
        print(verdict({"controle 260 com A vazio": False}, {}).render())
        return 2

    ker = kernel_tr(Ngeo)
    w8 = [z for z in ker if bin(z).count("1") == 8]
    print(f"\n|Ker_tr| = {len(ker)}   peso-8: {len(w8)}", flush=True)
    print(f"{'|D|':>4} {'|E4|':>5} {'|A|':>4} {'|C|':>5} {'dmin':>5}  status",
          flush=True)
    print("-" * 78, flush=True)

    resultados = []
    melhor = (0, None, None)
    for k in (5, 6, 8, 10, 12, 14, 16, 20):
        Dk = w8[:k]
        Elist = computa_E4(Nlist, Dk)
        t1 = time.time()
        f, A, st = resolve_minc(Elist, Dk, rng, deadline_s=200)
        dt = time.time() - t1
        if f is None:
            print(f"{k:4d} {len(Elist):5d} {len(A):4d} {'?':>5} {'?':>5}  {st} "
                  f"({dt:.0f}s)", flush=True)
            resultados.append({"k": k, "|E4|": len(Elist), "|A|": len(A),
                               "status": st})
            continue
        C = constroi_geral(Nlist, Elist, Dk, f, A)
        dm = dmin_de(C)
        n = len(C)
        mark = "  <== MELHOR" if dm >= 5 and n > melhor[0] else ""
        print(f"{k:4d} {len(Elist):5d} {len(A):4d} {n:5d} {dm:5d}  {st} "
              f"({dt:.0f}s){mark}", flush=True)
        resultados.append({"k": k, "|E4|": len(Elist), "|A|": len(A),
                           "|C|": n, "dmin": dm, "status": st})
        if dm >= 5 and n > melhor[0]:
            melhor = (n, sorted(C), k)

    nb, Cb, kb = melhor
    print(f"\nMELHOR: |C| = {nb}  (|D|={kb})", flush=True)
    v = verdict({
        "controle 260 com A vazio": ok_ctrl,
        "A(16,5) >= 261 via deleted ancestors": nb >= 261,
        "codigo final verificado dmin >= 5": nb > 0,
    }, {"melhor": nb, "k": kb, "segundos": round(time.time() - T0, 1),
        "por_k": [(r["k"], r.get("|C|"), r.get("dmin"), r.get("|A|"),
                   r.get("status")) for r in resultados]})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "deleted_anc.json"
    out.write_text(json.dumps({"melhor": nb, "k": kb, "por_k": resultados,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    if Cb:
        cp = Path(__file__).resolve().parent / "results" / f"C_{nb}.json"
        cp.write_text(json.dumps(Cb))
        print(f"codigo salvo: {cp}", flush=True)
    return 0 if nb >= 261 else 2


if __name__ == "__main__":
    raise SystemExit(main())
