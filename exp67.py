"""EXP67: hierarquia de quocientes com busca de clique ALVO (heuristica).

exp66 fez o j=5 exato (omega=8, |C|=256, verificado). Para j<=4 o grafo passa
de 4096 vertices e o max-clique exato e' caro -- e nao preciso do maximo, so de
UM clique grande o bastante para bater 260. Entao:

  1. mede |D| e densidade no grafo local (barato)
  2. busca heuristica de clique (greedy randomizado + reparo = ILS curto)
  3. se o clique achado der |C| > 260, VERIFICA dmin por forca bruta
     (um limite inferior valido de A(16,5) nao precisa de otimalidade)

Alvos: j=4 precisa omega>=17 (272); j=3 precisa omega>=33 (264);
       j=2 precisa omega>=66 (264); j=1 precisa omega>=131 (262).
"""
from __future__ import annotations
import sys, json, time, random
from pathlib import Path
from itertools import combinations
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import dmin_de
from exp60 import carrega_N
from evolve_lab.verdict import verdict

NI = 1 << 16
ALVO = {5: 9, 4: 17, 3: 33, 2: 66, 1: 131}


def cosets(Kp, verbose=False):
    Karr = np.array(Kp, dtype=np.uint32)
    ksz = len(Kp)
    cid = np.full(NI, -1, dtype=np.int64)
    reps, pesos = [], []
    for w in range(NI):
        if cid[w] != -1:
            continue
        mem = w ^ Karr
        reps.append(w)
        pesos.append(int(np.bitwise_count(mem).min()))
        cid[mem] = len(reps) - 1
    return np.array(reps, dtype=np.uint32), np.array(pesos), cid, ksz


def grafo_local(Kp):
    rp, cw, cid, ksz = cosets(Kp)
    zc = int(cid[0])
    D = np.nonzero(cw >= 5)[0]
    m = len(D)
    if m < 2:
        return None
    rpd = rp[D]
    sub = np.zeros((m, m), dtype=bool)
    for i in range(m):
        sub[i] = cw[cid[rpd ^ rpd[i]]] >= 5
        sub[i, i] = False
    return {"m": m, "sub": sub, "D": D, "rp": rp, "cw": cw, "cid": cid,
            "zc": zc, "ksz": ksz}


def clique_alvo(g, alvo: int, rng: random.Random, iters: int = 4000):
    """Greedy randomizado + reparo; devolve lista de indices locais."""
    m, sub = g["m"], g["sub"]
    graus = sub.sum(1)
    ordem = np.argsort(-graus)
    melhor: list[int] = []
    for it in range(iters):
        S: list[int] = []
        cand = list(range(m))
        rng.shuffle(cand)
        cand.sort(key=lambda v: -int(graus[v]))
        # greedy com ruido
        for v in cand:
            ok = True
            for u in S:
                if not sub[u, v]:
                    ok = False
                    break
            if ok:
                S.append(v)
                if len(S) >= alvo:
                    return S
        if len(S) > len(melhor):
            melhor = list(S)
    return melhor


def monta(sel_local, g):
    D, rp, cid, zc = g["D"], g["rp"], g["cid"], g["zc"]
    Kp = g["Kp"]
    Karr = np.array(Kp, dtype=np.uint32)
    C = set()
    for c in [zc] + [int(D[i]) for i in sel_local]:
        base = int(rp[c])
        C |= {int(base ^ int(k)) for k in Karr}
    return C


def main() -> int:
    print("=" * 78)
    print("EXP67 -- hierarquia de quocientes: busca de clique alvo")
    print("=" * 78, flush=True)
    T0 = time.time()
    rng = random.Random(20261216)

    Ncod, _ = carrega_N()
    Nset = set(Ncod)
    K = sorted(z for z in range(NI) if {w ^ z for w in Nset} == Nset)
    base, span = [], {0}
    for v in K:
        if v and v not in span:
            base.append(v)
            span |= {x ^ v for x in span}
    print(f"K = RM(1,4)  {len(K)} palavras  base {len(base)}", flush=True)

    res = []
    melhor = (256, None, None, None, 5)

    for j in (5, 4, 3, 2, 1):
        subs, seen = [], set()
        for comb in combinations(base, j):
            sp = {0}
            for v in comb:
                sp |= {x ^ v for x in sp}
            if len(sp) != (1 << j):
                continue
            key = tuple(sorted(sp))
            if key in seen:
                continue
            seen.add(key)
            subs.append(list(key))
        print(f"\n--- j={j}: {len(subs)} subespacos distintos, "
              f"alvo omega={ALVO[j]} (|C|={2**j*ALVO[j]}) ---", flush=True)
        t_j = time.time()
        melhor_j = (0, None, None, None)
        for si, Kp in enumerate(subs):
            g = grafo_local(Kp)
            if g is None:
                continue
            g["Kp"] = Kp
            m, sub = g["m"], g["sub"]
            dens = float(sub.sum()) / (m * (m - 1)) if m > 1 else 0
            if si < 2:
                print(f"  sub{si}: |K'|={len(Kp)} cosets={NI//len(Kp)} "
                      f"|D|={m} dens={dens:.3f}", flush=True)
            sel = clique_alvo(g, ALVO[j], rng,
                              iters=(600 if m > 3000 else 1500))
            om = len(sel) + 1
            val = (1 << j) * om
            if val > melhor_j[0]:
                melhor_j = (val, om, Kp, sel, g)
            if val > melhor[0]:
                melhor = (val, j, Kp, sel, om, g)
                print(f"  *** j={j}: omega={om} -> |C|={val} ***", flush=True)
                if val > 260:
                    C = monta(sel, g)
                    dm = dmin_de(C)
                    print(f"      verificacao: |C|={len(C)} dmin={dm}",
                          flush=True)
                    if dm >= 5:
                        p = Path(__file__).resolve().parent / "results" / f"C_{len(C)}.json"
                        p.write_text(json.dumps(sorted(C)))
                        print(f"      *** A(16,5) >= {len(C)} *** {p}",
                              flush=True)
        if melhor_j[0]:
            val, om, Kp, sel, g = melhor_j
            C = monta(sel, g)
            dm = dmin_de(C)
            print(f"  j={j}: melhor omega={om} |C|={val} "
                  f"dmin_verificado={dm}  ({time.time()-t_j:.0f}s)", flush=True)
            res.append({"j": j, "omega": om, "|C|": len(C), "dmin": dm})

    nb = melhor[0]
    print(f"\ntotal {time.time()-T0:.0f}s", flush=True)
    print(f"MELHOR: |C| = {nb} em j={melhor[1]}", flush=True)

    v = verdict({
        "controle j=5 reproduz 256": any(
            r["j"] == 5 and r["|C|"] == 256 and r["dmin"] >= 5 for r in res),
        "todos os niveis deram codigo com dmin>=5": all(
            r["dmin"] >= 5 for r in res) if res else False,
        "algum nivel supera 260": any(
            r["|C|"] > 260 and r["dmin"] >= 5 for r in res),
    }, {"por_nivel": res, "melhor": nb, "melhor_j": melhor[1],
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "hierarquia_v2.json"
    out.write_text(json.dumps({"por_nivel": res, "melhor": nb,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    return 0 if any(r["|C|"] > 260 and r["dmin"] >= 5 for r in res) else 2


if __name__ == "__main__":
    raise SystemExit(main())
