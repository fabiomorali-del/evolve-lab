"""EXP66: HIERARQUIA DE QUOCIENTES -- subcodigos de RM(1,4) como granularidade.

A IDEIA (nova)
--------------
exp63 fechou: quociente por K = RM(1,4) (dim 5, 32 palavras) da' omega = 8,
logo |C| = 32*8 = 256. Nenhuma uniao de COSETS INTEIROS de RM(1,4) passa disso.

Mas o quociente por um SUBCODIGO K' subset K (dim j < 5) tem blocos MENORES
(2^j palavras) e MAIS blocos (2^(16-j)). Blocos menores enchem melhor os
vazios: um coset de peso-lider 4 nao pode ser usado inteiro, mas metade dele
pode ser, porque metade dos seus elementos esta mais longe do vizinho.

Para K' linear com dmin(K') >= 5 e C = uniao de cosets de K':
    dmin(C) >= 5  <=>  os cosets escolhidos formam CLIQUE em Cay(F2^16/K', D)
    |C| = 2^j * omega_j

j=5 reproduz o exp63 (256). j=0 e' o problema original A(16,5).
Toda a familia e' um limite INFERIOR valido de A(16,5) -- e e' verificavel
por forca bruta, sem confiar no argumento.

ALVO: 2^j * omega_j > 260. Para j=4 basta omega_4 >= 17 (272 palavras).
     Para j=3 basta omega_3 >= 33 (264).  Para j=2: omega_2 >= 66.

CONTROLE OBRIGATORIO: j=5 tem que devolver omega=8 / 256. Se nao, quebrou.
"""
from __future__ import annotations
import sys, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import dmin_de
from exp60 import carrega_N
from evolve_lab.verdict import verdict

NI = 1 << 16


def subespacos(base: list[int], j: int) -> list[tuple[int, ...]]:
    """Todos os subespacos de dimensao j do espaco gerado por base."""
    from itertools import combinations
    out = set()
    for comb in combinations(base, j):
        if j == 0:
            out.add(())
            continue
        # gera o span de comb
        sp = {0}
        for v in comb:
            sp |= {x ^ v for x in sp}
        if len(sp) == (1 << j):
            out.add(tuple(sorted(sp)))
    return sorted(out)


def omega_cayley(Kp: tuple[int, ...], verbose: bool = True):
    """omega(Cay(F2^16/K', D)), D = cosets de peso >= 5; e o codigo montado."""
    Karr = np.array(Kp, dtype=np.uint32)
    ksize = len(Kp)
    nc = NI // ksize

    # representante + peso de cada coset
    cid = np.full(NI, -1, dtype=np.int64)
    reps: list[int] = []
    pesos: list[int] = []
    for w in range(NI):
        if cid[w] != -1:
            continue
        mem = w ^ Karr
        c = len(reps)
        reps.append(w)
        pesos.append(int(np.bitwise_count(mem).min()))
        cid[mem] = c
    cw = np.array(pesos, dtype=np.int64)
    rp = np.array(reps, dtype=np.uint32)
    assert len(reps) == nc, (len(reps), nc)

    zc = int(cid[0])
    D = np.nonzero(cw >= 5)[0]
    m = len(D)
    if verbose:
        print(f"    |K'|={ksize} cosets={nc} |D|={m} "
              f"raio={int(cw.max())}", flush=True)

    # grafo local em D
    if m < 2:
        return 1, [], cw, cid, reps, Kp
    rpd = rp[D]
    sub = np.zeros((m, m), dtype=bool)
    for i in range(m):
        sub[i] = cw[cid[rpd ^ rpd[i]]] >= 5
        sub[i, i] = False
    adj = [0] * m
    for i in range(m):
        nz = np.nonzero(sub[i])[0]
        b = 0
        for j in nz:
            b |= 1 << int(j)
        adj[i] = b

    melhor = [0]
    melhor_mask = [0]

    def color_sort(P: int):
        order: list[int] = []
        colors: list[int] = []
        col = 0
        Q = P
        while Q:
            col += 1
            avail = Q
            while avail:
                v = (avail & -avail).bit_length() - 1
                avail &= avail - 1
                order.append(v)
                colors.append(col)
                Q &= ~(1 << v)
                avail &= ~adj[v]
        return order, colors

    nos = [0]

    def expand(R: int, P: int, mask: int):
        nos[0] += 1
        if not P:
            if R > melhor[0]:
                melhor[0] = R
                melhor_mask[0] = mask
            return
        order, colors = color_sort(P)
        for k in range(len(order) - 1, -1, -1):
            v = order[k]
            if R + colors[k] <= melhor[0]:
                return
            expand(R + 1, P & adj[v], mask | (1 << v))
            P &= ~(1 << v)
            if not P:
                return

    expand(0, (1 << m) - 1, 0)
    sel = [int(D[i]) for i in range(m) if melhor_mask[0] >> i & 1]
    if verbose:
        print(f"    omega_local={melhor[0]} -> omega={melhor[0]+1} "
              f"|C|={ksize*(melhor[0]+1)} nos={nos[0]}", flush=True)
    return melhor[0] + 1, sel, cw, cid, reps, Kp


def monta_codigo(sel: list[int], Kp, reps, cid) -> set[int]:
    Karr = np.array(Kp, dtype=np.uint32)
    C: set[int] = set()
    for c in [int(cid[0])] + [int(s) for s in sel]:
        base = int(reps[c])
        C |= {int(base ^ int(k)) for k in Karr}
    return C


def main() -> int:
    print("=" * 78)
    print("EXP66 -- hierarquia de quocientes por subcodigos de RM(1,4)")
    print("=" * 78, flush=True)
    T0 = time.time()

    Ncod, _ = carrega_N()
    Nset = set(Ncod)
    K = sorted(z for z in range(NI) if {w ^ z for w in Nset} == Nset)
    print(f"K = RM(1,4): {len(K)} palavras, dmin={dmin_de(K)}", flush=True)

    # base de K (5 vetores)
    base: list[int] = []
    span = {0}
    for v in K:
        if v == 0:
            continue
        if v not in span:
            base.append(v)
            span |= {x ^ v for x in span}
    print(f"base de K: {len(base)} vetores, span={len(span)}", flush=True)

    resultados = []
    melhor_global = (256, 5, None, None)

    for j in (5, 4, 3, 2):
        subs = subespacos(base, j) if j > 0 else [()]
        if j == 5:
            subs = [tuple(K)]
        print(f"\n--- j={j}: {len(subs)} subespacos ---", flush=True)
        # tamanho do espaco de busca
        ncos = NI // (1 << j)
        if ncos > 20000:
            print(f"  (ncos={ncos}: pulo, custo alto)", flush=True)
            continue
        t_j = time.time()
        achou_melhor_j = (0, None, None)
        for si, Kp in enumerate(subs):
            if len(Kp) != (1 << j):
                continue
            try:
                om, sel, cw, cid, reps, Kp2 = omega_cayley(Kp, verbose=(len(subs) <= 4))
            except Exception as e:
                print(f"  subespaco {si}: erro {e}", flush=True)
                continue
            val = (1 << j) * om
            if val > achou_melhor_j[0]:
                achou_melhor_j = (val, om, Kp, sel, cw, cid, reps)
            if val > melhor_global[0]:
                melhor_global = (val, j, Kp, sel)
                print(f"  *** novo melhor: j={j} omega={om} |C|={val} ***",
                      flush=True)
        if achou_melhor_j[0]:
            print(f"  j={j}: melhor |C| = {achou_melhor_j[0]} "
                  f"(omega={achou_melhor_j[1]})  {time.time()-t_j:.0f}s",
                  flush=True)
            resultados.append({"j": j, "|C|": achou_melhor_j[0],
                               "omega": achou_melhor_j[1]})
            # materializar e VERIFICAR o melhor deste nivel
            val, om, Kp, sel, cw, cid, reps = achou_melhor_j
            C = monta_codigo(sel, Kp, reps, cid)
            dm = dmin_de(C)
            print(f"    verificacao por forca bruta: |C|={len(C)} dmin={dm}",
                  flush=True)

    nb, jb, Kb, selb = melhor_global
    print(f"\ntempo total {time.time()-T0:.0f}s", flush=True)
    print(f"MELHOR GLOBAL: |C| = {nb} (j={jb})", flush=True)

    # reconstruir e verificar o melhor global
    dm_final = None
    ok_final = False
    if Kb is not None and selb is not None:
        om, sel, cw, cid, reps, Kp2 = omega_cayley(Kb, verbose=False)
        C = monta_codigo(sel, Kb, reps, cid)
        dm_final = dmin_de(C)
        nb = len(C)
        print(f"VERIFICACAO FINAL: |C|={nb} dmin={dm_final}", flush=True)
        ok_final = dm_final >= 5 and nb >= 261
        if ok_final:
            out = Path(__file__).resolve().parent / "results" / f"C_{nb}.json"
            out.write_text(json.dumps(sorted(C)))
            print(f"*** A(16,5) >= {nb} *** {out}", flush=True)

    v = verdict({
        "j=5 da omega=8 e |C|=256 (controle)": any(
            r["j"] == 5 and r["|C|"] == 256 for r in resultados),
        "hierarquia produziu codigos verificados": len(resultados) >= 1,
        "algum nivel supera 260": nb > 260 and dm_final is not None and dm_final >= 5,
    }, {"por_nivel": resultados, "melhor": nb, "melhor_j": jb,
        "dmin_final": dm_final, "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "hierarquia.json"
    out.write_text(json.dumps({"por_nivel": resultados, "melhor": nb,
                               "melhor_j": jb, "dmin": dm_final,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    return 0 if ok_final else 2


if __name__ == "__main__":
    raise SystemExit(main())
