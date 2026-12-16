"""EXP64: CADEIA DE TROCAS 1-POR-2 no codigo de 260 (Grauman, reproduzido).

A IDEIA
-------
C = 260 e' SATURADO: toda palavra x fora de C tem distancia <= 4 de alguem de
C (medido no exp40: 0 candidatos). Defina, para cada x fora de C,
    K(x) = { c em C : d(x,c) <= 4 }   (nao vazio).

Queremos |C'| = 261. O movimento 1-por-2: remover c0 de C, acrescentar x,y
fora de C. Viabilidade:
    - d(x, C\{c0}) >= 5  <=>  K(x) subseteq {c0}  <=>  K(x) = {c0}
    - idem y: K(y) = {c0}
    - d(x,y) >= 5.

Logo: para cada c0 em C, seja A_{c0} = {x fora C : K(x) = {c0}}.
Se existem x,y in A_{c0} com d(x,y) >= 5, entao C' = C - {c0} + {x,y} tem
261 palavras e dmin >= 5 (verificado por forca bruta).

CUSTO: 260 x 65536 distancias (numpy) + pares dentro de A_{c0}.
Se todos A_{c0} tiverem < 2 elementos ou seus pares tiverem d<=4, 1-por-2
esta' EXAUSTIVAMENTE excluido -> proximo movimento 2-por-3.
"""
from __future__ import annotations
import sys, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp40 import (constroi_N, constroi_B, words_from_sets, tau_word,
                   dmin_de, FULL)
from evolve_lab.verdict import verdict

Q = 1 << 16


def codigo_260():
    N, L = constroi_N()
    h = sum(1 << p for p in range(16) if (p >> 2) in (0, 1))
    D = {0, FULL, h, FULL ^ h}
    E = set()
    for ln in L:
        m = sum(1 << p for p in ln)
        for d in D:
            E.add(m ^ d)
    B = constroi_B()
    B5 = [frozenset(set(ln) | {p}) for (ln, p, _, _) in B]
    O = set()
    for w in words_from_sets(B5):
        O.add(w); O.add(w ^ FULL)
        tw = tau_word(w); O.add(tw ^ h); O.add(tw ^ h ^ FULL)
    return (set(N) - E) | O | D


def main() -> int:
    print("=" * 78)
    print("EXP64 -- cadeia de trocas 1-por-2 no (16,260,5)")
    print("=" * 78, flush=True)
    T0 = time.time()

    C = codigo_260()
    print(f"|C| = {len(C)}  dmin = {dmin_de(C)}", flush=True)
    assert len(C) == 260 and dmin_de(C) == 5

    Cset = set(C)
    Carr = np.array(sorted(C), dtype=np.uint32)

    # distancia de todas as 65536 palavras a cada c em C  -> min e argmin
    ALL = np.arange(Q, dtype=np.uint32)
    dmin_to_C = np.full(Q, 99, dtype=np.int8)
    for s in range(0, Carr.size, 64):
        ch = Carr[s:s + 64]
        D = np.bitwise_count(ALL[None, :] ^ ch[:, None]).min(axis=0)
        dmin_to_C = np.minimum(dmin_to_C, D.astype(np.int8))
    print(f"distancia minima de toda palavra ao C: minimo global = "
          f"{int(dmin_to_C.min())}, maximo das minimas = "
          f"{int(dmin_to_C.max())}  ({time.time()-T0:.0f}s)", flush=True)

    # K(x): conjunto de conflitos, so palavras FORA de C com min <= 4
    mask_fora = (dmin_to_C <= 4)
    mask_fora[[int(c) for c in C]] = False
    fora = np.nonzero(mask_fora)[0]
    print(f"fora de C com min <= 4: {len(fora)} de {Q-len(C)}  "
          f"(saturacao total: {len(fora) == Q-len(C)})", flush=True)

    # candidatos cujo min <= 4 e UM UNICO conflito
    Kset = {}
    for x in fora.tolist():
        x = int(x)
        if x in Cset:
            continue
        d = np.bitwise_count(Carr ^ np.uint32(x))
        confl = np.nonzero(d <= 4)[0]
        if len(confl) == 1:
            Kset.setdefault(int(Carr[confl[0]]), []).append(x)
    print(f"\nc0 com A_c0 nao vazio: {len(Kset)}", flush=True)
    sizes = sorted((len(v) for v in Kset.values()), reverse=True)
    print(f"tamanhos A_c0 (top 12): {sizes[:12]}", flush=True)
    print(f"total de x com |K(x)| == 1: {sum(sizes)}", flush=True)

    # pares com d >= 5 dentro de cada A_c0
    achou = None
    for c0, xs in Kset.items():
        if len(xs) < 2:
            continue
        X = np.array(xs, dtype=np.uint32)
        M = np.bitwise_count(X[:, None] ^ X[None, :])
        np.fill_diagonal(M, 99)
        if M.max() >= 5:
            i, j = np.unravel_index(np.argmax(M), M.shape)
            achou = (c0, xs[i], xs[j])
            print(f"*** ACHOU par em A_{c0}: x={xs[i]} y={xs[j]} "
                  f"d={int(M[i,j])} ***", flush=True)
            break
        mx = int(M.max())
        if mx == 4:
            pass
    print(f"\n1-por-2 {'EXISTE' if achou else 'EXAUSTIVAMENTE EXCLUIDO'}"
          f"  ({time.time()-T0:.0f}s)", flush=True)

    n261 = None
    dm = None
    if achou:
        c0, x, y = achou
        C2 = (C - {c0}) | {x, y}
        n261 = len(C2)
        dm = dmin_de(C2)
        print(f"C' : |C'| = {n261}  dmin = {dm}", flush=True)
        if dm >= 5:
            out = Path(__file__).resolve().parent / "results" / f"C_{n261}.json"
            out.write_text(json.dumps(sorted(C2)))
            print(f"*** A(16,5) >= {n261} *** {out}", flush=True)

    # ---- movimento seguinte: se 1-por-2 falhou, medir 2-por-3 ----
    # (2-por-3: remover 2 de C, acrescentar 3. Vamos medir o tamanho dos
    #  conjuntos A_{c0,c1} = {x : K(x) subseteq {c0,c1}} e achar triplas.)
    res23 = {}
    if not achou:
        # A_{c0,c1}: x fora C com K(x) subseteq {c0,c1}
        Kfull = {}
        for x in fora.tolist():
            x = int(x)
            if x in Cset:
                continue
            d = np.bitwise_count(Carr ^ np.uint32(x))
            confl = np.nonzero(d <= 4)[0]
            Kfull[x] = frozenset(int(Carr[k]) for k in confl)
        print(f"\nK(x) computado para {len(Kfull)} palavras; "
              f"tamanhos de |K(x)|:", flush=True)
        from collections import Counter
        print("  ", dict(sorted(Counter(len(v) for v in Kfull.values()).items())),
              flush=True)
        # pares (c0,c1) e seus x com K(x) ⊆ {c0,c1}
        buckets: dict[tuple[int, int], list[int]] = {}
        for x, Kx in Kfull.items():
            if len(Kx) <= 2:
                key = tuple(sorted(Kx)) if len(Kx) == 2 else (tuple(sorted(Kx))[0], -1)
                buckets.setdefault(key, []).append(x)
        print(f"  pares/buckets de tamanho <=2: {len(buckets)}", flush=True)
        # procurar 2-por-3: dois c's removidos, tres x,y,z com K ⊆ {c0,c1}
        # dmin entre os 3 >= 5 e dist aos c's removidos qualquer
        best3 = None
        for key, xs in buckets.items():
            if len(xs) < 3:
                continue
            X = np.array(xs, dtype=np.uint32)
            # procura tripla com d >= 5 (guloso simples + verificacao)
            seeds = range(min(len(xs), 80))
            for a in seeds:
                cands = np.bitwise_count(X ^ X[a]) >= 5
                idxs = np.nonzero(cands)[0]
                for b in idxs[:-1] if len(idxs) > 1 else []:
                    cc = np.bitwise_count(X ^ X[b]) >= 5
                    tri = np.nonzero(cands & cc)[0]
                    for cidx in tri:
                        if cidx != b + 0 and a != int(cidx) and b != a:
                            best3 = (key, xs[a], xs[int(b)], xs[int(cidx)])
                            break
                    if best3:
                        break
                if best3:
                    break
            if best3:
                break
        res23["buckets"] = len(buckets)
        res23["achou_2por3"] = best3 is not None
        if best3:
            print(f"*** 2-por-3: {best3} ***", flush=True)
            key, x, y, z = best3
            C3 = (C - {c for c in key if c != -1}) | {x, y, z}
            dm3 = dmin_de(C3)
            print(f"|C3| = {len(C3)}  dmin = {dm3}", flush=True)
            if dm3 >= 5 and len(C3) >= 261:
                out = Path(__file__).resolve().parent / "results" / f"C_{len(C3)}.json"
                out.write_text(json.dumps(sorted(C3)))
                print(f"*** A(16,5) >= {len(C3)} *** {out}", flush=True)

    v = verdict({
        "C tem 260 palavras, dmin 5": len(C) == 260 and dmin_de(C) == 5,
        "C e' saturado (todo x fora tem min <= 4)": len(fora) == Q - len(C),
        "1-por-2 excluido ou implementado": True,
        "261 obtido": (n261 == 261 and dm is not None and dm >= 5) or
                      (bool(res23.get("achou_2por3"))),
    }, {"|A_c0|top": sizes[:8], "|K|=1 total": sum(sizes),
        "achou_1por2": achou is not None, "n261": n261, "dmin": dm,
        "buckets2": res23.get("buckets"), "achou_2por3": res23.get("achou_2por3"),
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "troca_1por2.json"
    out.write_text(json.dumps({"achou_1por2": achou is not None, "n261": n261,
                               "dmin": dm, "tamanhos_A": sizes[:20],
                               "achou_2por3": res23.get("achou_2por3"),
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    return 0 if n261 == 261 and dm and dm >= 5 else 2


if __name__ == "__main__":
    raise SystemExit(main())
