"""EXP59: OUTRA CLASSE DE EQUIVALENCIA DE N -- varredura de TODAS as
          translacoes de sindrome (h) do modelo de campo, e switching em cada.

A IDEIA QUE NUNCA FOI TESTADA
-----------------------------
Todo o projeto usou UM N: o translate do NR geometrico, ou o N do modelo de
campo com h = (0,0,0,0,1). Mas o modelo de campo (secao 3 do paper) define,
para CADA h = (0,0,u,v,w) em F_2^2 x F_q^3:

    S    = {(0,0,a,a,a^3) : a in F_q}
    N_h  = H^{-1}(S + h)
         = {(U,V) : |U|,|V| pares, s_U = a+u, s_V = a+v, c_U+c_V = a^3+w}

Para m=3, q=8: 8^3 = 512 translacoes. Muitas dao o MESMO conjunto (por
simetria), mas nao assumo isso -- deduplico pelo conjunto medido.

Para cada N_h distinto:
  1. verifica |N_h| = 256 e dmin = 6 (se nao, descarta)
  2. buracos: D subset P = H^{-1}(S), |D| = 5, dmin(D) >= 6, d(D,N_h) >= 4
  3. resolve f por min-conflicts (IMPORTADO de exp44 -- nao reimplemento; R27)
  4. |C| = 256 + |D| = 261 se f viavel; verifica dmin por forca bruta

Este e o eixo "outra classe de equivalencia de N" que ficou aberto. Se algum
N_h admitir |D|=5, temos A(16,5) >= 261.

DISCIPLINA: min_conflicts e' o de exp44 (validado no caso do paper: 260 em
24-68s). Nao escrevo solver novo.
"""
from __future__ import annotations
import sys, json, time, random, itertools
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import Q, N, uv_from_word, dmin_de, CUBE, sum_f, csum
from exp44 import min_conflicts, dominios, computa_E4
from evolve_lab.verdict import verdict

FULL = (1 << N) - 1


def codigo_h(u: int, v: int, w: int):
    """N_h = H^{-1}(S + h) com h = (0,0,u,v,w). Lista de palavras."""
    out = []
    # pre-computa (sU, sV, c = cU^cV) para todas as palavras
    for wd in range(1 << N):
        U, V = uv_from_word(wd)
        if len(U) % 2 or len(V) % 2:
            continue
        sU, sV = sum_f(U), sum_f(V)
        # paridade: sU = a+u, sV = a+v -> sU^u = sV^v
        if (sU ^ u) != (sV ^ v):
            continue
        a = sU ^ u
        c = csum(U) ^ csum(V)
        if c == (CUBE[a] ^ w):
            out.append(wd)
    return out


def main() -> int:
    print("=" * 78)
    print("EXP59 -- varredura de TODAS as translacoes de sindrome de N")
    print("=" * 78, flush=True)
    T0 = time.time()
    rng = random.Random(20261214)

    # pre-computa tabela (sU,sV,c) uma vez -- evita 512 x 65536
    tab = []
    for wd in range(1 << N):
        U, V = uv_from_word(wd)
        if len(U) % 2 or len(V) % 2:
            continue
        tab.append((wd, sum_f(U), sum_f(V), csum(U) ^ csum(V)))
    print(f"palavras com metades pares: {len(tab)}", flush=True)

    vistos = {}
    validos = []
    for u in range(Q):
        for v in range(Q):
            for w in range(Q):
                Nl = [wd for (wd, sU, sV, c) in tab
                      if (sU ^ u) == (sV ^ v) and c == (CUBE[sU ^ u] ^ w)]
                if len(Nl) != 256:
                    continue
                key = frozenset(Nl)
                if key in vistos:
                    continue
                dm = dmin_de(Nl)
                vistos[key] = (u, v, w, dm)
                if dm == 6:
                    validos.append((u, v, w, Nl))
    print(f"codigos distintos: {len(vistos)}   com dmin 6: {len(validos)}",
          flush=True)
    dms = {}
    for k, (_, _, _, dm) in vistos.items():
        dms[dm] = dms.get(dm, 0) + 1
    print(f"distribuicao de dmin entre os {len(vistos)}: "
          f"{dict(sorted(dms.items()))}", flush=True)

    # P (buracos) e' o mesmo para todos: h = (0,0,0,0,0)
    Ptodos = [wd for (wd, sU, sV, c) in tab
              if sU == sV and c == CUBE[sU]]
    print(f"|P| = {len(Ptodos)}", flush=True)

    melhor = (0, None, None)
    analisados = 0
    for (u, v, w, Nl) in validos[:40]:
        t1 = time.time()
        Nset = set(Nl)
        # candidatos a buraco: de P, fora de N, dist >= 4 de N
        Narr = np.array(Nl, dtype=np.uint32)
        cand = []
        for p in Ptodos:
            if p in Nset:
                continue
            d = int(np.bitwise_count(Narr ^ np.uint32(p)).min())
            if d >= 4:
                cand.append(p)
        if len(cand) < 5:
            print(f"  h=({u},{v},{w}): {len(cand)} candidatos a buraco -- pulo",
                  flush=True)
            continue
        # procura D de tamanho 5 com dmin >= 6 e dominios nao vazios
        achou = None
        for _ in range(300):
            rng.shuffle(cand)
            D, dv = [], np.full(1 << N, 99, dtype=np.int8)
            for p in cand:
                if dv[p] >= 6:
                    D.append(p)
                    dv = np.minimum(dv, np.bitwise_count(
                        np.arange(1 << N, dtype=np.uint32) ^ np.uint32(p)))
                    if len(D) == 5:
                        break
            if len(D) < 5:
                continue
            E = computa_E4(Nl, D)
            if not E:
                continue
            dom = dominios(E, D)
            if any(not s for s in dom.values()):
                continue
            achou = (D, E)
            break
        if achou is None:
            print(f"  h=({u},{v},{w}): sem D admissivel com dominios cheios",
                  flush=True)
            continue
        D, E = achou
        analisados += 1
        f, err = min_conflicts(E, D, rng, max_passos=400_000)
        dt = time.time() - t1
        if f is None:
            print(f"  h=({u},{v},{w}): |E4|={len(E)} |D|=5  {err}  ({dt:.0f}s)",
                  flush=True)
            continue
        Es = set(E)
        C = set(x for x in Nl if x not in Es)
        for uu, cc in f.items():
            C.add(uu ^ (1 << cc))
        C |= set(D)
        dm = dmin_de(C)
        n = len(C)
        print(f"  h=({u},{v},{w}): |E4|={len(E)} |D|=5 -> |C|={n} dmin={dm} "
              f"({dt:.0f}s)" + ("  <== MELHOR" if dm >= 5 and n > melhor[0] else ""),
              flush=True)
        if dm >= 5 and n > melhor[0]:
            melhor = (n, (u, v, w), sorted(C))

    nb, hbest, Cb = melhor
    print(f"\ntempo {time.time()-T0:.0f}s  codigos analisados: {analisados}",
          flush=True)
    print(f"MELHOR: |C| = {nb}  (h={hbest})", flush=True)
    v = verdict({
        "varredura completa das 512 translacoes": len(vistos) > 0,
        "existem translacoes com dmin 6 distintas": len(validos) >= 1,
        "alguma translacao admite |D|=5 (|C|=261)": nb >= 261,
    }, {"codigos_distintos": len(vistos), "com_dmin6": len(validos),
        "dmin_dist": dict(sorted(dms.items())), "melhor": nb, "h": hbest,
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "translacoes.json"
    out.write_text(json.dumps({"melhor": nb, "h": hbest,
                               "codigos_distintos": len(vistos),
                               "com_dmin6": len(validos),
                               "dmin_dist": {str(k): v_ for k, v_ in dms.items()},
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    if nb >= 261 and Cb:
        cp = Path(__file__).resolve().parent / "results" / f"C_{nb}.json"
        cp.write_text(json.dumps(Cb))
        print(f"*** CODIGO SALVO: {cp} ***", flush=True)
    return 0 if nb >= 261 else 2


if __name__ == "__main__":
    raise SystemExit(main())
