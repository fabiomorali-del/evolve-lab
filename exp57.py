"""EXP57: five-coordinate switching + DELETED ANCESTORS em n=16.
          |C| = |N| - |E_removidas| - |A| + |sigma| + |Dbar|

IDEIA NOVA (o paper NAO cobre -- Secao A: "they do NOT cover additional
optional switches, DELETED ancestors, or other hole sets")

exp54-56: o esquema ciclico em n=16 da |C| = 264 SEMPRE, mas dmin = 4 SEMPRE.
As violacoes sao de dois tipos:
  (a) sigma x sigma  -- condicao (1): par a distancia 6 contrai
  (b) Dbar x N\\E     -- condicao (3): buraco a distancia 4 de palavra mantida
O paper exclui (a) exigindo T subset K (K nao existe em m=3) e (b) pela cap
condition (nenhum T satisfaz).

PERGUNTA QUE NINGUEM FEZ: em vez de exigir que as condicoes valham para TODAS
as palavras, DELETAR as poucas que violam. Cada delecao custa 1 palavra; cada
buraco ganha 1. Com |Dbar| = 8 e |C| = 264, posso deletar ate 3 e ainda ficar
em 261 (que ja supera o recorde de 260).

MEDICAO POR T:
  A3 = {w in N\\E : existe p em Dbar com d(w,p)=4}   (violacao tipo b)
  A1 = conjunto minimo de vertices a remover de E para matar as contracoes (a)
  custo = |A3| + |A1|
  |C| = 264 - custo
Se custo <= 3 em algum T  ->  A(16,5) >= 261.

Para A1: as contracoes formam um GRAFO em E (aresta = par que contrai). O
conjunto minimo de vertices que cobre todas as arestas e' um VERTEX COVER
minimo, que e' NP-dificil em geral mas trivial de resolver exato aqui (|E|<=256,
grafo esparso) por ILP ou por busca em ramo.
"""
from __future__ import annotations
import sys, time, json
from itertools import combinations
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import (Q, N, uv_from_word, dmin_de, f_ciclico, CUBE, sum_f, csum)
from evolve_lab.verdict import verdict


def min_vertex_cover(n_vertices, edges):
    """Vertex cover minimo por ILP (HiGHS). Grafo esparso: rapido."""
    if not edges:
        return 0, set()
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    E = {tuple(sorted(e)) for e in edges}
    if len(E) > 200_000:
        return -1, set()
    A = lil_matrix((len(E), n_vertices), dtype=float)
    for r, (a, b) in enumerate(E):
        A[r, a] = 1.0
        A[r, b] = 1.0
    cons = LinearConstraint(A.tocsr(), lb=np.full(len(E), 1.0), ub=np.inf)
    res = milp(c=np.ones(n_vertices), constraints=cons,
               integrality=np.ones(n_vertices), bounds=Bounds(0, 1))
    if res.x is None:
        return -1, set()
    return int(round(res.fun)), {i for i in range(n_vertices) if res.x[i] > 0.5}


def main():
    print("=" * 78)
    print("EXP57 -- 5-coord switching + deleted ancestors em n=16")
    print("=" * 78, flush=True)
    T0 = time.time()
    P, Ncod = [], []
    for w in range(1 << N):
        U, V = uv_from_word(w)
        if len(U) % 2 or len(V) % 2:
            continue
        sU, sV = sum_f(U), sum_f(V)
        if sU != sV:
            continue
        c = csum(U) ^ csum(V)
        if c == CUBE[sU]:
            P.append(w)
        elif c == (CUBE[sU] ^ 1):
            Ncod.append(w)
    Pset, Nset = set(P), set(Ncod)
    print(f"|P|={len(P)} |N|={len(Ncod)} dmin(N)={dmin_de(Ncod)}", flush=True)

    melhor = None
    hist = {}
    t0 = time.time()
    for ti, T in enumerate(combinations(range(N), 5)):
        Tmask = sum(1 << x for x in T)
        # padrao de cada w em N
        pat = {}
        for w in Ncod:
            pat[w] = frozenset(i for i, x in enumerate(T) if (w >> x) & 1)
        E = [w for w in Ncod if len(pat[w]) <= 2]
        if any((w >> T[f_ciclico(pat[w])]) & 1 for w in E):
            continue
        sigma = {w: w ^ (1 << T[f_ciclico(pat[w])]) for w in E}
        Dbar = [p for p in P if (p & Tmask) == 0]

        # (b) violacoes Dbar x N\E
        Eset = set(E)
        Dset = set(Dbar)
        mantidas = [w for w in Ncod if w not in Eset]
        A3 = set()
        Marr = np.array(mantidas, dtype=np.uint32) if mantidas else np.array([], dtype=np.uint32)
        for p in Dbar:
            if Marr.size:
                d = np.bitwise_count(Marr ^ np.uint32(p))
                A3 |= {int(Marr[i]) for i in np.nonzero(d == 4)[0]}

        # (a) contracoes sigma x sigma -> vertex cover em E
        Earr = np.array(E, dtype=np.uint32)
        sig = np.array([sigma[w] for w in E], dtype=np.uint32)
        S = np.bitwise_count(sig[:, None] ^ sig[None, :])
        ii, jj = np.nonzero(np.triu(S < 5, 1))
        pares = list(zip(ii.tolist(), jj.tolist()))
        vc, vcset = min_vertex_cover(len(E), pares)
        A1 = {E[i] for i in vcset}

        custo = len(A3 | A1)
        n = 264 - custo
        hist[custo] = hist.get(custo, 0) + 1
        if melhor is None or custo < melhor[0]:
            melhor = (custo, T, n, len(A3), vc, len(A3 | A1),
                      sorted(A3 | A1))
            if custo == 0:
                break

    print(f"\ntempo {time.time()-T0:.0f}s", flush=True)
    print(f"distribuicao de CUSTO (delecoes necessarias): "
          f"{dict(sorted(hist.items()))}", flush=True)
    custo, T, n, na3, vc, nel, Adel = melhor
    print(f"\nMELHOR T = {T}", flush=True)
    print(f"  |A3| (Dbar x N\\E) = {na3}", flush=True)
    print(f"  vertex cover minimo das contracoes = {vc}", flush=True)
    print(f"  uniao = {nel}  ->  |C| = 264 - {nel} = {n}", flush=True)

    # VERIFICAR o codigo final por forca bruta
    ok_final = False
    if nel <= 3:
        Tmask = sum(1 << x for x in T)
        pat = {w: frozenset(i for i, x in enumerate(T) if (w >> x) & 1)
               for w in Ncod}
        E = [w for w in Ncod if len(pat[w]) <= 2]
        sigma = {w: w ^ (1 << T[f_ciclico(pat[w])]) for w in E}
        Dbar = [p for p in P if (p & Tmask) == 0]
        Eset = set(E)
        C = ((Nset - Eset - set(Adel))
             | {sigma[w] for w in E if w not in set(Adel)}
             | set(Dbar))
        dm = dmin_de(C)
        print(f"\nVERIFICACAO por forca bruta: |C| = {len(C)}  dmin = {dm}",
              flush=True)
        ok_final = (dm >= 5 and len(C) >= 261)
        if ok_final:
            out = Path(__file__).resolve().parent / "results" / f"C_{len(C)}.json"
            out.write_text(json.dumps(sorted(C)))
            print(f"*** A(16,5) >= {len(C)} *** salvo em {out}", flush=True)

    v = verdict({
        "varredura dos 4368 T completa": len(hist) > 0,
        "custo minimo de delecao <= 3": nel <= 3,
        "codigo final verificado dmin>=5 e |C|>=261": ok_final,
        "A(16,5) >= 261": ok_final,
    }, {"custo_min": nel, "|C|": n, "hist": hist,
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)
    return 0 if ok_final else 2


if __name__ == "__main__":
    raise SystemExit(main())
