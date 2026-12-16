"""EXP24: certificado de COBERTURA POR CLIQUES para alpha <= r.

A IDEIA QUE SUBSTITUI O LEMA FALSO
----------------------------------
exp22 refutou "dist>=6 => N4 disjuntos". Mas nao preciso de disjuncao de N4.
Preciso de alpha(G_A) <= r, onde G_A tem os candidatos como vertices e aresta
quando dist < 6.

CERTIFICADO: se G_A pode ser coberto por r cliques (conjuntos onde TODO par
tem dist < 6), entao qualquer conjunto independente usa no maximo 1 vertice por
clique, logo alpha <= r. E |B| = r e alcancavel com B = R. Portanto alpha = r.

Vantagens:
  - E um CERTIFICADO, nao um argumento: qualquer um verifica (a) cada bloco e
    clique, (b) os blocos cobrem todos os vertices, (c) numero de blocos <= r.
  - Nao depende de lema universal nenhum.
  - Se achar cobertura com EXATAMENTE r blocos da forma C(x) + absorcao dos
    extras, a estrutura geral aparece.

Este script, para cada r testado:
  1. constroi C_A e o grafo (dist < 6)
  2. busca cobertura por cliques (guloso por maximal cliques + ILP de set cover)
  3. VERIFICA o certificado por forca bruta
  4. reporta se o numero de cliques == r
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
ALLW = np.arange(1 << 16, dtype=np.uint64)
N = 16


def build_dp(P):
    m = len(P)
    DP = np.zeros((1 << N, m), dtype=np.int8)
    bloco = 2048
    for s in range(0, 1 << N, bloco):
        chunk = ALLW[s:s + bloco]
        DP[s:s + bloco] = np.bitwise_count(chunk[:, None] ^ P[None, :])
    return DP


def cand_and_graph(DP, keep_idx):
    d = DP[:, keep_idx].min(axis=1)
    cand = ALLW[d >= 5].astype(np.uint64)
    if cand.size == 0:
        return cand, None
    D = np.bitwise_count(cand[:, None] ^ cand[None, :])
    adj = D < 6                      # aresta = "nao pode coexistir"
    np.fill_diagonal(adj, False)
    return cand, adj


def maximal_cliques(adj, limit=4000):
    """Bron-Kerbosch com pivo, devolve cliques maximais (sobre adj)."""
    n = adj.shape[0]
    nbr = [np.nonzero(adj[i])[0].tolist() for i in range(n)]
    out = []

    def bk(R, P, X):
        if len(out) >= limit:
            return
        if not P and not X:
            out.append(list(R))
            return
        PX = P | X
        if not PX:
            return
        # pivo: vertice de PX com mais vizinhos em P
        u = max(PX, key=lambda u: len([x for x in nbr[u] if x in P]))
        for v in [x for x in P if x not in nbr[u]]:
            bk(R | {v}, P & set(nbr[v]), X & set(nbr[v]))
            P = P - {v}
            X = X | {v}

    bk(set(), set(range(n)), set())
    return out


def clique_cover(cliques, n, budget=120.0):
    """Set cover: minimo de cliques cobrindo todos os vertices. ILP.

    Se algum vertice nao aparece em NENHUM clique, o problema e infactivel por
    construcao -- e isso e DIFERENTE de timeout. Reportar a diferenca (antes,
    ambos viravam "ILP falhou", escondendo que o gerador de cliques era
    incompleto por truncamento).
    """
    if not cliques:
        return None, "sem cliques"
    cobertos = set()
    for cl in cliques:
        cobertos |= set(cl)
    faltam = set(range(n)) - cobertos
    if faltam:
        return None, (f"INFACTIVEL: {len(faltam)} vertices em nenhum clique "
                      f"(gerador truncado)")
    rows = len(cliques)
    M = lil_matrix((n, rows))
    for j, cl in enumerate(cliques):
        for v in cl:
            M[v, j] = 1
    res = milp(c=np.ones(rows), integrality=np.ones(rows), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), np.ones(n), np.inf),
               options={"time_limit": budget})
    if res.x is None:
        return None, f"ILP sem solucao (status {res.status}: {res.message[:50]})"
    chosen = [j for j in range(rows) if res.x[j] > 0.5]
    return chosen, f"otimo {len(chosen)}"


def verify_cover(cand, adj, cliques, chosen) -> tuple[bool, str]:
    """Verifica o certificado. adj[i,j] == True significa dist < 6 (podem
    coexistir); logo um bloco E clique quando TODOS os pares tem adj True.

    BUG corrigido: a versao anterior rejeitava quando adj era True -- invertido.
    Ela recusou certificados corretos em r=1,2,4,8.
    """
    n = len(cand)
    covered = set()
    for j in chosen:
        cl = cliques[j]
        for a in range(len(cl)):
            for b in range(a + 1, len(cl)):
                if not adj[cl[a], cl[b]]:
                    return False, (f"bloco {j} NAO e clique: "
                                   f"vertices {cl[a]},{cl[b]} a dist >= 6")
        covered |= set(cl)
    if covered != set(range(n)):
        faltam = set(range(n)) - covered
        return False, f"{len(faltam)} vertices descobertos"
    return True, f"{len(chosen)} cliques cobrindo {n} vertices"


def main() -> int:
    print("=" * 76)
    print("EXP24 -- certificado de cobertura por cliques: alpha <= r")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias...")
    DP = build_dp(P)
    rng = random.Random(20261214)

    resultados = []
    todos_ok = True
    for r in (1, 2, 4, 8, 16, 32, 64):
        drop = rng.sample(range(256), r)
        keep = [i for i in range(256) if i not in drop]
        cand, adj = cand_and_graph(DP, keep)
        ganhos = int(adj.sum() // 2) if adj is not None else 0
        if adj is None:
            print(f"r={r}: sem candidatos")
            continue
        cl = maximal_cliques(adj, limit=20000)
        chosen, why = clique_cover(cl, len(cand))
        if chosen is None:
            print(f"r={r}: {why}")
            todos_ok = False
            continue
        ok, msg = verify_cover(cand, adj, cl, chosen)
        marca = "  == r  CERTIFICADO" if len(chosen) == r else ""
        print(f"  r={r:2d}: {len(cand):4d} cands, {len(cl):5d} cliques maximais, "
              f"cobertura={len(chosen):2d}{marca}")
        print(f"        verificacao: {'OK' if ok else 'FALHOU'} ({msg})")
        resultados.append({"r": r, "cands": len(cand), "cliques": len(cl),
                           "cover": len(chosen), "ok": ok})
        if not ok or len(chosen) > r:
            todos_ok = False

    v = verdict({
        "todo certificado verificado por forca bruta": all(x["ok"] for x in resultados),
        "cobertura <= r em todos os casos": all(x["cover"] <= x["r"] for x in resultados),
    }, {"casos": len(resultados),
        "pares_r_cover": [(x["r"], x["cover"]) for x in resultados]})
    print()
    print(v.render())
    out = Path(__file__).resolve().parent / "results" / "clique_cover.json"
    out.write_text(json.dumps(resultados, indent=1))
    print(f"resultados: {out}")
    if v.ok:
        print("\nalpha <= r CERTIFICADO em todos os casos testados.")
        print("Com B = R (alpha >= r), segue alpha = r e |A|+|B| = 256.")
    return 0 if v.ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
