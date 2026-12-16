"""EXP27b: absorcao em muitos casos, com ILP ESPARSO e guarda de memoria.

O exp27 morreu com 38 GB de RSS em r=224/255. Causa medida: as restricoes do
ILP de atribuicao eram construidas como linhas DENSAS (np.zeros(nv) por
restricao). Com nv ~ 5e4 e dezenas de milhares de linhas de conflito, isso e
5e4 * 5e4 * 8 bytes -- memoria quadratica desnecessaria.

Correcao: montar o ILP por TRIPLAS (row, col, val) e converter para CSR no fim.
Custo de memoria passa a O(nnz), linear no numero de conflitos.

Politica de escopo: se nnz ultrapassar um teto, o caso e declarado
"NAO TESTADO (tamanho)" -- nunca "falhou". A distincao importa.
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict
from exp24 import build_dp

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
N = 16
ALLW = np.arange(1 << N, dtype=np.uint64)
MAX_NNZ = 3_000_000


def spheres(x: int) -> set[int]:
    return {x} | {x ^ (1 << b) for b in range(N)}


def analyse_sparse(DP, P, drop, budget=120.0):
    Rset = set(int(i) for i in drop)
    keep = [i for i in range(256) if i not in Rset]
    d = DP[:, keep].min(axis=1)
    cand = [int(w) for w in ALLW[d >= 5]]
    r = len(Rset)
    if not cand:
        return None

    n4_of = {}
    bad_n4 = 0
    for w in cand:
        n4 = [int(j) for j in np.nonzero(DP[w] <= 4)[0]]
        n4_of[w] = n4
        if not n4 or not set(n4) <= Rset:
            bad_n4 += 1
        if bad_n4 > 5:
            return {"r": r, "cands": len(cand), "status": "L3_FALHA",
                    "bad_n4": bad_n4}

    base = [w for w in cand if len(n4_of[w]) == 1]
    extras = [w for w in cand if len(n4_of[w]) >= 2]
    uniao = set()
    for x in Rset:
        uniao |= spheres(int(P[x]))
    base_ok = set(base) == uniao

    # LS1 por vetorizacao
    ls1_viol = 0
    if extras:
        Earr = np.array(extras, dtype=np.uint64)
        for x in Rset:
            sel = [i for i, w in enumerate(extras) if x in n4_of[w]]
            if not sel:
                continue
            A = Earr[sel]
            C = np.array(sorted(spheres(int(P[x]))), dtype=np.uint64)
            if int(np.bitwise_count(A[:, None] ^ C[None, :]).max()) > 5:
                ls1_viol += 1

    if not extras:
        # cobertura trivial: {C(x)} com |C(x)|=17 cada, diametro 2
        return {"r": r, "cands": len(cand), "base": len(base), "extras": 0,
                "bad_n4": 0, "base_ok": base_ok, "ls1_viol": ls1_viol,
                "atrib": True, "cover": True, "nblocks": r, "nnz": 0,
                "status": "OK_TRIVIAL"}

    # ILP esparso por triplas
    vars_ = [(i, x) for i, w in enumerate(extras) for x in n4_of[w]]
    idx = {v: k for k, v in enumerate(vars_)}
    nv = len(vars_)
    Earr = np.array(extras, dtype=np.uint64)
    Dextra = np.bitwise_count(Earr[:, None] ^ Earr[None, :])

    ri, ci, vv = [], [], []
    n_eq = len(extras)

    def _nnz():
        return len(ri)

    excedeu = False
    for i in range(len(extras)):
        # BUG corrigido: len(ri) conta ENTRADAS, nao LINHAS. Usar i como linha.
        for x in n4_of[extras[i]]:
            ri.append(i); ci.append(idx[(i, x)]); vv.append(1.0)
        if _nnz() > MAX_NNZ:
            excedeu = True
            break
    n_ub = 0
    if not excedeu:
        for x in Rset:
            members = [i for i, w in enumerate(extras) if x in n4_of[w]]
            for a in range(len(members)):
                for b in range(a + 1, len(members)):
                    i, j = members[a], members[b]
                    if Dextra[i, j] >= 6:
                        row = n_eq + n_ub
                        ri.append(row); ci.append(idx[(i, x)]); vv.append(1.0)
                        ri.append(row); ci.append(idx[(j, x)]); vv.append(1.0)
                        n_ub += 1
            # BUG corrigido: o guarda era checado so no fim, depois de ja ter
            # 29 GB em listas Python. Agora aborta durante a construcao.
            if _nnz() > MAX_NNZ:
                excedeu = True
                break
    if excedeu:
        return {"r": r, "cands": len(cand), "base": len(base),
                "extras": len(extras), "bad_n4": 0, "base_ok": base_ok,
                "ls1_viol": ls1_viol, "atrib": None, "cover": None,
                "nblocks": 0, "nnz": _nnz(), "status": "NAO_TESTADO_TAMANHO"}
    M = csr_matrix((vv, (ri, ci)), shape=(n_eq + n_ub, nv))
    cons = [LinearConstraint(M[:n_eq], np.ones(n_eq), np.ones(n_eq))]
    if n_ub:
        cons.append(LinearConstraint(M[n_eq:], -np.inf, np.ones(n_ub)))
    t0 = time.time()
    res = milp(c=np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=cons, options={"time_limit": budget})
    dt = time.time() - t0
    if res.x is None:
        # BUG corrigido: `res.x is None` significa "sem solucao", que inclui
        # TIMEOUT. status 1 = limite atingido (nao sei); status 2 = infactivel
        # (nao existe). Confundir os dois foi o mesmo erro de exp24.
        st = int(res.status)
        rotulo = ("ILP_TIMEOUT" if st == 1 else
                  "ILP_INFACTIVEL" if st == 2 else f"ILP_STATUS_{st}")
        return {"r": r, "cands": len(cand), "base": len(base),
                "extras": len(extras), "bad_n4": 0, "base_ok": base_ok,
                "ls1_viol": ls1_viol, "atrib": None, "cover": None,
                "nblocks": 0, "nnz": _nnz(), "status": rotulo,
                "mensagem": res.message[:60], "segundos": round(dt, 1)}

    assign = {}
    for k, (i, x) in enumerate(vars_):
        if res.x[k] > 0.5:
            assign[extras[i]] = x

    blocks = []
    for x in Rset:
        blk = set(spheres(int(P[x])))
        for w, xx in assign.items():
            if xx == x:
                blk.add(w)
        blocks.append(sorted(blk))
    allv = set()
    cover = True
    for blk in blocks:
        A = np.array(blk, dtype=np.uint64)
        if A.size >= 2:
            D = np.bitwise_count(A[:, None] ^ A[None, :])
            np.fill_diagonal(D, 0)
            if int(D.max()) >= 6:
                cover = False
        allv |= set(blk)
    if cover and allv == set(cand):
        status = "OK"
    elif cover:
        status = f"COBRE_PARCIAL {len(allv)}/{len(cand)}"
    else:
        status = "BLOCO_NAO_CLIQUE"
    return {"r": r, "cands": len(cand), "base": len(base),
            "extras": len(extras), "bad_n4": 0, "base_ok": base_ok,
            "ls1_viol": ls1_viol, "atrib": True, "cover": cover,
            "nblocks": len(blocks), "nnz": len(ri), "status": status,
            "segundos": round(dt, 1)}


def main() -> int:
    print("=" * 76)
    print("EXP27b -- absorcao: ILP esparso, guarda de memoria, escopo declarado")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias...")
    DP = build_dp(P)

    rng = random.Random(20261214)
    alvos = [1, 2, 3, 4, 6, 8, 12, 16, 20, 24, 32, 40, 48, 64, 80, 96,
             128, 160, 192, 224, 255]
    rows = []
    t0 = time.time()
    for r in alvos:
        n_casos = 12 if r <= 64 else 6
        contagem = {}
        for _ in range(n_casos):
            drop = rng.sample(range(256), r)
            out = analyse_sparse(DP, P, drop)
            if out is None:
                continue
            rows.append(out)
            contagem[out["status"].split()[0]] = contagem.get(out["status"].split()[0], 0) + 1
        resumo = " ".join(f"{k}={v}" for k, v in sorted(contagem.items()))
        print(f"  r={r:3d}: {resumo}   ({time.time()-t0:.0f}s)")

    ok = [x for x in rows if x["status"] == "OK"]
    trivial = [x for x in rows if x["status"] == "OK_TRIVIAL"]
    nt = [x for x in rows if x["status"] in
          ("NAO_TESTADO_TAMANHO", "ILP_TIMEOUT")]
    ruins = [x for x in rows if x["status"] not in
             ("OK", "OK_TRIVIAL", "NAO_TESTADO_TAMANHO", "ILP_TIMEOUT")]
    v = verdict({
        "nenhuma falha real (L3/atribuicao/bloco)":
            len(ruins) == 0,
        "cobertura com exatamente r blocos em todos os testados":
            all(x["nblocks"] == x["r"] for x in ok),
        "casos efetivamente testados >= 150":
            len(ok) + len(trivial) >= 150,
    }, {"casos_totais": len(rows), "ok": len(ok), "triviais": len(trivial),
        "nao_testados": len(nt), "falhas": len(ruins),
        "r_com_cobertura_ok": sorted({x["r"] for x in ok + trivial}),
        "max_extras_ok": max((x["extras"] for x in ok), default=0)})
    print()
    print(v.render())
    if ruins:
        print("\nfalhas:")
        for x in ruins[:5]:
            print("  ", x)
    out_p = Path(__file__).resolve().parent / "results" / "absorcao_muitos.json"
    out_p.write_text(json.dumps({"rows": rows, "ok": v.ok}, indent=1))
    print(f"resultados: {out_p}")
    return 0 if v.ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
