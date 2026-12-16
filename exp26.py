"""EXP26: a absorcao dos extras -- o passo que falta para a prova geral.

ARGUMENTO ANALITICO (para testar)
---------------------------------
C(x) = {x} uniao esfera-1(x), diametro 2. Seja w um candidato EXTRA com
x em N4(w) (isto e, dist(w,x) <= 4). Para qualquer y em C(x),

    dist(w, y) <= dist(w, x) + dist(x, y) <= 4 + 1 = 5 < 6.

LS1. Logo w e compativel com TODO elemento de C(x), para qualquer x em N4(w).
     Portanto o unico conflito possivel ao anexar extras ao bloco C(x) e entre
     DOIS EXTRAS anexados ao mesmo x (dist(w,w') pode chegar a 8).

A PROVA FICARIA ASSIM
---------------------
Blocos B_x = C(x) uniao {extras anexados a x}, um bloco por x em R.
  - Por LS1, extra vs C(x) sempre OK.
  - Extra vs extra no mesmo bloco: precisa de escolha cuidadosa.
  - C(x) vs C(x): diametro 2, OK.
Se existe ATRIBUICAO de cada extra a um x em N4(w) sem criar par extra-extra
a distancia >= 6 no mesmo bloco, entao {B_x} e cobertura por r cliques,
logo alpha <= r e a lei segue.

Este script:
  1. verifica LS1 numericamente (todos os extras, todos os x, todos os y),
  2. verifica N4(w) contido em R para todo candidato (e nao vazio),
  3. resolve a atribuicao por ILP (variaveis z[w][x], restricao por par conflitante),
  4. VERIFICA a cobertura resultante por forca bruta.

Se 1-4 passarem para varios r, a prova geral esta a um passo de forma:
resta mostrar que o ILP de atribuicao e sempre factivel (argumento de Hall).
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict
from exp24 import build_dp

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
N = 16
ALLW = np.arange(1 << N, dtype=np.uint64)


def spheres(x: int) -> set[int]:
    """C(x) = {x} uniao {x ^ (1<<b)}."""
    return {x} | {x ^ (1 << b) for b in range(N)}


def analyse_r(DP, P, drop, verbose=False):
    """Devolve dicionario com as verificacoes e a cobertura, ou None."""
    Rset = set(int(i) for i in drop)
    keep = [i for i in range(256) if i not in Rset]
    d = DP[:, keep].min(axis=1)
    cand = [int(w) for w in ALLW[d >= 5]]
    r = len(Rset)
    if not cand:
        return None

    # --- LS0: N4(w) contido em R e nao vazio (L3)
    bad_n4 = 0
    n4_of = {}
    for w in cand:
        n4 = [int(j) for j in np.nonzero(DP[w] <= 4)[0]]
        n4_of[w] = n4
        if not n4 or not set(n4) <= Rset:
            bad_n4 += 1

    # --- separar base (|N4|=1) e extras
    base = [w for w in cand if len(n4_of[w]) == 1]
    extras = [w for w in cand if len(n4_of[w]) >= 2]

    # --- base deve ser exatamente a uniao dos C(x) para x em R
    uniao = set()
    for x in Rset:
        uniao |= spheres(int(P[x]))
    base_ok = set(base) == uniao

    # --- LS1: extra vs C(x) a distancia <= 5 para todo x em N4(w)
    ls1_viol = 0
    if extras:
        E = np.array(extras, dtype=np.uint64)
        for x in Rset:
            cx = sorted(spheres(int(P[x])))
            # extras que tem x no N4
            sel = [i for i, w in enumerate(extras) if x in n4_of[w]]
            if not sel:
                continue
            A = np.array([extras[i] for i in sel], dtype=np.uint64)
            C = np.array(cx, dtype=np.uint64)
            D = np.bitwise_count(A[:, None] ^ C[None, :])
            if int(D.max()) > 5:
                ls1_viol += 1

    # --- atribuicao dos extras por ILP
    atrib_ok = True
    assign = {}
    if extras:
        vars_ = []
        for i, w in enumerate(extras):
            for x in n4_of[w]:
                vars_.append((i, x))
        idx = {v: k for k, v in enumerate(vars_)}
        nv = len(vars_)
        rows_eq, b_eq = [], []
        for i in range(len(extras)):
            row = np.zeros(nv)
            for x in n4_of[extras[i]]:
                row[idx[(i, x)]] = 1
            rows_eq.append(row)
            b_eq.append(1.0)
        # conflitos extra-extra no mesmo x
        rows_ub, b_ub = [], []
        Earr = np.array(extras, dtype=np.uint64)
        Dextra = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
        for x in Rset:
            members = [i for i, w in enumerate(extras) if x in n4_of[w]]
            for a in range(len(members)):
                for b in range(a + 1, len(members)):
                    i, j = members[a], members[b]
                    if Dextra[i, j] >= 6:
                        row = np.zeros(nv)
                        row[idx[(i, x)]] = 1
                        row[idx[(j, x)]] = 1
                        rows_ub.append(row)
                        b_ub.append(1.0)
        cons = [LinearConstraint(np.array(rows_eq), np.array(b_eq), np.array(b_eq))]
        if rows_ub:
            cons.append(LinearConstraint(np.array(rows_ub), -np.inf, np.array(b_ub)))
        res = milp(c=np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(0, 1),
                   constraints=cons)
        if res.x is None:
            atrib_ok = False
        else:
            for k, (i, x) in enumerate(vars_):
                if res.x[k] > 0.5:
                    assign[extras[i]] = x

    # --- construir e VERIFICAR a cobertura
    cover_ok, cover_msg = False, "atribuicao falhou"
    nblocks = 0
    if atrib_ok:
        blocks = []
        for x in Rset:
            blk = set(spheres(int(P[x])))
            for w, xx in assign.items():
                if xx == x:
                    blk.add(w)
            blocks.append(sorted(blk))
        nblocks = len(blocks)
        # forca bruta: cada bloco e clique e cobre tudo
        allv = set()
        ok = True
        why = ""
        for blk in blocks:
            A = np.array(blk, dtype=np.uint64)
            A = A[A < (1 << N)]  # C(x) tem palavras de 16 bits, extras tambem
            if A.size >= 2:
                D = np.bitwise_count(A[:, None] ^ A[None, :])
                np.fill_diagonal(D, 0)
                if int(D.max()) >= 6:
                    ok = False
                    why = f"bloco diam {int(D.max())}"
                    break
            allv |= set(int(v) for v in blk)
        if ok:
            if allv == set(cand):
                cover_ok = True
                cover_msg = f"{nblocks} blocos, cobrem {len(cand)} vertices"
            else:
                cover_msg = f"cobre {len(allv)} de {len(cand)}"
        else:
            cover_msg = why

    return {"r": r, "cands": len(cand), "base": len(base), "extras": len(extras),
            "bad_n4": bad_n4, "base_ok": base_ok, "ls1_viol": ls1_viol,
            "atrib_ok": atrib_ok, "cover_ok": cover_ok, "nblocks": nblocks,
            "cover_msg": cover_msg}


def main() -> int:
    print("=" * 76)
    print("EXP26 -- absorcao dos extras: LS1 + atribuicao + cobertura verificada")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias...")
    DP = build_dp(P)
    rng = random.Random(20261214)

    rows = []
    for r in (1, 2, 4, 8, 16, 24, 32, 48, 64, 96, 128):
        drop = rng.sample(range(256), r)
        out = analyse_r(DP, P, drop)
        if out is None:
            print(f"r={r}: sem candidatos")
            continue
        rows.append(out)
        marca = "OK" if out["cover_ok"] and out["extras"] >= 0 else "FALHOU"
        print(f"  r={out['r']:3d}: cands={out['cands']:4d} base={out['base']:4d} "
              f"extras={out['extras']:3d} n4_fora={out['bad_n4']} "
              f"base==uniao={out['base_ok']} LS1_viol={out['ls1_viol']} "
              f"atrib={out['atrib_ok']} cover={out['cover_ok']} [{marca}]")
        if not (out["cover_ok"] and out["bad_n4"] == 0 and out["base_ok"]
                and out["ls1_viol"] == 0 and out["atrib_ok"]):
            print(f"       detalhe: {out['cover_msg']}")

    v = verdict({
        "todo candidato tem N4 contido em R e nao vazio (L3)":
            all(x["bad_n4"] == 0 for x in rows),
        "base (|N4|=1) == uniao dos C(x)": all(x["base_ok"] for x in rows),
        "LS1: extra vs C(x) sempre <= 5": all(x["ls1_viol"] == 0 for x in rows),
        "atribuicao dos extras factivel (ILP)": all(x["atrib_ok"] for x in rows),
        "cobertura verificada e == r blocos":
            all(x["cover_ok"] and x["nblocks"] == x["r"] for x in rows),
    }, {"casos": len(rows), "r_medidos": [x["r"] for x in rows],
        "extras": [(x["r"], x["extras"]) for x in rows]})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "absorcao.json"
    out.write_text(json.dumps({"rows": rows, "ok": v.ok}, indent=1))
    print(f"resultados: {out}")
    if v.ok:
        print("\nABSORCAO FUNCIONA em todos os r testados: LS1 vale, a atribuicao")
        print("e factivel, e a cobertura tem exatamente r blocos verificados.")
        print("Falta so um argumento de Hall para dizer que o ILP e SEMPRE factivel.")
    return 0 if v.ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
