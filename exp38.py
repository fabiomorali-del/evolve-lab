"""EXP38: a construcao de Grauman implementada como SAT -- e generalizada.

O QUE O PAPER DIZ (verificado, secao 2 e 8)
-------------------------------------------
Lemma 2.2 (Switching with holes). N, D subconjuntos de F2^n, ambos PARES, cada
um com dmin >= 6, e d(N,D) >= 4. Seja E subconjunto de N e f: E -> I. Entao

    C = (N \\ E) uniao sigma_f(E) uniao D,   sigma_f(v) = v + e_{f(v)}

tem dmin >= 5  se e somente se as tres condicoes valem:
  (1) se u,v em E, d(u,v)=6 e f(u) != f(v), entao as DUAS coordenadas
      escolhidas NAO podem ambas estar em supp(u+v);
  (2) se u em E, p em D e d(u,p)=4, entao u_{f(u)} = p_{f(u)};
  (3) todo v em N \\ E dista >= 6 de D.
E entao |C| = |N| + |D|.

Pre-requisito: todo v em E4(D) = {v em N : d(v,p)=4 para algum p em D} tem de
estar em E. Senao (3) falha.

CASO n=16 (secao 8 do paper)
----------------------------
N = translate do codigo de Nordstrom-Robinson (Preparata de comprimento 16).
Os 20 words de peso 4 de N sao as linhas afins de AG(2,4).
QUATRO buracos forcam exatamente 72 switches. Resultado: |C| = 256 + 4 = 260.

O QUE ESTE ARQUIVO FAZ (e o que ele acrescenta)
-----------------------------------------------
1. Acha D (buracos) por busca: palavras PARES, dmin(D) >= 6, d(D,N) >= 4.
2. Calcula E = E4(D) exatamente (todos os que distam 4 de algum buraco).
3. Resolve f por SAT (CaDiCaL), codificando as condicoes (1) e (2).
4. VERIFICA o codigo final por forca bruta, do zero.

ACRESCINTO -- a generalizacao que o paper NAO faz: o paper fixa 4 buracos porque
precisa de 4. Mas a contabilidade |C| = |N| + |D| vale para QUALQUER |D| que
satisfaca as condicoes. Se |D| = 5 funcionar, temos A(16,5) >= 261: um recorde.
Este script testa |D| = 4, 5, 6, 7, 8.

Se 261 sair, e RECORDE (tabela de Brouwer registra 260).
"""

from __future__ import annotations

import itertools
import json
import random
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

N = 16
Q = 1 << N
ALLW = np.arange(Q, dtype=np.uint32)
D_HOLE = 6      # dmin dos buracos
D_CROSS = 4     # distancia buraco-codigo minima


def dmin_de(words) -> int:
    words = sorted(set(int(x) for x in words))
    if len(words) < 2:
        return -1
    A = np.array(words, dtype=np.uint32)
    best = 99
    for s in range(0, len(A), 128):
        ch = A[s:s + 128]
        D = np.bitwise_count(ch[:, None] ^ A[None, :])
        D[np.arange(ch.size), s + np.arange(ch.size)] = 99
        best = min(best, int(D.min()))
    return best


def dvec_to(words) -> np.ndarray:
    dv = np.full(Q, 99, dtype=np.int8)
    A = np.array(list(words), dtype=np.uint32)
    for s in range(0, A.size, 128):
        ch = A[s:s + 128]
        dv = np.minimum(dv,
                        np.bitwise_count(ALLW[None, :] ^ ch[:, None]).min(axis=0))
    return dv


def acha_D(Nset: set[int], k: int, rng: random.Random,
           tentativas: int = 40000):
    """Acha k buracos pares, dmin >= 6, dist >= 4 de N."""
    # candidatos: pares, dist >= 4 de N (para nao colidir), dist >= 6 entre si
    pares = [int(w) for w in ALLW if int(np.bitwise_count(np.uint32(w))) % 2 == 0]
    dvN = dvec_to(Nset)
    # buracos precisam dist >= 4 de N (d(N,D) >= 4) e nao estar em N
    cand = [w for w in pares if dvN[w] >= D_CROSS and w not in Nset]
    if len(cand) < k:
        return None
    rng.shuffle(cand)
    for _ in range(tentativas // max(1, len(cand))):
        escolha = []
        dv = np.full(Q, 99, dtype=np.int8)
        for w in cand:
            if dv[w] >= D_HOLE:
                escolha.append(w)
                dv = np.minimum(dv, np.bitwise_count(ALLW ^ np.uint32(w)))
                if len(escolha) == k:
                    return escolha
        rng.shuffle(cand)
    return None


def calcula_E(Nlist: list[int], Dlist: list[int]) -> list[int]:
    """E4(D) = {v em N : d(v,p)=4 para algum p em D}."""
    A = np.array(Nlist, dtype=np.uint32)
    E = set()
    for p in Dlist:
        dp = np.bitwise_count(A ^ np.uint32(p))
        E |= {int(A[i]) for i in np.nonzero(dp == 4)[0]}
    return sorted(E)


def sat_f(Nlist: list[int], Elist: list[int], Dlist: list[int]):
    """Resolve f: E -> 0..15 por SAT. Devolve dict w -> coord, ou None.

    Variaveis: para cada u em E e cada coordenada c em 0..15, x[u,c] booleano.
    Exatamente uma c por u (at-least-one + at-most-one).
    Cond (2): se d(u,p)=4 e u_c != p_c, entao NAO x[u,c].
    Cond (1): para u,v em E com d(u,v)=6, e para c != c' ambos em supp(u+v):
              NAO (x[u,c] AND x[v,c']).
    """
    idx = {}
    def var(u, c):
        k = (u, c)
        if k not in idx:
            idx[k] = len(idx) + 1
        return idx[k]

    clausulas = []
    # at-least-one e at-most-one por palavra
    for u in Elist:
        clausulas.append([var(u, c) for c in range(N)])
        for c in range(N):
            for c2 in range(c + 1, N):
                clausulas.append([-var(u, c), -var(u, c2)])
    # cond (2)
    for u in Elist:
        for p in Dlist:
            if int(np.bitwise_count(np.uint32(u) ^ np.uint32(p))) == 4:
                for c in range(N):
                    if ((u >> c) & 1) != ((p >> c) & 1):
                        clausulas.append([-var(u, c)])
    # cond (1)
    Earr = np.array(Elist, dtype=np.uint32)
    m = len(Elist)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
    for i in range(m):
        for j in range(i + 1, m):
            if int(De[i, j]) != 6:
                continue
            supp = int(Earr[i] ^ Earr[j])
            cs = [c for c in range(N) if (supp >> c) & 1]
            for c in cs:
                for c2 in cs:
                    if c != c2:
                        clausulas.append([-var(int(Earr[i]), c),
                                          -var(int(Earr[j]), c2)])
    nv = len(idx)
    try:
        from pysat.solvers import Cadical153
    except ImportError:
        try:
            from pysat.solvers import Glucose3 as Cadical153
        except ImportError:
            return None, "pysat ausente"
    with Cadical153(bootstrap_with=clausulas) as solver:
        if solver.solve():
            modelo = {l: True for l in solver.get_model() if l > 0}
            f_map = {}
            for u in Elist:
                for c in range(N):
                    if modelo.get(var(u, c)):
                        f_map[u] = c
            return f_map, f"SAT ({len(clausulas)} clausulas, {nv} vars)"
        return None, f"UNSAT ({len(clausulas)} clausulas, {nv} vars)"


def constroi(Nlist, Elist, Dlist, f_map):
    """C = (N \\ E) uniao sigma_f(E) uniao D."""
    Eset = set(Elist)
    C = set(w for w in Nlist if w not in Eset)
    for u in Elist:
        C.add(u ^ (1 << f_map[u]))
    C |= set(Dlist)
    return C


def main() -> int:
    print("=" * 76)
    print("EXP38 -- construcao de Grauman (Lemma 2.2) por SAT, generalizada")
    print("=" * 76)
    T0 = time.time()
    rng = random.Random(20261214)
    Nlist = [int(w) for w in json.loads(
        (Path(__file__).resolve().parent / "results" /
         "preparata16.json").read_text())["words"]]
    Nset = set(Nlist)
    print(f"N = Preparata: |N|={len(Nlist)} dmin={dmin_de(Nlist)}")
    pesos = sorted({int(np.bitwise_count(np.uint32(w))) for w in Nlist})
    print(f"pesos em N: {pesos}")
    par = all(p % 2 == 0 for w in Nlist
              for p in [int(np.bitwise_count(np.uint32(w)))])
    print(f"todos pares: {par}")

    resultados = []
    melhor = (0, None)
    for k in (4, 5, 6, 7, 8):
        Dlist = acha_D(Nset, k, rng)
        if Dlist is None:
            print(f"\nk={k}: nao achei buracos admissiveis")
            continue
        dmD = dmin_de(Dlist)
        dvN = dvec_to(Nlist)
        dmin_cross = min(int(dvN[p]) for p in Dlist)
        print(f"\nk={k}: buracos={len(Dlist)} dmin(D)={dmD} "
              f"dist(D,N)min={dmin_cross}")
        Elist = calcula_E(Nlist, Dlist)
        print(f"  |E4(D)| = {len(Elist)} (palavras que distam 4 de algum buraco)")
        f_map, msg = sat_f(Nlist, Elist, Dlist)
        print(f"  SAT: {msg}")
        if f_map is None:
            resultados.append({"k": k, "|D|": len(Dlist), "|E|": len(Elist),
                               "sat": msg, "|C|": None})
            continue
        C = constroi(Nlist, Elist, Dlist, f_map)
        dm = dmin_de(C)
        print(f"  |C| = {len(C)}  dmin verificado = {dm}  "
              f"({time.time()-T0:.0f}s)")
        resultados.append({"k": k, "|D|": len(Dlist), "|E|": len(Elist),
                           "sat": "SAT", "|C|": len(C), "dmin": dm})
        if dm >= 5 and len(C) > melhor[0]:
            melhor = (len(C), sorted(C))
            print(f"  <== MELHOR: {len(C)} palavras")

    n_best, Cbest = melhor
    print(f"\nMELHOR: {n_best} palavras")
    v = verdict({
        "algum codigo construido com dmin >= 5":
            any(x.get("dmin", 0) >= 5 for x in resultados),
        "A(16,5) >= 260 (Grauman reproduzido)": n_best >= 260,
        "A(16,5) >= 261 (RECORDE, supera Brouwer)": n_best >= 261,
    }, {"melhor": n_best, "por_k": [(x["k"], x.get("|C|"), x.get("dmin"))
                                    for x in resultados],
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "grauman.json"
    out.write_text(json.dumps({"melhor": n_best, "por_k": resultados,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}")
    if Cbest:
        cp = Path(__file__).resolve().parent / "results" / "C_grauman.json"
        cp.write_text(json.dumps(Cbest))
        print(f"codigo salvo em: {cp}")
    return 0 if n_best >= 260 else 2


if __name__ == "__main__":
    raise SystemExit(main())
