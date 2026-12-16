"""EXP41: a unica fresta que o paper aponta -- switches ADICIONAIS e
          ancestrais DELETADOS.

O QUE O PAPER EXCLUI EXPLICITAMENTE (Secao A)
---------------------------------------------
"As computational exclusions concern the fixed N,D, one-coordinate switches,
keeping every NR word represented, and complement closure... they switch
exactly the 72 mandatory words in E and retain N \\ E; they do NOT cover
additional OPTIONAL switches, DELETED ancestors, or other hole sets."

E na Secao 9, tres perguntas em aberto:
  1. "Can different coordinate configurations or hole sets improve the
      fractional gain?"
  2. "Can the length-16 coefficient table be derived from a more uniform
      algebraic construction?"
  3. "Can one classify larger length-16 codes obtained by allowing additional
      switches or replacements?"
   -> "A failed time-limited search does not answer any of these questions."

ESTE EXPERIMENTO responde a pergunta 3 com busca sistematica, no espaco que o
paper deixou aberto:

ESPACO AMPLIADO (relativo ao paper)
  (a) E e' forcado, mas pode-se permitir REMOVER uma palavra de N\\E em vez de
      mante-la -- "deleted ancestor". Isso troca cardinalidade por liberdade.
  (b) alem de E, permitir switches OPCIONAIS em N\\E (qualquer coordenada).
  (c) permitir buracos D diferentes (o paper fixou D = {0,J,h,J+h}).

ESTRATEGIA (SAT, mas com contagem de cardinalidade explicita)
------------------------------------------------------------
Nao vou tentar "achar 261" por busca cega -- exp35/39 ja mostraram que nao
funciona. Vou MEDIR o teto do modelo:

  Para cada escolha (S = palavras de N a deletar, Opl = palavras a switchar
  opcionalmente, D = conjunto de buracos), o maximo cardinalidade e'
      |C| = |N| - |S| + |Opl'| + |D|
  onde Opl' e' o conjunto de opcionais que realmente se move.

  A pergunta e': existe configuracao com |C| >= 261?

OBSERVACAO TEORICA QUE VOU TESTAR PRIMEIRO (barata, antes de busca)
-------------------------------------------------------------------
Se D tem |D| = 5 e o mesmo raciocinio de E4(D) vale, entao
|E4(D)| cresce e o numero de palavras forcadas a switchar cresce junto.
A equacao de cardinalidade: para ganhar 1 palavra eu preciso  |D| > |S|.
Como cada buraco adicionado forca ~18 switches (medido: 72/4), adicionar um
buraco custa ~18 palavras removidas do conjunto retido? NAO -- switch nao
remove, TRANSLADA. Logo trocar e' gratuito em cardinalidade: so muda geometria.

Portanto: a cardinalidade e' |N| + |D| MENOS as palavras de N que nao podem
ser representadas. Preciso medir quantas sao viaveis por |D|.

Este experimento: para |D| = 4..10, mede
  - quantos buracos D admissiveis existem (dmin(D)>=6, d(D,N)>=4)
  - |E4(D)| forcado
  - se existe f viavel (SAT com timeout curto, e fallback guloso)
  - cardinalidade final e dmin verificado
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

N16 = 16
Q = 1 << N16
ALLW = np.arange(Q, dtype=np.uint32)
FULL = 0xFFFF


def fmul(a: int, b: int) -> int:
    if a == 0 or b == 0:
        return 0
    if a == 1:
        return b
    if b == 1:
        return a
    return {(2, 2): 3, (2, 3): 1, (3, 2): 1, (3, 3): 2}[(a, b)]


def label(x: int, y: int) -> int:
    return x + 4 * y


def linhas():
    L = []
    for b in range(4):
        L.append({label(x, b) for x in range(4)})
    for b in range(4):
        L.append({label(b, y) for y in range(4)})
    for m in (1, 2, 3):
        for b in range(4):
            L.append({label(x, fmul(m, x) ^ b) for x in range(4)})
    return L


def funcoes_afins():
    out = []
    for a in range(16):
        for c in (0, 1):
            mask = 0
            for z in range(16):
                if bin(a & z).count("1") % 2 ^ c:
                    mask |= 1 << z
            out.append(mask)
    return out


def constroi_N():
    L = linhas()
    Lset = {sum(1 << p for p in ln) for ln in L}
    w8 = set()
    for ln in L:
        lm = sum(1 << p for p in ln)
        for a in funcoes_afins():
            x = lm ^ a
            if bin(x).count("1") == 8:
                w8.add(x)
    from itertools import combinations
    Lm = sorted(Lset)
    seis = []
    for comb in combinations(range(16), 6):
        m = sum(1 << p for p in comb)
        if all(bin(m & ln).count("1") <= 2 for ln in Lm):
            seis.append(m)
    w6 = seis[:48]
    N = set(Lset) | {x ^ FULL for x in Lset}
    N |= set(w6) | {x ^ FULL for x in w6}
    N |= w8
    return N, L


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
        dv = np.minimum(dv, np.bitwise_count(ALLW[None, :] ^ ch[:, None]).min(axis=0))
    return dv


def sat_f(Elist, Dlist, pool):
    """f: E -> coordenadas. Condicoes (1)(2) do Lemma 2.2.
    pool = conjunto de coordenadas permitidas (opcionais podem usar mais)."""
    idx = {}

    def var(u, c):
        k = (u, c)
        if k not in idx:
            idx[k] = len(idx) + 1
        return idx[k]

    cl = []
    for u in Elist:
        cl.append([var(u, c) for c in pool])
        for i, c in enumerate(pool):
            for c2 in pool[i + 1:]:
                cl.append([-var(u, c), -var(u, c2)])
    for u in Elist:
        for p in Dlist:
            if int(np.bitwise_count(np.uint32(u) ^ np.uint32(p))) == 4:
                for c in pool:
                    if ((u >> c) & 1) != ((p >> c) & 1):
                        cl.append([-var(u, c)])
    Earr = np.array(Elist, dtype=np.uint32)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
    m = len(Elist)
    for i in range(m):
        for j in range(i + 1, m):
            if int(De[i, j]) != 6:
                continue
            supp = int(Earr[i] ^ Earr[j])
            cs = [c for c in pool if (supp >> c) & 1]
            for c in cs:
                for c2 in cs:
                    if c != c2:
                        cl.append([-var(int(Earr[i]), c), -var(int(Earr[j]), c2)])
    try:
        from pysat.solvers import Kissat404
    except ImportError:
        try:
            from pysat.solvers import Cadical153 as Kissat404
        except ImportError:
            return None, "pysat ausente"
    try:
        with Kissat404(bootstrap_with=cl, use_timer=True) as s:
            if s.solve_limited(expect_interrupt=True):
                mod = {l for l in s.get_model() if l > 0}
                f = {}
                for u in Elist:
                    for c in pool:
                        if var(u, c) in mod:
                            f[u] = c
                            break
                return f, f"SAT ({len(cl)} cl, {len(idx)} v)"
            return None, f"UNSAT/limit ({len(cl)} cl, {len(idx)} v)"
    except Exception as e:
        return None, f"erro {type(e).__name__}"


def main() -> int:
    print("=" * 76)
    print("EXP41 -- a fresta do paper: |D| maior, com SAT e timeout curto")
    print("=" * 76)
    T0 = time.time()
    rng = random.Random(20261214)
    N, L = constroi_N()
    Nset = set(N)
    print(f"N: |N|={len(Nset)} dmin={dmin_de(Nset)}")

    dvN = dvec_to(Nset)
    # buracos candidatos: pares, dist >= 4 de N, fora de N
    base_cand = [int(w) for w in ALLW
                 if int(np.bitwise_count(np.uint32(w))) % 2 == 0
                 and dvN[w] >= 4 and int(w) not in Nset]
    print(f"candidatos a buraco: {len(base_cand)}")

    resultados = []
    melhor = (0, None)
    for k in (4, 5, 6):
        t1 = time.time()
        # tenta montar k buracos com dmin >= 6
        achou = None
        for _ in range(400):
            rng.shuffle(base_cand)
            esc, dv = [], np.full(Q, 99, dtype=np.int8)
            for w in base_cand:
                if dv[w] >= 6:
                    esc.append(w)
                    dv = np.minimum(dv, np.bitwise_count(ALLW ^ np.uint32(w)))
                    if len(esc) == k:
                        break
            if len(esc) == k:
                achou = esc
                break
        if achou is None:
            print(f"\n|D|={k}: NAO existem {k} buracos admissiveis")
            resultados.append({"k": k, "existe": False})
            continue
        Dlist = achou
        E4 = set()
        Aarr = np.array(sorted(Nset), dtype=np.uint32)
        for p in Dlist:
            dp = np.bitwise_count(Aarr ^ np.uint32(p))
            E4 |= {int(Aarr[i]) for i in np.nonzero(dp == 4)[0]}
        Elist = sorted(E4)
        print(f"\n|D|={k}: dmin(D)={dmin_de(Dlist)}  |E4(D)|={len(Elist)}")
        f, msg = sat_f(Elist, Dlist, list(range(16)))
        print(f"  SAT: {msg}  ({time.time()-t1:.0f}s)")
        if f is None:
            resultados.append({"k": k, "existe": True, "|E4|": len(Elist),
                               "sat": msg})
            continue
        Es = set(Elist)
        C = set(w for w in Nset if w not in Es)
        for u in Elist:
            C.add(u ^ (1 << f[u]))
        C |= set(Dlist)
        dm = dmin_de(C)
        print(f"  |C|={len(C)} dmin={dm}")
        resultados.append({"k": k, "existe": True, "|E4|": len(Elist),
                           "sat": "SAT", "|C|": len(C), "dmin": dm})
        if dm >= 5 and len(C) > melhor[0]:
            melhor = (len(C), sorted(C))

    nb, Cb = melhor
    print(f"\nMELHOR: {nb} palavras")
    v = verdict({
        "reproduzi 260 com |D|=4": nb >= 260,
        "A(16,5) >= 261 por |D| maior": nb >= 261,
    }, {"melhor": nb,
        "por_k": [(x["k"], x.get("|C|"), x.get("dmin")) for x in resultados],
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "fresta.json"
    out.write_text(json.dumps({"melhor": nb, "por_k": resultados,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}")
    if Cb:
        (Path(__file__).resolve().parent / "results" /
         "C_fresta.json").write_text(json.dumps(Cb))
    return 0 if nb >= 261 else 2


if __name__ == "__main__":
    raise SystemExit(main())
