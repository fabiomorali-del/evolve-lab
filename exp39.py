"""EXP39: resolve f por busca gulosa com reparo -- reproduz Grauman e generaliza.

POR QUE NAO SAT
---------------
A codificacao SAT de exp38 (72 palavras x 16 coordenadas, 50522 clausulas,
1152 variaveis) NAO terminou em 200s em Kissat404/Minisat22/Glucose4. Isso e
suspeito para uma instancia desse tamanho -- provavelmente e UNSAT DIFICIL
(ou a codificacao tem redundancia que mata a propagacao).

Caminho direto: as condicoes do Lemma 2.2 sao LOCAIS. Posso resolver f por
guloso + reparo e VERIFICAR o resultado por forca bruta. Se o codigo final tem
dmin >= 5, a construcao esta correta -- nao importa como f foi achada.

  (2) para u em E, p em D com d(u,p)=4: f(u) precisa estar em Ag(u,p)
      (as 12 coordenadas onde u e p coincidem). Se u tem varios buracos,
      f(u) em INTERSECAO dos Ag.
  (1) para u,v em E com d(u,v)=6: nao pode f(u),f(v) ambos em supp(u xor v)
      com f(u) != f(v).

Algoritmo:
  - dominio[u] = intersecao dos Ag(u,p).
  - repetir: para cada u com conflito, remover f(u) do dominio e reescolher.
  - se dominio vazio, desistir daquele D.

Depois: construir C e VERIFICAR dmin por forca bruta.
Se |C| >= 261 com dmin >= 5, isso SUPERA o recorde publicado de 260.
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

N = 16
Q = 1 << N
ALLW = np.arange(Q, dtype=np.uint32)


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


def acha_D(Nset: set[int], k: int, rng: random.Random, tent: int = 3000):
    """k buracos pares, dmin >= 6, dist >= 4 de N, disjuntos de N."""
    dvN = dvec_to(Nset)
    cand = [int(w) for w in ALLW
            if int(np.bitwise_count(np.uint32(w))) % 2 == 0
            and dvN[w] >= 4 and int(w) not in Nset]
    rng.shuffle(cand)
    melhor = []
    for _ in range(tent):
        escolha, dv = [], np.full(Q, 99, dtype=np.int8)
        for w in cand:
            if dv[w] >= 6:
                escolha.append(w)
                dv = np.minimum(dv, np.bitwise_count(ALLW ^ np.uint32(w)))
                if len(escolha) == k:
                    return escolha
        if len(escolha) > len(melhor):
            melhor = escolha
        rng.shuffle(cand)
    return melhor if len(melhor) == k else None


def calcula_E(Nlist, Dlist):
    A = np.array(Nlist, dtype=np.uint32)
    E = set()
    for p in Dlist:
        dp = np.bitwise_count(A ^ np.uint32(p))
        E |= {int(A[i]) for i in np.nonzero(dp == 4)[0]}
    return sorted(E)


def resolve_f(Elist, Dlist, rng, tentativas=400):
    """Guloso com reparo. Devolve f (dict) ou None."""
    dominio = {}
    for u in Elist:
        ags = []
        for p in Dlist:
            if int(np.bitwise_count(np.uint32(u) ^ np.uint32(p))) == 4:
                ags.append({c for c in range(N) if ((u >> c) & 1) == ((p >> c) & 1)})
        if not ags:
            dominio[u] = set(range(N))
        else:
            d = set(ags[0])
            for s in ags[1:]:
                d &= s
            dominio[u] = d
        if not dominio[u]:
            return None, "dominio vazio"

    # pares a distancia 6
    Earr = np.array(Elist, dtype=np.uint32)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
    m = len(Elist)
    pares6 = []
    for i in range(m):
        for j in range(i + 1, m):
            if int(De[i, j]) == 6:
                supp = int(Earr[i] ^ Earr[j])
                pares6.append((i, j, supp))

    def conflitos(f):
        out = []
        for i, j, supp in pares6:
            cu, cv = f[i], f[j]
            if cu != cv and ((supp >> cu) & 1) and ((supp >> cv) & 1):
                out.append((i, j))
        return out

    for tent in range(tentativas):
        f = {}
        for i, u in enumerate(Elist):
            dom = list(dominio[u])
            f[i] = rng.choice(dom)
        for _ in range(60):
            conf = conflitos(f)
            if not conf:
                return {Elist[i]: f[i] for i in f}, "OK"
            for (i, j) in conf[:6]:
                # reescolhe um dos dois, removendo a coordenada conflitante
                alvo = rng.choice([i, j])
                u = Elist[alvo]
                atual = f[alvo]
                dom = list(dominio[u])
                if len(dom) > 1:
                    opcoes = [c for c in dom if c != atual]
                    f[alvo] = rng.choice(opcoes)
        if tent % 100 == 0:
            rng.shuffle(Elist)
    return None, "nao convergiu"


def constroi(Nlist, Elist, Dlist, f_map):
    Eset = set(Elist)
    C = set(w for w in Nlist if w not in Eset)
    for u in Elist:
        C.add(u ^ (1 << f_map[u]))
    C |= set(Dlist)
    return C


def main() -> int:
    print("=" * 76)
    print("EXP39 -- Grauman por guloso+reparo, generalizado para |D| = 4..8")
    print("=" * 76)
    T0 = time.time()
    rng = random.Random(20261214)
    Nlist = [int(w) for w in json.loads(
        (Path(__file__).resolve().parent / "results" /
         "preparata16.json").read_text())["words"]]
    Nset = set(Nlist)
    print(f"N: |N|={len(Nlist)} dmin={dmin_de(Nlist)}")

    resultados = []
    melhor = (0, None)
    for k in (4, 5, 6, 7, 8, 9, 10):
        Dlist = acha_D(Nset, k, rng, tent=1500)
        if Dlist is None:
            print(f"\nk={k}: nao achei {k} buracos admissiveis")
            resultados.append({"k": k, "|D|": None})
            continue
        Elist = calcula_E(Nlist, Dlist)
        f_map, msg = resolve_f(Elist, Dlist, rng)
        linha = f"k={k}: |D|={len(Dlist)} |E4|={len(Elist)} f:{msg}"
        if f_map is None:
            print(linha)
            resultados.append({"k": k, "|D|": len(Dlist), "|E|": len(Elist),
                               "f": msg})
            continue
        C = constroi(Nlist, Elist, Dlist, f_map)
        dm = dmin_de(C)
        linha += f" -> |C|={len(C)} dmin={dm}"
        if dm < 5:
            linha += "  (dmin BAIXO -- condicoes nao bastaram)"
        elif len(C) > 256:
            linha += "  <== PASSOU DE 256"
        print(linha)
        resultados.append({"k": k, "|D|": len(Dlist), "|E|": len(Elist),
                           "|C|": len(C), "dmin": dm})
        if dm >= 5 and len(C) > melhor[0]:
            melhor = (len(C), sorted(C))

    n_best, Cbest = melhor
    print(f"\nMELHOR: {n_best} palavras")
    v = verdict({
        "construi codigo com dmin >= 5": n_best >= 256,
        "A(16,5) >= 260 (Grauman reproduzido)": n_best >= 260,
        "A(16,5) >= 261 (SUPERA o recorde publicado)": n_best >= 261,
    }, {"melhor": n_best,
        "por_k": [(x["k"], x.get("|C|"), x.get("dmin")) for x in resultados],
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "grauman2.json"
    out.write_text(json.dumps({"melhor": n_best, "por_k": resultados,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}")
    if Cbest:
        cp = Path(__file__).resolve().parent / "results" / "C_260.json"
        cp.write_text(json.dumps(Cbest))
        print(f"codigo salvo em: {cp}")
    return 0 if n_best >= 260 else 2


if __name__ == "__main__":
    raise SystemExit(main())
