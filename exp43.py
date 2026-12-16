"""EXP43: quantos buracos do kernel de traducao sao REALMENTE viaveis?
          Resolve f por busca exata (nao SAT) e verifica |C| por forca bruta.

CONTEXTO MEDIDO (exp42)
-----------------------
|Ker_tr(N)| = 32, dim 5. Os 30 elementos nao-triviais tem PESO 8 e formam
RM(1,4) = [16,5,8] -- logo QUALQUER subconjunto D tem dmin(D) >= 8.
Todo z do kernel satisfaz d(z,N) = 4 (medido: min=max=4).
O paper usou apenas 2 desses 30 (h e h+J) mais {0,J}.

A condicao (2) do Lemma 2.2 nunca esvazia a interseccao ate |D| = 12:
  |D|= 4 -> |E4|= 69, u vazios: 0
  |D|= 8 -> |E4|=112, u vazios: 0
  |D|=12 -> |E4|=139, u vazios: 0
  |D|=16 -> |E4|=156, u vazios: 4
Logo a condicao (2) sozinha permite |D| = 12. O limite vem da condicao (1).

Como |C| = |N| + |D|, |D|=5 ja da 261.

POR QUE NAO SAT: medido em exp41 -- o CNF de 72 palavras tem 1024 pares a
distancia 6 (40% de densidade) e 39752 clausulas; Kissat/Cadical nao resolvem
em 250s MESMO com solucao conhecida (n=48 resolve em 0.01s, n=72 nao resolve).
CDCL sofre com essa densidade.

ESTRATEGIA EXATA (nova)
-----------------------
Fatorar por coordenada. Para cada coordenada c, o conjunto de palavras que
PODEM receber f(u)=c e' L_c = {u : c in dominio(u)}. A condicao (1) diz que
se u,v com d(u,v)=6 ambos escolhem coordenadas em supp(u^v), e' conflito.

Reformulacao: a escolha f induz, para cada coordenada c, um conjunto
A_c = {u : f(u) = c}. As restricoes:
  (a) A_c sao uma PARTICAO de E (cada u em exatamente um A_c);
  (b) A_c dentro do dominio de cada u;
  (c) para u em A_c e v em A_d com c != d e c,d em supp(u^v): proibido
      quando d(u,v) = 6.

Faco busca em profundidade sobre coordenadas com propagacao, que e' muito mais
eficiente que CDCL neste caso porque a estrutura e' de atribuicao, nao de
satisfabilidade booleana densa.

VERIFICACAO: o codigo final e' verificado por forca bruta (dmin e tamanho).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from exp40 import constroi_N, dmin_de, FULL, Q, ALLW
from evolve_lab.verdict import verdict


def dvec_to(words) -> np.ndarray:
    dv = np.full(Q, 99, dtype=np.int8)
    A = np.array(list(words), dtype=np.uint32)
    for s in range(0, A.size, 128):
        ch = A[s:s + 128]
        dv = np.minimum(dv, np.bitwise_count(ALLW[None, :] ^ ch[:, None]).min(axis=0))
    return dv


def kernel_tr(Nset):
    Ns = sorted(Nset)
    return [z for z in range(1 << 16) if {w ^ z for w in Ns} == Nset]


def computa_E4(Nlist, Dlist):
    A = np.array(Nlist, dtype=np.uint32)
    E = set()
    for p in Dlist:
        dp = np.bitwise_count(A ^ np.uint32(p))
        E |= {int(A[i]) for i in np.nonzero(dp == 4)[0]}
    return sorted(E)


def dominios(Elist, Dlist):
    """dominio[u] = interseccao dos Ag(u,p) sobre buracos a distancia 4."""
    dom = {}
    for u in Elist:
        inter = set(range(16))
        achou = False
        for p in Dlist:
            if int(np.bitwise_count(np.uint32(u) ^ np.uint32(p))) == 4:
                achou = True
                inter &= {c for c in range(16) if ((u >> c) & 1) == ((p >> c) & 1)}
        dom[u] = inter if achou else set(range(16))
    return dom


def resolve_f_exato(Elist, Dlist, limite_nos: int = 4_000_000):
    """DFS sobre palavras, ordem por dominio mais restrito.

    Devolve (f, nos) ou (None, nos).
    """
    dom = dominios(Elist, Dlist)
    if any(not d for d in dom.values()):
        return None, 0

    n = len(Elist)
    ordem = sorted(range(n), key=lambda i: len(dom[Elist[i]]))
    idx_de = {Elist[i]: i for i in range(n)}

    # conflitos: (i,j) com d=6 -> supp
    Earr = np.array(Elist, dtype=np.uint32)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
    conflitos = {}
    for i in range(n):
        lst = []
        for j in range(n):
            if i != j and int(De[i, j]) == 6:
                lst.append((j, int(Earr[i] ^ Earr[j])))
        conflitos[i] = lst

    f = [-1] * n
    nos = [0]

    def viavel(i, c):
        ui = Elist[i]
        for (j, supp) in conflitos[i]:
            if f[j] == -1:
                continue
            cj = f[j]
            if cj != c and ((supp >> c) & 1) and ((supp >> cj) & 1):
                return False
        return True

    def dfs(k):
        if nos[0] > limite_nos:
            return False
        nos[0] += 1
        if k == n:
            return True
        i = ordem[k]
        for c in sorted(dom[Elist[i]]):
            if viavel(i, c):
                f[i] = c
                if dfs(k + 1):
                    return True
                f[i] = -1
        return False

    ok = dfs(0)
    if not ok:
        return None, nos[0]
    return {Elist[i]: f[i] for i in range(n)}, nos[0]


def constroi(Nlist, Elist, Dlist, fmap):
    Es = set(Elist)
    C = set(w for w in Nlist if w not in Es)
    for u in Elist:
        C.add(u ^ (1 << fmap[u]))
    C |= set(Dlist)
    return C


def main() -> int:
    print("=" * 76)
    print("EXP43 -- busca exata (DFS) sobre buracos do kernel de traducao")
    print("=" * 76)
    T0 = time.time()
    Nlist = [int(w) for w in json.loads(
        (Path(__file__).resolve().parent / "results" /
         "preparata16.json").read_text())["words"]]
    # usar o N geometrico do exp40 (o NR verdadeiro)
    Ngeo, L = constroi_N()
    print(f"|N_geometrico| = {len(Ngeo)} dmin = {dmin_de(Ngeo)}")
    Nset = set(Ngeo)
    Nlist = sorted(Nset)

    ker = kernel_tr(Nset)
    w8 = [z for z in ker if bin(z).count("1") == 8]
    print(f"|Ker_tr| = {len(ker)}  candidatos de peso 8: {len(w8)}")

    resultados = []
    melhor = (0, None, None)
    for k in (4, 5, 6, 8, 10, 12):
        Dk = w8[:k]
        Elist = computa_E4(Nlist, Dk)
        t1 = time.time()
        f, nos = resolve_f_exato(Elist, Dk)
        dt = time.time() - t1
        linha = f"|D|={k:2d}: |E4|={len(Elist):3d}"
        if f is None:
            linha += f"  SEM SOLUCAO ({nos} nos, {dt:.1f}s)"
            print(linha)
            resultados.append({"k": k, "|E4|": len(Elist), "ok": False,
                               "nos": nos})
            continue
        C = constroi(Nlist, Elist, Dk, f)
        dm = dmin_de(C)
        linha += f"  |C|={len(C):3d} dmin={dm}  ({nos} nos, {dt:.1f}s)"
        if dm >= 5 and len(C) > melhor[0]:
            linha += "  <== MELHOR"
            melhor = (len(C), sorted(C), k)
        print(linha)
        resultados.append({"k": k, "|E4|": len(Elist), "|C|": len(C),
                           "dmin": dm, "nos": nos, "ok": dm >= 5})

    nb, Cb, kb = melhor
    print(f"\nMELHOR: {nb} palavras (|D|={kb})")
    v = verdict({
        "reproduzi 260 (|D|=4)": nb >= 260,
        "A(16,5) >= 261 com |D| > 4": nb >= 261,
    }, {"melhor": nb, "k": kb, "segundos": round(time.time() - T0, 1),
        "por_k": [(x["k"], x.get("|C|"), x.get("dmin")) for x in resultados]})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "kernel_buracos.json"
    out.write_text(json.dumps({"melhor": nb, "k": kb, "por_k": resultados,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}")
    if Cb:
        (Path(__file__).resolve().parent / "results" /
         "C_kernel.json").write_text(json.dumps(Cb))
    return 0 if nb >= 261 else 2


if __name__ == "__main__":
    raise SystemExit(main())
