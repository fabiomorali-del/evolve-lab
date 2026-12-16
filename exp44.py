"""EXP44: min-conflicts para o CSP de Grauman -- validado no caso conhecido.

DIAGNOSTICO QUE LEVOU AQUI
--------------------------
exp41/43: SAT (Kissat/Cadical/Glucose/Minisat) NAO resolve o CNF de 72 palavras
a partir do zero. Mas com o f do paper como ASSUMPTIONS, Cadical responde SAT
em 0.04s. Conclusao: o CNF esta CORRETO e o solver esta CORRETO -- o problema
e puramente BUSCA (o espaco de busca e' grande, a solucao e' rara).

DFS ingenuo tambem falha (4M nos, sem solucao). A ferramenta certa para CSP
desse tamanho e' MIN-CONFLICTS (busca local), que e' ordens de magnitude
melhor que DFS quando as solucoes existem mas sao raras.

DISCIPLINA: min-conflicts e' validado no D do paper (|D|=4, solucao conhecida)
ANTES de ser usado em |D| > 4. Se falhar no caso conhecido, esta quebrado.

O CSP
-----
Variaveis: u em E. Dominio: dominio[u] (intersecao dos Ag(u,p)).
Restricao (1): u,v com d(u,v)=6, f(u)!=f(v) => NAO ambos em supp(u^v).

Min-conflicts: comeca aleatorio, repetidamente pega uma variavel em conflito e
move para o valor que minimiza conflitos (com ruido aleatorio para escapar de
platôs).
"""

from __future__ import annotations

import json
import random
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
    dom = {}
    for u in Elist:
        inter, achou = set(range(16)), False
        for p in Dlist:
            if int(np.bitwise_count(np.uint32(u) ^ np.uint32(p))) == 4:
                achou = True
                inter &= {c for c in range(16) if ((u >> c) & 1) == ((p >> c) & 1)}
        dom[u] = inter if achou else set(range(16))
    return dom


def min_conflicts(Elist, Dlist, rng, max_passos: int = 300_000):
    """Min-conflicts com ruido. Devolve (f, None) ou (None, motivo)."""
    dom = dominios(Elist, Dlist)
    if any(not d for d in dom.values()):
        return None, "dominio vazio"

    n = len(Elist)
    indice = {u: i for i, u in enumerate(Elist)}
    Earr = np.array(Elist, dtype=np.uint32)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])

    # lista de restricoes binarias: (i, j, supp)
    restr = []
    for i in range(n):
        for j in range(i + 1, n):
            if int(De[i, j]) == 6:
                restr.append((i, j, int(Earr[i] ^ Earr[j])))
    # adjacencia: para cada i, lista de (j, supp)
    adj = [[] for _ in range(n)]
    for (i, j, supp) in restr:
        adj[i].append((j, supp))
        adj[j].append((i, supp))

    def viola(i, ci, f):
        """conflitos que a variavel i tem com valor ci, dado f."""
        k = 0
        for (j, supp) in adj[i]:
            cj = f[j]
            if cj < 0 or cj == ci:
                continue
            if ((supp >> ci) & 1) and ((supp >> cj) & 1):
                k += 1
        return k

    def total_conflitos(f):
        k = 0
        for (i, j, supp) in restr:
            ci, cj = f[i], f[j]
            if ci == cj:
                continue
            if ((supp >> ci) & 1) and ((supp >> cj) & 1):
                k += 1
        return k

    for tentativa in range(8):
        f = [-1] * n
        for i in range(n):
            op = sorted(dom[Elist[i]])
            f[i] = op[rng.randrange(len(op))]
        for passo in range(max_passos // 8):
            # lista de variaveis em conflito
            conf = []
            for (i, j, supp) in restr:
                ci, cj = f[i], f[j]
                if ci != cj and ((supp >> ci) & 1) and ((supp >> cj) & 1):
                    conf.append(i)
                    conf.append(j)
            if not conf:
                return {Elist[i]: f[i] for i in range(n)}, None
            v = conf[rng.randrange(len(conf))]
            if rng.random() < 0.25:
                op = sorted(dom[Elist[v]])
                f[v] = op[rng.randrange(len(op))]
            else:
                op = sorted(dom[Elist[v]])
                melhor, best = None, None
                for c in op:
                    k = viola(v, c, f)
                    if best is None or k < best:
                        best, melhor = k, c
                f[v] = melhor
    return None, f"nao convergiu ({total_conflitos(f)} conflitos restantes)"


def constroi(Nlist, Elist, Dlist, fmap):
    Es = set(Elist)
    C = set(w for w in Nlist if w not in Es)
    for u in Elist:
        C.add(u ^ (1 << fmap[u]))
    C |= set(Dlist)
    return C


def main() -> int:
    print("=" * 76)
    print("EXP44 -- min-conflicts, validado no caso conhecido antes de extrapolar")
    print("=" * 76)
    T0 = time.time()
    rng = random.Random(20261214)

    Ngeo, L = constroi_N()
    Nlist = sorted(Ngeo)
    print(f"|N| = {len(Nlist)} dmin = {dmin_de(Nlist)}")

    h = sum(1 << p for p in range(16) if (p >> 2) in (0, 1))
    Dpaper = [0, h, FULL ^ h, FULL]

    # ---------- VALIDACAO no caso conhecido ----------
    print("\n--- validacao: D do paper (solucao conhecida) ---")
    E0 = computa_E4(Nlist, Dpaper)
    print(f"|E4| = {len(E0)}")
    t1 = time.time()
    f0, erro0 = min_conflicts(E0, Dpaper, rng)
    print(f"min-conflicts: {'SOLUCAO' if f0 else erro0}  "
          f"({time.time()-t1:.1f}s)")
    ok_valid = False
    if f0:
        C0 = constroi(Nlist, E0, Dpaper, f0)
        dm0 = dmin_de(C0)
        print(f"  |C| = {len(C0)}  dmin = {dm0}")
        ok_valid = (len(C0) == 260 and dm0 >= 5)
        print(f"  VALIDACAO: {'OK' if ok_valid else 'FALHOU'}")
    if not ok_valid:
        print("\nmin-conflicts nao passou no caso conhecido -- nao extrapolo.")
        v = verdict({"min-conflicts validado no caso conhecido": False},
                    {"|C|": None})
        print()
        print(v.render())
        return 2

    # ---------- extrapolacao ----------
    ker = kernel_tr(Ngeo)
    w8 = [z for z in ker if bin(z).count("1") == 8]
    print(f"\n--- extrapolacao: |Ker_tr|={len(ker)}, {len(w8)} de peso 8 ---")

    resultados = []
    melhor = (0, None, None)
    for k in (5, 6, 8, 10, 12, 16):
        if k > len(w8):
            continue
        Dk = w8[:k]
        Elist = computa_E4(Nlist, Dk)
        t1 = time.time()
        f, erro = min_conflicts(Elist, Dk, rng)
        dt = time.time() - t1
        linha = f"|D|={k:2d}: |E4|={len(Elist):3d}"
        if not f:
            linha += f"  {erro}  ({dt:.1f}s)"
            print(linha)
            resultados.append({"k": k, "|E4|": len(Elist), "ok": False})
            continue
        C = constroi(Nlist, Elist, Dk, f)
        dm = dmin_de(C)
        linha += f"  |C|={len(C):3d} dmin={dm}  ({dt:.1f}s)"
        if dm >= 5 and len(C) > melhor[0]:
            linha += "  <== MELHOR"
            melhor = (len(C), sorted(C), k)
        print(linha)
        resultados.append({"k": k, "|E4|": len(Elist), "|C|": len(C),
                           "dmin": dm, "ok": dm >= 5})

    nb, Cb, kb = melhor
    print(f"\nMELHOR: {nb} palavras (|D|={kb})")
    v = verdict({
        "min-conflicts validado no caso conhecido (260)": ok_valid,
        "A(16,5) >= 261 com |D| > 4": nb >= 261,
        "codigo verificado tem dmin >= 5": nb > 0,
    }, {"melhor": nb, "k": kb, "segundos": round(time.time() - T0, 1),
        "por_k": [(x["k"], x.get("|C|"), x.get("dmin")) for x in resultados]})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "minconf.json"
    out.write_text(json.dumps({"melhor": nb, "k": kb, "por_k": resultados,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}")
    if Cb:
        (Path(__file__).resolve().parent / "results" /
         "C_minconf.json").write_text(json.dumps(Cb))
    return 0 if nb >= 261 else 2


if __name__ == "__main__":
    raise SystemExit(main())
