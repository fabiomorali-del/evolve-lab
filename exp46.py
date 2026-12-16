"""EXP46: o eixo que o paper NAO explorou -- DELETED ANCESTORS.

GENERALIZACAO DO LEMMA 2.2 (derivada aqui, verificada por forca bruta)
----------------------------------------------------------------------
Paper: C = (N\\E) uniao sigma_f(E) uniao D,  |C| = |N| + |D|.
Generalizacao com delecao A:
    C = (N \\(A uniao E)) uniao sigma_f(E) uniao D
    |C| = |N| - |A| + |D|              <-- cada buraco ganha 1, cada delecao custa 1
    E  = E4(D) \\ A                     <-- so precisam de f as palavras que FICAM

As tres condicoes viram DUAS, sobre E apenas:
  (1) u,v em E, d(u,v)=6, f(u)!=f(v) => nao ambos f(u),f(v) em supp(u xor v)
  (2) u em E, p em D com d(u,p)=4 => f(u) = f(u) na coordenada de p (Ag(u,p))
A condicao (3) do paper vira AUTOMATICA: E4(D) subset A uniao E por definicao.

E duas condicoes somem por PARIDADE (todas as palavras de N sao pares):
  - sigma_f(u) vs w em N\\(A uniao E): d(u,w) >= 6 => wt((u xor e_c) xor w)
    = d(u,w) +- 1 em {5,7} >= 5. SEMPRE OK.
  - p vs w mantidas: d >= 4 e par => >= 6; se = 4 entao w em E4(D) e nao foi
    mantida. OK.

POR QUE ISSO IMPORTA
--------------------
exp45: |D|=5 com {0,J}+3 peso-8 e UNSAT *porque* uma palavra tem dominio vazio
pela condicao (2) -- quatro Ag(u,p) de 12 coordenadas com interseccao vazia.
Mas se essa palavra for DELETADA, ela nao precisa de f! A obstrucao desaparece
ao custo de 1.

Conta: |C| = 256 - |A| + |D|. Preciso |D| - |A| >= 5.
  |D|=5, A=0  -> 261   (mas |D|=5 tem 1 dominio vazio => A>=1 => 260)
  |D|=6, A<=1 -> 261
  |D|=8, A<=3 -> 261
  |D|=12, A<=7 -> 261
  |D|=16, A<=11 -> 261   (medido em exp42: 4 dominios vazios em 16 => |C|=268!)

O ponto doce: |D| grande o bastante para o desconto de delecao compensar, e
pequeno o bastante para nao virar 120 dominios vazios (k=30 => |C|=166).

VERIFICACAO: dmin e tamanho por forca bruta, sempre. min-conflicts validado
no caso do paper antes de extrapolar (regra: controle antes de ambicao).
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from exp40 import constroi_N, dmin_de, FULL
from exp44 import computa_E4, kernel_tr, dominios
from evolve_lab.verdict import verdict


def resolve_com_delecao(Elist, Dlist, rng, max_passos=200_000, max_del=None):
    """Min-conflicts sobre E, com delecao gulosa das palavras que nao cedem.

    Devolve (fmap, A, motivo). fmap cobre E = Elist \\ A.
    """
    dom = dominios(Elist, Dlist)
    # A0 obrigatorio: dominio vazio pela condicao (2)
    A = {u for u, d in dom.items() if not d}
    if max_del is not None and len(A) > max_del:
        return None, A, f"dominios vazios {len(A)} > orcamento {max_del}"

    for _rodada in range(6):
        E = [u for u in Elist if u not in A]
        if len(E) < 2:
            return {}, A, "E vazio"
        n = len(E)
        indice = {u: i for i, u in enumerate(E)}
        Earr = np.array(E, dtype=np.uint32)
        De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
        pares = []
        for i in range(n):
            for j in range(i + 1, n):
                if int(De[i, j]) == 6:
                    pares.append((i, j, int(Earr[i] ^ Earr[j])))
        adj = [[] for _ in range(n)]
        for (i, j, s) in pares:
            adj[i].append((j, s))
            adj[j].append((i, s))
        if not pares:
            f = [sorted(dom[u])[0] for u in E]
            return {E[i]: f[i] for i in range(n)}, A, "sem restricoes (1)"

        PI = np.array([p[0] for p in pares], dtype=np.int64)
        PJ = np.array([p[1] for p in pares], dtype=np.int64)
        PS = np.array([p[2] for p in pares], dtype=np.int64)

        def conflitos(f):
            f = np.asarray(f, dtype=np.int64)
            ci, cj = f[PI], f[PJ]
            m = (((PS >> ci) & 1) & ((PS >> cj) & 1) & (ci != cj)).astype(bool)
            return m

        def viola(i, c, f):
            k = 0
            for (j, s) in adj[i]:
                cj = f[j]
                if cj != c and ((s >> c) & 1) and ((s >> cj) & 1):
                    k += 1
            return k

        melhor_f, melhor_nc = None, 10 ** 9
        for _tent in range(3):
            f = [sorted(dom[u])[rng.randrange(len(dom[u]))] for u in E]
            for _passo in range(max_passos // 3):
                m = conflitos(f)
                nc = int(m.sum())
                if nc == 0:
                    return {E[i]: f[i] for i in range(n)}, A, "SAT"
                if nc < melhor_nc:
                    melhor_nc, melhor_f = nc, list(f)
                idx = np.nonzero(m)[0]
                k = int(idx[rng.randrange(len(idx))])
                v = int(PI[k]) if rng.random() < 0.5 else int(PJ[k])
                if rng.random() < 0.25:
                    op = sorted(dom[E[v]])
                    f[v] = op[rng.randrange(len(op))]
                else:
                    op = sorted(dom[E[v]])
                    best_c, best_k = None, None
                    for c in op:
                        kk = viola(v, c, f)
                        if best_k is None or kk < best_k:
                            best_k, best_c = kk, c
                    f[v] = best_c

        # nao convergiu: deletar a palavra de MAIOR grau de conflito
        f = melhor_f
        m = conflitos(f)
        grau = np.zeros(n, dtype=np.int64)
        np.add.at(grau, PI[m], 1)
        np.add.at(grau, PJ[m], 1)
        A = A | {E[int(np.argmax(grau))]}
        if max_del is not None and len(A) > max_del:
            return None, A, f"orcamento de delecao estourado ({len(A)})"

    return None, A, "nao convergiu apos delecoes"


def constroi_geral(Nlist, Elist, Dlist, fmap, A):
    Es = set(Elist)
    C = set(w for w in Nlist if w not in Es and w not in A)
    for u, c in fmap.items():
        C.add(u ^ (1 << c))
    C |= set(Dlist)
    return C


def main() -> int:
    print("=" * 78)
    print("EXP46 -- DELETED ANCESTORS: |C| = |N| - |A| + |D|")
    print("=" * 78, flush=True)
    T0 = time.time()
    rng = random.Random(20261214)

    Ngeo, L = constroi_N()
    Nlist = sorted(Ngeo)
    print(f"|N| = {len(Nlist)}  dmin = {dmin_de(Nlist)}", flush=True)

    # ---------- CONTROLE: D do paper, A = vazio ----------
    h = sum(1 << p for p in range(16) if (p >> 2) in (0, 1))
    Dpaper = [0, h, FULL ^ h, FULL]
    E0 = computa_E4(Nlist, Dpaper)
    t1 = time.time()
    f0, A0, msg0 = resolve_com_delecao(E0, Dpaper, rng, max_passos=200_000)
    print(f"\nCONTROLE (D do paper, |E4|={len(E0)}): {msg0} "
          f"|A|={len(A0)} ({time.time()-t1:.0f}s)", flush=True)
    ok_ctrl = False
    if f0 is not None:
        C0 = constroi_geral(Nlist, E0, Dpaper, f0, A0)
        dm0 = dmin_de(C0)
        print(f"  |C| = {len(C0)}  dmin = {dm0}", flush=True)
        ok_ctrl = (len(C0) == 260 and dm0 >= 5)
        print(f"  CONTROLE: {'OK (260)' if ok_ctrl else 'FALHOU'}", flush=True)
    if not ok_ctrl:
        print("\ncontrole falhou -- nao extrapolo.", flush=True)
        print(verdict({"controle 260 com A vazio": False}, {}).render())
        return 2

    # ---------- EXTRAPOLACAO ----------
    ker = kernel_tr(Ngeo)
    w8 = [z for z in ker if bin(z).count("1") == 8]
    print(f"\n|Ker_tr| = {len(ker)}  de peso 8: {len(w8)}", flush=True)
    print(f"{'|D|':>4} {'|E4|':>5} {'|A|':>4} {'|C|':>5} {'dmin':>5}  {'msg':<24}",
          flush=True)
    print("-" * 78, flush=True)

    resultados = []
    melhor = (0, None, None, None)
    for k in (5, 6, 8, 10, 12, 14, 16):
        Dk = w8[:k]
        Elist = computa_E4(Nlist, Dk)
        orc_del = k - 4          # so vale a pena se |D|-|A| > 4
        t1 = time.time()
        f, A, msg = resolve_com_delecao(Elist, Dk, rng, max_passos=120_000,
                                        max_del=orc_del)
        dt = time.time() - t1
        if f is None:
            print(f"{k:4d} {len(Elist):5d} {len(A):4d} {'-':>5} {'-':>5}  "
                  f"{msg} ({dt:.0f}s)", flush=True)
            resultados.append({"k": k, "|E4|": len(Elist), "|A|": len(A),
                               "ok": False, "msg": msg})
            continue
        C = constroi_geral(Nlist, Elist, Dk, f, A)
        dm = dmin_de(C)
        n = len(C)
        print(f"{k:4d} {len(Elist):5d} {len(A):4d} {n:5d} {dm:5d}  {msg} "
              f"({dt:.0f}s)" + ("  <== MELHOR" if dm >= 5 and n > melhor[0] else ""),
              flush=True)
        resultados.append({"k": k, "|E4|": len(Elist), "|A|": len(A),
                           "|C|": n, "dmin": dm, "ok": dm >= 5})
        if dm >= 5 and n > melhor[0]:
            melhor = (n, sorted(C), k, len(A))

    nb, Cb, kb, ab = melhor
    print(f"\nMELHOR: |C| = {nb}  (|D|={kb}, |A|={ab})", flush=True)
    v = verdict({
        "controle 260 com A vazio": ok_ctrl,
        "A(16,5) >= 261 via deleted ancestors": nb >= 261,
        "codigo final verificado dmin >= 5": nb > 0,
    }, {"melhor": nb, "k": kb, "|A|": ab,
        "segundos": round(time.time() - T0, 1),
        "por_k": [(r["k"], r.get("|C|"), r.get("dmin"), r.get("|A|"))
                  for r in resultados]})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "deleted_ancestors.json"
    out.write_text(json.dumps({"melhor": nb, "k": kb, "A": ab,
                               "por_k": resultados, "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    if Cb:
        cp = Path(__file__).resolve().parent / "results" / f"C_{nb}.json"
        cp.write_text(json.dumps(Cb))
        print(f"codigo salvo: {cp}", flush=True)
    return 0 if nb >= 261 else 2


if __name__ == "__main__":
    raise SystemExit(main())
