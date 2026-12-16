"""EXP47: deleted ancestors com busca FORTE (breakout/weighting) e delecao
          apenas por dominio vazio comprovado.

CORRECAO DE ERRO DE METODO (auto-auditoria do exp46)
----------------------------------------------------
O exp46 falhou o CONTROLE (deu 259 com |A|=1 em vez de 260 com |A|=0). A causa
nao era estrutura: era orcamento. Re-medido:

    min_conflicts em D do paper, 600k passos: SOLUCAO em 68.8s -> 260, dmin 5
    min_conflicts em D do paper, 200k passos: falhou

O exp46 "deletava" a palavra de maior grau quando a busca nao convergia. Isso
converte FALHA DE BUSCA em FATO ESTRUTURAL -- o mesmo erro do exp38/41 que a
R24 proibe (timeout != UNSAT). Aqui a forma nova e': falha-de-busca !=
delecao forcada.

REGRA CORRIGIDA:
  A e' SOMENTE {u : dominio[u] = vazio}  -- provado pela condicao (2), sem busca
  nao-convergencia da busca => reportar DESCONHECIDO, nao deletar

COMPUTACAO DA CONTA
-------------------
|C| = |N| - |A| + |D|,  A = dominio vazio (forcado)
Medido antes (exp42, D = hiperplanos de AG(4,2)):
  |D|= 4 -> 0 vazios -> teto 260
  |D|= 5 -> 1 vazio (exp45, com {0,J}+3) ou 0 vazio (so peso 8) -> 261
  |D|= 8 -> 0 vazios -> 264
  |D|=12 -> 0 vazios -> 268
  |D|=16 -> 4 vazios -> 268
  |D|=20 -> 24 vazios -> 252
  |D|=30 -> 120 vazios -> 166

Logo o ponto doce e' |D| em 5..16 com A forcado pequeno. Isto testa o eixo
"deleted ancestors" que a Secao A do paper declara NAO coberto, e ao mesmo
tempo o eixo "outros conjuntos de buracos" (pergunta 1 da Secao 9).

BUSCA: breakout (weights dinamicos nas restricoes violadas), que resolve CSPs
densos onde min-conflicts puro faz plato. Restrições = pares dist-6.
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
from exp44 import computa_E4, dominios, kernel_tr
from evolve_lab.verdict import verdict


def resolve_breakout(Elist, Dlist, rng, tlimite=120.0, max_passos=4_000_000):
    """Breakout local search.

    Devolve (fmap, A_forcado, status).
    A_forcado = {u : dominio[u] vazio}  (provado, sem busca)
    status in {'SAT','NAO_CONVERGIU','TRIVIAL'}
    """
    dom = dominios(Elist, Dlist)
    A = {u for u, d in dom.items() if not d}
    E = [u for u in Elist if u not in A]
    if not E:
        return {}, A, "TRIVIAL"
    n = len(E)
    Earr = np.array(E, dtype=np.uint32)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
    II, JJ = np.nonzero(np.triu(De == 6, 1))
    SS = (Earr[II] ^ Earr[JJ]).astype(np.uint32)
    P = len(II)
    if P == 0:
        return {E[i]: sorted(dom[E[i]])[0] for i in range(n)}, A, "SAT"

    # adj por variavel
    adj = [[] for _ in range(n)]
    for k in range(P):
        i, j = int(II[k]), int(JJ[k])
        adj[i].append((k, j, int(SS[k])))
        adj[j].append((k, i, int(SS[k])))

    domlist = [sorted(dom[u]) for u in E]

    def viol_pairs(f):
        ci = np.array([f[i] for i in II])
        cj = np.array([f[j] for j in JJ])
        return (((SS >> ci) & 1) & ((SS >> cj) & 1) & (ci != cj)).astype(bool)

    f = [domlist[i][rng.randrange(len(domlist[i]))] for i in range(n)]
    w = np.ones(P, dtype=np.int32)
    t0 = time.time()

    for passo in range(max_passos):
        if passo % 2048 == 0 and time.time() - t0 > tlimite:
            return None, A, "NAO_CONVERGIU"
        v = viol_pairs(f)
        if not v.any():
            return {E[i]: f[i] for i in range(n)}, A, "SAT"
        # escolhe variavel de restricao violada (ponderada)
        idx = np.nonzero(v)[0]
        ww = w[idx].astype(np.float64)
        ww /= ww.sum()
        k = int(idx[int(rng.choices(range(len(idx)), weights=ww, k=1)[0])])
        var = int(II[k]) if rng.random() < 0.5 else int(JJ[k])

        # melhor valor por custo ponderado
        melhor, best = None, None
        custos = []
        for c in domlist[var]:
            custo = 0
            viol = []
            for (kk, j, s) in adj[var]:
                cj = f[j]
                if cj != c and ((s >> c) & 1) and ((s >> cj) & 1):
                    custo += int(w[kk])
                    viol.append(kk)
            custos.append((custo, c, viol))
        best = min(x[0] for x in custos)
        cand = [x for x in custos if x[0] == best]
        escolha = cand[rng.randrange(len(cand))]
        if rng.random() < 0.02:
            f[var] = domlist[var][rng.randrange(len(domlist[var]))]
        else:
            f[var] = escolha[1]
        # breakout: se nao houve melhora, aumenta peso das violadas
        if best >= len(adj[var]) and len(adj[var]) > 0:
            v2 = viol_pairs(f)
            w[v2] += 1
            if w.max() > 10 ** 6:
                w = np.maximum(1, w // 2)

    return None, A, "NAO_CONVERGIU"


def constroi_geral(Nlist, Elist, Dlist, fmap, A):
    Es = set(Elist)
    C = set(w for w in Nlist if w not in Es and w not in A)
    for u, c in fmap.items():
        C.add(u ^ (1 << c))
    C |= set(Dlist)
    return C


def main() -> int:
    print("=" * 78)
    print("EXP47 -- breakout + deleted ancestors (A = dominio vazio)")
    print("=" * 78, flush=True)
    T0 = time.time()
    rng = random.Random(20261214)

    Ngeo, L = constroi_N()
    Nlist = sorted(Ngeo)
    print(f"|N| = {len(Nlist)}  dmin = {dmin_de(Nlist)}", flush=True)

    # ---------- CONTROLE ----------
    h = sum(1 << p for p in range(16) if (p >> 2) in (0, 1))
    Dpaper = [0, h, FULL ^ h, FULL]
    E0 = computa_E4(Nlist, Dpaper)
    t1 = time.time()
    f0, A0, st0 = resolve_breakout(E0, Dpaper, rng, tlimite=180)
    dt0 = time.time() - t1
    print(f"\nCONTROLE: status={st0} |A|={len(A0)} ({dt0:.0f}s)", flush=True)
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
    print(f"\n|Ker_tr| = {len(ker)}   peso-8 (hiperplanos de AG(4,2)): {len(w8)}",
          flush=True)
    print(f"{'|D|':>4} {'|E4|':>5} {'|A|':>4} {'|C|':>5} {'dmin':>5}  status",
          flush=True)
    print("-" * 78, flush=True)

    resultados = []
    melhor = (0, None, None)
    for k in (5, 6, 8, 10, 12, 14, 16):
        Dk = w8[:k]
        Elist = computa_E4(Nlist, Dk)
        t1 = time.time()
        f, A, st = resolve_breakout(Elist, Dk, rng, tlimite=110)
        dt = time.time() - t1
        if f is None:
            print(f"{k:4d} {len(Elist):5d} {len(A):4d} {'?':>5} {'?':>5}  "
                  f"{st} ({dt:.0f}s)", flush=True)
            resultados.append({"k": k, "|E4|": len(Elist), "|A|": len(A),
                               "status": st})
            continue
        C = constroi_geral(Nlist, Elist, Dk, f, A)
        dm = dmin_de(C)
        n = len(C)
        print(f"{k:4d} {len(Elist):5d} {len(A):4d} {n:5d} {dm:5d}  {st} "
              f"({dt:.0f}s)" +
              ("  <== DELEGADO" if dm >= 5 and n > melhor[0] else ""), flush=True)
        resultados.append({"k": k, "|E4|": len(Elist), "|A|": len(A),
                           "|C|": n, "dmin": dm, "status": st})
        if dm >= 5 and n > melhor[0]:
            melhor = (n, sorted(C), k)

    nb, Cb, kb = melhor
    print(f"\nMELHOR: |C| = {nb}  (|D|={kb})", flush=True)
    v = verdict({
        "controle 260 com A vazio": ok_ctrl,
        "A(16,5) >= 261 via deleted ancestors / outros D": nb >= 261,
        "codigo final verificado dmin >= 5": nb > 0,
    }, {"melhor": nb, "k": kb, "segundos": round(time.time() - T0, 1),
        "por_k": [(r["k"], r.get("|C|"), r.get("dmin"), r.get("|A|"),
                   r.get("status")) for r in resultados]})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "breakout.json"
    out.write_text(json.dumps({"melhor": nb, "k": kb, "por_k": resultados,
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    if Cb:
        cp = Path(__file__).resolve().parent / "results" / f"C_{nb}.json"
        cp.write_text(json.dumps(Cb))
        print(f"codigo salvo: {cp}", flush=True)
    return 0 if nb >= 261 else 2


if __name__ == "__main__":
    raise SystemExit(main())
