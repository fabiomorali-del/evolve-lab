"""EXP58: varredura SISTEMATICA de todas as formas de |D|=5 (e 6) -- a familia
          que da 261/262 por adicao ao N de 256.

POR QUE ESTE SCRIPT
-------------------
exp45 testou apenas DUAS formas de |D|=5:
   {0,J} + 3 de peso 8  -> dominio vazio (UNSAT trivial)
   5 de peso 8 puro      -> SAT estourou 900s
Nunca testei {0} + 4 peso-8, nem {J} + 4 peso-8, que tambem dao |C| = 261.
E exp49 (que mediria |D|=12..20) foi morto por mim antes de terminar.

CONTAS
------
|C| = |N| + |D|,  |N| = 256
   |D|=4 -> 260  (o paper)
   |D|=5 -> 261  <- SUPERA o recorde
   |D|=6 -> 262

VARREDURA: para cada candidato D, mede
  - |E4(D)| = palavras forcadas a switchar
  - dominios vazios (UNSAT por unary propagation, sem busca)
  - SAT com orcamento, no encoding REDUZIDO (só valores do dominio)
  - se SAT: |C| e dmin por forca bruta -- o numero que vale

ENCODING REDUZIDO (diferenca em relacao a exp45): as variaveis sao apenas
(u,c) com c no dominio de u. Isso remove as clausulas unitarias da condicao (2)
(ja embutida no dominio) e encurta o AMO de 120 para ~45 clausulas por palavra.

CONTROLE OBRIGATORIO: o D do paper (|D|=4) tem de dar SAT e |C|=260.
Se falhar, nada aqui vale.
"""
from __future__ import annotations
import sys, json, time, random
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import Q, N, uv_from_word, dmin_de, CUBE, sum_f, csum
from evolve_lab.verdict import verdict

FULL = (1 << N) - 1


def carrega():
    P, Ncod = [], []
    for w in range(1 << N):
        U, V = uv_from_word(w)
        if len(U) % 2 or len(V) % 2:
            continue
        sU, sV = sum_f(U), sum_f(V)
        if sU != sV:
            continue
        c = csum(U) ^ csum(V)
        if c == CUBE[sU]:
            P.append(w)
        elif c == (CUBE[sU] ^ 1):
            Ncod.append(w)
    return P, Ncod


def kernel_tr(Nset):
    Ns = sorted(Nset)
    return [z for z in range(1 << N) if {w ^ z for w in Ns} == Nset]


def e4(Nlist, Dlist):
    A = np.array(Nlist, dtype=np.uint32)
    E = set()
    for p in Dlist:
        d = np.bitwise_count(A ^ np.uint32(p))
        E |= {int(A[i]) for i in np.nonzero(d == 4)[0]}
    return sorted(E)


def dominios(Elist, Dlist):
    dom = {}
    for u in Elist:
        inter, achou = set(range(N)), False
        for p in Dlist:
            if int(np.bitwise_count(np.uint32(u) ^ np.uint32(p))) == 4:
                achou = True
                inter &= {c for c in range(N) if ((u >> c) & 1) == ((p >> c) & 1)}
        dom[u] = inter if achou else set(range(N))
    return dom


def sat_reduzido(Elist, dom, orcamento_s=90.0):
    """CNF sobre (u,c) com c no dominio. Devolve (fmap|None, status, ncl)."""
    idx = {}
    for u in Elist:
        for c in sorted(dom[u]):
            idx[(u, c)] = len(idx) + 1
    cl = []
    for u in Elist:
        vs = [idx[(u, c)] for c in sorted(dom[u])]
        cl.append(vs)
        for i in range(len(vs)):
            for j in range(i + 1, len(vs)):
                cl.append([-vs[i], -vs[j]])
    Earr = np.array(Elist, dtype=np.uint32)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
    npar = 0
    for i in range(len(Elist)):
        for j in range(i + 1, len(Elist)):
            if int(De[i, j]) != 6:
                continue
            npar += 1
            supp = int(Earr[i] ^ Earr[j])
            ui, uj = int(Earr[i]), int(Earr[j])
            # (coord, var) para as coordenadas de supp dentro do dominio
            ci = [(c, idx[(ui, c)]) for c in sorted(dom[ui]) if (supp >> c) & 1]
            cj = [(c, idx[(uj, c)]) for c in sorted(dom[uj]) if (supp >> c) & 1]
            for ca, va in ci:
                for cb, vb in cj:
                    if ca != cb:
                        cl.append([-va, -vb])
    try:
        from pysat.solvers import Kissat404
    except ImportError:
        from pysat.solvers import Cadical153 as Kissat404
    t0 = time.time()
    import threading
    resultado = {}

    def roda():
        try:
            with Kissat404(bootstrap_with=cl) as s:
                r = s.solve()
                if r:
                    mod = {l for l in s.get_model() if l > 0}
                    fmap = {}
                    for u in Elist:
                        for c in sorted(dom[u]):
                            if idx[(u, c)] in mod:
                                fmap[u] = c
                                break
                    resultado['r'] = fmap
                else:
                    resultado['r'] = False
        except Exception as e:
            resultado['e'] = type(e).__name__

    th = threading.Thread(target=roda, daemon=True)
    th.start()
    th.join(orcamento_s)
    if 'e' in resultado:
        return None, f"erro {resultado['e']}", len(cl)
    if 'r' not in resultado:
        return None, f"timeout {orcamento_s:.0f}s", len(cl)
    r = resultado['r']
    if r is False:
        return None, "UNSAT", len(cl)
    return r, "SAT", len(cl)


def main():
    print("=" * 78)
    print("EXP58 -- varredura sistematica de |D| = 5 e 6 para A(16,5) >= 261")
    print("=" * 78, flush=True)
    T0 = time.time()
    P, Ncod = carrega()
    Nset = set(Ncod)
    Nlist = sorted(Nset)
    print(f"|P|={len(P)} |N|={len(Ncod)} dmin(N)={dmin_de(Nlist)}", flush=True)

    ker = kernel_tr(Nset)
    w8 = sorted(z for z in ker if bin(z).count("1") == 8)
    print(f"|ker_tr|={len(ker)}   peso-8: {len(w8)}", flush=True)

    rng = random.Random(20261214)
    h = sum(1 << p for p in range(N) if (p >> 2) in (0, 1))
    candidatos = [
        ("CONTROLE paper 4", [0, h, FULL ^ h, FULL]),
        ("{0}+4w8", [0] + w8[:4]),
        ("{J}+4w8", [FULL] + w8[:4]),
        ("5w8 (a)", w8[:5]),
        ("5w8 (b)", w8[5:10]),
        ("5w8 (c)", rng.sample(w8, 5)),
        ("5w8 (d)", rng.sample(w8, 5)),
        ("6w8", w8[:6]),
        ("{0,J}+4w8", [0, FULL] + w8[:4]),
        ("{0}+5w8", [0] + w8[:5]),
    ]

    print(f"\n{'candidato':<18} {'|D|':>3} {'|E4|':>5} {'vazios':>6} "
          f"{'status':<14} {'|C|':>4} {'dmin':>5}", flush=True)
    print("-" * 78, flush=True)

    linhas = []
    ok_ctrl = False
    melhor = (0, None, None)
    for nome, D in candidatos:
        D = list(dict.fromkeys(D))
        Elist = e4(Nlist, D)
        dom = dominios(Elist, D)
        vaz = sum(1 for v in dom.values() if not v)
        if vaz:
            print(f"{nome:<18} {len(D):3d} {len(Elist):5d} {vaz:6d} "
                  f"{'UNSAT trivial':<14} {'-':>4} {'-':>5}", flush=True)
            linhas.append({"nome": nome, "|D|": len(D), "|E4|": len(Elist),
                           "vazios": vaz, "status": "UNSAT trivial"})
            continue
        fmap, st, ncl = sat_reduzido(Elist, dom, orcamento_s=90)
        nc, dm = "-", "-"
        if fmap is not None:
            Es = set(Elist)
            C = set(w for w in Nlist if w not in Es)
            for u, c in fmap.items():
                C.add(u ^ (1 << c))
            C |= set(D)
            nc, dm = len(C), dmin_de(C)
            if len(D) == 4 and nc == 260 and dm >= 5:
                ok_ctrl = True
            if dm >= 5 and nc > melhor[0]:
                melhor = (nc, nome, sorted(C))
        print(f"{nome:<18} {len(D):3d} {len(Elist):5d} {vaz:6d} "
              f"{st+' ('+str(ncl)+'cl)':<14} {str(nc):>4} {str(dm):>5}",
              flush=True)
        linhas.append({"nome": nome, "|D|": len(D), "|E4|": len(Elist),
                       "vazios": 0, "status": st, "cl": ncl,
                       "|C|": nc if isinstance(nc, int) else None,
                       "dmin": dm if isinstance(dm, int) else None})

    print(f"\ntempo {time.time()-T0:.0f}s", flush=True)
    nb, nome_b, Cb = melhor
    print(f"MELHOR: |C| = {nb}  ({nome_b})", flush=True)

    v = verdict({
        "controle 260 (|D|=4 do paper) reproduzido": ok_ctrl,
        "A(16,5) >= 261 por |D|=5": nb >= 261,
    }, {"melhor": nb, "candidato": nome_b,
        "segundos": round(time.time() - T0, 1), "linhas": linhas})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "varredura_D5.json"
    out.write_text(json.dumps({"melhor": nb, "candidato": nome_b,
                               "linhas": linhas, "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    if nb >= 261 and Cb:
        cp = Path(__file__).resolve().parent / "results" / f"C_{nb}.json"
        cp.write_text(json.dumps(Cb))
        print(f"*** CODIGO SALVO: {cp} ***", flush=True)
    return 0 if nb >= 261 else 2


if __name__ == "__main__":
    raise SystemExit(main())
