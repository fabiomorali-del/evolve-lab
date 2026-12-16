"""EXP49: deleted ancestors usando exp44.min_conflicts SEM reimplementar.

HISTORICO DE ERROS DESTA LINHA (auto-auditoria)
-----------------------------------------------
exp46: min-conflicts fraco (200k passos) -> controle deu 259, deletou 1 palavra
       por FALHA DE BUSCA. Erro: falha de busca convertida em fato estrutural.
exp47: breakout implementado do zero -> controle NAO_CONVERGIU em 180s.
exp48: min-conflicts reimplementado -> controle NAO_CONVERGIU em 240s.

O CONTROLE JA FOI RESOLVIDO 3 VEZES com exp44.min_conflicts (600k passos):
    260 palavras, dmin 5, 68.8s   (verificado nesta sessao)
    260 palavras, dmin 5, 24.2s   (exp44 original)

Regra que eu violei tres vezes seguidas: NAO reimplemente o solver que ja foi
validado. Importe e chame. Cada reimplementacao trouxe uma regressao silenciosa
(o controle falha e eu quase reportei "sem solucao estrutural").

ESTE SCRIPT: A = {u : dominio[u] = vazio} (provado por unary propagation,
sem busca), E = resto, e exp44.min_conflicts(E, D, rng) com 600k passos.
|C| = |N| - |A| + |D|.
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
from exp44 import computa_E4, dominios, kernel_tr, min_conflicts
from evolve_lab.verdict import verdict


def resolve(Elist, Dlist, rng, max_passos=600_000):
    """A = dominio vazio; resto por exp44.min_conflicts (VALIDADO)."""
    dom = dominios(Elist, Dlist)
    A = {u for u, d in dom.items() if not d}
    E = [u for u in Elist if u not in A]
    if not E:
        return {}, A, "TRIVIAL"
    if len(E) < 2:
        return {u: sorted(dom[u])[0] for u in E}, A, "TRIVIAL"
    f, erro = min_conflicts(E, Dlist, rng, max_passos=max_passos)
    if f is None:
        return None, A, erro
    return f, A, "SAT"


def constroi_geral(Nlist, Elist, Dlist, fmap, A):
    Es = set(Elist)
    C = set(w for w in Nlist if w not in Es and w not in A)
    for u, c in fmap.items():
        C.add(u ^ (1 << c))
    C |= set(Dlist)
    return C


def main() -> int:
    print("=" * 78)
    print("EXP49 -- deleted ancestors com exp44.min_conflicts (nao reimplementado)")
    print("=" * 78, flush=True)
    T0 = time.time()
    rng = random.Random(20261214)
    Ngeo, L = constroi_N()
    Nlist = sorted(Ngeo)
    print(f"|N| = {len(Nlist)}  dmin = {dmin_de(Nlist)}", flush=True)

    h = sum(1 << p for p in range(16) if (p >> 2) in (0, 1))
    Dpaper = [0, h, FULL ^ h, FULL]
    E0 = computa_E4(Nlist, Dpaper)
    t1 = time.time()
    f0, A0, st0 = resolve(E0, Dpaper, rng)
    dt0 = time.time() - t1
    print(f"\nCONTROLE: {st0} |A|={len(A0)} ({dt0:.0f}s)", flush=True)
    ok_ctrl = False
    if f0 is not None:
        C0 = constroi_geral(Nlist, E0, Dpaper, f0, A0)
        dm0 = dmin_de(C0)
        print(f"  |C| = {len(C0)}  dmin = {dm0}", flush=True)
        ok_ctrl = (len(C0) == 260 and dm0 >= 5)
        print(f"  CONTROLE: {'OK (260)' if ok_ctrl else 'FALHOU'}", flush=True)
    if not ok_ctrl:
        print("controle falhou -- nao extrapolo.", flush=True)
        print(verdict({"controle 260 com A vazio": False}, {}).render())
        return 2

    ker = kernel_tr(Ngeo)
    w8 = [z for z in ker if bin(z).count("1") == 8]
    print(f"\n|Ker_tr| = {len(ker)}   peso-8: {len(w8)}", flush=True)
    print(f"{'|D|':>4} {'|E4|':>5} {'|A|':>4} {'|C|':>5} {'dmin':>5}  status",
          flush=True)
    print("-" * 78, flush=True)

    resultados = []
    melhor = (0, None, None)
    for k in (5, 6, 8, 10, 12, 14, 16, 20):
        Dk = w8[:k]
        Elist = computa_E4(Nlist, Dk)
        t1 = time.time()
        f, A, st = resolve(Elist, Dk, rng)
        dt = time.time() - t1
        if f is None:
            print(f"{k:4d} {len(Elist):5d} {len(A):4d} {'?':>5} {'?':>5}  {st} "
                  f"({dt:.0f}s)", flush=True)
            resultados.append({"k": k, "|E4|": len(Elist), "|A|": len(A),
                               "status": st})
            continue
        C = constroi_geral(Nlist, Elist, Dk, f, A)
        dm = dmin_de(C)
        n = len(C)
        mark = "  <== MELHOR" if dm >= 5 and n > melhor[0] else ""
        print(f"{k:4d} {len(Elist):5d} {len(A):4d} {n:5d} {dm:5d}  {st} "
              f"({dt:.0f}s){mark}", flush=True)
        resultados.append({"k": k, "|E4|": len(Elist), "|A|": len(A),
                           "|C|": n, "dmin": dm, "status": st})
        if dm >= 5 and n > melhor[0]:
            melhor = (n, sorted(C), k)

    nb, Cb, kb = melhor
    print(f"\nMELHOR: |C| = {nb}  (|D|={kb})", flush=True)
    v = verdict({
        "controle 260 com A vazio": ok_ctrl,
        "A(16,5) >= 261 via deleted ancestors": nb >= 261,
        "codigo final verificado dmin >= 5": nb > 0,
    }, {"melhor": nb, "k": kb, "segundos": round(time.time() - T0, 1),
        "por_k": [(r["k"], r.get("|C|"), r.get("dmin"), r.get("|A|"),
                   r.get("status")) for r in resultados]})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "deleted_final.json"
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
