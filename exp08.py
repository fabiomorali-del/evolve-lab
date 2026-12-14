"""EXP08: A2(17,6) por extensao CORRETA (distancia ao codigo, nao peso).

O bug do exp07: filtrei candidatos por `peso(w) >= d`, mas a condicao e
`dist(w, c) >= d` para todo c no codigo. Medi um contraexemplo concreto
(candidato 1502, peso 8, mas dist 2 de base[2]=1501).

Aqui a condicao e calculada do jeito certo: `distance_to_code` devolve
min_{c em C} bitcount(w ^ c) para todo w em 2^17 -- vetorizado, exato.

Se nao houver candidatos, a base e maximal e isso e uma conclusao forte.
Se houver, procuro o maior conjunto mutuamente compativel.

Tudo verificado por `verify_code` no final.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from evolve_lab.codes import verify_code
from evolve_lab.extend import analyse
from evolve_lab.qr import code_from_generator, qr_generator
from evolve_lab.seeds import lexicode


def run_base(base_words, label, n=17, d=6):
    C = np.array(sorted(set(base_words)), dtype=np.uint64)
    v = verify_code([int(w) for w in C], n, d)
    print(f"\n--- base {label}: {v.size} palavras, dmin={v.min_distance} ({v.status}) ---")
    if v.status != "VALID":
        print("  base invalida, pulando")
        return None
    res = analyse(C, n, d, budget=120.0)
    extra = res["extra"]
    full = sorted(set(int(w) for w in C) | set(extra))
    vv = verify_code(full, n, d)
    lo = 260
    if vv.status != "VALID":
        tag = f"DESCARTADO ({vv.reason})"
    elif len(full) > lo:
        tag = f"RECORDE! {len(full)} > {lo}"
    elif len(full) == lo:
        tag = f"empata {lo}"
    else:
        tag = f"abaixo ({len(full)} < {lo})"
    print(f"  total: {len(full)}  {vv.status} dmin={vv.min_distance}  :: {tag}")
    return {"label": label, "base": len(C), "candidates": res["candidates"],
            "extra": len(extra), "total": len(full), "status": vv.status,
            "dmin": vv.min_distance, "verdict": tag,
            "seconds": res["seconds"], "extra_words": extra}


def main() -> int:
    print("=" * 78)
    print("EXP08 -- A2(17,6): extensao CORRETA por distancia ao codigo")
    print("=" * 78)

    g, k, Q = qr_generator(17)
    qr = [int(w) for w in code_from_generator(g, 17)]
    lex = [int(w) for w in lexicode(17, 6)]

    results = []
    for base, label in ((qr, "QR [17,8,6]"), (lex, "lexicode [17,8,6]")):
        r = run_base(base, label)
        if r:
            results.append(r)

    out = Path(__file__).resolve().parent / "results" / "exp08.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(results, indent=2))
    print(f"\nresultados: {out}")

    print("\n" + "=" * 78)
    print("VEREDITO")
    print("=" * 78)
    for r in results:
        print(f"  {r['label']:20s} admissiveis={r['candidates']:5d} "
              f"extras={r['extra']:2d} total={r['total']:3d} :: {r['verdict']}")
    if all(r["candidates"] == 0 for r in results):
        print("\n  Ambas as bases sao MAXIMAIS: nenhuma palavra de 2^17 pode ser")
        print("  adicionada sem violar dmin=6. O recorde de 260 nao vem de um")
        print("  destes codigos lineares.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
