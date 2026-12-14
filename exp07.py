"""EXP07: A2(17,6) >= 260 = 256 (linear) + 4 (cosetos).

O raciocinio: todas as construcoes que testei sao lineares, e nenhuma passa de
256 em n=17 com d=6 (dim 9 daria 512, violando o upper bound 340). O publicado
e 260 = 256 + 4. Logo o codigo recordista e NAO-LINEAR: um codigo linear de
256 mais 4 palavras escolhidas a mao.

Busco essas 4 palavras em cosetos: fixado C linear [17,8,6], uma palavra extra
w precisa estar a distancia >= 6 de todo C, o que equivale a dizer que o peso
do coseto C+w e todo >= 6. Dentro do coseto, procuro conjunto independente.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from evolve_lab.codes import verify_code
from evolve_lab.coset import search_cosets
from evolve_lab.qr import code_from_generator, qr_generator


def main() -> int:
    print("=" * 78)
    print("EXP07 -- A2(17,6): 256 linear + quantas palavras extra?")
    print("=" * 78)

    g, k_wrong, Q = qr_generator(17)
    sub = np.array(sorted(code_from_generator(g, 17)), dtype=np.uint64)
    v8 = verify_code([int(w) for w in sub], 17, 6)
    print(f"base linear: {v8.size} palavras, dmin={v8.min_distance} ({v8.status})")
    if v8.status != "VALID":
        print("base invalida; abortando")
        return 1

    base = [int(w) for w in sub]
    print(f"\nprocurando cosetos com >= 4 palavras compativeis ...")
    t0 = time.time()
    res = search_cosets(sub, 17, 6, time_per_coset=2.0)
    extra = res["best"]
    print(f"\nmelhor coseto: {res['coset']} com {len(extra)} palavras "
          f"({res['seconds']}s, {res['tested']} cosetos)")

    full = sorted(set(base) | set(extra))
    vv = verify_code(full, 17, 6)
    print(f"codigo final: {len(full)} palavras -> {vv.status} "
          f"dmin={vv.min_distance}")

    lo = 260
    if vv.status != "VALID":
        tag = f"DESCARTADO: verificador rejeitou ({vv.reason})"
    elif len(full) > lo:
        tag = f"RECORDE! supera {lo}"
    elif len(full) == lo:
        tag = f"empata {lo}"
    else:
        tag = f"abaixo ({len(full)} < {lo})"
    print(f"\nMELHOR: {len(full)} -> {tag}")

    out = Path(__file__).resolve().parent / "results" / "exp07.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({
        "verdict": tag,
        "accepted": vv.status == "VALID",
        "reason": vv.reason,
        "base": len(base), "extra": len(extra), "total": len(full),
        "coset": res["coset"], "status": vv.status,
        "dmin": vv.min_distance, "published": lo,
        "extra_words": [int(x) for x in extra],
    }, indent=1))
    print(f"resultados: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
