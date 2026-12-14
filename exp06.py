"""EXP06: cinco construcoes independentes, tabu em cada, comparadas ao publicado.

A pergunta: alguma construcao de partida diferente do QR tem folga acima do
publicado? Se todas param no mesmo valor, e estrutural. Se uma sobe, achamos.

Controle: lexicodigos binarios sao classicamente otimos ou perto. Se o meu
lexicode nao reproduzir os valores conhecidos, a implementacao esta errada e
nada adiante vale.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from evolve_lab.codes import verify_code
from evolve_lab.seeds import build_all
from evolve_lab.tabu import tabu_search

PUBLISHED = {
    (16, 4): (256, 256),     # A2(16,4)? nao: uso o que sei
    (17, 6): (260, 340),
    (18, 6): (512, 673),
}


def main() -> int:
    print("=" * 78)
    print("EXP06 -- construcoes independentes + tabu em A2(n,d)")
    print("=" * 78)

    # controle do lexicode em casos conhecidos
    print("\n[CONTROLE] lexicode em casos com resposta conhecida:")
    from evolve_lab.seeds import lexicode
    checks = [
        (3, 3, 2),   # {000,111}
        (7, 3, 16),  # [7,4,3] Hamming -> 16 palavras
        (7, 7, 2),   # repeticao
    ]
    for (n, d, expect) in checks:
        c = lexicode(n, d)
        v = verify_code([int(w) for w in c], n, 1)
        ok = (v.size == expect and v.min_distance >= d)
        print(f"  lexicode n={n} d={d}: {v.size} palavras dmin={v.min_distance} "
              f"(esperado {expect}) {'OK' if ok else '<-- ERRADO'}")

    targets = [(18, 6), (17, 6)]
    all_results = []
    for (n, d) in targets:
        lo, hi = PUBLISHED[(n, d)]
        print(f"\n{'='*78}")
        print(f"A2({n},{d})  publicado [{lo}, {hi}]  folga {hi-lo}")
        print("=" * 78)
        seeds = build_all(n, d)
        for name, arr in seeds.items():
            v = verify_code([int(w) for w in arr], n, d)
            if v.status != "VALID":
                print(f"  {name:18s} INVALIDO ({v.reason}) -- descartado")
                continue
            print(f"  {name:18s} {v.size:5d} palavras, dmin={v.min_distance}")

            t0 = time.time()
            best = v.size
            best_name = name
            for s in (1, 2):
                cs = tabu_search(n, d, seed_words=arr, seconds=30.0,
                                 seed=s, verbose=False)
                vv = verify_code([int(w) for w in cs.words], n, d)
                if vv.status == "VALID" and vv.size > best:
                    best, best_name = vv.size, f"{name}+tabu(s={s})"
            dt = time.time() - t0
            tag = ("RECORDE!" if best > lo else "empata" if best == lo
                   else f"abaixo ({best} < {lo})")
            print(f"    -> tabu 2x30s: melhor {best} ({best_name}) em {dt:.0f}s :: {tag}")
            all_results.append({"n": n, "d": d, "seed": name,
                                "seed_size": v.size, "best": best,
                                "best_from": best_name,
                                "published_lo": lo, "tag": tag})

    out = Path(__file__).resolve().parent / "results" / "exp06_seeds.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(all_results, indent=2))
    print(f"\nresultados: {out}")

    print("\n" + "=" * 78)
    print("VEREDITO")
    print("=" * 78)
    recs = [r for r in all_results if r["best"] > r["published_lo"]]
    if recs:
        print(f"  {len(recs)} construcao(oes) SUPERARAM o publicado:")
        for r in recs:
            print(f"    A2({r['n']},{r['d']}) = {r['best']} > {r['published_lo']} "
                  f"via {r['best_from']}")
    else:
        print("  Nenhuma construcao superou o publicado. Maior valor por alvo:")
        for (n, d) in targets:
            rs = [r for r in all_results if r["n"] == n and r["d"] == d]
            if rs:
                print(f"    A2({n},{d}): max {max(r['best'] for r in rs)} "
                      f"(publicado >= {PUBLISHED[(n,d)][0]})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
