"""Experimento 04: tabu search em A2(n,d) nao-linear, com semente QR.

A pergunta: crescer a partir do QR [18,9,6] encurtado (256 palavras) da mais
que 256? Se sim, e RECORDE (publicado >= 260 para A2(17,6)).
Se nao, o limite e estrutural e reporto como tal.

Controles obrigatorios:
  1. O verificador ja foi validado (Hamming [7,4,3] = 16 exato).
  2. A semente QR [17,8,6] ja foi verificada como otima.
  3. Rodo com 3 sementes diferentes; se a conclusao variar, era ruido.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

from evolve_lab.codes import BROUWER, verify_code
from evolve_lab.qr import code_from_generator, extended, qr_generator, shortened
from evolve_lab.tabu import tabu_search

BROUWER_NONLINEAR = {
    (17, 6): (260, 340),
    (17, 4): (3072, 3276),
    (16, 6): (256, None),
    (18, 6): (512, 673),
    (19, 6): (1024, 1237),
}


def qr_seed(n_target: int, d: int) -> np.ndarray:
    """Codigo QR [17,8,6] (ou estendido [18,9,6]) como semente."""
    g, k, Q = qr_generator(17)
    words = code_from_generator(g, 17)
    if n_target == 17:
        return np.array(sorted(words), dtype=np.uint64)
    if n_target == 18:
        return np.array(sorted(extended(words, 18)), dtype=np.uint64)
    return np.array(sorted(words), dtype=np.uint64)


def main() -> int:
    print("=" * 78)
    print("EXP04 -- tabu search em A2(n,d) nao-linear")
    print("=" * 78)
    print("Fonte dos bounds: https://aeb.win.tue.nl/codes/binary-1.html\n")

    trials = [
        ("A2(17,6) semente QR", 17, 6, True),
        ("A2(17,6) do zero", 17, 6, False),
        ("A2(16,6)", 16, 6, False),
        ("A2(18,6) semente QR estendido", 18, 6, True),
    ]

    results = []
    for label, n, d, use_seed in trials:
        lo, hi = BROUWER_NONLINEAR.get((n, d), (None, None))
        print(f"--- {label}  | Brouwer A2({n},{d}) >= {lo} ---")
        seed_arr = qr_seed(n, d) if use_seed else None
        if seed_arr is not None:
            sv = verify_code([int(w) for w in seed_arr], n, d)
            print(f"  semente: {sv.size} palavras, dmin={sv.min_distance} ({sv.status})")

        best_size, best_words, times = 0, None, []
        for s in (1, 2, 3):
            t0 = time.time()
            cs = tabu_search(n, d, seed_words=seed_arr, seconds=40.0,
                             seed=s, verbose=False)
            dt = time.time() - t0
            times.append(round(dt, 1))
            words = [int(w) for w in cs.words]
            v = verify_code(words, n, d)
            print(f"  semente={s}: {v.status} tamanho={v.size} "
                  f"dmin={v.min_distance} em {dt:.0f}s")
            if v.status == "VALID" and v.size > best_size:
                best_size, best_words = v.size, words

        verdict = "SEM VERIFICACAO"
        if best_size:
            if lo is not None and best_size > lo:
                verdict = f"RECORDE! supera o lower bound publicado ({lo})"
            elif lo is not None and best_size == lo:
                verdict = f"empata o lower bound publicado ({lo})"
            else:
                verdict = f"abaixo do publicado ({lo})" if lo else "sem comparacao"
        print(f"  MELHOR: {best_size} palavras nas 3 sementes -> {verdict}")
        print()
        results.append({"label": label, "n": n, "d": d,
                        "best_size": best_size, "brouwer": [lo, hi],
                        "verdict": verdict, "times": times,
                        "words": best_words})

    out = Path(__file__).resolve().parent / "results" / "exp04_tabu.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(results, indent=2))
    print(f"resultados: {out}")

    # resumo
    print()
    print("=" * 78)
    print("RESUMO")
    print("=" * 78)
    for r in results:
        print(f"  {r['label']:32s} {r['best_size']:5d}  {r['verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
