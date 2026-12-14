"""Experimento 01: a maquina funciona? Mede tudo que afirma.

Bateria com verdade exata (BnB validado contra forca bruta em 120 grafos).
Baseline escrito a mao vs campeao evolutivo. Se nao houver melhora medivel,
digo isso -- o experimento negativo vale tanto quanto o positivo.
"""
from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.certify import verify
from evolve_lab.islands import Instance, baseline, evaluate, run, _greedy_independent
from evolve_lab.search import alpha_exact, dual_cover


def build_battery(seeds=range(12), n_range=(18, 34)) -> list[Instance]:
    out = []
    for s in seeds:
        rng = random.Random(1000 + s)
        n = rng.randint(*n_range)
        p = rng.choice([0.15, 0.25, 0.4, 0.55])
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if rng.random() < p]
        inst = Instance(f"g{s}_n{n}_p{p}", n, edges, truth=-1)
        inst.truth = alpha_exact(inst.n, inst.adj)
        out.append(inst)
    return out


def report(genome, battery, label):
    rows = []
    closed = 0
    gaps = []
    for it in battery:
        cliques, weights = dual_cover(it.n, it.adj, genome.picker() if genome else None)
        primal = _greedy_independent(it.n, it.adj)
        v = verify(it.n, it.edges,
                   {"primal": primal, "cliques": cliques, "weights": weights})
        up = float(v.upper) if v.upper is not None else float("inf")
        gap = up - float(v.lower)
        gaps.append(gap)
        if v.status == "CERTIFIED":
            closed += 1
        rows.append({"inst": it.name, "truth": it.truth, "lower": v.lower,
                     "upper": str(v.upper), "status": v.status,
                     "gap": round(gap, 4), "primal_size": len(primal)})
    mean_gap = sum(gaps) / len(gaps)
    print(f"  {label:10s} fechados={closed}/{len(battery)}"
          f"  gap medio={mean_gap:.3f}  max={max(gaps):.3f}")
    return {"label": label, "closed": closed, "mean_gap": mean_gap,
            "max_gap": max(gaps), "rows": rows}


def main() -> int:
    print("=" * 78)
    print("EXPERIMENTO 01 -- Evolucao de construcoes duais com verificador exato")
    print("=" * 78)

    t0 = time.time()
    battery = build_battery()
    print(f"\nbateria: {len(battery)} grafos, n em "
          f"[{min(i.n for i in battery)}, {max(i.n for i in battery)}], "
          f"alpha calculado por BnB em {time.time()-t0:.1f}s")
    print("  " + "  ".join(f"{i.name}:{i.truth}" for i in battery[:6]) + " ...")

    print("\n--- linha de base (pick escrito a mao no search.py) ---")
    b = report(None, battery, "baseline")

    print("\n--- ilhas evolutivas ---")
    t1 = time.time()
    champ, hist = run(battery, islands=4, pop_size=12, gens=14,
                      migrate_every=4, seed=7)
    dt = time.time() - t1
    print(f"\n  ({dt:.1f}s, {4*12*14} avaliacoes)")

    print("\n--- campeao ---")
    c = report(champ, battery, "campeao")
    print(f"  pesos: {[round(x,4) for x in champ.w]}")

    print("\n" + "=" * 78)
    print("VEREDITO")
    print("=" * 78)
    delta_closed = c["closed"] - b["closed"]
    delta_gap = b["mean_gap"] - c["mean_gap"]
    print(f"  fechados: {b['closed']} -> {c['closed']}  (delta {delta_closed:+d})")
    print(f"  gap medio: {b['mean_gap']:.3f} -> {c['mean_gap']:.3f}"
          f"  (ganho {delta_gap:+.3f})")
    if delta_closed > 0 or delta_gap > 0.01:
        print("  -> a evolucao MELHOROU a construcao.")
    elif delta_closed == 0 and abs(delta_gap) <= 0.01:
        print("  -> EMPATE dentro do ruido: a evolucao nao encontrou nada")
        print("     melhor que a heuristica escrita a mao.")
    else:
        print("  -> PIOROU. Registro como resultado negativo.")

    out = Path(__file__).resolve().parent / "results" / "exp01.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({
        "battery": [{"name": i.name, "n": i.n, "m": len(i.edges), "truth": i.truth}
                    for i in battery],
        "baseline": b, "champion": c, "champion_w": champ.w,
        "history": hist, "seconds": round(dt, 1),
    }, indent=2))
    print(f"\n  resultados: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
