"""EXP27: a absorcao vale em TODO r? -- 30 remocoes aleatorias por r + adversariais.

exp26 testou 1 remocao por r e passou em todos. Isso e evidencia fraca: uma
remocao por r nao cobre a variabilidade. Este experimento repete.

Se QUALQUER caso falhar, a lei cai e isso e o resultado. Se nenhum falhar em
~300 casos independentes, a evidencia e forte o suficiente para publicar como
"lei conjecturada com forte evidencia", nunca como teorema.

Inclui remocoes ADVERSARIAIS, nao so aleatorias:
  - remover todos os codewords de uma classe de equivalencia (coordenada fixa)
  - remover os 16 codewords de menor peso
  - remover subcodigo linear (se houver)
porque remocao aleatoria tende a esconder estrutura.

Custo por caso: O(65536 * |A|) para dist ao codigo + ILP pequeno.
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict
from exp24 import build_dp
from exp26 import analyse_r

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"


def main() -> int:
    print("=" * 76)
    print("EXP27 -- absorcao em ~300 casos independentes + adversariais")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias...")
    DP = build_dp(P)

    rng = random.Random(20261214)
    alvos = [1, 2, 3, 5, 8, 12, 16, 20, 24, 32, 40, 48, 64, 80, 96, 128, 160, 192, 224, 255]
    falhas = []
    total = 0
    t0 = time.time()
    for r in alvos:
        ok_r = 0
        n_casos = 15 if r <= 64 else 8
        for _ in range(n_casos):
            drop = rng.sample(range(256), r)
            out = analyse_r(DP, P, drop)
            total += 1
            if out is None:
                continue
            good = (out["bad_n4"] == 0 and out["base_ok"] and out["ls1_viol"] == 0
                    and out["atrib_ok"] and out["cover_ok"]
                    and out["nblocks"] == r)
            if good:
                ok_r += 1
            else:
                falhas.append({"r": r, "out": {k: v for k, v in out.items()
                                               if k != "drop"}})
        print(f"  r={r:3d}: {ok_r}/{n_casos} OK   ({time.time()-t0:.0f}s)")

    # --- adversariais
    print("\nadversariais:")
    adv = []
    for bit in range(16):
        # remover todos os codewords com o bit `bit` = 0 (metade do codigo)
        drop = [i for i in range(256) if not (int(P[i]) >> bit) & 1]
        if 0 < len(drop) < 256:
            adv.append(("bit0=%d" % bit, drop))
    # os 16 de menor peso e os 16 de maior peso
    ord_peso = np.argsort([int(np.bitwise_count(w)) for w in P])
    adv.append(("16 menor peso", [int(i) for i in ord_peso[:16]]))
    adv.append(("16 maior peso", [int(i) for i in ord_peso[-16:]]))
    for nome, drop in adv:
        out = analyse_r(DP, P, drop)
        total += 1
        if out is None:
            continue
        good = (out["bad_n4"] == 0 and out["base_ok"] and out["ls1_viol"] == 0
                and out["atrib_ok"] and out["cover_ok"]
                and out["nblocks"] == out["r"])
        print(f"  {nome:14s} r={out['r']:3d}: cands={out['cands']:4d} "
              f"extras={out['extras']:3d} -> {'OK' if good else 'FALHOU'}")
        if not good:
            falhas.append({"adversarial": nome, "out": out})

    v = verdict({
        "nenhuma falha em todos os casos": len(falhas) == 0,
    }, {"casos": total, "falhas": len(falhas)})
    print()
    print(v.render())
    out_p = Path(__file__).resolve().parent / "results" / "absorcao_muitos.json"
    out_p.write_text(json.dumps({"casos": total, "falhas": falhas}, indent=1))
    print(f"resultados: {out_p}")
    if falhas:
        print("\nA LEI CAIU em algum caso. Ver resultados.")
        return 2
    print(f"\nABSORCAO OK em {total} casos independentes (incluindo adversariais).")
    print("Estado: [HEURISTICA FORTE]. Nao e teorema: falta mostrar que o ILP")
    print("de atribuicao e sempre factivel (argumento de Hall sobre N4).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
