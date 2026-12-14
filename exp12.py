"""EXP12: busca LOCAL em Z4 -- fechar A2(16,6)=256 trocando 1 entrada da matriz.

MEDICAO QUE JUSTIFICA
---------------------
20 000 matrices Z4 aleatorias 4x8: maior dmin = 5 com 256 palavras.
O alvo e dmin 6. Distancia = 1. Nao e salto, e vizinhanca.

Vizinhanca: G' = G com UMA entrada trocada por outro valor de Z4 (64*3 = 192
vizinhos por passo). Hill-climb sobre o dmin do codigo Gray resultante, medido
por `verify_code` (calculo EXATO de todos os pares, nao amostra).

Parada: dmin >= 6 (sucesso) ou sem vizinho que melhore (minimo local).
Se cair em minimo local, reinicia de outra matriz aleatoria (restart).

Tudo arbitrado pelo verificador. Nada e suposto.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from exp10b import random_matrix, z4_words
from evolve_lab.codes import verify_code


def dmin_of(G, k=4, n4=8, n=16) -> int:
    words = z4_words(G, n4)
    v = verify_code(words, n, 6)
    return v.min_distance if v.min_distance is not None else 0


def hill_climb(G, rng, max_steps=60):
    cur = [row[:] for row in G]
    cur_d = dmin_of(cur)
    for _ in range(max_steps):
        if cur_d >= 6:
            return cur, cur_d
        best = (cur_d, None)
        for i in range(4):
            for j in range(8):
                old = cur[i][j]
                for val in range(4):
                    if val == old:
                        continue
                    cur[i][j] = val
                    d = dmin_of(cur)
                    if d > best[0]:
                        best = (d, (i, j, val))
                cur[i][j] = old
        if best[1] is None:
            return cur, cur_d   # minimo local
        i, j, val = best[1]
        cur[i][j] = val
        cur_d = best[0]
    return cur, cur_d


def main() -> int:
    print("=" * 76)
    print("EXP12 -- Z4 hill-climb, alvo A2(16,6)=256 com dmin 6")
    print("=" * 76)
    rng = random.Random(20261214)
    best = (0, None)
    for restart in range(40):
        G = random_matrix(4, 8, rng)
        if G is None:
            continue
        start = dmin_of(G)
        G2, d = hill_climb(G, rng)
        if d > best[0]:
            best = (d, G2)
            print(f"  restart {restart:2d}: dmin {start} -> {d}")
        if d >= 6:
            words = z4_words(G2, 8)
            v = verify_code(words, 16, 6)
            print(f"\ndmin 6 alcancado: {len(words)} palavras, dmin={v.min_distance}, {v.status}")
            # BUG anterior: verificava so dmin>=6 e chamava de "controle fechado"
            # com 64 palavras (alvo 256). dmin bom com tamanho errado NAO fecha
            # o controle. As duas condicoes sao necessarias.
            if v.status == "VALID" and len(words) == 256:
                print(f"controle A2(16,6)=256 -> razao {len(words)/256:.4f}")
                out = Path(__file__).resolve().parent / "results" / "z4_climb.json"
                out.parent.mkdir(exist_ok=True)
                out.write_text(json.dumps({"G": G2, "size": len(words),
                                           "dmin": v.min_distance,
                                           "words": words}, indent=1))
                print(f"resultados: {out}")
                print("\nCONTROLE FECHADO por hill-climb em Z4 (nao-linear).")
                return 0
            print(f"  -> dmin ok mas tamanho {len(words)} != 256: NAO fecha o controle")
            print("  -> o hill-climb maximiza dmin e nao tamanho; objetivo errado")
    print(f"\nmelhor dmin alcancado: {best[0]} (alvo 6)")
    print("NAO fechou: hill-climb em Z4 nao atinge dmin 6 em 40 restarts.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
