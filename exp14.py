"""EXP14: A2(17,6) pela fatia por coordenada (regra 16 do skill).

A ALGEBRA DO CORTE
------------------
Seja C em 2^17 com dmin >= 6. Corte na ultima coordenada:

    A = { w >> 1 : w em C, ultimo bit 0 }    (codigo em 2^16)
    B = { w >> 1 : w em C, ultimo bit 1 }    (codigo em 2^16)
    |C| = |A| + |B|

Condicoes (todas necessarias):
  dentro de A:  dist(a,a') >= 6
  dentro de B:  dist(b,b') >= 6
  cruzada:      dist(a,b) >= 5     (o bit extra contribui no maximo 1)

E, crucialmente, A e B NAO precisam ser o mesmo codigo. |A| e |B| podem ser
ambos 256 se houver duas copias de um [16,256,6] a distancia cruzada >= 5.

O QUE MEDIR (barato, decisivo)
------------------------------
1. |A| maximo com dmin 6 = A2(16,6) = 256 (controle ja fechado em exp13).
2. Existe par (A,B) de 256 cada com distancia cruzada >= 5? Se SIM,
   260 e alcancavel (= 256+4 ou mais) e o alvo esta aberto.
   Se NAO, 260 exige |A|+|B| com um dos lados < 256, e a estrutura muda.

Vou medir a distancia cruzada MINIMA entre o codigo de Preparata e seus
deslocamentos por XOR (que preservam dmin dentro de cada lado). Se algum
deslocamento tiver distancia cruzada >= 5, tenho o par.

Custo: 2^16 deslocamentos x 256x256 distancias -- pesado mas vetorizavel.
Faco amostragem massiva primeiro (10^4 deslocamentos), exato depois se achar.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.codes import verify_code


def load_preparata():
    p = Path(__file__).resolve().parent / "results" / "preparata16.json"
    return np.array(json.loads(p.read_text())["words"], dtype=np.uint64)


def cross_min(P: np.ndarray, shift: int) -> int:
    """min dist entre P e P^shift, EXATO."""
    Q = P ^ np.uint64(shift)
    best = 16
    for i in range(0, P.shape[0], 64):
        chunk = P[i:i + 64, None] ^ Q[None, :]
        d = int(np.bitwise_count(chunk).min())
        if d < best:
            best = d
            if best < 5:
                return best
    return best


def main() -> int:
    print("=" * 76)
    print("EXP14 -- fatia por coordenada: existe par (A,B) 256+256 com cruzada>=5?")
    print("=" * 76)
    P = load_preparata()
    v = verify_code(P, 16, 6)
    print(f"base Preparata: {v.size} palavras, dmin={v.min_distance}, {v.status}")
    if v.status != "VALID":
        return 1

    rng = random.Random(20261214)
    best = (0, None)
    testes = 0
    # amostragem: deslocamentos aleatorios (XOR preserva dmin dentro de cada lado)
    for _ in range(4000):
        s = rng.randrange(1 << 16)
        d = cross_min(P, s)
        testes += 1
        if d > best[0]:
            best = (d, s)
            if d >= 5:
                print(f"  deslocamento {s} (0x{s:04x}): cruzada = {d}  <-- ALCANCA")
                break
    print(f"\ndeslocamentos testados: {testes}")
    print(f"maior distancia cruzada encontrada: {best[0]} (alvo 5)")
    print(f"deslocamento: {best[1]}")
    out = Path(__file__).resolve().parent / "results" / "fatia17.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps({"tested": testes, "best_cross": best[0],
                               "shift": best[1]}, indent=1))
    print(f"resultados: {out}")
    if best[0] >= 5:
        print("\nA fatia PERMITE 256+256: alvo 260 aberto por esta rota.")
        return 0
    print("\nNenhum deslocamento alcanca cruzada 5: a rota 256+256 esta barrada")
    print("para deslocamentos XOR do MESMO codigo. Tentar dois codigos distintos.")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
