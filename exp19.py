"""Teste critico da lei |A|+|B|=256: os candidatos e o B sao tautologicos?

PERGUNTA
--------
exp17/18 mediram |B| = r sempre. Mas havia 17 candidatos a distancia >=5 no
caso r=1, nao 1. Entao |B|=r NAO e "so uma palavra admissivel".

O que acontece: os 17 candidatos sao mutuamente a distancia < 6 (sao as
traducoes de x por palavras de peso baixo). O unico subconjunto mutuamente
d>=6 e {x} -- a propria palavra removida.

Isso torna a lei TAUTOLOGICA? Teste direto: o B encontrado e sempre igual ao
conjunto removido R?

  Se B == R em todos os casos: a lei diz apenas "voce pode repor o que tirou",
  que e trivialmente verdadeiro e NAO fecha a rota 260 por estrutura.
  Se B != R em algum caso: ha estrutura real, e o total poderia passar de 256.

Este teste decide a interpretacao do docs/07. Roda brute force para r=1,2,3.
"""

from __future__ import annotations

import itertools
import json
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.codes import verify_code
from evolve_lab.verdict import code_verdict

ALLW = np.arange(1 << 16, dtype=np.uint64)
P = np.array(json.loads(
    (Path(__file__).resolve().parent / "results" / "preparata16.json").read_text()
)["words"], dtype=np.uint64)


def dist_to(C: np.ndarray) -> np.ndarray:
    d = np.full(1 << 16, 16, dtype=np.int16)
    for c in C:
        np.minimum(d, np.bitwise_count(ALLW ^ c), out=d)
    return d


def max_indep_brute(cand: list[int], d: int = 6) -> list[int]:
    n = len(cand)
    best: list[int] = []
    for mask in range(1, 1 << min(n, 20)):
        idx = [j for j in range(n) if mask >> j & 1]
        if len(idx) <= len(best):
            continue
        if all(int(np.bitwise_count(np.uint64(cand[a]) ^ np.uint64(cand[b]))) >= d
               for a, b in itertools.combinations(idx, 2)):
            best = idx
    return [cand[j] for j in best]


def main() -> int:
    print("=" * 74)
    print("TESTE CRITICO -- B e sempre igual ao conjunto removido R?")
    print("=" * 74)
    rng = random.Random(20261214)
    iguais = diferentes = 0
    casos = []
    for r in (1, 2, 3):
        for _ in range(6):
            drop = rng.sample(range(len(P)), r)
            R = [int(P[i]) for i in drop]
            A = np.delete(P, drop)
            d = dist_to(A)
            cand = [int(c) for c in ALLW[d >= 5]]
            if len(cand) > 20:
                cand = cand[:20]
            B = max_indep_brute(cand, 6)
            mesmo = sorted(B) == sorted(R)
            if mesmo:
                iguais += 1
            else:
                diferentes += 1
            casos.append({"r": r, "R": sorted(R), "B": sorted(B), "igual": mesmo})
            print(f"  r={r}  R={sorted(R)}")
            print(f"       B={sorted(B)}   {'IGUAL' if mesmo else 'DIFERENTE'}")
            if not mesmo:
                words = [int(w) << 1 for w in A] + [(w << 1) | 1 for w in B]
                v = verify_code(sorted(set(words)), 17, 6)
                print(f"       -> {code_verdict(v, n=17, d=6, alvo=260).render()}")
    print(f"\ncasos com B == R: {iguais}   B != R: {diferentes}")
    out = Path(__file__).resolve().parent / "results" / "tautologia.json"
    out.write_text(json.dumps({"iguais": iguais, "diferentes": diferentes,
                               "casos": casos}, indent=1))
    if diferentes == 0:
        print("\nCONCLUSAO: a lei e TAUTOLOGICA. B repoe exatamente o removido.")
        print("|A|+|B|=256 diz apenas 'nao se ganha repondo o que tirou'. Isso")
        print("NAO prova que 260 e inalcancavel a partir de Preparata -- apenas")
        print("que esta construcao especifica (corte + reposicao) e neutra.")
        return 0
    print("\nHa estrutura real: B != R em alguns casos. Investigar.")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
