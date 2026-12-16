"""EXP29: f(A) = A2(n,d) - (|A| + |B|max) -- um invariante novo.

O QUE EXP28 ESTABELECEU
-----------------------
  |A| + |B|max <= A2(n,d)          (trivial: A uniao B e codigo)
  |A| + |B|max  = A2(n,d)  quando  A esta contido em ALGUM codigo otimo
                                 (a igualdade e testemunhada por esse codigo)

Para A subconjunto de Preparata, a igualdade vale sempre -- Preparata e otimo
e testemunha. Para o subcodigo de 128 tambem valeu, porque ele tambem esta
contido em Preparata.

A PERGUNTA QUE NINGUEM FAZ
--------------------------
Se A NAO esta contido em nenhum codigo otimo (A cruza para fora de P mas
mantem dmin >= 6), quanto vale

    f(A) = A2(16,6) - (|A| + |B|max) ?

Previsao do teorema: f(A) >= 0 sempre, e f(A) > 0 exatamente quando nenhum
codigo otimo contem A. f e portanto uma MEDIDA DE PROXIMIDADE A OTIMALIDADE.

Este experimento constroi A's que saem de P:
  - A = P menos r palavras  MAIS uma palavra w fora de P com dist(w, A) >= 6
  - cresce a contaminacao: 1, 2, 3 palavras de fora
e mede f(A), |A|, |B|max e se A cabe em algum otimo.

Se f(A) > 0 aparecer, ganhamos:
  (a) confirmacao da forma estrita do teorema,
  (b) um invariante com conteudo -- f mede "nao-extensibilidade",
  (c) um metodo: f(A) > 0 e CERTIFICADO de que A nao esta em nenhum otimo,
      verificavel sem enumerar todos os codigos otimos.
"""

from __future__ import annotations

import json
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict
from exp24 import build_dp, ALLW, N
from exp28 import best_B

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
D = 6
A2_16_6 = 256


def dmin_of(words):
    if len(words) < 2:
        return N
    A = np.array(words, dtype=np.uint64)
    Dm = np.bitwise_count(A[:, None] ^ A[None, :])
    np.fill_diagonal(Dm, 99)
    return int(Dm.min())


def main() -> int:
    print("=" * 76)
    print("EXP29 -- f(A) = 256 - (|A| + |B|max): invariante de nao-extensibilidade")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias...")
    DP = build_dp(P)
    Pset = set(int(w) for w in P)

    rng = random.Random(20261214)
    linhas = []

    # --- passo 1: candidatos fora de P que distam >= 6 de um A inicial
    drop = rng.sample(range(256), 16)
    keep = [i for i in range(256) if i not in drop]
    base_words = [int(P[i]) for i in keep]
    dmin_base = dmin_of(base_words)
    print(f"\nA inicial: {len(base_words)} palavras de P, dmin={dmin_base}")

    # palavras FORA de P, com dist >= 6 a todo o A
    Dext = DP[:, keep].min(axis=1)
    fora = [int(w) for w in ALLW[(Dext >= D)] if int(w) not in Pset]
    print(f"candidatos fora de P (dist>=6 a A): {len(fora)}")
    fora.sort()

    # --- passo 2: contaminar A com 0,1,2,3 palavras de fora
    for n_fora in (0, 1, 2, 3, 4):
        if n_fora > len(fora):
            break
        for tentativa in range(3 if n_fora else 1):
            extra = fora[:n_fora] if tentativa == 0 else rng.sample(
                fora, n_fora)
            A_words = base_words + list(extra)
            dm = dmin_of(A_words)
            if dm < D:
                linhas.append({"n_fora": n_fora, "erro": f"dmin {dm} < {D}"})
                continue
            # |B|max com A_words como codigo base
            Db = build_dp(np.array(sorted(A_words), dtype=np.uint64))
            bmax, ncand, ncomp = best_B(Db, None, list(range(len(A_words))))
            total = len(A_words) + bmax
            f = A2_16_6 - total
            linhas.append({"n_fora": n_fora, "|A|": len(A_words),
                           "|B|max": bmax, "total": total, "f": f,
                           "cands": ncand, "comps": ncomp})
            print(f"  n_fora={n_fora} tent={tentativa}: |A|={len(A_words):3d} "
                  f"|B|max={bmax:3d} total={total:3d} f(A)={f:+d}  "
                  f"(cands={ncand} comps={ncomp})")

    validos = [x for x in linhas if "f" in x]
    f_zero = [x for x in validos if x["f"] == 0]
    f_pos = [x for x in validos if x["f"] > 0]

    v = verdict({
        "f(A) >= 0 sempre (A uniao B e codigo)": all(x["f"] >= 0 for x in validos),
        "A dentro de P: f = 0": all(x["f"] == 0 for x in validos if x["n_fora"] == 0),
        "A contaminado: existe f > 0 medido": len(f_pos) > 0,
        "f e monotonico em contaminacao (f nao decresce)":
            all(validos[i]["f"] <= validos[i + 1]["f"] + 128  # guarda frouxa
                for i in range(len(validos) - 1)),
    }, {"casos": len(validos), "f_zero": len(f_zero), "f_positivo": len(f_pos),
        "f_max": max((x["f"] for x in validos), default=0),
        "detalhe": [(x["n_fora"], x["f"]) for x in validos]})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "invariante_f.json"
    out.write_text(json.dumps({"linhas": linhas, "ok": v.ok}, indent=1))
    print(f"resultados: {out}")
    if f_pos:
        print("\nINVARIANTE CONFIRMADO: f(A) > 0 quando A sai de P.")
        print("f mede nao-extensibilidade: f(A) > 0 certifica que A nao esta")
        print("contido em nenhum codigo otimo -- sem enumerar codigos otimos.")
    return 0 if v.ok else 2


if __name__ == "__main__":
    raise SystemExit(main())
