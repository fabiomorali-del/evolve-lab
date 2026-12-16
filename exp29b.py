"""EXP29b: f(A) = A2(n,d) - (|A| + |B|max) para A que NAO cabe em codigo otimo.

O QUE O EXP29 DESCOBRIU (e por que ele nao mediu f > 0)
------------------------------------------------------
Com A = 240 palavras de P, o numero de candidatos admissiveis FORA de P e ZERO.
Nao e anomalia: e o mecanismo da lei.

  Se w e admissivel para A e w nao esta em P, entao P uniao {w} seria codigo
  de tamanho 257 > A2(16,6) = 256. Logo TODO w admissivel esta em P.

Portanto, para A subconjunto de P:
    B subconjunto de P \\ A   =>   |B| <= r, e B = P \\ A funciona
    => |B|max = r e |A| + |B|max = 256 SEMPRE.
A lei do 256 e, para A em P, um COROLARIO de OtIMALIDADE com prova de 3 linhas.

O QUE AINDA TEM CONTEUDO
------------------------
A prova acima so vale quando A esta contido em ALGUM codigo otimo. Se A nao
esta, a desigualdade |A| + |B| <= 256 continua valendo (A uniao B e codigo),
mas a igualdade pode falhar:

    f(A) = 256 - (|A| + |B|max)  >= 0
    f(A) = 0  <=>  existe codigo otimo contendo A

f e portanto um CERTIFICADO de nao-extensibilidade: f(A) > 0 prova que A nao
esta contido em nenhum codigo otimo, sem enumerar codigos otimos.

CONSTRUCAO DESTE EXPERIMENTO
----------------------------
Pegar k palavras de P (k pequeno, para sobrar espaco), depois adicionar
palavras FORA de P que distem >= 6 de todas as k. Com k pequeno existem tais
palavras. A resultante tem dmin >= 6 mas provavelmente nao cabe em nenhum
otimo -- e ai f(A) deve ser > 0.

Se f(A) = 0 em todos os casos mesmo assim, entao todo codigo com dmin >= 6 e
|A| + |B| = 256 e extensivel a um otimo: um fato novo e mais forte.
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
A2 = 256


def dmin_of(words):
    if len(words) < 2:
        return N
    A = np.array(words, dtype=np.uint64)
    Dm = np.bitwise_count(A[:, None] ^ A[None, :])
    np.fill_diagonal(Dm, 99)
    return int(Dm.min())


def main() -> int:
    print("=" * 76)
    print("EXP29b -- f(A) para A fora de toda orbita otima")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    print("precomputando distancias...")
    DP = build_dp(P)
    Pset = set(int(w) for w in P)
    rng = random.Random(20261214)

    linhas = []
    for k in (16, 32, 64, 96, 128):
        for tent in range(3):
            idx = rng.sample(range(256), k)
            A_words = [int(P[i]) for i in idx]
            # candidatos fora de P, dist >= 6 de todo A
            d = DP[:, idx].min(axis=1)
            fora = [int(w) for w in ALLW[d >= D] if int(w) not in Pset]
            if not fora:
                print(f"  k={k}: nenhuma palavra fora de P admissivel "
                      f"(A ja e maximal)")
                linhas.append({"k": k, "|A|": k, "fora": 0, "nota": "maximal"})
                continue
            # adicionar 1..3 palavras de fora, checando dmin
            add = []
            usados = set()
            for w in fora:
                if len(add) >= 3:
                    break
                if w in usados:
                    continue
                if not add:
                    add.append(w)
                    usados.add(w)
                else:
                    if min(int(np.bitwise_count(np.uint64(w) ^ np.uint64(x)))
                           for x in add) >= D:
                        add.append(w)
                        usados.add(w)
            A2w = A_words + add
            dm = dmin_of(A2w)
            if dm < D:
                print(f"  k={k} tent={tent}: dmin {dm} < {D}, descartado")
                continue
            Db = build_dp(np.array(sorted(A2w), dtype=np.uint64))
            bmax, ncand, ncomp = best_B(Db, None, list(range(len(A2w))))
            total = len(A2w) + bmax
            f = A2 - total
            linhas.append({"k": k, "tent": tent, "|A|": len(A2w),
                           "de_fora": len(add), "|B|max": bmax,
                           "total": total, "f": f, "cands": ncand,
                           "comps": ncomp})
            print(f"  k={k:3d} tent={tent}: |A|={len(A2w):3d} "
                  f"(+{len(add)} de fora) |B|max={bmax:3d} total={total:3d} "
                  f"f(A)={f:+d}  (cands={ncand} comps={ncomp})")

    validos = [x for x in linhas if "f" in x]
    f_pos = [x for x in validos if x["f"] > 0]
    f_zero = [x for x in validos if x["f"] == 0]
    print()
    v = verdict({
        "f(A) >= 0 sempre": all(x["f"] >= 0 for x in validos),
        "medimos A com palavra de fora de P": any(x["de_fora"] > 0
                                                  for x in validos),
        "existe f(A) > 0 (A nao cabe em otimo)": len(f_pos) > 0,
    }, {"casos": len(validos), "f_positivo": len(f_pos), "f_zero": len(f_zero),
        "f_valores": [(x["k"], x["de_fora"], x["f"]) for x in validos]})
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "invariante_f2.json"
    out.write_text(json.dumps({"linhas": linhas, "ok": v.ok}, indent=1))
    print(f"resultados: {out}")
    if f_pos:
        print("\nf(A) > 0 CONFIRMADO. f e certificado de nao-extensibilidade:")
        print("prova que A nao esta contido em nenhum codigo otimo.")
    elif validos and len(f_zero) == len(validos):
        print("\nf(A) = 0 em TODOS os casos: todo A com dmin>=6 e |A|+|B|=256")
        print("e extensivel a um codigo otimo. Fato mais forte que o esperado.")
    return 0 if (f_pos or (validos and len(f_zero) == len(validos))) else 2


if __name__ == "__main__":
    raise SystemExit(main())
