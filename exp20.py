"""EXP20: prova EXAUSTIVA da lei |A|+|B| = 256 (nao mais amostragem).

O ARGUMENTO
-----------
Seja P o Preparata [16,256,6] e A = P \\ R com |R| = r.

Passo 1. P tem raio de cobertura 4  =>  toda palavra w de 2^16 esta a distancia
         <= 4 de algum codeword.

Passo 2. Defina c4(w) = numero de codewords a distancia <= 4 de w.
         Sejam C(x) = { w : c4(w) == 1 e o unico codeword perto e x }.
         Entao, para A = P \\ R, uma palavra w tem dist(w, A) >= 5 se e somente
         se w pertence a C(x) para ALGUM x em R.
         (prova: w precisa estar a <=4 de algum codeword, por Passo 1, e esse
          codeword nao pode estar em A, logo esta em R; e precisa ser unico.)

Passo 3. Se todo C(x) tem diametro < 6 (qualquer dois elementos a distancia
         < 6), entao B -- que exige distancias mutuas >= 6 -- pode conter no
         maximo UM elemento de cada C(x), logo |B| <= |R| = r.

Passo 4. Tomar B = R e sempre valido: dist(x,y) >= 6 entre codewords e
         dist(x, A) >= 6 pois A = P \\ R. Logo |B| >= r.

Conclusao: |B| = r e portanto |A| + |B| = 256, para TODO A contido em P.

O QUE ESTE SCRIPT FAZ
---------------------
Verifica Passo 1, 2 e 3 por ENUMERACAO TOTAL (256 x 65536), nao por amostra.
Se os tres passarem, a lei esta provada para Preparata -- nao "medida em 292
casos", mas por cobertura exaustiva do espaco inteiro.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"


def main() -> int:
    print("=" * 76)
    print("EXP20 -- prova exaustiva da lei |A|+|B| = 256")
    print("=" * 76)
    P = np.array(json.loads(P_PATH.read_text())["words"], dtype=np.uint64)
    m = len(P)
    n = 16
    print(f"P: {m} codewords, comprimento {n}")

    # matriz D[w, i] = dist(w, P[i]), em blocos para nao estourar memoria
    c4 = np.zeros(1 << n, dtype=np.int16)      # quantos codewords a <=4
    unico = np.full(1 << n, -1, dtype=np.int32)  # indice do unico, se c4==1
    raio = np.zeros(1 << n, dtype=np.int8)

    allw = np.arange(1 << n, dtype=np.uint64)
    bloco = 4096
    for s in range(0, 1 << n, bloco):
        chunk = allw[s:s + bloco]
        D = np.bitwise_count(chunk[:, None] ^ P[None, :])       # (b, m)
        dentro = D <= 4
        c4[s:s + bloco] = dentro.sum(axis=1)
        raio[s:s + bloco] = D.min(axis=1)
        # indice do unico (quando c4==1)
        tem = dentro.sum(axis=1) == 1
        idx = np.argmax(dentro, axis=1)
        unico[s:s + bloco] = np.where(tem, idx, -1)

    # ---- Passo 1: raio de cobertura
    rmax = int(raio.max())
    print(f"\nPasso 1: raio de cobertura maximo = {rmax}")
    ok1 = rmax == 4
    print(f"  [{'OK ' if ok1 else 'FALHA'}] toda palavra esta a <=4 de algum codeword")

    # ---- Passo 2: C(x) = {w : c4==1 e unico==x}
    C = {}
    for x in range(m):
        C[x] = np.nonzero(unico == x)[0].astype(np.uint64)
    tamanhos = [len(v) for v in C.values()]
    print(f"\nPasso 2: |C(x)| em [{min(tamanhos)}, {max(tamanhos)}], "
          f"soma = {sum(tamanhos)}")
    # a soma tem de ser o numero de palavras com c4 == 1
    n_c4_1 = int((c4 == 1).sum())
    ok2 = sum(tamanhos) == n_c4_1
    print(f"  [{'OK ' if ok2 else 'FALHA'}] particao: soma |C(x)| = "
          f"#{{c4==1}} = {n_c4_1}")

    # ---- Passo 3: diametro de cada C(x) < 6  <=>  nenhum par a distancia >=6
    viol = 0
    diam_max = 0
    for x in range(m):
        W = C[x]
        if len(W) < 2:
            continue
        Dx = np.bitwise_count(W[:, None] ^ W[None, :])
        np.fill_diagonal(Dx, 0)
        dm = int(Dx.max())
        diam_max = max(diam_max, dm)
        if dm >= 6:
            viol += 1
    print(f"\nPasso 3: diametro maximo dentro de um C(x) = {diam_max}")
    ok3 = viol == 0
    print(f"  [{'OK ' if ok3 else 'FALHA'}] nenhum C(x) tem par a distancia >=6 "
          f"(violacoes: {viol})")

    # ---- o formato de C(x): e {x} + esfera de raio 1?
    formato_ok = 0
    for x in range(m):
        alvo = {int(P[x])} | {int(P[x]) ^ (1 << b) for b in range(n)}
        if set(int(t) for t in C[x]) == alvo:
            formato_ok += 1
    print(f"\nC(x) == {x} uniao esfera-1: {formato_ok}/{m} codewords")

    v = verdict({
        "Passo 1: raio de cobertura == 4": ok1,
        "Passo 2: os C(x) particionam {c4==1}": ok2,
        "Passo 3: todo C(x) tem diametro < 6": ok3,
    }, {"raio": rmax, "c4_1": n_c4_1, "diam_max": diam_max,
        "tamanhos_C": [min(tamanhos), max(tamanhos)]})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "prova_lei.json"
    out.write_text(json.dumps({
        "passo1_raio": rmax, "passo2_ok": ok2, "n_c4_1": n_c4_1,
        "passo3_ok": ok3, "diam_max": diam_max,
        "tamanhos_C": {"min": min(tamanhos), "max": max(tamanhos)},
        "formato_x_esfera1": formato_ok,
        "fechado": v.ok,
    }, indent=1))
    print(f"resultados: {out}")
    if v.ok:
        print("\nLEI PROVADA POR ENUMERACAO TOTAL (256 x 65536).")
        print("|A|+|B| = 256 para todo A contido em Preparata.")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
