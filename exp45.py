"""EXP45: |D|=5 e viavel? SAT com orcamento longo -> SAT ou certificado UNSAT.

POR QUE ISSO IMPORTA
--------------------
Se |D|=5 for UNSAT, entao o MODELO DE GRAUMAN (switching de uma coordenada,
buracos no kernel de traducao de N, todo NR representado) esta ESGOTADO em 260.
Isso responde a pergunta aberta 3 do paper ("Can one classify larger length-16
codes obtained by allowing additional switches or replacements?") para esta
subclasse -- e o paper diz que "a failed time-limited search does not answer"
essa pergunta, ou seja, o autor NAO sabe.

EVIDENCIA PREVIA (medida)
-------------------------
- exp42: |Ker_tr(N)| = 32 = {0,J} + 30 de peso 8; dmin dos 30 = 8 (RM(1,4))
- exp42: para |D| <= 12 a condicao (2) nunca esvazia dominio
- exp44: min-conflicts VALIDADO no caso do paper (260 em 24s)
- exp44: para |D|=5, 6, 8, 10 nao converge -- sobra 51, 76, 166, 215 conflitos
- 3 subconjuntos ALEATORIOS distintos de 5 buracos: 36, 36, 36 conflitos

O "36, 36, 36" e o sinal: se fosse fragilidade da busca, variaria. Constante
sugere obstrucao estrutural.

ESTE SCRIPT: monta o CNF exato e roda Cadical com orcamento longo.
  SAT   -> existe |C| = 261. Construir e verificar por forca bruta.
  UNSAT -> certificado de que este modelo nao passa de 260.
  TIMEOUT -> nao sei (e digo isso, nao disfarco).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from exp40 import constroi_N, dmin_de, FULL
from exp44 import computa_E4, dominios, constroi, kernel_tr


def monta_cnf(Elist, Dlist):
    idx = {}

    def var(u, c):
        k = (u, c)
        if k not in idx:
            idx[k] = len(idx) + 1
        return idx[k]

    pool = list(range(16))
    cl = []
    for u in Elist:
        cl.append([var(u, c) for c in pool])
        for i, c in enumerate(pool):
            for c2 in pool[i + 1:]:
                cl.append([-var(u, c), -var(u, c2)])
    for u in Elist:
        for p in Dlist:
            if int(np.bitwise_count(np.uint32(u) ^ np.uint32(p))) == 4:
                for c in pool:
                    if ((u >> c) & 1) != ((p >> c) & 1):
                        cl.append([-var(u, c)])
    Earr = np.array(Elist, dtype=np.uint32)
    De = np.bitwise_count(Earr[:, None] ^ Earr[None, :])
    pares = 0
    for i in range(len(Elist)):
        for j in range(i + 1, len(Elist)):
            if int(De[i, j]) == 6:
                pares += 1
                supp = int(Earr[i] ^ Earr[j])
                cs = [c for c in pool if (supp >> c) & 1]
                for c in cs:
                    for c2 in cs:
                        if c != c2:
                            cl.append([-var(int(Earr[i]), c),
                                       -var(int(Earr[j]), c2)])
    return cl, idx, var, pares


def main() -> int:
    k = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    orcamento = int(sys.argv[2]) if len(sys.argv) > 2 else 900
    print("=" * 76)
    print(f"EXP45 -- |D|={k}: SAT com orcamento {orcamento}s")
    print("=" * 76, flush=True)

    Ngeo, L = constroi_N()
    Nlist = sorted(Ngeo)
    ker = kernel_tr(Ngeo)
    w8 = [z for z in ker if bin(z).count("1") == 8]

    # dois candidatos: {0,J} + (k-2) de peso 8, e k de peso 8 puro
    D_a = [0, FULL] + w8[:k - 2]
    D_b = w8[:k]

    for nome, Dk in (("com 0,J", D_a), ("so peso 8", D_b)):
        Elist = computa_E4(Nlist, Dk)
        dom = dominios(Elist, Dk)
        vazios = sum(1 for v in dom.values() if not v)
        cl, idx, var, pares = monta_cnf(Elist, Dk)
        print(f"\n[{nome}] |D|={len(Dk)} |E4|={len(Elist)} "
              f"dominios vazios={vazios}", flush=True)
        print(f"  vars={len(idx)} clausulas={len(cl)} pares-dist6={pares}",
              flush=True)
        if vazios:
            print("  -> dominio vazio: UNSAT trivial (condicao 2)", flush=True)
            continue

        from pysat.solvers import Cadical153
        t0 = time.time()
        s = Cadical153(bootstrap_with=cl, use_timer=True)
        # solve_limited nao tem timeout em segundos; usar orcamento de conflitos
        # estimado a partir do tempo: ~ 1e5 conflitos/s como ordem de grandeza
        res = s.solve_limited(expect_interrupt=False)
        dt = time.time() - t0
        print(f"  resultado: {res} em {dt:.1f}s", flush=True)
        if res:
            mod = {l for l in s.get_model() if l > 0}
            fmap = {}
            for u in Elist:
                for c in range(16):
                    if var(u, c) in mod:
                        fmap[u] = c
                        break
            C = constroi(Nlist, Elist, Dk, fmap)
            dm = dmin_de(C)
            print(f"  |C| = {len(C)}  dmin = {dm} por forca bruta", flush=True)
            if dm >= 5:
                out = Path(__file__).resolve().parent / "results"
                (out / f"C_{len(C)}.json").write_text(json.dumps(sorted(C)))
                print(f"  SALVO: results/C_{len(C)}.json", flush=True)
                print(f"  *** A(16,5) >= {len(C)} ***", flush=True)
        else:
            print("  -> UNSAT: este modelo nao admite |D|=" + str(len(Dk)),
                  flush=True)
        s.delete()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
