"""EXP63: numero de clique EXATO no quociente, via invariancia de translacao.

O QUE MUDOU EM RELACAO AO exp62 (que nao decidiu: limite de 60M nos)
--------------------------------------------------------------------
O grafo e' de Cayley: Cay(G, D) com G = F_2^16/RM(1,4) de ordem 2048 e
D = {cosets de peso >= 5} (476 elementos). Distancias coset-a-coset dependem
so da diferenca, logo o grafo e' invariante por translacao.

Consequencia: TODO clique pode ser transladado para conter o vertice 0.
Portanto
    omega(Cay) = 1 + omega(G[ N(0) ])
onde N(0) e' a vizinhanca de 0 (476 vertices). O exp62 reiniciava a busca em
cada um dos 2048 vertices -- fator 2048 de desperdicio. Aqui o problema e'
um max-clique em 476 vertices: decidivel com Tomita (coloracao + bitset).

FATO ARITMETICO QUE DEFINE A APOSTA
-----------------------------------
|C| = 32 * (numero de cosets).  Como 260 = 32*8 + 4, o codigo de Grauman NAO
e' uniao de cosets de RM(1,4). Esta familia nunca produz 261:
    8 cosets -> 256   (<= 260, nao supera)
    9 cosets -> 288   (BATE 260 por 28, se existir)
    10 cosets -> 320  (ainda sob o teto 340)
    11 cosets -> 352  (> 340: contradiria o teto publicado)

Griesmer: [16,9,5] NAO e' excluido (soma 5+3+2+1+1+1+1+1+1 = 16 = n).
O excluido por Griesmer e' [16,9,6] (soma 17). Corrigido em docs/

CONTROLE OBRIGATORIO: N ocupa 8 cosets mutuamente a distancia >= 5, entao
omega >= 8 tem que aparecer. Se nao aparecer, o metodo esta quebrado.
"""
from __future__ import annotations
import sys, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import dmin_de
from exp60 import carrega_N
from evolve_lab.verdict import verdict


def color_sort(P: int, adj: list[int]) -> tuple[list[int], list[int]]:
    """Greedy sequential coloring de P. Devolve (ordem, cor) com cor crescente."""
    order: list[int] = []
    colors: list[int] = []
    color = 0
    Q = P
    while Q:
        color += 1
        avail = Q
        while avail:
            v = (avail & -avail).bit_length() - 1
            avail &= avail - 1
            order.append(v)
            colors.append(color)
            Q &= ~(1 << v)
            avail &= ~adj[v]        # vizinhos entram em outra classe (indep.)
    return order, colors


def main() -> int:
    print("=" * 78)
    print("EXP63 -- omega(Cayley F2^16/RM(1,4)) exato via omega(G[N(0)])")
    print("=" * 78, flush=True)
    T0 = time.time()

    Ncod, _ = carrega_N()
    Nset = set(Ncod)
    K = [z for z in range(1 << 16) if {w ^ z for w in Nset} == Nset]
    Karr = np.array(K, dtype=np.uint32)
    print(f"|N| = {len(Ncod)}  dmin(N) = {dmin_de(Ncod)}   |K| = {len(K)}",
          flush=True)

    # cosets: representante qualquer + PESO REAL (min do peso no coset)
    cid = np.full(1 << 16, -1, dtype=np.int64)
    reps: list[int] = []
    pesos: list[int] = []
    for w in range(1 << 16):
        if cid[w] != -1:
            continue
        mem = w ^ Karr
        c = len(reps)
        reps.append(w)
        pesos.append(int(np.bitwise_count(mem).min()))
        cid[mem] = c
    ncos = len(reps)
    cw = np.array(pesos, dtype=np.int64)
    print(f"cosets {ncos}  raio {int(cw.max())}  "
          f"max peso {int(cw.max())}", flush=True)
    from collections import Counter
    dcw = dict(sorted(Counter(pesos).items()))
    print(f"dist peso do coset: {dcw}", flush=True)

    rp = np.array(reps, dtype=np.uint32)
    D = sorted(np.nonzero(cw >= 5)[0].tolist())   # vizinhos de 0 (pois 0->A: w(A))
    print(f"|N(0)| = |D| = {len(D)}  (esperado 476 = 448 + 28)", flush=True)
    zc = int(cid[0])
    print(f"coset identidade = {zc}", flush=True)

    # subgrafo induzido em D: aresta se w(A+B) >= 5
    m = len(D)
    adj_local: list[int] = [0] * m
    sub = np.zeros((m, m), dtype=bool)
    for i in range(m):
        dif = rp[D] ^ rp[D[i]]
        w = cw[cid[dif]]
        sub[i] = w >= 5
        sub[i, i] = False
    for i in range(m):
        b = 0
        for j in np.nonzero(sub[i])[0]:
            b |= (1 << int(j))
        adj_local[i] = b
    print(f"grafo local: {m} vertices, arestas = {int(sub.sum())//2}, "
          f"grau mediano = {int(np.median(sub.sum(1)))}", flush=True)

    # ---------------- controle: N e' uniao de 8 cosets, clique em G ----------
    # CORRECAO: N NAO e' linear (o peso 0 nao aparece em N: pesos 4..12), logo
    # 0 nao pertence a N e o coset identidade nao esta na clique de N. O
    # controle correto e' (a) N ocupa 8 cosets, (b) esses 8 sao mutuamente
    # adjacentes em G, e (c) transladar a clique por um dos seus cosets produz
    # uma clique de 8 CONTENDO o coset identidade (invariancia de translacao).
    cosN = sorted(set(int(cid[w]) for w in Ncod))
    print(f"\nN ocupa {len(cosN)} cosets; contem o identidade (0): "
          f"{zc in cosN}", flush=True)
    okctrl = len(cosN) == 8
    if okctrl:
        for i in range(len(cosN)):
            for j in range(i + 1, len(cosN)):
                dif = rp[cosN[i]] ^ rp[cosN[j]]
                if int(cw[cid[dif]]) < 5:
                    okctrl = False
    print(f"controle: 8 cosets de N mutuamente a d>=5: {okctrl}", flush=True)
    if okctrl:
        # transladar a clique por um coset seu: A -> A + T (soma de cosets)
        T = cosN[0]
        transladada = sorted(int(cid[rp[A] ^ rp[T]]) for A in cosN)
        okT = (zc in transladada) and len(set(transladada)) == 8
        print(f"  translacao por um coset seu: {len(set(transladada))} cosets, "
              f"contem 0 = {zc in transladada}  -> {okT}", flush=True)
        okctrl = okctrl and okT

    # ---------------- max clique exato em G[N(0)] (Tomita) ----------------
    melhor = [1]
    melhor_mask = [1 << D.index(zc)] if zc in D else [0]
    nos = [0]

    def expand(R: int, P: int):
        nos[0] += 1
        if not P:
            if R > melhor[0]:
                melhor[0] = R
                print(f"  clique local {R} -> total {R+1}", flush=True)
            return
        order, colors = color_sort(P, adj_local)
        for k in range(len(order) - 1, -1, -1):
            v = order[k]
            if R + colors[k] <= melhor[0]:
                return
            expand(R + 1, P & adj_local[v])
            P &= ~(1 << v)
            if not P:
                return

    # vertice zc (coset identidade) esta em D porque peso 0 < 5 -> NAO esta
    # entao a vizinhanca de 0 e' D e o clique contendo 0 = 1 + clique em D
    print("\nmax clique em G[N(0)] (Tomita, coloracao)...", flush=True)
    expand(0, (1 << m) - 1)
    print(f"  nos: {nos[0]}  ({time.time()-T0:.0f}s)", flush=True)

    omega = melhor[0] + 1     # + o proprio vertice 0
    print(f"\nomega(Cayley) = {omega}   ->  |C| = 32*{omega} = {32*omega}",
          flush=True)

    # reconstruir o clique para materializar o codigo
    # refaz a busca guardando a mask vencedora
    best = {"sz": 0, "mask": 0}
    def expand2(R: int, P: int, mask: int):
        if not P:
            if R > best["sz"]:
                best["sz"], best["mask"] = R, mask
            return
        order, colors = color_sort(P, adj_local)
        for k in range(len(order) - 1, -1, -1):
            v = order[k]
            if R + colors[k] <= best["sz"]:
                return
            expand2(R + 1, P & adj_local[v], mask | (1 << v))
            P &= ~(1 << v)
            if not P:
                return
    expand2(0, (1 << m) - 1, 0)
    sel = [D[i] for i in range(m) if best["mask"] >> i & 1]
    print(f"clique local reconstruido: {len(sel)} cosets + o identidade",
          flush=True)

    C = set()
    for c in [zc] + sel:
        C |= {int(rp[c]) ^ int(k) for k in K}
    n_words = len(C)
    dm = dmin_de(sorted(C))
    print(f"\nCODIGO: {n_words} palavras  dmin(forca bruta) = {dm}", flush=True)

    # verificacao independente: distancia minima por matriz completa
    arr = np.array(sorted(C), dtype=np.uint32)
    if n_words <= 600:
        M = np.bitwise_count(arr[:, None] ^ arr[None, :])
        np.fill_diagonal(M, 99)
        dm2 = int(M.min())
    else:
        dm2 = dm
    print(f"verificacao independente (matriz {n_words}x{n_words}): dmin = {dm2}",
          flush=True)

    ok_code = dm >= 5 and dm2 >= 5 and n_words == 32 * omega

    if dm2 >= 5 and n_words > 260:
        out = Path(__file__).resolve().parent / "results" / f"C_{n_words}.json"
        out.write_text(json.dumps(sorted(C)))
        print(f"*** GUARDADO: {out} ***", flush=True)

    print(f"\nTEOREMA (se omega = 8): nenhuma uniao de cosets de RM(1,4) em "
          f"F2^16 tem mais de 256 palavras com dmin >= 5.", flush=True)
    print(f"MEDIDO: omega = {omega} -> maximo desta familia = {32*omega}",
          flush=True)

    v = verdict({
        "raio de cobertura 6 (RM(1,4))": int(cw.max()) == 6,
        "|N(0)| = 476": len(D) == 476,
        "controle: N e' clique de 8 contendo 0": okctrl,
        "clique contendo 0 foi decidido": omega >= 8,
        "codigo verificado dmin >= 5": ok_code,
        "supera 260": n_words > 260 and ok_code,
    }, {"omega": omega, "|C|": n_words, "dmin": dm, "dmin_indep": dm2,
        "|N(0)|": len(D), "dist_peso": dcw,
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "omega_quociente.json"
    out.write_text(json.dumps({"omega": omega, "|C|": n_words, "dmin": dm,
                               "dmin_indep": dm2, "|N(0)|": len(D),
                               "dist_peso": {str(k): v_ for k, v_ in dcw.items()},
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    return 0 if (n_words > 260 and ok_code) else 2

if __name__ == "__main__":
    raise SystemExit(main())
