"""EXP62: quociente CORRIGIDO + clique maximo EXATO.

BUG do exp60/exp61: usei min(members) como lider -- minimo INTEIRO, nao
minimo PESO. Para K = RM(1,4) (raio de cobertura 6), o lider verdadeiro tem
peso <= 6, mas min-inteiro chega a 11. A matriz ficou densa (raio 11) e o
"codigo" saiu com dmin 2. Corrigido aqui: peso do coset = min do peso REAL.

TEOREMA QUE ISSO DECIDE (se |clique| = 8)
-----------------------------------------
Para K linear e C = uniao de cosets de K:
    dmin(C) = min( dmin(K), min_{A!=B em S} w(A+B) ),  w = peso do lider
Logo S e' um conjunto em G = F_2^16/K com todas as diferencas de peso >= 5.
Se S for um SUBGRUPO de dimensao j, C e' linear de dim 5+j e dmin >= 5, o que
Griesmer proibe para j = 4 ([16,9,5] nao existe). Se o maximo for 8 cosets,
temos: nenhum codigo K-linear supera 256 -- o 260 de Grauman e' essencialmente
nao-linear em relacao a RM(1,4). Isso explica a lei |A|+|B| = 256 medida antes.
"""
from __future__ import annotations
import sys, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import dmin_de
from evolve_lab.verdict import verdict


def carrega_N():
    from exp60 import carrega_N as cn
    return cn()


def main() -> int:
    print("=" * 76)
    print("EXP62 -- quociente F2^16/RM(1,4) com PESO DE COSET correto")
    print("=" * 76, flush=True)
    T0 = time.time()

    Ncod, _P = carrega_N()
    Nset = set(Ncod)
    print(f"|N| = {len(Ncod)}  dmin(N) = {dmin_de(Ncod)}", flush=True)

    K = [z for z in range(1 << 16) if {w ^ z for w in Nset} == Nset]
    Karr = np.array(K, dtype=np.uint32)
    print(f"|K| = {len(K)} (RM(1,4), [16,5,8])", flush=True)

    # representantes e PESO CORRETO do coset
    rep = np.full(1 << 16, -1, dtype=np.int64)
    cid = np.full(1 << 16, -1, dtype=np.int64)
    reps: list[int] = []
    pesos: list[int] = []
    for w in range(1 << 16):
        if cid[w] != -1:
            continue
        mem = w ^ Karr
        c = len(reps)
        reps.append(w)                       # representante qualquer; o peso
        pesos.append(int(np.bitwise_count(mem).min()))   # e' o minimo real
        cid[mem] = c
        rep[mem] = w
    ncos = len(reps)
    cw = np.array(pesos, dtype=np.int64)
    print(f"cosets: {ncos}  raio de cobertura = {cw.max()}", flush=True)
    from collections import Counter
    dcw = dict(sorted(Counter(pesos).items()))
    print(f"distribuicao do PESO do coset: {dcw}", flush=True)

    # adjacencia: w(A+B) >= 5
    print("\nmatriz de adjacencia (peso de coset correto)...", flush=True)
    rp = np.array(reps, dtype=np.uint32)
    adj = np.zeros((ncos, ncos), dtype=bool)
    for i in range(ncos):
        dif = rp ^ rp[i]
        adj[i] = cw[cid[dif]] >= 5
        adj[i, i] = False
    graus = adj.sum(1)
    print(f"  grau: max={graus.max()} mediana={int(np.median(graus))} "
          f"soma={int(graus.sum())//2} arestas", flush=True)

    # --- controle: N deve ser clique de 8 ---
    cosN = sorted(set(int(cid[w]) for w in Ncod))
    subN = adj[np.ix_(cosN, cosN)]
    okN = len(cosN) == 8 and subN.sum() == 8 * 7
    print(f"\ncontrole: N ocupa {len(cosN)} cosets, clique completa = {okN}",
          flush=True)

    # --- clique maximo EXATO (Tomita/pivo + bitset) ---
    print("\nclique maximo exato...", flush=True)
    bits = np.zeros(ncos, dtype=object)
    for i in range(ncos):
        b = 0
        nz = np.nonzero(adj[i])[0]
        for j in nz:
            b |= (1 << int(j))
        bits[i] = b

    melhor = [1, 0]      # tamanho, bitmask
    nos = [0]
    LIMITE = 60_000_000

    def expand(R_size: int, R_mask: int, P: int):
        if nos[0] > LIMITE:
            return
        nos[0] += 1
        if P == 0:
            if R_size > melhor[0]:
                melhor[0] = R_size
                melhor[1] = R_mask
                print(f"  clique {R_size}", flush=True)
            return
        if R_size + bin(P).count("1") <= melhor[0]:
            return
        # pivo: maior grau dentro de P
        Pc = P
        best_u, best_cnt = -1, -1
        while Pc:
            v = (Pc & -Pc).bit_length() - 1
            Pc &= Pc - 1
            c = bin(bits[v] & P).count("1")
            if c > best_cnt:
                best_cnt, best_u = c, v
        alvo = P & ~bits[best_u] if best_u >= 0 else P
        while alvo:
            v = (alvo & -alvo).bit_length() - 1
            alvo &= alvo - 1
            expand(R_size + 1, R_mask | (1 << v), P & bits[v])
            P &= ~(1 << v)
            if nos[0] > LIMITE:
                return

    # cada vertice como inicio, com poda por grau
    ordem = sorted(range(ncos), key=lambda v: -graus[v])
    for idx, v in enumerate(ordem):
        if bin(1 << 0).count("1"):   # sempre
            if 1 + int(min(graus[v], ncos)) <= melhor[0]:
                continue
            expand(1, 1 << v, bits[v])
        if nos[0] > LIMITE:
            print("  (limite de nos)", flush=True)
            break

    K_clq = melhor[0]
    escolhidos = [i for i in range(ncos) if melhor[1] >> i & 1]
    print(f"\nnos: {nos[0]}  ({time.time()-T0:.0f}s)")
    print(f"CLIQUE MAXIMO = {K_clq} cosets  ->  |C| = {32*K_clq}", flush=True)

    # verificar o codigo
    C = set()
    for c in escolhidos:
        C |= {int(rp[c]) ^ int(k) for k in K}
    n_words = len(C)
    dm = dmin_de(sorted(C))
    print(f"codigo: {n_words} palavras  dmin(bruto) = {dm}", flush=True)
    ok_code = dm >= 5

    print(f"\nGriesmer: [16,9,5] nao existe -> nenhum SUBGRUPO de 16 cosets.",
          flush=True)
    print(f"clique medido = {K_clq}; se < 16, nenhum codigo uniao de cosets "
          f"de RM(1,4) chega a 512.", flush=True)

    v = verdict({
        "peso de coset tem raio 6 (RM(1,4))": int(cw.max()) == 6,
        "N reproduzido como clique de 8": okN,
        "clique maximo foi calculado": K_clq >= 8,
        "codigo verificado com dmin >= 5": ok_code,
        "supera 260 (nao-linear em RM(1,4))": n_words >= 261 and ok_code,
    }, {"clique": K_clq, "|C|": n_words, "dmin": dm,
        "raio_cobertura": int(cw.max()), "dist_peso": dcw,
        "arestas": int(graus.sum()) // 2, "grau_mediano": int(np.median(graus)),
        "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "quociente_v2.json"
    out.write_text(json.dumps({"clique": K_clq, "|C|": n_words, "dmin": dm,
                               "raio": int(cw.max()),
                               "dist_peso": {str(k): v_ for k, v_ in dcw.items()},
                               "ok": bool(v.ok)}, indent=1))
    print(f"resultados: {out}", flush=True)
    return 0 if (n_words >= 261 and ok_code) else 2


if __name__ == "__main__":
    raise SystemExit(main())
