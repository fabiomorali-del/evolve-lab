"""EXP60: A(16,5) reduzido a CLIQUE NO QUOCIENTE F_2^16 / RM(1,4).

A IDEIA (nova -- nao vi ninguem usar para n=16)
-----------------------------------------------
Medido nesta sessao (exp42/exp53): Ker_tr(N) = RM(1,4) = [16,5,8], e
|N| = 256 = 8 x 32. Como K = Ker_tr(N) satisfaz N + K = N, o codigo N e'
uniao de 8 COSETS distintos de K.

Chave: para um codigo LINEAR K e cosets A, B,
    min{ d(x,y) : x in A, y in B } = min{ wt(z) : z in A+B } =: d(A,B)
porque x+y percorre A+B. Logo, para C = uniao de cosets A_1..A_m de K:

    dmin(C) = min( dmin(K), min_{i<j} d(A_i, A_j) )

Com dmin(K) = 8, basta exigir d(A_i,A_j) >= 5 para TODO i<j, e entao
    |C| = 32 * m   com dmin >= 5.

O PROBLEMA VIRA: escolher o maior S subset G = F_2^16/K (grupo de ordem 2048)
tal que d(A,B) >= 5 para todo A != B em S. Como d(A,B) depende so de A+B,
isto e' um CLIQUE NUM GRAFO DE CAYLEY sobre G.

CONTROLE OBRIGATORIO: N e' uniao de 8 cosets com dmin(N) = 6, logo S_N tem
que aparecer como clique de tamanho 8 (pois 6 >= 5). Se o metodo nao achar
8, esta quebrado.

GANHO SE ACHAR 9: |C| = 32*9 = 288 com dmin >= 5  ->  A(16,5) >= 288.
(Publicado: 260. Teto publicado: 340. 288 estaria dentro.)

CUSTO: 2048 cosets; matriz de adjacencia pelo peso do lider; Bron-Kerbosch
com pivo sobre o subgrafo dos cosets de peso-lider >= 5.
"""
from __future__ import annotations
import sys, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import Q, N, uv_from_word, dmin_de, CUBE, sum_f, csum
from evolve_lab.verdict import verdict

FULL = (1 << N) - 1


def carrega_N():
    Ncod, P = [], []
    for w in range(1 << N):
        U, V = uv_from_word(w)
        if len(U) % 2 or len(V) % 2:
            continue
        sU, sV = sum_f(U), sum_f(V)
        if sU != sV:
            continue
        c = csum(U) ^ csum(V)
        if c == (CUBE[sU] ^ 1):
            Ncod.append(w)
        elif c == CUBE[sU]:
            P.append(w)
    return sorted(Ncod), sorted(P)


def peso(x: int) -> int:
    return bin(x).count("1")


def main() -> int:
    print("=" * 78)
    print("EXP60 -- A(16,5) como clique no quociente F2^16 / RM(1,4)")
    print("=" * 78, flush=True)
    T0 = time.time()

    Ncod, P = carrega_N()
    Nset = set(Ncod)
    print(f"|N| = {len(Ncod)}  dmin(N) = {dmin_de(Ncod)}", flush=True)

    # ---------- K = Ker_tr(N) ----------
    Ns = sorted(Nset)
    K = [z for z in range(1 << N) if {w ^ z for w in Ns} == Nset]
    print(f"|Ker_tr(N)| = {len(K)}  dim = {len(K).bit_length()-1}", flush=True)
    pesoK = sorted(peso(z) for z in K)
    print(f"pesos em K: {pesoK}", flush=True)
    dminK = min(p for p in pesoK if p > 0)
    print(f"dmin(K) = {dminK}", flush=True)

    # ---------- representante canonico de cada coset ----------
    Karr = np.array(K, dtype=np.uint32)
    ALL = np.arange(1 << N, dtype=np.uint32)
    # lider de coset: menor elemento (como inteiro) de w + K
    lider = np.full(1 << N, -1, dtype=np.int64)
    coset_id = np.full(1 << N, -1, dtype=np.int64)
    reps = []
    for w in range(1 << N):
        if lider[w] != -1:
            continue
        members = w ^ Karr
        rep = int(members.min())
        cid = len(reps)
        reps.append(rep)
        lider[members] = rep
        coset_id[members] = cid
    ncos = len(reps)
    print(f"cosets: {ncos}  (esperado 2^11 = 2048)", flush=True)

    # peso do lider de cada coset
    lw = np.array([peso(r) for r in reps], dtype=np.int64)
    from collections import Counter
    dist_lw = dict(sorted(Counter(lw.tolist()).items()))
    print(f"distribuicao do peso do lider: {dist_lw}", flush=True)
    print(f"raio de cobertura de K = {lw.max()}", flush=True)

    # ---------- matriz de adjacencia: d(A,B) >= 5 ----------
    # d(A,B) = peso do lider do coset de (rep_A ^ rep_B)
    rep_arr = np.array(reps, dtype=np.uint32)
    print("\nconstruindo matriz de adjacencia 2048x2048...", flush=True)
    adj = np.zeros((ncos, ncos), dtype=bool)
    for i in range(ncos):
        dif = rep_arr ^ rep_arr[i]
        lid = lider[dif]
        adj[i] = np.array([peso(int(x)) >= 5 for x in lid])
        adj[i, i] = False
    print(f"  graus: max={adj.sum(1).max()} "
          f"mediana={int(np.median(adj.sum(1)))}", flush=True)

    # ---------- validacao: N e' uniao de 8 cosets ----------
    cosN = sorted(set(int(coset_id[w]) for w in Ncod))
    print(f"\nN ocupa {len(cosN)} cosets  (esperado 8)", flush=True)
    sub = adj[np.ix_(cosN, cosN)]
    okN = (len(cosN) == 8 and sub.sum() == 8 * 7)
    print(f"  os 8 cosets de N sao mutuamente adjacentes (d>=5): {okN}",
          flush=True)
    # dmin real entre os cosets de N
    dminN_coset = 99
    for a in range(len(cosN)):
        for b in range(a + 1, len(cosN)):
            d = peso(int(lider[rep_arr[cosN[a]] ^ rep_arr[cosN[b]]]))
            dminN_coset = min(dminN_coset, d)
    print(f"  d(A,B) minimo entre os 8 cosets de N = {dminN_coset} "
          f"(dmin(N)={dmin_de(Ncod)})", flush=True)

    # ---------- BUG FIX: um clique PODE conter o coset 0 ----------
    # O grafo ja codifica d(A,B) >= 5 para todo par, inclusive (0, A) quando
    # d(0,A) = peso do lider >= 5. Excluir o coset 0 perde cliques que o usam.
    # Medido: candidato = lw >= 5 dava 1486, e um clique de 15 cosets => 480
    # palavras > teto publicado 340 -- sinal de que faltava o coset 0.
    cand = np.arange(ncos)
    print(f"\ncandidatos (TODOS os 2048 cosets): {len(cand)}", flush=True)
    print(f"  verifica: 0 e adjacente a {int(adj[0].sum())} cosets",
          flush=True)

    # Bron-Kerbosch com pivo no subgrafo induzido
    subadj = adj[np.ix_(cand, cand)]
    idxmap = {int(c): i for i, c in enumerate(cand)}
    n = len(cand)
    melhor = [1]
    melhor_set = [0]  # o proprio coset 0

    viz = [set(np.nonzero(subadj[i])[0].tolist()) for i in range(n)]
    # vertice 0 do quociente: qual e' o indice de cand do coset identidade?
    zero_coset = int(coset_id[0])
    zi = idxmap.get(zero_coset, None)
    print(f"coset identidade: {zero_coset}, presente em cand: {zi is not None}",
          flush=True)

    nos = [0]
    LIMITE = 3_000_000

    def bk(R, P, X):
        if nos[0] > LIMITE:
            return
        nos[0] += 1
        if not P and not X:
            if len(R) > melhor[0]:
                melhor[0] = len(R)
                melhor_set[0] = list(R)
                print(f"  clique {len(R)}: {sorted(cand[i] for i in R)}",
                      flush=True)
            return
        # pivo: maior grau em P
        u = max(P, key=lambda v: len(viz[v] & P)) if P else None
        alvo = P - (viz[u] if u is not None else set())
        for v in list(alvo):
            bk(R + [v], P & viz[v], X & viz[v])
            P = P - {v}
            X = X | {v}

    # forcamos o coset identidade no clique (qualquer clique pode ser transladado)
    piv = set(range(n))
    if zi is not None:
        bk([zi], viz[zi], set())
    else:
        bk([], piv, set())

    tam = melhor[0] + (1 if zi is not None else 0) if zi is not None else melhor[0]
    # cuidado: melhor_set ja contem zi quando forcamos
    tam = len(melhor_set[0]) if zi is not None else melhor[0]
    print(f"\nnos visitados: {nos[0]}  ({time.time()-T0:.0f}s)", flush=True)

    # ---------- construir e VERIFICAR o codigo ----------
    ok_final = False
    n_words = 0
    dm = -1
    if zi is not None and melhor_set[0]:
        escolhidos = [cand[i] for i in melhor_set[0]]
        C = set()
        for c in escolhidos:
            C |= {int(rep_arr[c]) ^ int(k) for k in K}
        n_words = len(C)
        dm = dmin_de(sorted(C))
        print(f"\nCODIGO: {len(escolhidos)} cosets x {len(K)} = {n_words} palavras",
              flush=True)
        print(f"  dmin por forca bruta = {dm}", flush=True)
        ok_final = (dm >= 5 and n_words >= 261)
        if ok_final:
            out = Path(__file__).resolve().parent / "results" / f"C_{n_words}.json"
            out.write_text(json.dumps(sorted(C)))
            print(f"*** A(16,5) >= {n_words} *** salvo em {out}", flush=True)

    v = verdict({
        "K = Ker_tr(N) tem dmin 8": dminK == 8,
        "quociente tem 2048 cosets": ncos == 2048,
        "N reproduzido como 8 cosets mutualmente d>=5": okN,
        "clique maximo encontrado >= 9": len(melhor_set[0]) >= 9,
        "codigo final verificado dmin>=5": dm >= 5,
        "A(16,5) >= 288 (9 cosets)": n_words >= 288 and dm >= 5,
        "A(16,5) >= 261 (supera 260)": n_words >= 261 and dm >= 5,
    }, {"clique": len(melhor_set[0]), "|C|": n_words, "dmin": dm,
        "dminK": dminK, "raio_cobertura": int(lw.max()),
        "cosets_com_lider_>=5": len(cand),
        "dist_lider": dist_lw, "segundos": round(time.time() - T0, 1)})
    print()
    print(v.render(), flush=True)

    out = Path(__file__).resolve().parent / "results" / "clique_quociente.json"
    out.write_text(json.dumps({"clique": len(melhor_set[0]), "|C|": n_words,
                               "dmin": dm, "dminK": dminK,
                               "dist_lider": {str(k): v_ for k, v_ in dist_lw.items()},
                               "cosets_>=5": len(cand), "ok": bool(v.ok)},
                              indent=1))
    print(f"resultados: {out}", flush=True)
    return 0 if ok_final else 2


if __name__ == "__main__":
    raise SystemExit(main())
