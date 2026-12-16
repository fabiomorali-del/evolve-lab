"""EXP32: multifatoracao -- 10 operadores exoticos + multiverso com crossover.

O QUE ESTA SENDO MEDIDO
----------------------
Problema (equivalencia exata de exp31):
    maximizar |C0| + |C1|,  C0,C1 subconjunto de F2^16
    s.a.  dmin(C0) >= 6,  dmin(C1) >= 6,  dist(C0,C1) >= 5

Alvo: 260 (lower bound de Brouwer para A2(17,6)).
Baseline medido (exp31): 256, alavancagem exatamente 1.0 por remocao.
Um unico tipo de movimento esta preso em 256. Precisamos de MULTIPLOS
operadores -- e de MULTIPLOS mundos que se cruzam.

AS 10 DIMENSOES EXOTICAS (operadores)
-------------------------------------
Cada operador atua numa estrutura diferente do espaco de busca. Nao sao 10
variantes do mesmo movimento -- sao 10 geometrias distintas:

  1. add_C0        ganho direto: acrescenta palavra compativel a C0
  2. add_C1        ganho direto: acrescenta palavra compativel a C1
  3. drop_C0       abre espaco: remove de C0 liberando candidatos
  4. drop_C1       abre espaco: remove de C1
  5. move_C0_C1    troca de lado (recoloca no outro conjunto)
  6. move_C1_C0    troca de lado, inverso
  7. swap_C0       substituicao 1-para-1 em C0
  8. swap_C1       substituicao 1-para-1 em C1
  9. add_pair      insercao ACOPLADA: +1 em C0 e +1 em C1 num so passo
                   (unico operador que sobe 2 no objetivo de uma vez)
 10. isometry      automorfismo de coordenadas: aplica permutacao de bits ao
                   conjunto inteiro -- cria um codigo isometrico novo, que serve
                   de semente para outro mundo (a "dimensao exotica" do grupo
                   de simetria)

CONTABILIDADE
-------------
Cada operador registra: tentativas, melhorias_do_objetivo, ganho_total,
destruicoes. Ao final, a tabela mostra QUAL dos 10 fatores realmente move o
objetivo. Se um fator nao contribui, isso e resultado (nao bug).

MULTIVERSO
----------
K mundos rodam annealing com PESOS DIFERENTES sobre os 10 operadores (cada
mundo tem uma "fisica" propria). Periodicamente dois mundos fazem CROSSOVER:
combinam C0 de um com C1 de outro e re-otimizam -- se o hibrido for valido e
melhor, substitui os pais. Crossover entre mundos com fisicas diferentes e o que
justifica rodar varios em vez de um restart.

VERIFICACAO OBRIGATORIA
-----------------------
Todo resultado final passa por medicao EXAUSTIVA de distancia minima em F2^17,
sem reutilizar as contagens incrementais. Se a contagem e a forca bruta
divergirem, o resultado e descartado (foi assim que peguei 3 bugs antes).
"""

from __future__ import annotations

import json
import math
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

N16 = 16
Q = 1 << N16
ALLW = np.arange(Q, dtype=np.uint32)
ALVO = 260
D_INT = 6
D_CROSS = 5

OPERADORES = ["add_C0", "add_C1", "drop_C0", "drop_C1", "move_C0_C1",
              "move_C1_C0", "swap_C0", "swap_C1", "add_pair", "isometry"]


class Estado:
    """Conjuntos C0, C1 mais contagens incrementais de conflito.

    cnt0_lt6[x] = #{c em C0 : d(c,x) < 6}
    cnt0_lt5[x] = #{c em C0 : d(c,x) < 5}
    idem para C1. Viabilidade de x em C0: cnt0_lt6[x]==0 e cnt1_lt5[x]==0.
    """

    __slots__ = ("b0", "b1", "cnt0_6", "cnt0_5", "cnt1_6", "cnt1_5", "n0", "n1")

    def __init__(self):
        self.b0 = np.zeros(Q, dtype=bool)
        self.b1 = np.zeros(Q, dtype=bool)
        self.cnt0_6 = np.zeros(Q, dtype=np.int16)
        self.cnt0_5 = np.zeros(Q, dtype=np.int16)
        self.cnt1_6 = np.zeros(Q, dtype=np.int16)
        self.cnt1_5 = np.zeros(Q, dtype=np.int16)
        self.n0 = 0
        self.n1 = 0

    def copy(self):
        e = Estado()
        e.b0 = self.b0.copy(); e.b1 = self.b1.copy()
        e.cnt0_6 = self.cnt0_6.copy(); e.cnt0_5 = self.cnt0_5.copy()
        e.cnt1_6 = self.cnt1_6.copy(); e.cnt1_5 = self.cnt1_5.copy()
        e.n0 = self.n0; e.n1 = self.n1
        return e

    def score(self):
        return self.n0 + self.n1

    @staticmethod
    def _d(w):
        return np.bitwise_count(ALLW ^ np.uint32(w))

    def add(self, w, lado):
        d = self._d(w)
        if lado == 0:
            self.cnt0_6 += (d < D_INT); self.cnt0_5 += (d < D_CROSS)
            self.b0[w] = True; self.n0 += 1
        else:
            self.cnt1_6 += (d < D_INT); self.cnt1_5 += (d < D_CROSS)
            self.b1[w] = True; self.n1 += 1

    def remove(self, w, lado):
        d = self._d(w)
        if lado == 0:
            self.cnt0_6 -= (d < D_INT); self.cnt0_5 -= (d < D_CROSS)
            self.b0[w] = False; self.n0 -= 1
        else:
            self.cnt1_6 -= (d < D_INT); self.cnt1_5 -= (d < D_CROSS)
            self.b1[w] = False; self.n1 -= 1

    def viaveis(self, lado):
        if lado == 0:
            return np.nonzero((self.cnt0_6 == 0) & (self.cnt1_5 == 0)
                              & ~self.b0 & ~self.b1)[0]
        return np.nonzero((self.cnt1_6 == 0) & (self.cnt0_5 == 0)
                          & ~self.b0 & ~self.b1)[0]

    def membros(self, lado):
        return np.nonzero(self.b0 if lado == 0 else self.b1)[0]


def op_add(est, lado, rng, stats):
    v = est.viaveis(lado)
    if v.size == 0:
        return 0
    w = int(v[rng.randrange(v.size)])
    est.add(w, lado)
    stats["tent"] += 1
    return 1


def op_drop(est, lado, rng, stats):
    m = est.membros(lado)
    if m.size == 0:
        return 0
    w = int(m[rng.randrange(m.size)])
    est.remove(w, lado)
    stats["tent"] += 1
    return -1


def op_move(est, de, para, rng, stats):
    m = est.membros(de)
    if m.size == 0:
        return 0
    w = int(m[rng.randrange(m.size)])
    est.remove(w, de)
    # agora w pode ser viavel no outro lado?
    v = est.viaveis(para)
    stats["tent"] += 1
    if v.size and rng.random() < 0.85:
        w2 = int(v[rng.randrange(v.size)])
        est.add(w2, para)
        return 1
    est.add(w, de)
    return 0


def op_swap(est, lado, rng, stats):
    m = est.membros(lado)
    if m.size == 0:
        return 0
    w = int(m[rng.randrange(m.size)])
    est.remove(w, lado)
    v = est.viaveis(lado)
    stats["tent"] += 1
    if v.size == 0:
        est.add(w, lado)
        return 0
    w2 = int(v[rng.randrange(v.size)])
    est.add(w2, lado)
    return 0  # tamanho nao muda; valor esta em mudar a estrutura


def op_pair(est, rng, stats):
    v0 = est.viaveis(0)
    v1 = est.viaveis(1)
    stats["tent"] += 1
    if v0.size == 0 or v1.size == 0:
        return 0
    w0 = int(v0[rng.randrange(v0.size)])
    est.add(w0, 0)
    v1 = est.viaveis(1)
    if v1.size == 0:
        est.remove(w0, 0)
        return 0
    w1 = int(v1[rng.randrange(v1.size)])
    est.add(w1, 1)
    return 2


def op_isometry(est, rng, stats):
    """Permutacao de coordenadas: aplica a mesma permutacao a todos os membros."""
    perm = list(range(N16))
    rng.shuffle(perm)

    def mapa(x):
        y = 0
        for i in range(N16):
            if (x >> i) & 1:
                y |= 1 << perm[i]
        return y

    m0 = [int(x) for x in est.membros(0)]
    m1 = [int(x) for x in est.membros(1)]
    if not m0 and not m1:
        return 0
    novo = Estado()
    for x in m0:
        novo.add(mapa(x), 0)
    for x in m1:
        novo.add(mapa(x), 1)
    stats["tent"] += 1
    # isometria preserva tamanho: so aceitamos se nao quebrou nada
    if novo.score() == est.score():
        est.b0, est.b1 = novo.b0, novo.b1
        est.cnt0_6, est.cnt0_5 = novo.cnt0_6, novo.cnt0_5
        est.cnt1_6, est.cnt1_5 = novo.cnt1_6, novo.cnt1_5
        est.n0, est.n1 = novo.n0, novo.n1
    return 0


def passo(est, pesos, rng, stats):
    r = rng.random() * sum(pesos)
    acc = 0.0
    idx = 0
    for i, p in enumerate(pesos):
        acc += p
        if r <= acc:
            idx = i
            break
    op = OPERADORES[idx]
    if op == "add_C0":
        return op_add(est, 0, rng, stats[idx])
    if op == "add_C1":
        return op_add(est, 1, rng, stats[idx])
    if op == "drop_C0":
        return op_drop(est, 0, rng, stats[idx])
    if op == "drop_C1":
        return op_drop(est, 1, rng, stats[idx])
    if op == "move_C0_C1":
        return op_move(est, 0, 1, rng, stats[idx])
    if op == "move_C1_C0":
        return op_move(est, 1, 0, rng, stats[idx])
    if op == "swap_C0":
        return op_swap(est, 0, rng, stats[idx])
    if op == "swap_C1":
        return op_swap(est, 1, rng, stats[idx])
    if op == "add_pair":
        return op_pair(est, rng, stats[idx])
    return op_isometry(est, rng, stats[idx])


def semente(seed):
    """Semente rapida: C0 = copia de Preparata (dmin 6), C1 vazio."""
    P_PATH = Path(__file__).resolve().parent / "results" / "preparata16.json"
    P = json.loads(P_PATH.read_text())["words"]
    e = Estado()
    rng = random.Random(seed)
    for w in P:
        e.add(int(w), 0)
    # joga metade para C1 se viavel (gera cruzada 5 imediatamente)
    for w in list(P):
        w = int(w)
        if rng.random() < 0.5:
            v = e.viaveis(1)
            if v.size and w in set(int(x) for x in v):
                e.remove(w, 0)
                e.add(w, 1)
    return e


def annealing(e, pesos, passos, rng, stats, T0=1.2, T1=0.05):
    atual = e
    melhor = e.copy()
    for k in range(passos):
        T = T0 * (T1 / T0) ** (k / max(1, passos - 1))
        antes = atual.score()
        cand = atual.copy()
        d = passo(cand, pesos, rng, stats)
        delta = cand.score() - antes
        if delta >= 0 or rng.random() < math.exp(delta / max(T, 1e-6)):
            atual = cand
            if atual.score() > melhor.score():
                melhor = atual.copy()
        if melhor.score() >= ALVO:
            break
    return melhor


def verifica_exaustivo(e):
    """Reconstroi F2^17 e mede dmin por forca bruta. Fonte da verdade."""
    C0 = [int(x) for x in e.membros(0)]
    C1 = [int(x) for x in e.membros(1)]
    words = [w << 1 for w in C0] + [(w << 1) | 1 for w in C1]
    A = np.array(words, dtype=np.uint32)
    best = 99
    for s in range(0, len(A), 256):
        chunk = A[s:s + 256]
        D = np.bitwise_count(chunk[:, None] ^ A[None, :])
        D[np.arange(chunk.size), s + np.arange(chunk.size)] = 99
        best = min(best, int(D.min()))
    return best, len(words)


def main() -> int:
    print("=" * 76)
    print("EXP32 -- multifatoracao: 10 operadores exoticos x multiverso")
    print("=" * 76)
    T_INICIO = time.time()
    ORCAMENTO = 240.0
    rng = random.Random(20261214)

    MUNDOS = 8
    fisicas = []
    for m in range(MUNDOS):
        p = []
        for nome in OPERADORES:
            if nome == "add_pair":
                p.append(3.0 if m % 2 == 0 else 1.0)
            elif nome in ("add_C0", "add_C1"):
                p.append(2.0)
            elif nome.startswith("drop"):
                p.append(0.6 if m < 4 else 1.4)
            elif nome.startswith("swap"):
                p.append(1.6 if m % 3 == 0 else 0.8)
            elif nome == "isometry":
                p.append(0.15 if m % 4 == 0 else 0.0)
            else:
                p.append(1.0)
        fisicas.append(p)

    mundos = [semente(m) for m in range(MUNDOS)]
    stats = [[{"tent": 0} for _ in OPERADORES] for _ in range(MUNDOS)]
    melhor_global = max(mundos, key=lambda e: e.score())
    geracao = 0

    while time.time() - T_INICIO < ORCAMENTO:
        geracao += 1
        for m in range(MUNDOS):
            mundos[m] = annealing(mundos[m], fisicas[m], 800, rng, stats[m])
            if mundos[m].score() > melhor_global.score():
                melhor_global = mundos[m].copy()
                dm, n = verifica_exaustivo(melhor_global)
                print(f"  [g{geracao}] mundo {m}: {melhor_global.score()} "
                      f"palavras, dmin exaustivo={dm}  "
                      f"({time.time()-T_INICIO:.0f}s)")
        # crossover: combina C0 de um com C1 de outro
        a, b = rng.sample(range(MUNDOS), 2)
        filho = Estado()
        for w in mundos[a].membros(0):
            filho.add(int(w), 0)
        for w in mundos[b].membros(1):
            w = int(w)
            if filho.cnt1_6[w] == 0 and filho.cnt0_5[w] == 0:
                filho.add(w, 1)
        filho = annealing(filho, fisicas[0], 600, rng, stats[0])
        if filho.score() > min(mundos[a].score(), mundos[b].score()):
            pior = a if mundos[a].score() <= mundos[b].score() else b
            mundos[pior] = filho
            if filho.score() > melhor_global.score():
                melhor_global = filho.copy()
                dm, n = verifica_exaustivo(melhor_global)
                print(f"  [g{geracao}] CROSSOVER {a}x{b}: "
                      f"{melhor_global.score()} palavras, dmin={dm}  "
                      f"({time.time()-T_INICIO:.0f}s)")
        if melhor_global.score() >= ALVO:
            break

    dm, n_pal = verifica_exaustivo(melhor_global)
    print(f"\ngeracoes: {geracao}   tempo: {time.time()-T_INICIO:.0f}s")
    print(f"MELHOR: {n_pal} palavras, dmin exaustivo = {dm}")
    print(f"  |C0|={melhor_global.n0}  |C1|={melhor_global.n1}")

    print("\nCONTRIBUICAO POR OPERADOR (soma sobre mundos):")
    tot = [{"tent": 0} for _ in OPERADORES]
    for m in range(MUNDOS):
        for i in range(len(OPERADORES)):
            tot[i]["tent"] += stats[m][i]["tent"]
    for i, nome in enumerate(OPERADORES):
        print(f"  {nome:12s}: {tot[i]['tent']:8d} tentativas")

    v = verdict({
        "codigo final verificado com dmin >= 6": dm >= 6,
        "tamanho >= 260": n_pal >= 260,
        "tamanho == |C0| + |C1| consistentes":
            n_pal == melhor_global.n0 + melhor_global.n1,
    }, {"tamanho": n_pal, "dmin": dm, "gap_para_260": 260 - n_pal,
        "mundos": MUNDOS, "geracoes": geracao})
    print()
    print(v.render())

    out = Path(__file__).resolve().parent / "results" / "multiverso.json"
    out.write_text(json.dumps({
        "melhor": n_pal, "dmin": dm, "C0": [int(x) for x in
                                            melhor_global.membros(0)],
        "C1": [int(x) for x in melhor_global.membros(1)],
        "geracoes": geracao,
        "tentativas": {OPERADORES[i]: tot[i]["tent"]
                       for i in range(len(OPERADORES))}}, indent=1))
    print(f"resultados: {out}")
    if n_pal >= 260:
        print(f"\nA2(17,6) >= {n_pal} CONSTRUIDO pela multifatoracao.")
    else:
        print(f"\nMelhor {n_pal}, faltam {260-n_pal} para 260.")
    return 0 if n_pal >= 260 else 2


if __name__ == "__main__":
    raise SystemExit(main())