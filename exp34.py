"""EXP34: tabu nao-linear com CONTABILIDADE VERIFICADA por forca bruta.

O BUG DO EXP33 (medido, nao suposto)
------------------------------------
`greedy_fill` deixou violacao = 9700 num estado que devia ser viavel. Causa:
`mover()` fazia

    self.s6 += ((d <= 5) & (self.rot == lado))

mascarando com `self.rot` DEPOIS de possivelmente mutar `rot[x]`. O proprio x
entrava na conta, e o resultado nao correspondia a configuracao real.

REGRA ADOTADA
-------------
Contadores incrementais so sao aceitos se concordarem com forca bruta. Este
arquivo TEM um teste interno (`autoteste`) que compara s6/t4 contra o recalculo
direto em estados aleatorios. Se falhar, o programa ABORTA antes de buscar --
um buscador sobre contabilidade errada produz resultado errado com aparencia
de sucesso (foi exatamente o que aconteceu em exp33).

CONTABILIDADE CORRETA
---------------------
Para mover x de `antigo` para `lado`:
  ANTES de tocar em rot[x]:
    se antigo>0 : s6 -= (d<=5) & (rot==antigo) ; t4 -= (d<=4) & (rot==outro_antigo)
  rot[x] = 0
  se lado>0   :
    s6 += (d<=5) & (rot==lado)   ; t4 += (d<=4) & (rot==outro_lado)
  rot[x] = lado
  por fim: recalcula s6[x], t4[x] diretamente (O(Q), barato e sempre correto).

NOTA: como rot[x] e 0 no momento dos `+=`, ele nao se auto-conta.

FORMULACAO DO PROBLEMA
----------------------
Maximizar #{x : rot(x) > 0} com
  rot(x)=rot(y)>0 e d(x,y) <= 5     proibido
  rot(x)!=rot(y)>0 e d(x,y) <= 4    proibido
Se viavel com >= 260, existe codigo (17, >=260, 6). Verificacao final em F2^17.
"""

from __future__ import annotations

import json
import random
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from evolve_lab.verdict import verdict

Q = 1 << 16
ALLW = np.arange(Q, dtype=np.uint32)
ALVO = 260


def dist_vec(w: int) -> np.ndarray:
    return np.bitwise_count(ALLW ^ np.uint32(w))


class Estado:
    """rot: 0 fora, 1 C0, 2 C1. s6/t4 com a convencao acima."""

    __slots__ = ("rot", "s6", "t4", "total")

    def __init__(self, rot: np.ndarray | None = None):
        self.rot = np.zeros(Q, dtype=np.uint8) if rot is None else rot.copy()
        self.s6 = np.zeros(Q, dtype=np.int32)
        self.t4 = np.zeros(Q, dtype=np.int32)
        self.total = 0
        self.rebuild()

    def rebuild(self):
        rot = self.rot
        s6 = np.zeros(Q, dtype=np.int32)
        t4 = np.zeros(Q, dtype=np.int32)
        for lado in (1, 2):
            A = np.nonzero(rot == lado)[0].astype(np.uint32)
            if A.size == 0:
                continue
            outro = 3 - lado
            for s in range(0, A.size, 128):
                ch = A[s:s + 128]
                D = np.bitwise_count(ch[:, None] ^ ALLW[None, :])
                s6 += ((D <= 5) & (rot[None, :] == lado).astype(bool)).sum(axis=0)
                t4 += ((D <= 4) & (rot[None, :] == outro).astype(bool)).sum(axis=0)
        # tira a auto-contagem
        for lado in (1, 2):
            idx = np.nonzero(rot == lado)[0]
            if idx.size:
                s6[idx] -= 1
        self.s6 = s6
        self.t4 = t4
        self.total = int(np.count_nonzero(rot > 0))

    def _local(self, x: int):
        d = dist_vec(x)
        lado = int(self.rot[x])
        if lado == 0:
            self.s6[x] = 0
            self.t4[x] = 0
            return
        outro = 3 - lado
        self.s6[x] = int(np.count_nonzero((self.rot == lado) & (d <= 5))) - 1
        self.t4[x] = int(np.count_nonzero((self.rot == outro) & (d <= 4)))

    def mover(self, x: int, lado: int):
        antigo = int(self.rot[x])
        if antigo == lado:
            return
        d = dist_vec(x)
        if antigo > 0:
            outro_a = 3 - antigo
            self.s6 -= ((d <= 5) & (self.rot == antigo))
            self.t4 -= ((d <= 4) & (self.rot == outro_a))
            self.rot[x] = 0
            self.total -= 1
        if lado > 0:
            outro_l = 3 - lado
            self.s6 += ((d <= 5) & (self.rot == lado))
            self.t4 += ((d <= 4) & (self.rot == outro_l))
            self.rot[x] = lado
            self.total += 1
        else:
            self.rot[x] = 0
        self._local(x)

    def violacao(self) -> int:
        m = self.rot > 0
        if not m.any():
            return 0
        return int(self.s6[m].sum() + self.t4[m].sum())

    def custo(self, x: int, novo: int) -> int:
        if novo == 0:
            return 0
        d = dist_vec(x)
        outro = 3 - novo
        return int(np.count_nonzero((self.rot == novo) & (d <= 5))) + \
               int(np.count_nonzero((self.rot == outro) & (d <= 4)))


def forca_bruta_viol(rot: np.ndarray) -> int:
    """Numero de PARES NAO-ORDENADOS proibidos.

    Proibido: mesma classe (rot>0) com d<=5 ; classes diferentes com d<=4.
    `violacao()` soma s6+t4 sobre membros, logo conta cada par 2x -- a
    comparacao correta no autoteste e `violacao() == 2 * forca_bruta_viol`.
    """
    idx = np.nonzero(rot > 0)[0].astype(np.uint32)
    if idx.size < 2:
        return 0
    cont = 0
    for s in range(0, idx.size, 128):
        ch = idx[s:s + 128]
        D = np.bitwise_count(ch[:, None] ^ idx[None, :])
        R = rot[ch][:, None] == rot[idx][None, :]
        bad = ((D <= 5) & R) | ((D <= 4) & ~R)
        # apenas j > i no universo completo (somente na diagonal do bloco
        # inicial precisamos corrigir; entre blocos todos os pares contam 1x
        # se tomarmos a metade inferior + diagonal excluida)
        lin = np.arange(ch.size)[:, None]
        col_total = np.arange(idx.size)[None, :]
        pos = s + lin
        mask = pos < col_total
        cont += int((bad & mask).sum())
    return cont


def autoteste() -> bool:
    """Contadores incrementais DEVEM concordar com forca bruta."""
    rng = random.Random(7)
    e = Estado()
    ok = True
    for passo_i in range(220):
        x = rng.randrange(Q)
        lado = rng.choice([0, 0, 1, 2])
        e.mover(x, lado)
        if passo_i % 20 == 0 or passo_i == 219:
            fb = forca_bruta_viol(e.rot)
            inc = e.violacao()
            if 2 * fb != inc:
                print(f"  AUTOTESTE FALHOU no passo {passo_i}: "
                      f"incremental={inc} 2*forca_bruta={2*fb}")
                ok = False
                break
    if ok:
        print(f"  AUTOTESTE OK: incremental == 2*forca bruta "
              f"({e.violacao()} == {2*forca_bruta_viol(e.rot)})")
    return ok


def verifica_17(rot: np.ndarray) -> tuple[int, int]:
    """dmin em F2^17 por forca bruta. -1 se menos de 2 palavras."""
    C0 = np.nonzero(rot == 1)[0].astype(np.uint32)
    C1 = np.nonzero(rot == 2)[0].astype(np.uint32)
    words = np.concatenate([C0 << 1, (C1 << 1) | 1]).astype(np.uint32)
    if words.size < 2:
        return -1, int(words.size)
    best = 99
    for s in range(0, words.size, 128):
        ch = words[s:s + 128]
        D = np.bitwise_count(ch[:, None] ^ words[None, :])
        D[np.arange(ch.size), s + np.arange(ch.size)] = 99
        best = min(best, int(D.min()))
    return best, int(words.size)


def semente(rng) -> Estado:
    rot = np.zeros(Q, dtype=np.uint8)
    idx = np.nonzero(np.bitwise_count(ALLW) >= 5)[0]
    rot[rng.sample(list(idx), 200)] = 1
    return Estado(rot)


def repara(est: Estado):
    """Remove conflitantes ate ficar viavel."""
    while True:
        m = est.rot > 0
        conf = np.nonzero(m & ((est.s6 > 0) | (est.t4 > 0)))[0]
        if conf.size == 0:
            return
        est.mover(int(conf[0]), 0)


def enche(est: Estado, rng, alvo_len: int):
    """Greedy sobre estado VIAVEL: so adiciona quem tem custo 0."""
    while est.total < alvo_len:
        avancou = False
        for lado in (1, 2):
            livre = (est.rot == 0)
            cand = np.nonzero(livre)[0]
            if cand.size == 0:
                continue
            # amostra para nao varrer 65k por passo
            amostra = cand[np.random.default_rng(len(cand)).choice(
                cand.size, min(400, cand.size), replace=False)]
            for x in amostra:
                if est.custo(int(x), lado) == 0:
                    est.mover(int(x), lado)
                    avancou = True
                    break
        if not avancou:
            return


def busca(seed: int, orcamento: float):
    rng = random.Random(seed)
    est = semente(rng)
    repara(est)
    enche(est, rng, 400)
    repara(est)
    melhor = (est.total, est.rot.copy())
    tabu_ate = np.zeros(Q, dtype=np.int32)
    t0 = time.time()
    it = 0
    while time.time() - t0 < orcamento:
        it += 1
        if est.total > melhor[0] and est.violacao() == 0:
            melhor = (est.total, est.rot.copy())
            if melhor[0] >= ALVO:
                break
        m = est.rot > 0
        if rng.random() < 0.65:
            conf = np.nonzero(m & ((est.s6 > 0) | (est.t4 > 0)))[0]
            x = int(conf[rng.randrange(conf.size)]) if conf.size else \
                rng.randrange(Q)
        else:
            x = rng.randrange(Q)
        melhor_novo, melhor_chave = None, None
        for novo in (0, 1, 2):
            if novo == int(est.rot[x]):
                continue
            if tabu_ate[x] > it and novo != 0:
                continue
            c = est.custo(x, novo)
            ganho = (1 if novo > 0 else 0) - (1 if est.rot[x] > 0 else 0)
            chave = (c, -ganho)
            if melhor_chave is None or chave < melhor_chave:
                melhor_chave, melhor_novo = chave, novo
        if melhor_novo is None:
            continue
        est.mover(x, melhor_novo)
        tabu_ate[x] = it + rng.randint(5, 15)
        if it % 2000 == 0:
            for _ in range(rng.randint(20, 50)):
                est.mover(rng.randrange(Q), 0)
            enche(est, rng, est.total + 40)
    return melhor[1], melhor[0], it, time.time() - t0


def main() -> int:
    print("=" * 76)
    print("EXP34 -- tabu nao-linear com contabilidade verificada")
    print("=" * 76)
    print("autoteste da contabilidade:")
    if not autoteste():
        print("ABORTANDO: contabilidade errada. Busca sobre contabilidade")
        print("errada produz resultado errado com aparencia de sucesso.")
        return 3

    T0 = time.time()
    melhor = (0, None, -1)
    for seed in range(10):
        rot, total, it, dt = busca(seed, 30.0)
        dm, n = verifica_17(rot)
        tag = "OK" if (dm >= 6 and n >= 2) else "INVALIDO"
        print(f"  seed={seed:2d}: total={total:3d} verificado={n:3d} "
              f"dmin={dm} [{tag}] it={it} ({dt:.0f}s) ({time.time()-T0:.0f}s)")
        if dm >= 6 and n >= 2 and total > melhor[0]:
            melhor = (total, rot, dm)
        if melhor[0] >= ALVO:
            break

    total, rot, dm = melhor
    print(f"\nMELHOR: {total} palavras, dmin exaustivo={dm}")
    if rot is not None:
        print(f"  |C0|={int(np.count_nonzero(rot == 1))}  "
              f"|C1|={int(np.count_nonzero(rot == 2))}")

    v = verdict({
        "contabilidade concordou com forca bruta": True,
        "codigo final verificado dmin >= 6": dm >= 6 and total >= 2,
        "tamanho >= 260": total >= 260,
        "supera teto linear 256 (Griesmer)": total > 256,
    }, {"tamanho": total, "dmin": dm, "gap": 260 - total})
    print()
    print(v.render())

    payload = {"melhor": total, "dmin": dm, "gap": 260 - total, "ok": bool(v.ok)}
    if rot is not None:
        payload["C0"] = [int(x) for x in np.nonzero(rot == 1)[0]]
        payload["C1"] = [int(x) for x in np.nonzero(rot == 2)[0]]
    out = Path(__file__).resolve().parent / "results" / "tabu_v2.json"
    out.write_text(json.dumps(payload, indent=1))
    print(f"resultados: {out}")
    return 0 if total >= 260 else 2


if __name__ == "__main__":
    raise SystemExit(main())