"""EXP33: busca TABU fora da familia linear -- alvo |D| = 260 em F2^16.

POR QUE FORA DA FAMILIA LINEAR
------------------------------
Descoberta exata desta sessao:

  (1) Se D e LINEAR de comprimento 16 com dmin >= 5, entao G5(D) e bipartido
      automaticamente: f(x) = peso(x) mod 2 separa, pois todo vetor de peso
      exatamente 5 tem paridade impar.
      => todo [16,k,>=5] linear da um codigo (17, 2^k, 6).

  (2) Griesmer para [16,9,5]: sum_{i=0..8} ceil(5/2^i) = 17 > 16 => NAO existe
      [16,9,5]. E [16,8,5] da exatamente 16 => existe => 256.

  Consequencia: o maximo da familia LINEAR e 256 por TEOREMA (Griesmer), nao por
  falta de busca. 260 exige D NAO-LINEAR.

FORMULACAO
----------
Rotular cada palavra de F2^16 com 0 (fora), 1 (C0) ou 2 (C1). Maximizar o numero
de rotuladas sujeito a:
   rot(x)=rot(y)>0 e d(x,y) <= 5   ->  PROIBIDO   (mesma classe: dmin >= 6)
   rot(x),rot(y)>0, diferentes, d(x,y) <= 4 -> PROIBIDO (cruzada >= 5)

Se viavel com total >= 260, entao C = {(x, rot(x)-1)} tem dmin >= 6 em F2^17.

CONTABILIDADE (ordem explicita remover-depois-adicionar)
-------------------------------------------------------
s6[x] = #{y : rot(y)=rot(x)>0, y != x, d(x,y) <= 5}
t4[x] = #{y : rot(y)=3-rot(x)>0, d(x,y) <= 4}

Ao trocar rot[x] de `antigo` para `lado`:
  passo 1 (remover): se antigo>0, subtrai-se (d(x,.)<=5) de s6 nos y da classe
     `antigo` -- isso reduz s6[x] em 1 (o proprio x), correto. Depois rot[x]=0.
  passo 2 (adicionar): se lado>0, soma-se (d(x,.)<=5) em s6 nos y da classe
     `lado` -- como rot[x]=0 nesse momento, s6[x] NAO e incrementado pelo
     proprio x (d=0), ficando igual ao numero de vizinhos de classe, correto.
  t4 analogo com <=4 e a classe oposta.

VERIFICACAO: reconstruir em F2^17 e medir dmin por forca bruta, sem reutilizar
as contagens. Divergencia => resultado DESCARTADO.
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
    __slots__ = ("rot", "s6", "t4", "total")

    def __init__(self, rot=None):
        if rot is None:
            self.rot = np.zeros(Q, dtype=np.uint8)
        else:
            self.rot = rot.copy()
        self.s6 = np.zeros(Q, dtype=np.int32)
        self.t4 = np.zeros(Q, dtype=np.int32)
        self.total = 0
        self._rebuild()

    def _rebuild(self):
        for lado in (1, 2):
            idx = np.nonzero(self.rot == lado)[0]
            if idx.size == 0:
                continue
            A = idx.astype(np.uint32)
            for s in range(0, A.size, 256):
                ch = A[s:s + 256]
                D = np.bitwise_count(ch[:, None] ^ ALLW[None, :])
                mask5 = (D <= 5)
                mask4 = (D <= 4)
                self.s6 += (mask5 * (self.rot[None, :] == lado)).sum(axis=0)
                outro = 3 - lado
                self.t4 += (mask4 * (self.rot[None, :] == outro)).sum(axis=0)
            self.s6[idx] -= 1  # nao contar o proprio elemento
        self.total = int(np.count_nonzero(self.rot > 0))

    def mover(self, x: int, lado: int):
        antigo = int(self.rot[x])
        if antigo == lado:
            return
        d = dist_vec(x)
        if antigo > 0:
            if antigo == 1:
                self.s6 -= (d <= 5)
                self.t4 -= ((d <= 4) & (self.rot == 2))
            else:
                self.s6 -= ((d <= 5) & (self.rot == 1))
                self.t4 -= (d <= 4)
            self.rot[x] = 0
            self.total -= 1
        if lado > 0:
            if lado == 1:
                self.s6 += ((d <= 5) & (self.rot == 1))
                self.t4 += ((d <= 4) & (self.rot == 2))
            else:
                self.s6 += ((d <= 5) & (self.rot == 2))
                self.t4 += ((d <= 4) & (self.rot == 1))
            self.rot[x] = lado
            self.total += 1

    def violacao(self) -> int:
        m = self.rot > 0
        if not m.any():
            return 0
        return int(self.s6[m].sum() + self.t4[m].sum())

    def viavel(self) -> bool:
        m = self.rot > 0
        if not m.any():
            return True
        return bool((self.s6[m] == 0).all() and (self.t4[m] == 0).all())

    def custo(self, x: int, novo: int) -> int:
        """Violacoes que x teria com rotulo `novo`. x nao conta a si mesmo."""
        if novo == 0:
            return 0
        d = dist_vec(x)
        outro = 3 - novo
        return int(np.count_nonzero((self.rot == novo) & (d <= 5))) + \
               int(np.count_nonzero((self.rot == outro) & (d <= 4)))


def verifica_17(rot: np.ndarray) -> tuple[int, int]:
    """Devolve (dmin, n). dmin = -1 se vazio -- NAO 99.

    BUG corrigido: usava 99 como sentinela de "vazio", mas o veredito testa
    `dm >= 6`, que e True para 99. Um codigo de ZERO palavras passava como
    "verificado com dmin >= 6". Sentinela tem de ser IMPOSSIVEL de satisfazer
    a condicao testada.
    """
    C0 = np.nonzero(rot == 1)[0].astype(np.uint32)
    C1 = np.nonzero(rot == 2)[0].astype(np.uint32)
    words = np.concatenate([C0 << 1, (C1 << 1) | 1]).astype(np.uint32)
    if words.size < 2:
        return -1, int(words.size)
    best = 99
    for s in range(0, words.size, 256):
        ch = words[s:s + 256]
        D = np.bitwise_count(ch[:, None] ^ words[None, :])
        D[np.arange(ch.size), s + np.arange(ch.size)] = 99
        best = min(best, int(D.min()))
    return best, int(words.size)


def semente(k0: int, rng) -> Estado:
    """Comeca com k0 palavras aleatorias de peso >= 5 em C0 (dmin solto)."""
    rot = np.zeros(Q, dtype=np.uint8)
    idx = np.nonzero(np.bitwise_count(ALLW) >= 5)[0]
    escolha = rng.sample(list(idx), min(k0, idx.size))
    rot[escolha] = 1
    return Estado(rot)


def greedy_fill(est: Estado, rng, alvo_len: int):
    """Preenche C0 e C1 com palavras sem conflito, alternando lados."""
    while est.total < alvo_len:
        avancou = False
        for lado in (1, 2):
            if est.total >= alvo_len:
                break
            outro = 3 - lado
            # viavel: s6==0 (mesma classe >=6) e t4==0 (cruzada >=5)
            livre = (est.s6 == 0) & (est.t4 == 0) & (est.rot == 0)
            cand = np.nonzero(livre)[0]
            if cand.size == 0:
                continue
            x = int(cand[rng.randrange(cand.size)])
            est.mover(x, lado)
            avancou = True
        if not avancou:
            break


def tabu(seed: int, orcamento: float):
    rng = random.Random(seed)
    est = semente(240, rng)
    greedy_fill(est, rng, 400)
    if not est.viavel():
        # repara: remove conflitantes
        m = est.rot > 0
        confl = np.nonzero(m & ((est.s6 > 0) | (est.t4 > 0)))[0]
        for x in confl:
            est.mover(int(x), 0)

    melhor_rot = est.rot.copy()
    melhor_total = est.total if est.viavel() else 0
    tabu_ate = np.zeros(Q, dtype=np.int32)
    t0 = time.time()
    it = 0
    while time.time() - t0 < orcamento:
        it += 1
        viol = est.violacao()
        if viol == 0 and est.total > melhor_total:
            melhor_total = est.total
            melhor_rot = est.rot.copy()
            if melhor_total >= ALVO:
                break

        m = est.rot > 0
        if viol > 0 and rng.random() < 0.65:
            conf = np.nonzero(m & ((est.s6 > 0) | (est.t4 > 0)))[0]
            x = int(conf[rng.randrange(conf.size)])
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
                melhor_chave = chave
                melhor_novo = novo
        if melhor_novo is None:
            continue
        est.mover(x, melhor_novo)
        tabu_ate[x] = it + rng.randint(5, 15)

        if it % 3000 == 0:
            # perturbacao: desrotula amostra e tenta realocar
            for _ in range(rng.randint(30, 80)):
                est.mover(rng.randrange(Q), 0)

    return melhor_rot, melhor_total, it, time.time() - t0


def main() -> int:
    print("=" * 76)
    print("EXP33 -- busca tabu nao-linear: |D| -> 260 em F2^16")
    print("=" * 76)
    T0 = time.time()
    melhor = (0, None, 99)
    for seed in range(10):
        rot, total, it, dt = tabu(seed, 40.0)
        dm, n = verifica_17(rot)
        ok = "OK" if dm >= 6 else "DMIN BAIXO"
        print(f"  seed={seed:2d}: total={total:3d} verificado={n:3d} "
              f"dmin={dm} [{ok}] it={it} ({dt:.0f}s) ({time.time()-T0:.0f}s)")
        if dm >= 6 and total > melhor[0]:
            melhor = (total, rot, dm)
        if melhor[0] >= ALVO:
            break

    total, rot, dm = melhor
    print(f"\nMELHOR GLOBAL: {total} palavras, dmin exaustivo={dm}")
    if rot is not None:
        print(f"  |C0|={int(np.count_nonzero(rot == 1))}  "
              f"|C1|={int(np.count_nonzero(rot == 2))}")

    v = verdict({
        "codigo final verificado dmin >= 6":
            dm >= 6 and total >= 2,
        "tamanho >= 260": total >= 260,
        "supera o teto linear de 256 (Griesmer)": total > 256,
    }, {"tamanho": total, "dmin": dm, "gap": 260 - total})
    print()
    print(v.render())

    payload = {"melhor": total, "dmin": dm, "gap": 260 - total, "ok": bool(v.ok)}
    if rot is not None:
        payload["C0"] = [int(x) for x in np.nonzero(rot == 1)[0]]
        payload["C1"] = [int(x) for x in np.nonzero(rot == 2)[0]]
    out = Path(__file__).resolve().parent / "results" / "tabu_naolinear.json"
    out.write_text(json.dumps(payload, indent=1))
    print(f"resultados: {out}")
    if total >= 260:
        print(f"\nA2(17,6) >= {total} CONSTRUIDO fora da familia linear.")
    else:
        print(f"\nMelhor {total}, faltam {260-total}. Fronteira medida.")
    return 0 if total >= 260 else 2


if __name__ == "__main__":
    raise SystemExit(main())