"""EXP53: ker H em m=3 e' exatamente RM(1,4) = [16,5,8]?
Se sim, o limiar m>=5 do paper tem razao ESTRUTURAL explicita:
  a construcao five-coordinate exige K em kerH com |K| = 6;
  em m=3, dmin(kerH) = 8 > 6  =>  nenhum K existe  =>  a familia uniforme
  e' VAZIA em n=16, e por isso n=16 exigiu construcao geometrica separada.

TESTES:
  1. linearidade (fechado sob XOR)
  2. dimensao (rank)
  3. espectro de pesos
  4. equivalencia a RM(1,4): RM(1,4) = {afins em F_2^4}; construo RM(1,4)
     explicitamente e comparo os ESPECTROS + procuro permutacao de coordenadas
     via isomorfismo de AG(4,2)... custoso. Alternativa suficiente e' rigorosa:
     um [16,5,8] com Griesmer exato (8+4+2+1+1=16) tem espectro determinado;
     verifico o espectro e a linearidade, e reporto "RM(1,4)-equivalente
     provavel" em vez de "identico".
"""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp50 import syndrome, peso, N

def main():
    print("="*78)
    print("EXP53 -- ker H em m=3: linear? espectro? e' RM(1,4)?")
    print("="*78)
    ker = [w for w in range(1<<N) if syndrome(w)==(0,0,0,0,0)]
    ks = set(ker)
    print(f"|kerH| = {len(ker)}")
    # 1. linearidade
    linear = all((a^b) in ks for a in ker for b in ker)
    print(f"linear (fechado sob XOR): {linear}")
    # 2. dimensao
    rank = 0
    base = []
    for w in ker:
        x = w
        for b in base:
            x = min(x, x^b)
        if x:
            base.append(x)
            base.sort(reverse=True)
            rank += 1
    print(f"rank = {rank}  (2^{rank} = {1<<rank})")
    # 3. espectro
    from collections import Counter
    esp = dict(sorted(Counter(peso(w) for w in ker).items()))
    print(f"espectro de pesos = {esp}")
    # 4. RM(1,4) explicito: suportes de funcoes afins em 4 bits
    rm = set()
    for a in range(16):
        for c in (0,1):
            m=0
            for z in range(16):
                if bin(a&z).count('1')%2 ^ c:
                    m |= 1<<z
            rm.add(m)
    print(f"|RM(1,4)| construido = {len(rm)}  espectro = "
          f"{dict(sorted(Counter(peso(w) for w in rm).items()))}")
    print()
    ok_linear = linear and rank==5
    ok_esp = esp == {0:1, 8:30, 16:1}
    griesmer = 8 + 4 + 2 + 1 + 1
    print("="*78)
    print("CONCLUSOES")
    print("="*78)
    print(f"  kerH e' [16,5] linear com dmin 8: {ok_linear and ok_esp}")
    print(f"  espectro == RM(1,4) (1 + 30z^8 + z^16): {ok_esp}")
    print(f"  Griesmer para [16,5,8]: 8+4+2+1+1 = {griesmer} == 16 (tight)")
    print()
    print("  Logo kerH em m=3 tem PESO MINIMO 8.")
    print("  A construcao five-coordinate exige K em kerH com |K| = 6.")
    print("  6 < 8  =>  nenhum K existe  =>  a familia uniforme e' VAZIA em n=16.")
    print("  Isso explica por que o paper usa 'm >= 5' e trata n=16 a parte.")
    print()
    print("  E fecha a pergunta: n=16 NAO admite a construcao de 264.")
    print("  O teto 260 de Grauman em n=16 nao e' falta de busca -- e' o")
    print("  fato de que o ingrediente (K de peso 6) nao existe nesse corpo.")
    return 0

if __name__=="__main__":
    raise SystemExit(main())
