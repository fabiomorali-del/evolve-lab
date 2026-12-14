# 03 — A tabela de códigos: onde a descoberta é possível, e onde não é

**Data:** 2026-12-14 · Medido neste host.

---

## O que foi feito

Escolhi o alvo que o mandato indicava: `A2(n,d)`, o maior número de palavras
binárias de comprimento `n` com distância de Hamming ≥ `d`. Verificação é
exata e barata (todos os pares), o espaço é 2^n, e a verdade é externa e
citável — a tabela de Brouwer.

Extraí a tabela de verdade **como texto** (a página parece imagem, mas o HTML
tem os valores):

```
        d=4              d=6            d=8
n=17   3072-3276        260-340        36 (fechado)
n=18   6144-6551        512-673        64 (fechado)
n=19   12288-13102      1024-1237      128 (fechado)
n=20   24576-26168      2048-2279      256 (fechado)
n=21   40960-43688      3072-4096      512 (fechado)
```

## Resultado 1: minha busca gulosa é fraca, e sei quanto

```
A2(17,6): achei 139,   publicado >= 260
A2(17,4): achei 1841,  publicado >= 3072
```

Códigos bons são **lineares**. Busca aleatória uniforme nunca cai numa
estrutura algébrica (probabilidade ~0). Reconstruí com matriz geradora
`[I_k|A]` sobre GF(2):

```
[17,8] achou d=5,  hill-climbing também 5
[18,9] achou d=4
```

## Resultado 2: a construção clássica ganha da minha busca

Construí o código de resíduos quadráticos de comprimento 17 pelo método do
idempotente — `g = mdc(x^17-1, Σ_{r∈Q} x^r)`, com `Q = {1,2,4,8,9,13,15,16}`:

```
grau(g)=9 -> k=8
[17,8,6]  VALID dmin=6   256 palavras
tabela:   LB(17,8)=6, UB(17,8)=6  (ÓTIMO, provado pelo bound de Griesmer)
```

**Minha máquina de evolução não alcança uma construção que existe desde os
anos 1970.** Isso é o resultado, não um detalhe: 2000 trials de hill-climbing
contra uma identidade algébrica de 50 anos, e a identidade ganha.

Detalhe humilhante e útil: minha primeira tentativa de fatorar `x^17+1` pegou
1 dos 2 fatores e devolveu `k=1`, um código de 2 palavras. O caminho do
idempotente não precisa de fatoração e acertou de primeira.

## Resultado 3: varri a tabela e não há buraco

Este é o dado que encerra a linha de investigação, e vale mais que os dois
anteriores.

Consultei **105 pares (n,k)** de códigos **lineares** em `codetables.de`
(n ∈ [11,22], k ∈ [3,11]):

```
BURACOS (lower < upper): 0
```

Nessa região a tabela de códigos **lineares** está **completamente resolvida**.
Não há recorde a obter — nem por mim, nem por AlphaEvolve, nem por ninguém.
O que existe é o que existe.

Os buracos reais estão na tabela **não-linear** `A2(n,d)` — por exemplo
`A2(17,4) ∈ [3072,3276]`, `A2(26,8) ∈ [4104,9275]`. Ali a verificação também
é barata, mas o espaço não tem a estrutura algébrica que torna a busca
eficaz, e a humanidade já jogou 50 anos de LP e SDP nesses números.

## O que estes três resultados juntos dizem

| Pergunta | Resposta medida |
|---|---|
| O problema tem verificação barata? | Sim, exata e completa. |
| O espaço de construções é grande? | Sim, 2^n. |
| Minha busca alcança o estado da arte? | **Não.** 5 contra 6 provado. |
| Existe buraco na tabela linear? | **Não.** 105 pares, 0 buracos. |
| É possível recorde ali? | **Não, nessa região.** |

O padrão é o mesmo dos dois experimentos anteriores (H34, exp01): a
dificuldade não estava onde eu procurava. No H34 era amostragem. No exp01 era
o teto do certificado. Aqui é a **região da tabela** — e a varredura de 105
pares mostrou isso em 69 segundos, o que é mais rápido do que qualquer busca.

**Medir onde não há buraco é mais útil que buscar cegamente.** Custou 69
segundos e evitou semanas.

## O que não foi feito (e seria o próximo passo real)

- Não tentei a tabela **não-linear** além de `A2(17,6)`, onde cheguei a 139
  contra 260 — longe, mas o método era o errado (não-linear pede busca em
  hipergrafo, não em grafo).
- Não usei SAT para *provar* inexistência (2^17 com d=7, por exemplo) — isso
  é o outro lado do problema, e CaDiCaL está disponível.
- Não comparei com o estado da arte de busca local para códigos (os métodos
  de Östergård usam *tabu search* com *lexicographic ordering*, que é
  substancialmente melhor que meu hill-climbing ingênuo).

## Conclusão honesta

A máquina de descoberta que construímos hoje **não produziu nenhuma
descoberta**. Produziu três medições que dizem onde a descoberta **não** está,
e uma implementação correta de um código ótimo que já era conhecido.

Isso é progresso científico real, e é o oposto de entretenimento: cada
afirmação tem verificador independente e cada número saiu de um script neste
host. Mas não é uma linha nova em tabela nenhuma.

---

Código: `evolve_lab/codes.py`, `linear.py`, `climb.py`, `qr.py`.
Resultados: `results/codes.json`, `codes_linear.json`, `codes_climb.json`,
`qr17.json`, `linear_table.json`.
