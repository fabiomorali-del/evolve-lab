# 15 — Five-coordinate switching em n=16: por que não dá 264

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## A construção que eu estava perdendo

O paper não é sobre switching de **uma** coordenada — o Lemma 2.2 é o caso
especial. O resultado uniforme (Teorema 5.2) é **five-coordinate switching**:

- `K` = palavra de peso 6 em `ker H`, **toda na primeira metade**.
- `T` = cinco pontos de `K` (as cinco coordenadas do switching).
- `A(v) = {i ∈ Z/5 : v_{t_i} = 1}`, e o mapa cíclico

```
f(∅)=0,  f({a})=a+1,  f({a,a+1})=a+2,  f({a,a+2})=a+3     (mod 5)
```

- `E = {v ∈ N : |A(v)| ≤ 2}`, `σ(v) = v ⊕ e_{t_{f(A(v))}}`
- `D̄ = {p ∈ P : p|_T = 0}`
- `C = (N \ E) ∪ σ(E) ∪ D̄`, e `|C| = M + |D̄| = M + M/32`

Para `n = 16`, `M = 256` ⇒ **`|C| = 264`**, se `K` existir.

## O ingrediente não existe em m=3

O modelo de campo (Seção 3) em `F_q`, `q = 2^m`, `n = 2q`, com
`H(U,V) = (p_U, p_V, s_U, s_V, c_U + c_V)` reproduz o NR exatamente:

```
|P| = 256   |N| = 256   dmin(N) = 6   d(P,N) = 4
pesos de N: {4:20, 6:48, 8:120, 10:48, 12:20}     == exp40 (NR geométrico)
```

Mas **`ker H` em m=3 é `RM(1,4)`**:

```
|ker H| = 32,  linear,  rank 5
espectro: {0:1, 8:30, 16:1}
Griesmer para [16,5,8]: 8+4+2+1+1 = 16  == 16  (tight)
peso mínimo = 8  >  6
```

Não existe palavra de peso 6 ⇒ **`K` não existe** ⇒ a família uniforme é
**vazia** em n=16.

### O limiar `m ≥ 5` do paper é estrutural, não técnico

Contagem exata de 6-subconjuntos de `F_{2^m}` com `Σx = 0` e `Σx³ = 0`:

```
m=3 (q=8)      0            <- não existe
m=4 (q=16)     48
m=5 (q=32)     992
m=6 (q=64)     20160
m=7 (q=128)    341376       (DP exata)
```

`m=3` é o **único** caso vazio. Isso explica por que o paper enuncia `m ≥ 5` e
trata n=16 com uma construção geométrica separada (72 switches + 4 buracos =
260) em vez da uniforme.

## Sem `K`, varri os 4368 `T` — e é exaustivamente inviável

Nada impede testar `T` diretamente, sem a exigência de `K`. Varredura completa
de `C(16,5) = 4368` casos:

```
|C| = 264  em 4368/4368
dmin = 4   em 4368/4368
sobreposições σ(E)∩D̄, σ(E)∩(N\E), D̄∩(N\E): 0
```

Classificação das violações (amostra dos 8 primeiros pares por `T`):

```
sigma × sigma      20440    <- condição (1): par a distância 6 contrai
D̄ × N\E           13335    <- condição (3): buraco a distância 4 de mantida
```

**Ambos os obstáculos que `K` e a *cap condition* existem para evitar estão
ativos em todo `T`.** A condição (2) nunca falha — coerente com o argumento do
painel IAS (`|∩Ag(u,p)| = 8 + c ≥ 9`).

## Deleted ancestors: custo 38, não 3

A pergunta que o paper **explicitamente não cobre** (Seção A: *"they do NOT
cover additional optional switches, deleted ancestors, or other hole sets"*):
se as condições falham em poucas palavras, quantas preciso deletar?

```
|C| = 264 − (deleções forçadas)

A₃ = {w ∈ N\E : ∃p ∈ D̄, d(w,p)=4}          (condição 3)
A₁ = vertex cover mínimo das contrações σ×σ   (condição 1, por ILP HiGHS)
```

Medido em todos os 4368 `T`:

```
deleções mínimas:  {38: 1152,  40: 1680,  44: 1536}
melhor T = (0,1,2,5,8):  |A₃| = 8,  vertex cover = 30,  união = 38
|C| = 264 − 38 = 226
```

**Precisaria de ≤ 3 para superar 260. Precisa de 38.** O esquema cíclico é
estruturalmente inviável em n=16 — não é falta de orçamento nem de busca.

## O que isso fecha e o que resta

| Eixo | Status |
|---|---|
| Mais buracos no kernel de tradução (1 coord) | **FECHADO** — teto `\|D\|=4`, `docs/14` |
| Five-coordinate switching em n=16 | **FECHADO** — `K` não existe; todos os `T` dão dmin 4 |
| Deleted ancestors no esquema cíclico | **FECHADO** — custo 38 ≫ 3 |
| `\|D\|=5` puro peso-8 (1 coord) | DESCONHECIDO — SAT estourou 900 s |
| Outra classe de equivalência de `N` | não tentado |
| União de códigos com alavancagem > 1 | medido 1.0 para Preparata |

O que **não** está fechado permite 261 em princípio: o teto de Delsarte é 426,
e os dois lados medidos (256 próprio, 260 de Grauman, 226 aqui) não esgotam o
espaço de códigos não-lineares com `G₅` bipartido.

---

Código: `exp50`–`exp57`. Resultados: `results/{five_coord,exp54..exp57}.log`.

### Erros de método nesta rodada (registrados por honestidade)

1. **`exp46`**: convertia **falha de busca** em fato estrutural (deletava a
   palavra de maior grau quando min-conflicts não convergia). O controle deu
   259 em vez de 260. É o mesmo erro de `exp38`, com forma nova.
2. **`exp47`/`exp48`**: reimplementei o solver duas vezes em vez de importar o
   `exp44.min_conflicts` que já estava validado — ambos falharam o controle.
   `exp49`, que só importa, passou (260 em 65 s).
3. **`exp54`/`exp56`**: bug de índice em `np.argwhere` (somava o offset do bloco
   nos dois eixos, mas o segundo já é global).
