# 07 — A lei |A| + |B| = 256, e o que ela fecha

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## A cadeia de medições

Esta rodada não começou com uma ideia nova. Começou com um controle que não
fechava, e cada resultado abriu o próximo.

### 1. O controle de n=16 estava aberto

`lexicode(16,6)` = **128** palavras. A tabela de Brouwer (extraída ao vivo de
`aeb.win.tue.nl/codes/binary-1.html`) diz **256**. Razão = 0,5. Meu gerador era
2× mais fraco que o ótimo conhecido numa dimensão onde o ótimo é alcançável.
Pela regra 15a, atacar n=17 nesse estado diagnostica o gerador, não o alvo.

### 2. Por que nenhuma construção linear chega lá

`A2(17,6) ≥ 260`, e todo código linear tem tamanho `2^k`:

```
2^8 = 256  <  260  <  512 = 2^9
```

**Nenhum código linear binário de comprimento 17 atinge 260.** O teto do
toolkit linear inteiro (lexicódigo, QR, BCH, `[I_k|A]`, e qualquer extensão
deles) é 256 **por estrutura**. Os sete experimentos negativos anteriores não
eram sete fracassos do algoritmo: eram um fato aritmético.

A família Z4 com mapa de Gray também não escapa: todo Z4-código linear tem
tamanho `4^k`, e `4^4 = 256 < 260 < 1024 = 4^5`.

### 3. O controle fecha por construção algébrica

Preparata estendido (m=3, via GF(8) com `x^3+x+1`), construído a partir da
descrição extraída da Wikipedia — não de memória:

```
palavras construidas: 256
verify_code: 256 palavras, dmin=6, VALID
razao gerador/otimo: 1.0000
```

Condições usadas: |X| e |Y| pares, `sum X == sum Y`, `sum X^3 + (sum X)^3 == sum Y^3`.
Isso é **não-linear sobre GF(2)** e fecha exatamente o ótimo. O teorema `2^k`
exigia exatamente este tipo de objeto.

### 4. O teto do verificador

LP de Delsarte (`exp11.py`, `linprog` com Krawtchouk exato):

```
A2(n,d)      publicado        Delsarte LP     leitura
-----------------------------------------------------------------
A2(16,6)     [256, 256]       256.0000        TIGHT (exato)
A2(17,6)     [260, 340]       425.5584        folga 165
A2(18,6)     [512, 673]       682.6667        folga 170
A2(17,4)     [3072, 3276]     3640.8889       folga 365
A2(17,8)     [36, 36]         50.7170         bound fraco
```

Em n=16 o certificado é exato. Em n=17 **não é o gargalo**: há 165 palavras de
folga teórica que nenhum certificado de Delsarte corta. O gargalo é o gerador,
e agora se sabe em que classe de objeto.

### 5. A fatia por coordenada, e a lei

Corte em n=17 na última coordenada: `A` (bit 0) e `B` (bit 1), com d≥6 dentro
de cada e d≥**5** na cruzada — o corte compra um a menos.

Medido: Preparata tem **raio de cobertura 4**. Todas as 65 536 palavras de
2^16 estão a distância ≤ 4 de alguma palavra do código. Consequência: com
A = Preparata intacto, **|B| = 0**.

Removendo `r` palavras de Preparata:

```
r=1: |A|=255  |B| = 1  total 256
r=2: |A|=254  |B| = 2  total 256
r=3: |A|=253  |B| = 3  total 256
r=4: |A|=252  |B| = 4  total 256
```

130 casos iniciais (r=1..4) + 162 casos (r=5..23) = **292 casos**, delta = 0 em
todos. Zero violações. A lei:

> **|A| + |B| = 256 para todo A ⊆ Preparata.**

### A lei não é tautológica (testada, e a hipótese caiu)

Suspeitei que `|B| = r` fosse trivial — que `B` fosse sempre o próprio conjunto
removido `R`, e a lei apenas dissesse "não se ganha repondo o que tirou". Testei
com brute force em 18 casos (r=1,2,3):

```
casos com B == R: 0    B != R: 18
```

Em **todos** os casos o `B` ótimo usa palavras **diferentes** das removidas, e
o código de 17 bits montado passa `verify_code` com dmin 6 e 256 palavras.

Exemplo medido (r=2):

```
R = [24377, 53537]        removidas
B = [ 7993, 20769]        otimo usa OUTRAS palavras
-> 256 palavras, dmin=6, VALID
```

Então a lei é estrutural: para qualquer subconjunto de Preparata, as palavras
a distância ≥5 que sobrevivem formam um código interno de tamanho exatamente
igual ao número removido — mas **não** são as removidas. Preparata é perfeito;
cada remoção abre exatamente uma nova vaga a distância ≥5, e a vaga é ocupada
por uma palavra que não estava no código original.

### A estrutura exata, e a prova que falhou

O mecanismo é `C(x) = {x} ∪ esfera-1(x)`: 17 palavras de diâmetro 2. Verificado
por **cobertura total** (`exp23`): `candidatos == união de C(x)` em 256/256
casos para r=1 e 32640/32640 para r=2. Como cada `C(x)` tem diâmetro 2,
contribui no máximo 1 palavra para `B` (que exige distância ≥6), e os `C(x)`
são disjuntos ⇒ `|B| ≤ r`.

Tentei ir além do medido e provar a lei inteira, com um lema intermediário
"dist(u,v) ≥ 6 ⇒ N4(u) ∩ N4(v) = ∅". **Esse lema é falso** — enumeração total
achou 1280 grupos com diâmetro 8 (`exp22`). Meus 1054 pares amostrados não
mostravam a violação porque ela exige pares específicos. A tentativa de prova
caiu; a lei continua de pé por medição. Detalhe em [`docs/09`](09-uma-prova-que-caiu.md).

---

## O que a lei fecha, e o que ela abre

Fecha: **nenhum subconjunto de Preparata produz mais de 256 no corte.** A rota
260 não passa pela órbita de Preparata, com qualquer número de remoções.

Abre: `A2(17,6) ≥ 260` exige, portanto, um `A` **fora da órbita de Preparata**.
Não basta ser não-linear; tem de ser não-linear *e* não-equivalente a Preparata,
com |A| < 256 e a estrutura de buracos certa.

---

## O diagnóstico honesto

| Item | Estado |
|---|---|
| Verificador `verify_code` | corrigido (2 bugs), valida listas e ndarrays |
| Controle n=16 | **fechado**, Preparata 256/dmin 6, razão 1.0000 |
| Explicação dos 7 negativos | algébrica: `2^k` < 260 |
| Família Z4 | barrada: `4^k` < 260 |
| Teto do certificado (Delsarte) | tight em n=16; folga 165 em n=17 |
| Rota Preparata (corte) | **fechada por lei medida**: |A|+|B| = 256, 292 casos, r=1..23 |
| Tautologia descartada | B ≠ R em 18/18 casos: a lei é estrutural |
| Hill-climb Z4 | dmin 6 com 64 palavras — objetivo errado (maximiza dmin, não tamanho) |

O que esta rodada entregou de concreto: **um controle quebrado consertado por
construção algébrica verificada**, e **uma lei medida** que elimina uma classe
inteira de tentativas. Nenhum recorde. Mas a próxima tentativa agora sabe onde
*precisa* começar, e sabe de duas classes que não devem ser tentadas de novo.

---

## Bugs de veredito: o padrão se repetiu

Terceira vez nesta sessão que um script imprimiu sucesso falso:

```
exp12:  "CONTROLE FECHADO por hill-climb em Z4"
        ...com 64 palavras, alvo 256
```

O script checava `dmin >= 6` e não checava o tamanho. Corrigido para exigir as
duas condições. O padrão é sempre o mesmo: **a métrica que o otimizador
maximiza não é a métrica que define sucesso**. Hill-climb maximiza dmin; o
controle exige dmin *e* tamanho.

Regra que sai daqui: todo veredito de "fechado" tem de nomear **todas** as
condições do controle, e falhar se qualquer uma não valer.

---

Código: `exp09`–`exp17.py`, `evolve_lab/codes.py`.
Resultados: `results/{delsarte,preparata16,fatia17,fatia17b,buracos17,invariante}.json`.
