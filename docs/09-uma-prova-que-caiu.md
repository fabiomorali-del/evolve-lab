# 09 — Uma prova que caiu, e o que sobrou no lugar

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## O que eu tentei provar, e como falhou

Documentei em `docs/07` a lei `|A| + |B| = 256` para subconjuntos de Preparata,
medida em 292 casos. Depois tentei transformar isso em **teorema**, com uma
cadeia de lemas:

```
L1. raio de cobertura de Preparata = 4              [verificado, exp20]
L2. todo N4(w) não vazio                            [verificado, exp20]
L3. se dist(w,A) >= 5 então N4(w) ⊆ R               [argumento correto]
L4. se dist(u,v) >= 6 então N4(u) ∩ N4(v) = ∅       [FALSO]
L5. B = R é admissível                              [verificado]
```

`exp20` passou em L1, L2 e L3 e eu quase declarei a lei provada. Mas ao revisar
vi a lacuna: L4 nunca havia sido testado. Rodei `exp22` com enumeração total.

Resultado:

```
diametro maximo dentro de um grupo = 8
grupos com diametro >= 6: 1280    (de 256 grupos)
L4: FALHA
```

**L4 é falso.** O que minha medição amostral anterior (`1054 pares com dist≥6,
0 violações`) sugeria verdadeiro era falso — porque amostrei pares aleatórios
de candidatos, e as violações exigem pares específicos. Cinco mil amostras não
provam nada sobre 2^32 pares.

A "prova" de `exp20` está **invalidada**. A lei continua medida, não provada.

---

## O que substituiu a prova: cobertura total

Em vez de um lema que eu não consigo estabelecer, enumerei **todos** os casos
onde isso é viável (`exp23`):

```
r=1:    256/256 subconjuntos      alpha = 1 em todos, 0 violações
r=2:  32640/32640 subconjuntos    alpha = 2 em todos, 0 violações
```

E, mais útil que a igualdade `alpha = r`, a estrutura exata:

```
candidatos == união de C(x)   em 256/256 (r=1) e 32640/32640 (r=2)
```

onde `C(x) = {x} ∪ esfera-1(x)` — 17 palavras, diâmetro 2.

Isso **é** o argumento correto, e agora com cobertura total:

> Se `dist(w, A) ≥ 5` então `N4(w) ⊆ R` (L3, correto). Cada `C(x)` tem diâmetro
> 2, logo contribui no máximo 1 palavra a `B`. E os `C(x)` são disjuntos.
> Portanto `|B| ≤ |R| = r`. Com `B = R` admissível, `|B| = r`.

A diferença sutil: **não** é que `N4(u)` e `N4(v)` sejam disjuntos quando
`dist(u,v) ≥ 6` (falso). É que você não precisa de dois elementos de um mesmo
`C(x)`, porque dois deles estão a distância ≤ 2 < 6. O argumento funciona por
elemento, não por conjunto `N4`.

**Estado epistêmico:** [FATO] para `r ≤ 2`, por cobertura total.
[HEURÍSTICA] para `r` maior, medido em 292 casos com ILP exato, sem prova.

---

## A lição que vale mais que o resultado

Eu tinha um resultado certo (a lei), uma intuição certa (o esqueleto da prova),
e um lema intermediário falso. A intuição errada foi "amostrar pares é
suficiente para validar um lema universal". Não é: 1054 amostras de um espaço
de 2^32.

E o mecanismo pelo qual o erro apareceu foi **eu reler a própria prova** e
notar que L4 não tinha teste. O `verdict` do `docs/08` não teria pego isso —
ele audita a linha de conclusão, não a validade dos lemas. A defesa aqui foi
diferente: **listar os lemas e exigir evidência para cada um**.

Soma-se ao padrão da sessão: cinco vezes o resultado foi anunciado antes de
estar fechado, e cinco vezes o fechamento veio de conferir um passo tomado
como dado.

---

## Onde a lei está agora

| Afirmação | Estado | Evidência |
|---|---|---|
| lei vale para r ≤ 2 | [FATO] | cobertura total: 32896 subconjuntos |
| lei vale para r = 1..64 | [FATO medido] | ILP exato, 39 casos, 0 violações |
| lei vale para todo r | [HEURÍSTICA] | 292 casos amostrados, sem prova |
| lema L4 (N4 disjuntos) | **REFUTADO** | 1280 grupos com diâmetro 8 |
| lei é tautológica? | não | B ≠ R em 18/18 casos |

A porta que a lei fecha — `A2(17,6) ≥ 260` por subconjunto de Preparata — está
fechada com evidência, e a razão é estrutural (C(x) de diâmetro 2), não
aritmética de contagem.

---

Código: `exp20` (tentativa de prova), `exp21` (ILP exato r até 64),
`exp22` (refutação de L4), `exp23` (cobertura total r≤2).
Resultados: `results/{prova_lei,alpha_ilp,prova_l4,exaustivo_r12}.json`.
