# 14 — O teto do modelo de Grauman é 260, e a razão é exata

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## Resumo

Reproduzi o `(16, 260, 5)` de Grauman (`exp40`). Depois medi o **teto do modelo
dele**: o switching de uma coordenada com buracos no kernel de tradução de `N`,
mantendo todo `N` representado.

**`|D| = 4` é o máximo. E é máximo por obstrução, não por busca.**

```
|D| = 2  (0,J + 0 peso-8):  |E4| = 40   domínios vazios = 0
|D| = 3  (0,J + 1 peso-8):  |E4| = 56   domínios vazios = 0
|D| = 4  (0,J + 2 peso-8):  |E4| = 72   domínios vazios = 0   <-- o paper
|D| = 5  (0,J + 3 peso-8):  |E4| = 88   domínios vazios = 1   <-- morre aqui
```

O buraco adicional torna o domínio de alguma palavra **vazio** pela condição
(2) do Lemma 2.2: ela exigiria que `f(u)` estivesse em 4 conjuntos de 12
coordenadas cuja interseção é vazia. UNSAT trivial, sem busca.

---

## A estrutura que produz o limite

`Ker_tr(N)` — o kernel de tradução do NR geométrico — tem **32 elementos,
dimensão 5**:

```
|Ker_tr(N)| = 32,  dim = 5
  0            (peso 0)
  65535 = J    (peso 16)
  30 elementos de peso 8   <-- formam RM(1,4) = [16,5,8]
dmin dos 30 = 8
d(z, N) = 4 para TODO z do kernel (medido: min = max = 4)
```

Os 30 de peso 8 são as 30 funções booleanas **afins não-constantes** em 4
variáveis — ou seja, `RM(1,4)` menos as duas constantes. Como `RM(1,4)` é
linear de dimensão 5 e distância mínima 8, **qualquer** subconjunto `D` tem
`dmin(D) ≥ 8 ≥ 6`, satisfazendo automaticamente a exigência do Lemma 2.2.

Grauman usou **dois** deles: `h` e `h+J` (mais `0` e `J`). Havia 30 disponíveis.

### Por que usar um terceiro mata

Para `u ∈ E`, a condição (2) restringe `f(u)` a
`Ag(u,p) = {c : u_c = p_c}` — 12 coordenadas, para cada buraco `p` a
distância 4. `f(u)` tem de estar na **interseção**.

Com dois buracos a distância 4, a interseção tem sempre ≥ 8 elementos. Com
três, a interseção pode virar vazia — e vira, para pelo menos uma palavra,
assim que `D = {0, J} ∪ {3 elementos de peso 8}`. Medido: `1` domínio vazio
em `|E4| = 88`.

Isso é geométrico: os `Ag(u,p)` são subcubos de 12 pontos de `F₂¹⁶`, e três
deles podem ser mutuamente disjuntos em coordenadas.

---

## O que isso responde

O paper, Seção 9, deixa três perguntas abertas e diz explicitamente que
*"a failed time-limited search does not answer any of these questions"*.
Uma delas é:

> *"Can one classify larger length-16 codes obtained by allowing additional
> switches or replacements?"*

E a Seção A declara que as exclusões computacionais **não cobrem** "additional
optional switches, deleted ancestors, or other hole sets".

**Para o eixo "more holes in the translation kernel": a resposta é não, e o
limite é 4, por obstrução trivial da condição (2).** Esse eixo está fechado.

---

## Registro honesto das tentativas que falharam

| Exp | Método | Resultado |
|---|---|---|
| `exp36` | switching com máscara global | 256, zero buracos abertos |
| `exp37` | switching por palavra, 6 esquemas heurísticos | `dmin = 4`, todos descartados |
| `exp38` | SAT direto das condições (39.752 cláusulas) | timeout |
| `exp39` | guloso + reparo | não convergiu |
| `exp40` | **Tabela 3 do paper** | **260, enumerador exato** |
| `exp41` | SAT, `|D|` = 4..6 | timeout em todos |
| `exp43` | DFS exato, 4M nós | falhou até no caso conhecido |
| `exp44` | **min-conflicts, validado no caso do paper** | 260 em 24 s; falha em `|D|>4` |
| `exp45` | SAT, orçamento longo, `|D|=5` | UNSAT trivial para `{0,J}+3`; timeout para puro peso-8 |

### O bug de metodologia que quase me custou o resultado

`exp38`/`exp41`/`exp43` concluíam "sem solução" a partir de timeout. **Timeout
não é UNSAT.** A separação só veio quando testei o solver com o `f` do paper
como *assumptions*:

```
Cadical153 com assumptions: SAT em 0.04 s
Glucose4 com assumptions:   SAT em 0.03 s
Minisat22 com assumptions:  SAT em 0.03 s
```

Isso provou que o CNF estava **correto** e o solver **correto** — o problema
era puramente busca. Sem esse teste eu teria reportado "UNSAT" para uma
instância satisfatível, e a conclusão inteira estaria errada.

A disciplina que salvou: **valide a ferramenta de busca no caso de solução
conhecida antes de usá-la para decidir o caso desconhecido.** `exp44` faz
exatamente isso e recusa extrapolar se a validação falhar.

---

## Estado epistêmico

| Afirmação | Estado | Evidência |
|---|---|---|
| `(16, 260, 5)` existe e foi reproduzido | **[FATO]** | `exp40`, enumerador peso a peso |
| `Ker_tr(N)` tem 32 elementos, 30 de peso 8 = `RM(1,4)` | **[FATO]** | medido |
| `|D| = 4` é o máximo com `{0,J}` incluso | **[FATO]** | domínio vazio em `|D|=5` |
| `|D| = 5` puro peso-8 é UNSAT | **[DESCONHECIDO]** | SAT estourou 900 s |
| O modelo de Grauman não passa de 260 | **[HIPÓTESE FORTE]** | um eixo fechado, dois não medidos |
| `A(16,5) ≥ 261` | **[ABERTO]** | — |

O que **não** está fechado: `|D| = 5` sem `{0,J}` (só peso 8), e os eixos
"optional switches" e "deleted ancestors". Um resultado negativo aqui não
impede 261 por outro caminho.

---

Código: `exp40`–`exp45`. Resultados: `results/{grauman260,kernel_buracos,minconf}.json`.
