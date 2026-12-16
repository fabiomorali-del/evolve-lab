# 13 — Reprodução do (16, 260, 5) de Grauman e a pergunta aberta

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## O que foi reproduzido

Reconstrução do código de 260 palavras a partir da Seção 8 + Tabela 3 do paper
("Five-coordinate switching of Preparata codes and a 260-word binary code of
length 16", Grauman, Zenodo 24542887).

### Construção (transcrita do paper, não inventada)

- Coordenadas `F₄²` rotuladas por `x + 4y`, `J` = conjunto completo.
- `N` = translate geométrico de Nordstrom–Robinson: 20 retas de AG(2,4),
  seus complementos, 48 seis-subconjuntos com ≤2 pontos em cada reta, e 120
  pesos-8 distintos `L + A` com `A` suporte de função afim.
- `h = {(x,y): y ∈ {0,1}}` (`encoding 255`), `D = {0, J, h, J+h}`.
- `E = {L + d}` — 72 switches forçados.
- `B_L = L ∪ {p_L}` com `p_L` da Tabela 3 (cinco famílias de retas):
  `p(b) = c ⊕ b₀u ⊕ b₁v ⊕ b₀b₁q`.
- `O = B ∪ (B+J) ∪ (τ(B)+h) ∪ (τ(B)+h+J)`, `τ(x,y) = (x+1,y)`.
- `C = (N \ E) ∪ O ∪ D`.

### Medido (força bruta, nada injetado)

```
|N| = 256   dmin = 6
enumerador de N: {4:20, 6:48, 8:120, 10:48, 12:20}      == paper
h = 255
D = [0, 255, 65280, 65535]   dmin = 8
|E| = 72      |B| = 20      |O| = 72
|C| = 260     dmin = 5
enumerador de C: {5:20, 6:48, 7:16, 8:90, 9:16, 10:48, 11:20, 16:1}  == paper
```

**O enumerador bate peso a peso.** Isso é um cheque far finer do que o
tamanho: 20 palavras de peso 5, 16 de peso 7, 16 de peso 9, 90 de peso 8.
Reprodução exata.

### O que isso vale

- **Verificação independente** do resultado da Seção 8 (não apenas a citação).
- **Credibilidade** para o que vem: a mesma implementação verifica que o
  código tem dmin 5.

---

## A pergunta aberta: palavras adjacentes ao `C`

O paper diz "We make no claim of global optimality". Medi a pergunta mais
direta: **existe palavra à distância ≥ 5 de todas as 260?**

```
candidatos (qualquer peso) a distância >= 5 de C: 0
```

**O código de 260 é saturado.** Nenhuma palavra — nem de peso par nem ímpar —
pode ser adicionada. Então:

- `A(16,5) ≥ 261` **não** sai por adição a este C.
- Só sai por **troca** (mover o conjunto, substituir palavras), não por
  adicionar.
- Isso está alinhado com o paper: switching com o mesmo `N` e `D` só dá
  260; a Seção A do paper exclui buscas exatas no modelo fixado.

Esse "0 candidatos" não é falha; é um fato medido que **fecha** o caminho
"encontre um buraco e insira" para este código.

---

## Sequência de tentativas e o que cada uma entregou

| Exp | Método | Resultado |
|---|---|---|
| `exp30` | grafo-5 bipartido, greedy | 147, longe de 260 |
| `exp31` | dois códigos C₀,C₁, dmin 6 + cruzada 5 | 256 (alavancagem 1.0) |
| `exp32` | 10 operadores × 8 mundos × 84 gerações | 256 |
| `exp34` | tabu com contabilidade verificada | 81 (álgebra bate busca) |
| `exp35` | A₂(16,5) semente Preparata | 256 |
| `exp36` | switching máscara global | 256 (zero buracos) |
| `exp37` | switching por palavra, 6 esquemas | dmin 4 (todos descartados) |
| `exp38` | SAT das condições de Grauman | SAT não terminou (200s) |
| `exp39` | guloso+reparo | não convergiu |
| `exp40` | **reconstrução da Tabela 3** | **260, dmin 5, enumerador exato** |

O ponto de virada foi **ler o paper em vez de adivinhar**: `exp36`/`exp37`
tentavam switching com máscara global e com `f(w)` heurístico, ambos falharam.
A Seção 8 mostra que a escolha de `f` depende de geometria finita (retas de
AG(2,4), involução, Tabela 3) — não de uma fórmula fechada simples.

---

## Estado epistêmico

| Afirmação | Estado | Evidência |
|---|---|---|
| Existe `(16, 260, 5)` (Grauman) | **[FATO]** | reproduzido, enumerador exato |
| O código de 260 é saturado (0 adjacentes) | **[FATO]** | medido por força bruta |
| `A(16,5) ≥ 261` não sai por adição | **[FATO]** | 0 candidatos |
| `A(16,5) = A(17,6)` por puncionamento | **[FATO]** | paper + padrão conhecido |
| `A(17,6) ≥ 260` | **[FATO]** | pelo item 1 |
| `A(16,5) ≤ 426` (Delsarte LP) | **[FATO]** | `exp11` |
| `A(16,5) ≥ 261` | **[ABERTO]** | alvo |

---

## O que resta

Elevar a 261 exige uma **mudança global**, não uma adição:

1. **Outro `N`** (outra classe de equivalência de código ótimo) ou outro `D`.
2. **Outro modelo**: união de dois códigos com cruzada 5 e tamanhos `a + b`
   onde a alavancagem > 1 (foi exatamente 1.0 para Preparata em `exp31`).
3. **Permitir switches adicionais** (o paper considerou só os 72 obrigatórios
   com `N` e `D` fixos; os "optional switches" e "deleted ancestors" ficam
   explicitamente de fora).

Código: `exp40.py`. Resultados: `results/grauman260.json`.
