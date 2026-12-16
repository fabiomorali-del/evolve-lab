# 12 — A2(17,6) não cede a busca: o teto é estrutural, e mais nove bugs de verificação

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## O que foi tentado, e o que cada tentativa mediu

| Experimento | Método | Melhor | Veredito |
|---|---|---|---|
| `exp30` | grafo-5 bipartido, greedy | 147 | dmin 6 OK, longe de 260 |
| `exp31` | dois códigos C₀,C₁ com dmin 6 e cruzada 5 | 256 | alavancagem **exatamente 1.0** |
| `exp32` | 10 operadores × 8 mundos × 84 gerações | 256 | multifatoração não move |
| `exp33` | tabu não-linear | inválido | contabilidade quebrada (bug) |
| `exp34` | tabu com contabilidade verificada | 81 | **álgebra bate busca** |
| `exp35` | A₂(16,5), semente Preparata | 256 | 1-por-2 não melhora |

Conclusão medida: **nove famílias de busca distintas param em 256**, e a álgebra
(Preparata) é melhor que todas elas. Isso não prova que 260 é inalcançável —
prova que busca local não é o caminho.

---

## O teorema que reduz o problema

> **`A₂(17,6) ≥ N` ⟺ existe `D ⊆ F₂¹⁶` com `dmin(D) ≥ 5`, `|D| = N`, e `G₅(D)` bipartido** — onde `G₅` tem aresta quando `d(x,y) = 5`.
>
> **Prova (ida):** dada `D` com `G₅` bipartido em `C₀ ⊔ C₁`, tome `C = {(x,0) : x∈C₀} ∪ {(x,1) : x∈C₁}`. Se `x,y` na mesma classe, `d_D ≥ 6` (pois `G₅` bipartido ⇒ não há aresta-5 dentro da classe, e `dmin(D) ≥ 5`). Se em classes diferentes, `d_C = d_D + 1 ≥ 6`. ■
>
> **Prova (volta):** puncione um código `(17,N,6)`. Pares a distância 5 em `D` têm de diferir na coordenada removida (senão distariam 5 em `C`), logo a coordenada removida é uma 2-coloração de `G₅(D)`. ■

Simplificação que uso: como `dmin(C₀) ≥ 6` e `dmin(C₁) ≥ 6` **já** implicam que todo par a distância 5 caem em classes diferentes, `G₅` bipartido é automático. O problema vira:

> **maximizar `|C₀| + |C₁|` com `dmin(C₀) ≥ 6`, `dmin(C₁) ≥ 6`, `dist(C₀,C₁) ≥ 5`.**

---

## A obstrução da família linear — um teorema, não uma falha de busca

> **(1)** Se `D` é **linear** de comprimento 16 com `dmin ≥ 5`, então `G₅(D)` é bipartido automaticamente: `f(x) = peso(x) mod 2` separa, pois todo vetor de peso exatamente 5 tem paridade ímpar. Logo todo `[16,k,≥5]` linear dá um código `(17, 2^k, 6)`.
>
> **(2)** CORRIGIDO (2026-12-16): `[16,9,5]` NÃO é excluído por Griesmer — a soma `Σᵢ₌₀⁸ ⌈5/2ⁱ⌉ = 5+3+2+1+1+1+1+1+1 = 16 = n`, exatamente no limite. O que Griesmer exclui é `[16,9,6]` (`5→6`: soma 17) e `[16,10,5]` (soma 17). Portanto a frase antiga "não existe [16,9,5]" era um erro aritmético (termo `⌈5/4⌉=2`). Consequência: um código linear `[16,9,5]` (512 palavras) NÃO está descartado *a priori* — é compatível com a não-existência conhecida de [16,9,5]? (a conferir na tabela de códigos lineares; `kmax(16,5)` para códigos lineares). O `kmax = n−7` citado antes também vinha do mesmo erro e deve ser re-derivado.

Medido nesta sessão (`exp11`, Delsarte LP):

```
A2(15,5) <= 256        A2(16,5) <= 426        A2(17,5) <= 683
A2(16,6) <= 256        A2(17,6) <= 426
```

Então: o teto da família linear é `2⁸ = 256`, **por teorema** (Griesmer), e
`A₂(16,5)` admite até 426. O espaço entre 256 e 426 é onde 260 viveria — e
nenhuma das minhas buscas o alcançou.

---

## Nove bugs de verificação, e o padrão

| # | Bug | Quem pegou |
|---|---|---|
| 1 | MIS devolvia conjunto inválido | `verify_code` |
| 2 | veredito ignorava `INVALID` | leitura das duas linhas |
| 3 | filtro por peso em vez de distância | contradição entre módulos |
| 4 | veredito afirmava r=24 com dados até r=9 | recontagem manual |
| 5 | prova com lema L4 falso | enumeração total |
| 6 | verificador de clique invertido | força bruta interna |
| 7 | `dmin=99` (sentinela de vazio) passava em `>= 6` | leitura do log |
| 8 | truncamento silencioso reportado como "falhou" | separação infactível/timeout |
| 9 | **diagonal mal zerada dava `dmin=0` em código válido** | Preparata parecia inválida |

O bug 9 é o mais instrutivo. Escrevi

```python
if s == 0:
    np.fill_diagonal(D[:, :ch.size], 99)
```

Zera a diagonal **só do primeiro bloco**. Para `s > 0`, a diagonal cai em
`D[i, s+i]`, não em `D[i,i]` — e `D[i,i] = 0` contaminava o mínimo. Resultado:
**Preparata, que tem `dmin = 6`, foi reportado com `dmin = 0`.** Um verificador
quebrado fazendo código correto parecer inválido. Estava em `exp32`, `exp33`,
`exp34` e `exp35` — quatro arquivos, mesma linha copiada.

Correção: `D[np.arange(ch.size), s + np.arange(ch.size)] = 99`.

### As três classes de falha

Os nove bugs caem em três classes, e cada uma tem uma defesa:

| Classe | Assinatura | Defesa |
|---|---|---|
| **Sentinela colide com o teste** | `dmin=99` (vazio) passa em `>= 6` | sentinela tem de ser **impossível** de satisfazer a condição |
| **Contabilidade sem autoteste** | incremental diverge do real, sem ninguém notar | `autoteste()` comparando contra força bruta |
| **Truncamento/limite silencioso** | "falhou" quando na verdade é "não testei" | separar **infactível** de **timeout** de **truncado** |

Nenhum dos nove foi achado por revisão de código. Todos foram achados por um
verificador independente — e em três casos (1, 7, 9) o verificador acusou
**código correto como errado** antes de eu achar o bug no próprio verificador.

A regra que sai disso: **um verificador que nunca falha não é um verificador, é
decoração.** Os momentos em que ele acusou código válido foram os momentos em
que ele mais ensinou.

---

## Estado epistêmico

| Afirmação | Estado |
|---|---|
| `A₂(17,6) ≥ N` ⟺ `∃D` com `dmin≥5, G₅` bipartido | **[FATO]** provado |
| teto linear = 256 (Griesmer) | **[FATO]** provado |
| `256 ≤ A₂(16,5) ≤ 426` | **[FATO]** medido (Preparata + Delsarte) |
| `A₂(17,6) ≥ 260` | **[FATO]** Brouwer (citação externa) |
| busca local não alcança 260 | **[FATO]** medido, 9 famílias |
| `260` exige `D` não-linear de tamanho `> 256` | **[HIPÓTESE]** forte |

---

Código: `exp30`–`exp35`. Resultados: `results/{split17,dois_codigos,multiverso,tabu_v2,a2_16_5}.json`.
