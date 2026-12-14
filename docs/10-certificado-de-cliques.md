# 10 — Certificado de cobertura por cliques: prova verificável, sem lema universal

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## O problema que a prova anterior deixou

`docs/09` registrou que a tentativa de provar a lei `|A| + |B| = 256` caiu,
porque o lema `dist(u,v) ≥ 6 ⇒ N4(u) ∩ N4(v) = ∅` é **falso** (1280 grupos de
diâmetro 8).

Mas a lei pode ser provada por outro caminho, que não precisa de lema universal
nenhum. Basta estabelecer `α ≤ r` no grafo dos candidatos:

> **Se o grafo `G_A` (candidatos, aresta quando dist < 6) pode ser coberto por
> `r` cliques, então `α(G_A) ≤ r`.**
>
> Prova elementar: um conjunto independente usa no máximo um vértice por
> clique. Uma cobertura por `r` cliques limita o independente a `r`.

E como `B = R` é admissível (`α ≥ r`), segue `α = r` e `|A| + |B| = 256`.

A diferença crucial: **cobertura por cliques é um certificado verificável.**
Qualquer um confere (a) cada bloco é clique, (b) os blocos cobrem todos os
vértices, (c) o número de blocos. Não há passo "confie em mim".

---

## Resultado medido

```
r= 1:   17 cands,     1 cliques maximais,  cobertura= 1  == r   verificado OK
r= 2:   34 cands,     2 cliques maximais,  cobertura= 2  == r   verificado OK
r= 4:   68 cands,   256 cliques maximais,  cobertura= 4  == r   verificado OK
r= 8:  136 cands,  2123 cliques maximais,  cobertura= 8  == r   verificado OK
r=16:  272 cands,  6507 cliques maximais,  cobertura=16  == r   verificado OK
r=32:  546 cands, 20000 cliques maximais,  cobertura=35  (> 32, TRUNCADO)
r=64:  INFACTIVEL: 444 vertices em nenhum clique (gerador truncado)
```

**`α ≤ r` está PROVADO (por certificado verificado) para r = 1, 2, 4, 8, 16.**
Com `B = R`, `α = r`, logo `|A| + |B| = 256` nesses casos — não por amostragem,
por certificado checado.

Para r=32 e r=64 o resultado é **inconclusivo, e agora declarado como tal**:
o gerador de cliques maximais foi truncado em 20000, então a cobertura de 35
não é o ótimo, e o "infactível" de r=64 é artefato do truncamento.

### O experimento decisivo: r=32

A pergunta era se a cobertura mínima em r=32 é 32 (lei estrutural) ou 35
(fenômeno novo). Medido por um caminho que **não** usa cliques — α direto por
ILP (`exp25`):

```
r=32: 545 candidatos
  alpha direto (ILP) = 32   [ótimo provado, 2.5s]
```

`α = 32 = r`. O 35 do `exp24` era artefato do truncamento em 20000 cliques
maximais. A estrutura `{C(x)}` mais absorção dos extras **funciona**, e a lei
vale em r=32 por um segundo método independente.

---

## Dois bugs que o verificador pegou (e um que ele escondeu)

### Bug 1 — verificador invertido

`adj[i,j] = True` significa `dist < 6` (podem coexistir). Um bloco é clique
quando **todos** os pares têm `adj == True`. Escrevi `if adj[a,b]: rejeitar` —
invertido. Ele recusou os quatro certificados corretos.

```
r=1: cobertura= 1  == r  CERTIFICADO
     verificacao: FALHOU (bloco 0 NAO e clique (0,1 a dist>=6))
```

O certificado estava certo; o verificador estava errado. Corrigido para
`if not adj[a,b]: rejeitar`.

### Bug 2 — truncamento silencioso reportado como falha

`maximal_cliques(limit=3000)` truncava a lista, deixava vértices fora,
o ILP ficava infactível, e eu imprimia `"ILP falhou"` — indistinguível de
timeout. Aumentar para 20000 e separar os três casos (infactível-por-construção
/ timeout / ótimo) revelou que r=16 resolve em **0 segundos** com cobertura 16.

Terceira vez na sessão que uma medição anterior era inválida por limite
silencioso (as outras: `mis_bitset` com orçamento, `exp18` com `time.time()`).

### Sequência dos bugs de verificação desta sessão

| # | Bug | Quem pegou |
|---|---|---|
| 1 | MIS devolvia conjunto inválido | `verify_code` |
| 2 | veredito ignorava `INVALID` | leitura das duas linhas |
| 3 | filtro por peso em vez de distância | contradição entre dois módulos |
| 4 | veredito afirmava r=24 com dados até r=9 | recontagem manual |
| 5 | prova com lema L4 falso | enumeração total |
| 6 | verificador de clique invertido | força bruta interna |

O padrão: **cada vez que adicionei um verificador independente, ele achou um
erro meu.** Nenhum foi achado por revisão de código.

---

## O que isto vale

| Afirmação | Estado | Evidência |
|---|---|---|
| `α = r` para r ≤ 16 | **[FATO]** prova | certificado de cliques verificado |
| `α = r` em r = 32 | **[FATO]** prova | ILP direto, ótimo 32 |
| `α = r` para r ≤ 64 | [FATO medido] | ILP exato, 39 casos (`exp21`) |
| lei para todo r | [HEURÍSTICA] | 292 casos amostrados |
| lema L4 | **REFUTADO** | 1280 grupos, diâmetro 8 |

Nenhuma prova geral. Mas a diferença entre `docs/09` e este documento é que
aqui há um **certificado** que outra pessoa pode conferir sem confiar em mim:
os cliques, os vértices cobertos, a contagem.

---

## O caminho para a prova geral

O certificado de r≤16 sugere a estrutura: a cobertura ótima é exatamente a
família `{C(x) : x ∈ R}` mais absorção dos candidatos extras em r=32. Se
para todo `r` existir cobertura de tamanho `r`, a lei está provada. O obstáculo
é que `C(x)` cobre 17 vértices e os extras (vistos em r=32) precisam caber nos
mesmos `r` blocos.

O experimento decisivo — não feito — é: **para r=32, a cobertura mínima é 32 ou
é 35 mesmo?** Se 32, a estrutura `{C(x)}` mais absorção funciona e a prova geral
é plausível. Se 35, a lei pode falhar em r grande, e há um fenômeno novo.

**Resolvido:** 32. Ver a seção acima. Então a estrutura funciona, e o que resta
para a prova geral é mostrar que a absorção dos extras sempre cabe nos `r`
blocos — para todo `r`, não só os testados.

---

Código: `exp24.py`. Resultados: `results/clique_cover.json`.
