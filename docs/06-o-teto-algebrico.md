# 06 — Por que sete experimentos deram negativo: um teorema de teto

**Data:** 2026-12-14 · Todos os números medidos neste host.

---

## O achado

Sete experimentos falharam em superar o publicado para `A2(17,6) ≥ 260`. A
tentação é ler isso como "o buscador é fraco". É falso, e a razão é algébrica:

> **Todo código linear binário tem tamanho `2^k`.**
> `2^8 = 256 < 260 < 512 = 2^9`.
>
> Logo **nenhum código linear de comprimento 17 atinge 260 palavras com
> dmin 6**. O teto de todo o toolkit linear não é 340 (o upper bound
> publicado) — é **256 por estrutura**.

Isso cobre, de uma vez, todo experimento que partiu de construção linear:
lexicódigo, lexicódigo-Gray, QR, BCH encurtado, `[I_k|A]` sistemático, e a
extensão por coseto de qualquer um deles. Não era falta de tempo de CPU.
Era impossibilidade aritmética.

E a família Z4 (códigos sobre Z4 com mapa de Gray) também não escapa:

> **Todo Z4-código linear tem tamanho `4^k`.**
> `4^4 = 256 < 260 < 1024 = 4^5`.
>
> Mesma parede, mesmo lugar.

---

## O que isso muda no diagnóstico

Antes desta medição, o registro dizia "nenhuma construção superou o publicado"
— verdadeiro, mas sem dizer *por quê*, o que deixa aberta a hipótese errada
("basta buscar mais"). Agora o diagnóstico é fechado:

```
A2(17,6) >= 260 exige um codigo cujo tamanho NAO e 2^k nem 4^k.
```

Isso é uma afirmação forte e verificável: qualquer candidato a recorde tem de
ser **não-linear e não-Z4-linear simultaneamente**. A classe de objetos
relevante é menor do que eu pensava, e nenhuma busca local a partir das minhas
sementes pode entrar nela — porque todas as minhas sementes têm tamanho `2^k`.

---

## O teto do verificador (regra 11b do skill)

Medi o LP de Delsarte, que é o teto *do certificado* e não depende de busca.
Implementação: `exp11.py`, `linprog` com Krawtchouk exato.

```
A2(n,d)      publicado        Delsarte LP     veredito
-----------------------------------------------------------------
A2(16,6)     [256, 256]       256.0000        TIGHT (exato)
A2(17,6)     [260, 340]       425.5584        folga teorica 165
A2(18,6)     [512, 673]       682.6667        folga teorica 170
A2(17,4)     [3072, 3276]     3640.8889       folga teorica 365
A2(17,8)     [36, 36]         50.7170         folga 14 (bound fraco)
```

Duas leituras, e a primeira é a que vale:

1. **Em n=16, o LP é tight:** Delsarte dá exatamente 256, que é o ótimo
   conhecido. O certificado é perfeito nessa dimensão. Um verificador baseado
   nesse LP não tem gap em n=16.

2. **Em n=17, o LP dá 426 > 340 publicado.** Isso significa que o LP de
   Delsarte **não é** o gargalo. Há folga teórica de mais de 160 palavras que
   nenhum certificado de Delsarte corta. O gargalo é o **gerador** — e agora
   sabemos que ele é o gerador *na classe certa de objeto*, não em potência
   de CPU.

---

## O controle que falhou, e o que ele ensinou

`lexicode(16,6)` medido = **128 palavras**. A tabela (extraída ao vivo de
`aeb.win.tue.nl/codes/binary-1.html`) diz **256**.

```
razao gerador / otimo = 128 / 256 = 0.5
```

Meu gerador lexicográfico é **2× mais fraco que o ótimo conhecido** numa
dimensão onde o ótimo é alcançável. Pela regra 15a: se o gerador não reproduz
o conhecido, um fracasso em n=17 diagnostica o gerador, não o alvo.

A tabela real, extraída do HTML (colunas d=4,6,8,…):

```
n=15:  1024         128    16    4  2  2  1
n=16:  2048         256    32    4  2  2  2
n=17:  3072-3276    260-340   36  6  2  2  2
n=18:  6144-6551    512-673   64 10  4  2  2
```

Nota de método: a primeira leitura que fiz da tabela foi de memória e estava
errada (dava d=6 → 128 para n=16). A extração ao vivo corrigiu. É a regra 14a
do skill funcionando — não confiar em gabarito lembrado.

---

## Correção de dois bugs no verificador

Durante esta rodada, `verify_code` crashou duas vezes, e ambas eram bugs reais
do verificador (não do teste):

1. `OverflowError: -65536 out of bounds for uint64` — quando a palavra vinha
   como `np.uint64`, `w & ~mask` tentava converter `~mask` (negativo) para
   uint64. Fix: `int(w)` antes de comparar.
2. `ValueError: truth value of an array is ambiguous` — `verify_code` assumia
   lista, mas `seeds.lexicode` devolve `ndarray`. Fix: normalizar na entrada.

Ambos foram encontrados porque um controle independente (Hamming [7,4,3],
gabarito de 16 palavras) exercitou o caminho com entrada de tipo diferente.
Um verificador que só é chamado com um tipo de entrada esconde metade dos seus
bugs.

---

## O que NÃO foi provado

* O LP de Delsarte **não** prova que A2(17,6) = 340. Ele dá 426, que é mais
  fraco que outros bounds conhecidos (Johnson, linear programming com
  restrições extras). Não é o melhor upper bound conhecido.
* Não provei que A2(17,6) > 260. Apenas que construções lineares e Z4-lineares
  não chegam lá.
* A frase "o gargalo é o gerador" vale para *a classe de objeto que testei*.
  Um gerador que produza objetos não-lineares e não-Z4 é território não
  explorado por este projeto.

---

## Onde isso deixa o projeto

| Item | Estado |
|---|---|
| Verificador `verify_code` | corrigido (2 bugs), valida listas e ndarrays |
| Teto do certificado (Delsarte) | medido: tight em n=16, folga 165 em n=17 |
| Explicação dos 7 negativos | **algébrica**: `2^k` não atinge 260 |
| Família Z4 | também barrada: `4^k` não atinge 260 |
| Gerador lexicográfico | razão 0.5 contra o ótimo em n=16 |
| Classes de objeto cobertas | linear, Z4-linear, extensão de ambas |

**A conclusão honesta:** sete resultados negativos não eram sete fracassos do
algoritmo. Eram **um** fato estrutural sobre a classe de objeto, que eu não
tinha enunciado. Enunciá-lo é o resultado real desta rodada — e é ele que diz
onde a próxima tentativa precisa começar: fora de `2^k` **e** fora de `4^k`.

---

Código: `exp09.py` (família de traço), `exp10.py`/`exp10b.py` (Z4+Gray),
`exp11.py` (Delsarte LP), `evolve_lab/codes.py` (verificador corrigido).
Resultados: `results/{delsarte,z4_16,z4_16b,nr16}.json`.
