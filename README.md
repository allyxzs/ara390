# ARA 390 — Valores extremos em Eiffel

![logo](assets/logo.svg)

**A maior maré, prevista**

![demo](assets/demo.gif)

O livro de registro de marés do farol, página a página: a GEV nos
três tipos, o nível de retorno de 100 anos, os máximos de blocos
simulados, o teorema de Fisher–Tippett nos três domínios de atração,
as excedências POT com a Pareto generalizada e o estimador de Hill
lendo a cauda. Todo o núcleo matemático é escrito em **Eiffel**
(Liberty Eiffel, o compilador GNU da linguagem de Bertrand Meyer) —
contratos, classes e a maré mais alta anotada a tinta azul.

![print](assets/print.png)

![gráfico](assets/grafico.svg)

## Perguntas e respostas

| Pergunta | Resposta |
|---|---|
| GEV μ=10, σ=2, ξ=0 (Gumbel): mediana, q90, q99? | **10,733026**, **14,500735**, **19,200298** |
| E com ξ=0,2 (Fréchet, cauda pesada)? | mediana **10,760561**, q90 **15,684274**, q99 **25,093653** |
| E com ξ=−0,2 (Weibull)? | mediana **10,706804**, q90 **13,624187**, q99 **16,014929**; teto finito em **20** |
| Maré de 100 anos nos três tipos? | **16,014929** (Weibull), **19,200298** (Gumbel), **25,093653** (Fréchet) |
| E a de 500 anos com ξ=0,2? | **34,650306** (com ξ=−0,2, só **17,114023**) |
| Máximos de blocos: 50 anos × 365 dias Exp(1), semente 390? | média **6,530606**, ajuste Gumbel μ=**5,975304**, σ=**0,962036** (teórico ln 365=5,899897, σ=1) |
| Fisher–Tippett exponencial: P(M₁₀₀₀ ≤ ln 1000)? | **0,367695**, convergindo ao Gumbel e⁻¹=**0,367879** |
| Uniforme e Pareto nos seus limites? | (1−1/100)¹⁰⁰=**0,366032** → e⁻¹; Pareto n=10000: **0,778798** → e^(−1/4)=**0,778801** |
| GPD u=5, σ=1,5, ξ=0,25: P(X>u+3 \| X>u)? | **0,197531** (ξ=0 daria 0,135335); excesso médio **2,0** |
| Retorno POT de 100 anos (λ=4 excedências/ano)? | **25,832816** |
| Hill em Pareto(α=2), n=2000, semente 390, k=200? | ξ̂=**0,512021** (verdadeiro 0,5), α̂=**1,953046**, limiar **3,250377** |

## Como rodar

Requer o **Liberty Eiffel** (release Bell, tarball oficial do
Savannah). O script `tools/bootstrap_eiffel.sh` baixa o tarball para
`~/eiffel-ara390`, compila o germ em C em paralelo e constrói só as
três ferramentas necessárias (`compile_to_c`, `compile`, `se`) —
o `install.sh` oficial faz o mesmo sequencialmente, recompila o
compilador duas vezes e constrói ~15 ferramentas:

```sh
sh tools/bootstrap_eiffel.sh
```

O lançador procura o `se` nesta ordem: `$SE_BIN`,
`~/eiffel-ara390/bell/target/bin/se` e `se` no PATH. Na primeira
chamada ele compila `src/ara390.e` para `build/ara390`
(`se compile -boost -no_gc`); depois executa o binário direto.

```sh
chmod +x bin/ara390
./bin/ara390 --version
./bin/ara390 demo
./bin/ara390 retorno 100
make test
make serve   # http://127.0.0.1:3900
```

Saída real de `./bin/ara390 retorno`:

```text
REGISTRO 2 - Nivel de retorno z_T (mu=10, sigma=2)
T(anos)   xi=-0.2    xi=0.0     xi=0.2
10        13.624187  14.500735  15.684274
50        15.417717  17.803877  21.823183
100       16.014929  19.200298  25.093653
500       17.114023  22.427215  34.650306
A mare de 100 anos: 16.014929 (Weibull), 19.200298 (Gumbel),
25.093653 (Frechet). O sinal de xi decide o tamanho do raro.
```

Saída real de `./bin/ara390 hill`:

```text
REGISTRO 6 - Estimador de Hill: Pareto(alpha=2), n=2000, semente 390
k=50: xi=0.574776  alpha=1.739808  limiar=6.476192
k=100: xi=0.547718  alpha=1.825757  limiar=4.534651
k=200: xi=0.512021  alpha=1.953046  limiar=3.250377
k=400: xi=0.531349  alpha=1.882002  limiar=2.230371
O verdadeiro e xi=0.5 (alpha=2): Hill le a cauda pelas maiores mares.
```

## Comandos

| Comando | O que faz |
|---|---|
| `--version` | `ARA 390 1.0.0` |
| `demo` | demonstração determinística completa (os seis registros) |
| `gev` | quantis da GEV para ξ=−0,2, 0, 0,2 (μ=10, σ=2) |
| `retorno [T]` | nível de retorno de T anos (sem T: tabela 10–500) |
| `blocos` | máximos de blocos simulados + ajuste Gumbel |
| `fisher` | Fisher–Tippett: três domínios de atração |
| `gpd` | excedências POT / Pareto generalizada |
| `hill [k]` | estimador de Hill em Pareto(α=2) simulado |
| `grafico` | SVG dos níveis de retorno (stdout) |
| `pagina` | página HTML do livro de registro (stdout) |
| `api <rota> [n]` | JSON: `resumo`, `gev`, `retorno`, `blocos`, `fisher`, `gpd`, `hill` |
| `testes` | 72 verificações internas em Eiffel |
| `ajuda` | ajuda |

## Web e API

`make serve` sobe um despachante Python mínimo em **127.0.0.1:3900**
(o núcleo é todo Eiffel; o despachante só repassa rotas, porque o
Liberty Eiffel de linha de comando não expõe um servidor HTTP simples
sem bibliotecas de rede adicionais). A página é o livro de registro:
papel azulado, tinta azul, tabela pautada de marés.

- `GET /` — página do livro de registro
- `GET /api/resumo`, `/api/gev`, `/api/blocos`, `/api/fisher`,
  `/api/gpd` — JSON
- `GET /api/retorno?n=100` — JSON (`n` de 2 a 10000; fora disso, 400)
- `GET /api/hill?n=200` — JSON (`n` de 10 a 1000; fora disso, 400)
- rota desconhecida: 404; método diferente de GET: 405

Exemplo real de `GET /api/retorno?n=100`:

```json
{"t_anos":100,"xi_menos_0_2":16.014929,"xi_0":19.200298,"xi_0_2":25.093653}
```

## A matemática, registro a registro

**Registro 1 — a GEV.** O máximo de um bloco longo, normalizado, só
pode seguir a família G(x) = exp(−(1+ξ(x−μ)/σ)^(−1/ξ)). O sinal de ξ
escolhe o tipo: ξ>0 Fréchet (cauda pesada, sem teto), ξ=0 Gumbel
(cauda leve, média μ+γσ), ξ<0 Weibull (teto finito μ−σ/ξ = 20 no
exemplo). Os quantis saem invertendo a CDF em forma fechada.

**Registro 2 — nível de retorno.** z_T é o nível excedido em média
uma vez a cada T anos: o quantil 1−1/T. A maré de 100 anos muda de
16,01 a 25,09 só pelo sinal de ξ — é por isso que estimar ξ dos
registros é a decisão inteira do projeto de uma defesa costeira.

**Registro 3 — máximos de blocos.** 50 anos × 365 dias exponenciais
(LCG próprio, semente 390): a média dos máximos anuais é 6,530606 e o
ajuste Gumbel por momentos dá μ=5,975304, σ=0,962036, perto do teórico
μ=ln 365=5,899897, σ=1 que Fisher–Tippett promete para a exponencial.

**Registro 4 — Fisher–Tippett.** Três mares, três limites: exponencial
→ Gumbel (P(Mₙ≤ln n) de 0,348678 em n=10 a 0,367695 em n=1000, rumo a
e⁻¹), uniforme → Weibull ((1−1/n)ⁿ→e⁻¹) e Pareto(α=2) → Fréchet
(P(Mₙ≤2√n)→e^(−1/4)=0,778801). Não há um quarto tipo.

**Registro 5 — excedências (POT/GPD).** Em vez de um máximo por ano,
toda maré acima do limiar u conta: o excesso segue a Pareto
generalizada P(X>u+y|X>u)=(1+ξy/σ)^(−1/ξ), com excesso médio
σ/(1−ξ)=2,0 e retorno POT de 100 anos 25,832816 a λ=4 excedências/ano.

**Registro 6 — Hill.** A cauda pesada se lê pelas maiores observações:
ξ̂(k)=(1/k)Σ log(X₍ᵢ₎/X₍ₖ₊₁₎). Em Pareto(α=2) simulado (n=2000,
semente 390), k=200 dá ξ̂=0,512021 contra o verdadeiro 0,5 — e a
tabela mostra o preço de k pequeno (variância) e grande (viés).

## Testes

```sh
make test
```

72 verificações internas em Eiffel (âncoras analíticas conferidas
independentemente em Python: quantis GEV nos três ξ, retornos, GPD,
Fisher–Tippett exato, simulações de blocos e Hill com semente fixa) e
testes de integração em shell, incluindo o `grafico.svg`
byte-idêntico ao gerado pelo núcleo.

## Estrutura

```text
bin/ara390            lançador (localiza o se, compila na 1ª chamada)
src/ara390.e          núcleo completo em Eiffel
src/web.py            despachante web mínimo (127.0.0.1:3900)
tests/testes.sh       integração
tools/make_gifs.py    gera demo.gif e print.png da demo real
tools/bootstrap_eiffel.sh  instala o Liberty Eiffel em ~/eiffel-ara390
assets/               logo.svg, grafico.svg, demo.gif, print.png
```

## Ressalvas honestas

- Os parâmetros (μ=10, σ=2, ξ=±0,2; GPD u=5, σ=1,5, ξ=0,25) são
  didáticos, não ajustados a uma série real de marés; o ajuste aqui é
  só o Gumbel por momentos dos blocos simulados (MLE/L-momentos
  ficariam para uma versão com dados).
- O Liberty Eiffel é a release Bell (2016.05), a última tarball
  oficial; o bootstrap abreviado compila o compilador em alguns
  minutos e, sem o BDW GC instalado, o binário é gerado com `-no_gc`
  (o programa é curto e determinístico, então não faz diferença
  prática).
- A saída do núcleo é ASCII sem acentos (o Liberty Eiffel trata
  strings como bytes); README e página usam o português completo onde
  o formato permite — a página gerada também é ASCII pelo mesmo motivo.
- Hill é mostrado num Pareto puro, onde ele é consistente; em dados
  reais a escolha de k é o problema difícil, e a tabela k=50…400
  ilustra a variância, não um critério de escolha.
- O nível de retorno supõe blocos anuais independentes e clima
  estacionário; com tendência (nível do mar subindo) o "100 anos"
  de hoje não é o de amanhã.

## Licença

MIT © 2026 allyxzs. Veja [LICENSE](LICENSE).
