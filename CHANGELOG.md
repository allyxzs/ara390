# Changelog

## 1.0.0 — 2026-12-13

- Primeira versão do ARA 390, agente de valores extremos em Eiffel.
- GEV nos três tipos (Weibull, Gumbel, Fréchet) com quantis e teto
  finito, e nível de retorno de 10 a 500 anos.
- Máximos de blocos simulados (50 anos × 365 dias, semente 390) com
  ajuste Gumbel pelo método dos momentos.
- Fisher–Tippett nos três domínios de atração (exponencial, uniforme
  e Pareto) com valores exatos convergindo aos limites.
- Excedências POT com Pareto generalizada (GPD) e nível de retorno POT.
- Estimador de Hill em Pareto(α=2) simulado (n=2000, semente 390).
- CLI, página em estilo de livro de registro de marés e API JSON em
  127.0.0.1:3900.
- 72 verificações internas em Eiffel e testes de integração.
