#!/bin/sh
# Testes de integração do ARA 390.
set -eu
cd "$(dirname "$0")/.."
falhas=0
total=0
conferir() {
    total=$((total + 1))
    if [ "$1" = "$2" ]; then
        :
    else
        falhas=$((falhas + 1))
        echo "FALHOU: $3 (esperado [$2], obtido [$1])"
    fi
}
contem() {
    total=$((total + 1))
    case "$1" in
        *"$2"*) : ;;
        *) falhas=$((falhas + 1)); echo "FALHOU: $3 não contém [$2]" ;;
    esac
}

conferir "$(./bin/ara390 --version)" "ARA 390 1.0.0" "versão"
demo=$(./bin/ara390 demo)
contem "$demo" "q99 25.093653" "demo GEV Frechet"
contem "$demo" "teto finito: mu-sigma/xi = 20.000000" "demo teto Weibull"
contem "$demo" "25.093653 (Frechet)" "demo retorno 100"
contem "$demo" "Media dos maximos anuais: 6.530606" "demo blocos"
contem "$demo" "mu=5.975304" "demo ajuste Gumbel"
contem "$demo" "n=1000: 0.367695" "demo Fisher-Tippett"
contem "$demo" "P(X > u+3 | X > u) = 0.197531" "demo GPD"
contem "$demo" "de 100 anos = 25.832816" "demo POT"
contem "$demo" "k=200: xi=0.512021" "demo Hill"
contem "$(./bin/ara390 gev)" "mediana 10.733026" "gev"
contem "$(./bin/ara390 retorno 100)" "xi= 0.2 (Frechet): 25.093653" "retorno 100"
contem "$(./bin/ara390 blocos)" "sigma=0.962036" "blocos"
contem "$(./bin/ara390 fisher)" "n=10000: 0.778798" "fisher"
contem "$(./bin/ara390 gpd)" "Excesso medio" "gpd"
contem "$(./bin/ara390 hill 200)" "xi estimado = 0.512021" "hill 200"
contem "$(./bin/ara390 api resumo)" '"linguagem":"Eiffel"' "api resumo"
contem "$(./bin/ara390 api retorno 100)" '"xi_0_2":25.093653' "api retorno"
contem "$(./bin/ara390 api hill 200)" '"xi":0.512021' "api hill"
contem "$(./bin/ara390 api gpd)" '"retorno_pot_100":25.832816' "api gpd"
contem "$(./bin/ara390 pagina)" "LIVRO DE REGISTRO DE MARES" "página"
contem "$(./bin/ara390 ajuda)" "grafico" "ajuda"

# grafico.svg gerado pelo núcleo deve ser byte-idêntico ao versionado
./bin/ara390 grafico > /tmp/ara390-grafico-teste.svg
total=$((total + 1))
if ! cmp -s /tmp/ara390-grafico-teste.svg assets/grafico.svg; then
    falhas=$((falhas + 1)); echo "FALHOU: grafico.svg difere do gerado"
fi

# testes internos em Eiffel (72 verificações)
./bin/ara390 testes > /tmp/ara390-testes-teste.txt
contem "$(cat /tmp/ara390-testes-teste.txt)" "72/72" "testes Eiffel"

echo "Integração: $((total - falhas))/$total passaram"
[ "$falhas" -eq 0 ]
