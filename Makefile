# Makefile do ARA 390 - Valores extremos em Eiffel.

.PHONY: build test demo grafico serve clean

build:
	./bin/ara390 --version

test:
	sh tests/testes.sh

demo:
	./bin/ara390 demo

grafico:
	./bin/ara390 grafico > assets/grafico.svg

serve:
	python3 src/web.py 3900

clean:
	rm -rf build
