#!/usr/bin/env python3
"""Despachante web mínimo do ARA 390.

O núcleo matemático é todo em Eiffel (src/ara390.e); este arquivo
só escuta em 127.0.0.1:3900 e repassa as rotas para o executável,
porque o Liberty Eiffel de linha de comando não expõe um servidor
HTTP simples sem bibliotecas de rede adicionais.
"""
import json
import subprocess
import sys
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

RAIZ = Path(__file__).resolve().parent.parent
BIN = RAIZ / "bin" / "ara390"
ROTAS_API = {"resumo", "gev", "retorno", "blocos", "fisher", "gpd", "hill"}
# rota -> (n padrão, n mínimo, n máximo)
PARAMETROS = {"retorno": (100, 2, 10000), "hill": (200, 10, 1000)}


def rodar(*args):
    r = subprocess.run([str(BIN), *args], capture_output=True, text=True,
                       timeout=120)
    return r.stdout


class Manipulador(BaseHTTPRequestHandler):
    def responder(self, codigo, corpo, tipo="application/json; charset=utf-8"):
        dados = corpo.encode("utf-8")
        self.send_response(codigo)
        self.send_header("Content-Type", tipo)
        self.send_header("Content-Length", str(len(dados)))
        self.end_headers()
        self.wfile.write(dados)

    def do_GET(self):
        url = urlparse(self.path)
        if url.path == "/":
            self.responder(200, rodar("pagina"), "text/html; charset=utf-8")
        elif url.path.startswith("/api/"):
            rota = url.path[len("/api/"):]
            if rota not in ROTAS_API:
                self.responder(404, json.dumps({"erro": "rota desconhecida"}))
                return
            padrao, minimo, maximo = PARAMETROS.get(rota, (100, 2, 10000))
            qs = parse_qs(url.query)
            n = qs.get("n", [str(padrao)])[0]
            if not n.isdigit() or not (minimo <= int(n) <= maximo):
                self.responder(400, json.dumps(
                    {"erro": f"n deve ser inteiro entre {minimo} e {maximo}"}))
                return
            self.responder(200, rodar("api", rota, n).strip())
        else:
            self.responder(404, json.dumps({"erro": "rota desconhecida"}))

    def do_POST(self):
        self.responder(405, json.dumps({"erro": "método não permitido"}))

    do_PUT = do_POST
    do_DELETE = do_POST

    def log_message(self, *args):
        pass


if __name__ == "__main__":
    porta = int(sys.argv[1]) if len(sys.argv) > 1 else 3900
    HTTPServer(("127.0.0.1", porta), Manipulador).serve_forever()
