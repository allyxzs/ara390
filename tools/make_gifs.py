#!/usr/bin/env python3
"""Gera assets/demo.gif e assets/print.png (820x460) da demo real.

Estilo: livro de registro de marés do farol — papel azulado claro,
tinta azul, régua de marégrafo à direita. Sem gradientes nem efeitos.
"""
import subprocess
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

RAIZ = Path(__file__).resolve().parent.parent
LARG, ALT = 820, 460
PAPEL = (244, 246, 248)
TINTA = (22, 50, 79)
AZUL = (29, 78, 137)
CINZA = (122, 138, 153)
VERMELHO = (176, 58, 46)


def fonte(tamanho, negrito=False):
    nomes = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf" if negrito
        else "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    ]
    for nome in nomes:
        try:
            return ImageFont.truetype(nome, tamanho)
        except OSError:
            continue
    return ImageFont.load_default()


def quadro(linhas, destaque=None):
    img = Image.new("RGB", (LARG, ALT), PAPEL)
    d = ImageDraw.Draw(img)
    d.rectangle([14, 14, LARG - 15, ALT - 15], outline=AZUL, width=2)
    d.rectangle([22, 22, LARG - 23, ALT - 23], outline=CINZA, width=1)
    # régua do marégrafo à direita
    d.line([LARG - 52, 70, LARG - 52, ALT - 70], fill=CINZA, width=1)
    for i, rotulo in enumerate(["20", "15", "10"]):
        y = 70 + i * (ALT - 140) // 2
        d.line([LARG - 62, y, LARG - 42, y], fill=CINZA, width=1)
        d.text((LARG - 38, y), rotulo, font=fonte(12), fill=CINZA, anchor="lm")
    d.line([LARG - 64, 70 + (ALT - 140) // 3, LARG - 40, 70 + (ALT - 140) // 3],
           fill=VERMELHO, width=3)
    d.text(((LARG - 60) // 2, 44), "FAROL · LIVRO DE REGISTRO DE MARÉS · ARA 390",
           font=fonte(15), fill=AZUL, anchor="mm")
    d.line([56, 64, LARG - 84, 64], fill=CINZA, width=1)
    y = 84
    for i, linha in enumerate(linhas):
        cor = VERMELHO if i == destaque else TINTA
        f = fonte(14, negrito=linha.startswith("REGISTRO"))
        d.text((52, y), linha, font=f, fill=cor)
        y += 23
        if y > ALT - 52:
            break
    d.text(((LARG - 60) // 2, ALT - 34), "ARA 390 · A maior maré, prevista",
           font=fonte(14), fill=AZUL, anchor="mm")
    return img


def main():
    demo = subprocess.run([str(RAIZ / "bin" / "ara390"), "demo"],
                          capture_output=True, text=True, check=True).stdout
    linhas = [l for l in demo.splitlines() if l.strip()]
    # print.png: primeira página do registro (linhas iniciais da demo)
    quadro(linhas[:14]).save(RAIZ / "assets" / "print.png")
    # demo.gif: páginas revelando os registros, ~15 s no total
    paginas = [linhas[i:i + 13] for i in range(0, len(linhas), 13)]
    quadros = []
    for pagina in paginas:
        for corte in range(2, len(pagina) + 1, 2):
            quadros.append(quadro(pagina[:corte], destaque=corte - 1))
        quadros.append(quadro(pagina))
    duracao = max(300, 15000 // len(quadros))
    quadros[0].save(RAIZ / "assets" / "demo.gif", save_all=True,
                    append_images=quadros[1:], duration=duracao, loop=0)
    print(f"{len(quadros)} quadros, {duracao} ms cada, "
          f"total {len(quadros) * duracao / 1000:.1f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
