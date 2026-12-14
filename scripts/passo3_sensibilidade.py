"""Passo 3 — sensibilidade dos resultados do HEV a detalhes de configuração.

Refaz as árvores NJ da sequência original e das duas codificações em texto,
mudando UM item de cada vez em relação à configuração do BSB:
  - caractere separador ($ -> # ou quebra de linha) e ausência de separador;
  - nível de cada compressor (bzip2 1; zstd 19; brotli 9 e 10; PPMd ordem 8 e 32).
A simetrização pela média está no passo 3c (não recomprime nada).
Demora cerca de 40 minutos com 2 núcleos; por isso não está no rodar_tudo.py.
Saída: saidas/hev/sensibilidade_nj.json  (chave "variação|codificação" -> RF)
"""
import bz2
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import brotli
import numpy as np
import pyppmd
import zstandard

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import codificacao as C  # noqa: E402
import experimento as E  # noqa: E402
import ncd as N  # noqa: E402
import ncdlib as L  # noqa: E402

RAIZ = os.path.dirname(AQUI)
SEQS = E.ler_fasta(os.path.join(RAIZ, "dados", "hev_ictv_48.fasta"))
NOMES = list(SEQS)
ROT = [L.nome_limpo(n) for n in NOMES]
CODS = ["original", "pp_texto", "neutro_texto"]

# nome da variação -> (função que devolve o tamanho comprimido, separador)
VARIACOES = {
    "bzip2_nivel1": (lambda d: len(bz2.compress(d, 1)), b"$"),
    "zstd_nivel19": (lambda d: len(zstandard.ZstdCompressor(level=19).compress(d)), b"$"),
    "brotli_q10": (lambda d: len(brotli.compress(d, quality=10)), b"$"),
    "brotli_q9": (lambda d: len(brotli.compress(d, quality=9)), b"$"),
    "ppmd_ordem8": (lambda d: len(pyppmd.compress(d, max_order=8, mem_size=64 << 20)), b"$"),
    "ppmd_ordem32": (lambda d: len(pyppmd.compress(d, max_order=32, mem_size=64 << 20)), b"$"),
    "zstd_semsep": (N.COMPRESSORES["zstd"], b""),
    "brotli_semsep": (N.COMPRESSORES["brotli"], b""),
}
for _c in N.DO_BSB:
    VARIACOES[f"{_c}_sep_hash"] = (N.COMPRESSORES[_c], b"#")
    VARIACOES[f"{_c}_sep_quebra"] = (N.COMPRESSORES[_c], b"\n")
# as variações de separador só fazem sentido testar na sequência original
SO_ORIGINAL = {k for k in VARIACOES if "_sep_" in k}


def _linha(args):
    var, cod, i = args
    f, sep = VARIACOES[var]
    dados = [C.codificar(SEQS[n], cod) for n in NOMES]
    c = [f(x) for x in dados]
    return i, [0.0 if j == i else (f(dados[i] + sep + dados[j]) - min(c[i], c[j])) / max(c[i], c[j])
               for j in range(len(dados))]


def rf_nj(var, cod, ref):
    M = np.zeros((len(NOMES), len(NOMES)))
    with ProcessPoolExecutor() as ex:
        for i, linha in ex.map(_linha, [(var, cod, i) for i in range(len(NOMES))]):
            M[i] = linha
    return L.rf(ref, L.construir(ROT, N.simetrizar(M), "nj"))[0]


def main():
    ref = L.ler_newick_arquivo(os.path.join(RAIZ, "saidas", "referencia_hev", "arvore_ictv_nj_jc.nwk"))
    out = {}
    for var in VARIACOES:
        for cod in (["original"] if var in SO_ORIGINAL else CODS):
            out[f"{var}|{cod}"] = rf_nj(var, cod, ref)
            print(f"{var:20s} {cod:13s} RF {out[f'{var}|{cod}']}", flush=True)
    with open(os.path.join(RAIZ, "saidas", "hev", "sensibilidade_nj.json"), "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
