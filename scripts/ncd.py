"""ncd.py — compressores e matrizes NCD.

Os compressores e parâmetros são os mesmos do compressor.py do Pariz (modo
linear_puro, que gerou o artigo do BSB):
    bzip2  nível 9 (o Pariz chamava o bzip2 externo, que usa -9 por padrão
           e a mesma libbzip2 do módulo bz2 do Python)
    zstd   nível 22
    brotli qualidade 11
    PPMd   ordem 16, 64 MB de memória
Também ficam disponíveis lzma e gzip, só para a calibração com o snacc.

NCD(x, y) = (C(x$y) - min(C(x), C(y))) / max(C(x), C(y)), com '$' como
separador, como no Pariz. Nas codificações em bits (pp_bits, neutro_bits), o
'$' (byte 0x24 = 0010 0100) coincide com o par "CG" do código neutro; por isso,
nelas, o separador é o byte 0xAA (1010 1010), que não existe em nenhum dos dois
alfabetos de 4 bits. A matriz é calculada nos dois sentidos (x$y e y$x)
e simetrizada por min(d_ij, d_ji), com diagonal zero (igual ao Pariz).
"""
from __future__ import annotations

import bz2
import gzip
import lzma
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import brotli
import pyppmd
import zstandard

SEP = b"$"
SEP_BITS = b"\xaa"


def separador(codificacao: str) -> bytes:
    """Separador usado entre x e y: '$' (como no BSB) ou 0xAA nas formas em bits."""
    return SEP_BITS if codificacao.endswith("_bits") else SEP


def _zstd(d: bytes) -> int:
    return len(zstandard.ZstdCompressor(level=22).compress(d))


COMPRESSORES = {
    "bzip2": lambda d: len(bz2.compress(d, compresslevel=9)),
    "zstd": _zstd,
    "brotli": lambda d: len(brotli.compress(d, quality=11)),
    "ppmd": lambda d: len(pyppmd.compress(d, max_order=16, mem_size=64 << 20)),
    # só para a calibração com o snacc:
    "lzma": lambda d: len(lzma.compress(d)),
    "gzip": lambda d: len(gzip.compress(d, compresslevel=9, mtime=0)),
}
DO_BSB = ["bzip2", "zstd", "brotli", "ppmd"]


def ncd(cx: int, cy: int, cxy: int) -> float:
    return (cxy - min(cx, cy)) / max(cx, cy)


def _linha(args):
    """Calcula C(x_i $ x_j) para todo j (uma linha da matriz)."""
    comp, dados, i, sep = args
    f = COMPRESSORES[comp]
    return i, [f(dados[i] + sep + dados[j]) if j != i else 0 for j in range(len(dados))]


def matriz_ncd(dados: list[bytes], comp: str, processos: int | None = None, sep: bytes = SEP):
    """Retorna (matriz crua NxN, NCD(x,x) de cada sequência).

    A matriz crua tem d_ij = NCD(x_i, x_j) calculado com x_i primeiro.
    """
    f = COMPRESSORES[comp]
    c = [f(x) for x in dados]
    n = len(dados)
    cxy = np.zeros((n, n))
    processos = processos or os.cpu_count() or 1
    with ProcessPoolExecutor(processos) as ex:
        for i, linha in ex.map(_linha, [(comp, dados, i, sep) for i in range(n)]):
            cxy[i] = linha
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                M[i, j] = ncd(c[i], c[j], cxy[i, j])
    auto = np.array([ncd(c[i], c[i], f(dados[i] + sep + dados[i])) for i in range(n)])
    return M, auto


def simetrizar(M: np.ndarray) -> np.ndarray:
    S = np.minimum(M, M.T)
    np.fill_diagonal(S, 0.0)
    return S


def salvar_matriz(caminho: str, nomes, M: np.ndarray) -> None:
    """Formato do Pariz: uma linha 'NCD(a.txt,b.txt)=valor' por par."""
    with open(caminho, "w", encoding="utf-8", newline="\n") as f:
        for i, a in enumerate(nomes):
            for j, b in enumerate(nomes):
                f.write(f"NCD({a}.txt,{b}.txt)={M[i, j]:.6f}\n")
