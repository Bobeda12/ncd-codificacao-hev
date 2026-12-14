"""Passo 3 — sensibilidade dos resultados do HEV a detalhes de configuração.

Refaz as árvores NJ da sequência original e das duas codificações em texto,
mudando UM item de cada vez em relação à configuração do BSB:
  - caractere separador ($ -> # ou quebra de linha; só na sequência original);
  - ausência de separador (os 4 compressores);
  - nível de cada compressor (bzip2 1; zstd 19; brotli 9 e 10; PPMd ordem 8, 32 e 64);
  - genomas sem a cauda poli-A final (os 4 compressores).
Também guarda a NCD média de cada genoma contra ele mesmo (NCD_xx).
A simetrização pela média está no passo 3c (não recomprime nada).

Ordem dos genomas: a mesma do resto do pipeline (ordem alfabética dos nomes,
como em ncdlib.ler_matriz), para que o desempate do NJ seja o mesmo.
Demora cerca de 30 minutos com 2 núcleos; por isso não está no rodar_tudo.py.
Saída: saidas/hev/sensibilidade_nj.json
        {"variação|codificação": {"RF": ..., "NCD_xx": ...}}
"""
import bz2
import json
import os
import re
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
_SEQS = E.ler_fasta(os.path.join(RAIZ, "dados", "hev_ictv_48.fasta"))
NOMES = sorted(_SEQS, key=L.nome_limpo)            # mesma ordem de ncdlib.ler_matriz
ROT = [L.nome_limpo(n) for n in NOMES]
SEQS = [_SEQS[n] for n in NOMES]
SEQS_SEM_POLIA = [re.sub(r"A{5,}$", "", s) for s in SEQS]   # tira só caudas de 5+ A
CODS = ["original", "pp_texto", "neutro_texto"]

# nome da variação -> (função de tamanho comprimido, separador, sem poli-A?)
VARIACOES = {
    "bzip2_nivel1": (lambda d: len(bz2.compress(d, 1)), b"$", False),
    "zstd_nivel19": (lambda d: len(zstandard.ZstdCompressor(level=19).compress(d)), b"$", False),
    "brotli_q10": (lambda d: len(brotli.compress(d, quality=10)), b"$", False),
    "brotli_q9": (lambda d: len(brotli.compress(d, quality=9)), b"$", False),
    "ppmd_ordem8": (lambda d: len(pyppmd.compress(d, max_order=8, mem_size=64 << 20)), b"$", False),
    "ppmd_ordem32": (lambda d: len(pyppmd.compress(d, max_order=32, mem_size=64 << 20)), b"$", False),
    "ppmd_ordem64": (lambda d: len(pyppmd.compress(d, max_order=64, mem_size=64 << 20)), b"$", False),
}
for _c in N.DO_BSB:
    VARIACOES[f"{_c}_semsep"] = (N.COMPRESSORES[_c], b"", False)
    VARIACOES[f"{_c}_sem_poliA"] = (N.COMPRESSORES[_c], b"$", True)
    VARIACOES[f"{_c}_sep_hash"] = (N.COMPRESSORES[_c], b"#", False)
    VARIACOES[f"{_c}_sep_quebra"] = (N.COMPRESSORES[_c], b"\n", False)
SO_ORIGINAL = {k for k in VARIACOES if "_sep_" in k}   # trocar o caractere: só na original


def _linha(args):
    """Uma linha da matriz: C(x_i sep x_j) para todo j. Recebe os dados já codificados."""
    var, dados, i = args
    f, sep, _ = VARIACOES[var]
    return i, [0 if j == i else f(dados[i] + sep + dados[j]) for j in range(len(dados))]


def rodar(var, cod, ref):
    f, sep, sem_polia = VARIACOES[var]
    dados = [C.codificar(s, cod) for s in (SEQS_SEM_POLIA if sem_polia else SEQS)]
    c = [f(x) for x in dados]                                 # C(x) calculado uma vez só
    n = len(dados)
    cxy = np.zeros((n, n))
    with ProcessPoolExecutor() as ex:
        for i, linha in ex.map(_linha, [(var, dados, i) for i in range(n)]):
            cxy[i] = linha
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                M[i, j] = N.ncd(c[i], c[j], cxy[i, j])
    auto = float(np.mean([N.ncd(c[i], c[i], f(dados[i] + sep + dados[i])) for i in range(n)]))
    rf = L.rf(ref, L.construir(ROT, N.simetrizar(M), "nj"))[0]
    return {"RF": int(rf), "NCD_xx": round(auto, 4)}


def main():
    ref = L.ler_newick_arquivo(os.path.join(RAIZ, "saidas", "referencia_hev", "arvore_ictv_nj_jc.nwk"))
    out = {}
    for var in VARIACOES:
        for cod in (["original"] if var in SO_ORIGINAL else CODS):
            out[f"{var}|{cod}"] = rodar(var, cod, ref)
            print(f"{var:20s} {cod:13s} {out[f'{var}|{cod}']}", flush=True)
    with open(os.path.join(RAIZ, "saidas", "hev", "sensibilidade_nj.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
