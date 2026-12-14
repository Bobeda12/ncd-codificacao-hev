"""Passo 3c — RF (NJ) das matrizes do HEV simetrizadas pela MÉDIA, em vez do mínimo.

Não recomprime nada: lê as matrizes cruas de saidas/hev/matrizes.
Saída: saidas/hev/sensibilidade_simetrizacao_nj.json
"""
import glob
import json
import os
import sys

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import ncdlib as L  # noqa: E402

RAIZ = os.path.dirname(AQUI)
ref = L.ler_newick_arquivo(os.path.join(RAIZ, "saidas", "referencia_hev", "arvore_ictv_nj_jc.nwk"))
out = {}
for a in sorted(glob.glob(os.path.join(RAIZ, "saidas", "hev", "matrizes", "ncd-*.txt"))):
    comp, cod = os.path.basename(a)[4:-4].split("-")
    rot, M = L.ler_matriz(a)
    S = (M + M.T) / 2
    np.fill_diagonal(S, 0)
    out[f"{comp}|{cod}"] = L.rf(ref, L.construir(rot, S, "nj"))[0]
    print(f"{cod:13s} {comp:7s} RF {out[f'{comp}|{cod}']}")
with open(os.path.join(RAIZ, "saidas", "hev", "sensibilidade_simetrizacao_nj.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, indent=1)
