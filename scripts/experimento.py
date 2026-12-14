"""experimento.py — roda uma combinação de dataset x codificação x compressor x método.

Para cada combinação:
  1. codifica as sequências (codificacao.py) e calcula a matriz NCD (ncd.py);
     a matriz fica salva e não é recalculada se já existir;
  2. monta a árvore (NJ, UPGMA ou complete linkage, igual ao BSB, via ncdlib);
  3. compara com o gabarito:
       RF e nRF        nº de ramos diferentes (0 = mesma topologia), como no BSB
       RF_suporte      quantos ramos BEM APOIADOS do gabarito (bootstrap >= 70%)
                       a árvore NÃO recuperou (só quando há bootstrap)
       quartetos       fração dos grupos de 4 genomas com arranjo diferente
       spearman        correlação de postos entre a NCD e a distância de
                       referência (contínua: separa casos que o RF empata)
       jackknife       nRF médio tirando um genoma de cada vez (N réplicas,
                       sem recomprimir nada) — mede se o resultado é estável
Todas as árvores são comparadas como não enraizadas.
"""
from __future__ import annotations

import csv
import itertools
import json
import os
import sys
import time

import numpy as np
from Bio import SeqIO
from scipy.stats import spearmanr

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
import codificacao as COD  # noqa: E402
import ncd as NCD  # noqa: E402
import ncdlib as L  # noqa: E402

METODOS = ["nj", "upgma", "complete"]


def ler_fasta(caminho):
    """Retorna {nome: sequência} na ordem do arquivo. O nome é o 1º campo do cabeçalho."""
    return {r.id: str(r.seq).upper() for r in SeqIO.parse(caminho, "fasta")}


def copia_unitaria(x: L.No) -> L.No:
    return L.No(x.nome, 1.0, [copia_unitaria(c) for c in x.filhos])


def distancia_quartetos(t1: L.No, t2: L.No, ordem) -> float:
    """Igual a ncdlib.distancia_quartetos, mas vetorizado (condição dos 4 pontos
    sobre o nº de ramos entre as folhas). Só para árvores binárias."""
    def topologias(t):
        D = L.patristicas(copia_unitaria(t), ordem)
        q = np.array(list(itertools.combinations(range(len(ordem)), 4)))
        a, b, c, d = q.T
        s = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]])
        return np.argmin(s, axis=0)
    return float(np.mean(topologias(t1) != topologias(t2)))


def matriz(dataset, seqs, codificacao, comp, pasta):
    """Lê do disco ou calcula. Devolve (nomes, matriz simetrizada, NCD(x,x) médio)."""
    os.makedirs(pasta, exist_ok=True)
    arq = os.path.join(pasta, f"ncd-{comp}-{codificacao}.txt")
    arq_auto = arq.replace(".txt", ".auto.json")
    nomes = list(seqs)
    if not os.path.exists(arq):
        t0 = time.time()
        dados = [COD.codificar(seqs[n], codificacao) for n in nomes]
        M, auto = NCD.matriz_ncd(dados, comp)
        NCD.salvar_matriz(arq, nomes, M)
        with open(arq_auto, "w") as f:
            json.dump(dict(zip(nomes, auto.round(6).tolist())), f)
        print(f"  [{dataset}] {codificacao:15s} {comp:7s} {time.time() - t0:6.1f} s", flush=True)
    rot, M = L.ler_matriz(arq)
    with open(arq_auto) as f:
        auto = json.load(f)
    return rot, NCD.simetrizar(M), float(np.mean(list(auto.values())))


def avaliar(rot, S, ref, metodo, dist_ref=None, suporte=None, jackknife=True):
    arv = L.construir(rot, S, metodo)
    r, nr = L.rf(ref, arv)
    out = {"RF": r, "nRF": round(nr, 4)}
    if suporte is not None:
        bips = L.bipartições(arv)
        fortes = [b for b, s in suporte.items() if s >= 0.7]
        out["RF_suporte"] = sum(b not in bips for b in fortes)
        out["n_fortes"] = len(fortes)
    out["quartetos"] = round(distancia_quartetos(ref, arv, rot), 4)
    if dist_ref is not None:
        iu = np.triu_indices(len(rot), 1)
        out["spearman"] = round(spearmanr(S[iu], dist_ref[iu]).statistic, 4)
    if jackknife:
        vals = []
        for k in range(len(rot)):
            manter = [i for i in range(len(rot)) if i != k]
            sub = [rot[i] for i in manter]
            a = L.construir(sub, S[np.ix_(manter, manter)], metodo)
            vals.append(L.rf(L.podar(ref, set(sub)), a)[1])
        out["nRF_jack"] = vals
        out["nRF_jack_media"] = round(float(np.mean(vals)), 4)
    return arv, out


def salvar_csv(caminho, linhas, colunas):
    with open(caminho, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=colunas, extrasaction="ignore")
        w.writeheader()
        w.writerows(linhas)
