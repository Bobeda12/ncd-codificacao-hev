"""
ncdlib.py — biblioteca da reanálise do artigo BSB 2026 (NCD + filogenia).

Tudo aqui é testado em testes/test_ncdlib.py. Funções:
  - leitura das matrizes NCD do grupo (formato "NCD(a.txt,b.txt)=valor")
  - leitura/escrita de Newick
  - construção de árvores (UPGMA, Complete Linkage, NJ) do MESMO jeito que o
    gerador_arvores.py do Pariz (para reproduzir a Tabela 1)
  - NJ próprio (independente do Biopython) para conferência
  - métricas: RF / nRF, distância de quartetos, CTS (porte fiel do Newick.java),
    distâncias patrísticas, Mantel
"""
from __future__ import annotations

import itertools
import random
import re
from dataclasses import dataclass, field
from io import StringIO

import numpy as np

# ---------------------------------------------------------------------------
# Matrizes
# ---------------------------------------------------------------------------
_PADRAO = re.compile(r"NCD\((.+?)\.txt,(.+?)\.txt\)=(\S+)")


def nome_limpo(n: str) -> str:
    n = n.strip().strip("'").strip('"')
    if n.endswith(".txt"):
        n = n[:-4]
    return n.lower()


def ler_matriz(caminho: str, remover_random: bool = True):
    """Lê a matriz NCD. Retorna (nomes ordenados, matriz NxN crua, sem simetrizar).

    A diagonal fica com o valor do arquivo, se existir (NCD(x,x)); senão 0.
    """
    dist = {}
    nomes = set()
    with open(caminho, encoding="utf-8", errors="replace") as f:
        for linha in f:
            m = _PADRAO.search(linha.strip())
            if not m:
                continue
            a, b, v = nome_limpo(m.group(1)), nome_limpo(m.group(2)), float(m.group(3))
            if remover_random and ("randomfasta" in a or "randomfasta" in b):
                continue
            dist[(a, b)] = v
            nomes.update([a, b])
    nomes = sorted(nomes)
    idx = {n: i for i, n in enumerate(nomes)}
    M = np.full((len(nomes), len(nomes)), np.nan)
    for (a, b), v in dist.items():
        M[idx[a], idx[b]] = v
    for i in range(len(nomes)):
        if np.isnan(M[i, i]):
            M[i, i] = 0.0
    if np.isnan(M).any():
        faltando = [(nomes[i], nomes[j]) for i, j in zip(*np.where(np.isnan(M)))]
        raise ValueError(f"{caminho}: pares faltando: {faltando[:5]}")
    return nomes, M


def simetrizar_como_pariz(M: np.ndarray) -> np.ndarray:
    """Igual ao gerador_arvores.py: zera diagonal e usa min(d_ij, d_ji)."""
    S = M.copy()
    np.fill_diagonal(S, 0.0)
    return np.minimum(S, S.T)


def submatriz(nomes, M, manter):
    idx = [nomes.index(n) for n in manter]
    return list(manter), M[np.ix_(idx, idx)]


# ---------------------------------------------------------------------------
# Árvores (Newick)
# ---------------------------------------------------------------------------
@dataclass(eq=False)
class No:
    nome: str | None = None
    comp: float | None = None
    filhos: list = field(default_factory=list)
    suporte: str | None = None

    def folha(self):
        return not self.filhos

    def folhas(self):
        if self.folha():
            return [self.nome]
        out = []
        for c in self.filhos:
            out.extend(c.folhas())
        return out


def ler_newick(s: str) -> No:
    """Parser de Newick: aceita comprimentos, rótulos internos, aspas e [comentários]."""
    s = re.sub(r"\[[^\]]*\]", "", s)  # tira comentários/anotações do BEAST
    s = "".join(s.split())
    s = s.rstrip(";")
    pos = 0

    def ler_rotulo():
        nonlocal pos
        ini = pos
        while pos < len(s) and s[pos] not in ",():;":
            pos += 1
        return s[ini:pos]

    def ler_comp():
        nonlocal pos
        if pos < len(s) and s[pos] == ":":
            pos += 1
            ini = pos
            while pos < len(s) and s[pos] not in ",();":
                pos += 1
            return float(s[ini:pos])
        return None

    def no():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            filhos = [no()]
            while s[pos] == ",":
                pos += 1
                filhos.append(no())
            assert s[pos] == ")", f"esperava ')' em {pos}"
            pos += 1
            rot = ler_rotulo()
            c = ler_comp()
            return No(None, c, filhos, rot or None)
        rot = ler_rotulo()
        c = ler_comp()
        return No(nome_limpo(rot), c, [])

    raiz = no()
    if pos != len(s):
        raise ValueError(f"lixo após a árvore na posição {pos}: {s[pos:pos+20]}")
    return raiz


def ler_newick_arquivo(caminho: str) -> No:
    with open(caminho, encoding="utf-8") as f:
        return ler_newick(f.read())


def escrever_newick(n: No, com_comp: bool = False) -> str:
    def rec(x):
        if x.folha():
            t = x.nome
        else:
            t = "(" + ",".join(rec(c) for c in x.filhos) + ")"
        if com_comp and x.comp is not None:
            t += f":{x.comp:.10f}"
        return t

    return rec(n) + ";"


def podar(n: No, manter: set) -> No | None:
    """Mantém só as folhas em `manter`, removendo nós de grau 1 (soma comprimentos)."""
    if n.folha():
        return No(n.nome, n.comp, []) if n.nome in manter else None
    filhos = [c for c in (podar(c, manter) for c in n.filhos) if c is not None]
    if not filhos:
        return None
    if len(filhos) == 1:
        f = filhos[0]
        if n.comp is not None or f.comp is not None:
            f.comp = (n.comp or 0.0) + (f.comp or 0.0)
        return f
    return No(None, n.comp, filhos, n.suporte)


# ---------------------------------------------------------------------------
# Bipartições, RF, quartetos
# ---------------------------------------------------------------------------
def bipartições(raiz: No, taxa=None) -> set:
    """Conjunto de bipartições NÃO triviais (árvore tratada como não enraizada).

    Cada bipartição é representada pelo lado que NÃO contém o menor táxon.
    """
    taxa = frozenset(taxa or raiz.folhas())
    ancora = min(taxa)
    n = len(taxa)
    out = set()

    def rec(x):
        if x.folha():
            return frozenset([x.nome])
        acc = frozenset()
        for c in x.filhos:
            acc |= rec(c)
        if 2 <= len(acc) <= n - 2:
            lado = acc if ancora not in acc else taxa - acc
            out.add(lado)
        return acc

    rec(raiz)
    return out


def rf(t1: No, t2: No):
    """Retorna (RF, nRF) com nRF = RF / (2(N-3)), como no artigo."""
    taxa = set(t1.folhas())
    assert taxa == set(t2.folhas()), "conjuntos de táxons diferentes"
    b1, b2 = bipartições(t1, taxa), bipartições(t2, taxa)
    d = len(b1 ^ b2)
    return d, d / (2 * (len(taxa) - 3))


def _topologia_quarteto(bips, a, b, c, d):
    """0: ab|cd, 1: ac|bd, 2: ad|bc, -1: não resolvido."""
    for lado in bips:
        ia, ib, ic, id_ = a in lado, b in lado, c in lado, d in lado
        s = ia + ib + ic + id_
        if s != 2:
            continue
        if ia == ib:
            return 0
        if ia == ic:
            return 1
        return 2
    return -1


def distancia_quartetos(t1: No, t2: No) -> float:
    """Fração dos C(N,4) quartetos com topologia diferente nas duas árvores."""
    taxa = sorted(t1.folhas())
    assert set(taxa) == set(t2.folhas())
    b1, b2 = bipartições(t1, taxa), bipartições(t2, taxa)
    dif = tot = 0
    for q in itertools.combinations(taxa, 4):
        tot += 1
        if _topologia_quarteto(b1, *q) != _topologia_quarteto(b2, *q):
            dif += 1
    return dif / tot


def eh_binaria(raiz: No, enraizada=True) -> bool:
    def rec(x, topo):
        if x.folha():
            return True
        k = len(x.filhos)
        ok = k == 2 or (not enraizada and topo and k == 3)
        return ok and all(rec(c, False) for c in x.filhos)

    return rec(raiz, True)


# ---------------------------------------------------------------------------
# Distâncias patrísticas
# ---------------------------------------------------------------------------
def patristicas(raiz: No, ordem):
    """Matriz de distâncias patrísticas (soma dos comprimentos de ramo)."""
    prof = {}
    caminho = {}

    def rec(x, d, anc):
        anc = anc + [id(x)]
        if x.folha():
            prof[x.nome] = d
            caminho[x.nome] = anc
        for c in x.filhos:
            rec(c, d + (c.comp or 0.0), anc)

    profs_no = {}

    def rec2(x, d):
        profs_no[id(x)] = d
        for c in x.filhos:
            rec2(c, d + (c.comp or 0.0))

    rec(raiz, 0.0, [])
    rec2(raiz, 0.0)
    n = len(ordem)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            a, b = caminho[ordem[i]], caminho[ordem[j]]
            k = 0
            while k < min(len(a), len(b)) and a[k] == b[k]:
                k += 1
            mrca = a[k - 1]
            D[i, j] = D[j, i] = prof[ordem[i]] + prof[ordem[j]] - 2 * profs_no[mrca]
    return D


# ---------------------------------------------------------------------------
# Construção de árvores — igual ao pipeline do Pariz
# ---------------------------------------------------------------------------
def _scipy_para_no(no_sc, nomes):
    if no_sc.is_leaf():
        return No(nomes[no_sc.id], None, [])
    e, d = no_sc.get_left(), no_sc.get_right()
    ne, nd = _scipy_para_no(e, nomes), _scipy_para_no(d, nomes)
    ne.comp = max((no_sc.dist - e.dist) / 2, 0.0)
    nd.comp = max((no_sc.dist - d.dist) / 2, 0.0)
    return No(None, None, [ne, nd])


def arvore_hierarquica(nomes, D, metodo: str) -> No:
    from scipy.cluster.hierarchy import average, complete, to_tree
    from scipy.spatial.distance import squareform

    cond = squareform(D, force="tovector", checks=False)
    Z = {"upgma": average, "complete": complete}[metodo](cond)
    return _scipy_para_no(to_tree(Z), nomes)


def arvore_nj_biopython(nomes, D) -> No:
    """Exatamente como gerador_arvores.py (Biopython DistanceTreeConstructor.nj)."""
    from Bio import Phylo
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

    n = len(nomes)
    tri = [D[i, : i + 1].tolist() for i in range(n)]
    arv = DistanceTreeConstructor().nj(DistanceMatrix(list(nomes), tri))
    h = StringIO()
    Phylo.write(arv, h, "newick")
    return ler_newick(h.getvalue().strip())


def arvore_nj_propria(nomes, D) -> No:
    """NJ de Saitou & Nei (1987) / Studier & Keppler (1988), implementação independente.

    Desempate: menor índice (i, j). Retorna árvore não enraizada (raiz com 3 filhos).
    """
    nos = [No(n, None, []) for n in nomes]
    D = np.array(D, dtype=float)
    ativos = list(range(len(nomes)))
    while len(ativos) > 3:
        m = len(ativos)
        sub = D[np.ix_(ativos, ativos)]
        r = sub.sum(axis=1)
        Q = (m - 2) * sub - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        a, b = np.unravel_index(np.argmin(Q), Q.shape)
        if a > b:
            a, b = b, a
        i, j = ativos[a], ativos[b]
        li = 0.5 * D[i, j] + (r[a] - r[b]) / (2 * (m - 2))
        lj = D[i, j] - li
        nos[i].comp, nos[j].comp = li, lj
        novo = No(None, None, [nos[i], nos[j]])
        k = len(nos)
        nos.append(novo)
        nd = np.zeros((k + 1, k + 1))
        nd[:k, :k] = D
        for t in ativos:
            if t in (i, j):
                continue
            nd[k, t] = nd[t, k] = 0.5 * (D[i, t] + D[j, t] - D[i, j])
        D = nd
        ativos = [t for t in ativos if t not in (i, j)] + [k]
    a, b, c = ativos
    la = 0.5 * (D[a, b] + D[a, c] - D[b, c])
    lb = 0.5 * (D[a, b] + D[b, c] - D[a, c])
    lc = 0.5 * (D[a, c] + D[b, c] - D[a, b])
    nos[a].comp, nos[b].comp, nos[c].comp = la, lb, lc
    return No(None, None, [nos[a], nos[b], nos[c]])


def construir(nomes, D, metodo: str) -> No:
    if metodo in ("upgma", "complete"):
        return arvore_hierarquica(nomes, D, metodo)
    if metodo == "nj":
        return arvore_nj_biopython(nomes, D)
    raise ValueError(metodo)


# ---------------------------------------------------------------------------
# Enraizamento (para estudar a dependência do CTS em relação à raiz)
# ---------------------------------------------------------------------------
def _para_grafo(raiz: No):
    adj = {}

    def rec(x, pai):
        adj.setdefault(id(x), (x, []))
        if pai is not None:
            adj[id(x)][1].append(pai)
            adj[id(pai)][1].append(x)
        for c in x.filhos:
            rec(c, x)

    rec(raiz, None)
    return adj


def enraizar_na_aresta(raiz: No, lado: frozenset) -> No:
    """Reenraiza a árvore (topologia) na aresta que separa `lado` do resto."""
    adj = _para_grafo(raiz)
    folhas_de = {}
    todos = frozenset(raiz.folhas())

    # acha a aresta (u, v) com folhas abaixo de v (vista a partir de u) == lado
    def folhas_vistas(v, u):
        x = adj[id(v)][0]
        if x.folha():
            return frozenset([x.nome])
        acc = frozenset()
        for w in adj[id(v)][1]:
            if w is u:
                continue
            acc |= folhas_vistas(w, v)
        return acc

    alvo = None
    for k, (x, viz) in adj.items():
        for y in viz:
            f = folhas_vistas(y, x)
            if f == lado or f == todos - lado:
                alvo = (x, y) if f == lado else (y, x)
                break
        if alvo:
            break
    if alvo is None:
        raise ValueError("lado não corresponde a nenhuma aresta")
    u, v = alvo

    def construir_de(v, u):
        x = adj[id(v)][0]
        if x.folha():
            return No(x.nome, None, [])
        filhos = [construir_de(w, v) for w in adj[id(v)][1] if w is not u]
        if len(filhos) == 1:
            return filhos[0]
        return No(None, None, filhos)

    return No(None, None, [construir_de(v, u), construir_de(u, v)])


# ---------------------------------------------------------------------------
# CTS — porte fiel do Newick.java (compareTrees)
# ---------------------------------------------------------------------------
class _CNo:
    __slots__ = ("nome", "filhos", "altura")

    def __init__(self, nome=None, filhos=None):
        self.nome = nome
        self.filhos = filhos or []
        self.altura = -1

    def rotulos(self):
        if not self.filhos:
            return {self.nome} if self.nome else set()
        s = set()
        for c in self.filhos:
            s |= c.rotulos()
        return s

    def preencher(self):
        self.altura = 0
        for c in self.filhos:
            self.altura = max(self.altura, 1 + c.preencher())
        return self.altura

    def subarvores(self, h, out):
        if self.altura < h:
            return
        if self.altura == h:
            out.append(self)
        else:
            for c in self.filhos:
                c.subarvores(h, out)


def _para_cno(x: No) -> _CNo:
    if x.folha():
        return _CNo(x.nome)
    return _CNo(None, [_para_cno(c) for c in x.filhos])


def cts(ref: No, alvo: No, embaralhar: random.Random | None = None) -> float:
    """Custom Topological Score — tradução linha a linha de Newick.compareTrees.

    Diferenças em relação ao porte do Pariz (metricas.py) que reproduzem o Java:
      * altura2 pode ser 0 (o Java não pula esse caso);
      * depois de um casamento, o laço sobre st1 continua (o Java só sai do laço j).
    `embaralhar`: se dado, embaralha a ordem dos conjuntos de sub-árvores, imitando
    a ordem arbitrária do HashSet do Java (para testar se o resultado depende disso).
    """
    t1, t2 = _para_cno(ref), _para_cno(alvo)
    t1.preencher()
    t2.preencher()
    if t1.rotulos() != t2.rotulos():
        raise ValueError("conjuntos de táxons diferentes")
    diff = 0.0
    guarda = 0
    while t1.altura > 0:
        guarda += 1
        if guarda > 10_000:
            raise RuntimeError("CTS não convergiu")
        mudou_algo = False
        for soma in range(2, t1.altura + t2.altura + 1):
            mudou = False
            for h1 in range(soma, 0, -1):
                h2 = soma - h1
                st1, st2 = [], []
                t1.subarvores(h1, st1)
                t2.subarvores(h2, st2)
                if embaralhar is not None:
                    embaralhar.shuffle(st1)
                    embaralhar.shuffle(st2)
                for a in st1:
                    ra = a.rotulos()
                    for j, b in enumerate(st2):
                        if b is None:
                            continue
                        if ra == b.rotulos():
                            diff += soma / 2.0 - 1
                            m = min(ra)
                            a.filhos, a.nome = [], m
                            m2 = min(b.rotulos())
                            b.filhos, b.nome = [], m2
                            st2[j] = None
                            mudou = True
                            break
                if mudou:
                    t1.preencher()
                    t2.preencher()
                    break
            if mudou:
                mudou_algo = True
                break
        if not mudou_algo:
            # o Java entraria em laço infinito aqui; nunca deve acontecer
            raise RuntimeError("CTS travou: nenhuma sub-árvore em comum")
    return diff


def cts_pariz(ref: No, alvo: No) -> float:
    """Porte do metricas.py do Pariz (pula h2<=0 e para no 1º casamento)."""
    t1, t2 = _para_cno(ref), _para_cno(alvo)
    t1.preencher()
    t2.preencher()
    diff = 0.0
    while t1.altura > 0:
        change = False
        for soma in range(2, t1.altura + t2.altura + 1):
            for h1 in range(soma, 0, -1):
                h2 = soma - h1
                if h2 <= 0:
                    continue
                st1, st2 = [], []
                t1.subarvores(h1, st1)
                t2.subarvores(h2, st2)
                for a in st1:
                    for j, b in enumerate(st2):
                        if b is None:
                            continue
                        ra = a.rotulos()
                        if ra == b.rotulos():
                            diff += soma / 2.0 - 1.0
                            m2 = min(b.rotulos())
                            a.filhos, a.nome = [], min(ra)
                            b.filhos, b.nome = [], m2
                            st2[j] = None
                            change = True
                            break
                    if change:
                        break
                if change:
                    t1.preencher()
                    t2.preencher()
                    break
            if change:
                break
        if not change:
            break
    return diff


# ---------------------------------------------------------------------------
# Estatística
# ---------------------------------------------------------------------------
def mantel(A: np.ndarray, B: np.ndarray, n_perm=9999, metodo="spearman", rng=None):
    """Teste de Mantel (unicaudal, correlação positiva). Retorna (r, p)."""
    from scipy.stats import pearsonr, spearmanr

    rng = rng or np.random.default_rng(0)
    n = A.shape[0]
    iu = np.triu_indices(n, 1)
    f = (lambda x, y: spearmanr(x, y)[0]) if metodo == "spearman" else (lambda x, y: pearsonr(x, y)[0])
    a = A[iu]
    r0 = f(a, B[iu])
    cont = 0
    for _ in range(n_perm):
        p = rng.permutation(n)
        if f(a, B[np.ix_(p, p)][iu]) >= r0:
            cont += 1
    return r0, (cont + 1) / (n_perm + 1)


def cts_java(ref: No, alvo: No, jar: str) -> float:
    """Roda o Newick.jar original do orientador (só topologia, sem comprimentos)."""
    import os
    import subprocess
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        p1, p2 = os.path.join(d, "a.nwk"), os.path.join(d, "b.nwk")
        open(p1, "w").write(escrever_newick(ref))
        open(p2, "w").write(escrever_newick(alvo))
        env = dict(os.environ, JAVA_TOOL_OPTIONS="")
        out = subprocess.run(["java", "-jar", jar, p1, p2], capture_output=True, text=True,
                             timeout=120, env=env).stdout
    m = re.search(r"diff=([0-9.]+)", out)
    if not m:
        raise RuntimeError("Newick.jar falhou:\n" + out[-500:])
    return float(m.group(1))
