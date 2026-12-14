import os
AQUI=os.path.dirname(os.path.abspath(__file__)); RAIZ=os.path.dirname(AQUI); os.chdir(AQUI)
import pandas as pd, json
r=pd.read_csv(os.path.join(RAIZ,'saidas/hev/resultados.csv'))
d=pd.read_csv(os.path.join(RAIZ,'saidas/dengue/resultados.csv')); d['RF']=d['RF'].astype(int)
c=pd.read_csv(os.path.join(RAIZ,'saidas/hev/comparacoes_pareadas.csv'))
ordem=['original','pp_texto','neutro_texto','pp_bits','neutro_bits']
rot={'original':'Original','pp_texto':'PP, texto','neutro_texto':'Neutro, texto','pp_bits':'PP, binário','neutro_bits':'Neutro, binário'}
comps=['bzip2','zstd','brotli','ppmd']; cn={'bzip2':'bzip2','zstd':'zstd','brotli':'brotli','ppmd':'PPMd','lzma':'lzma','gzip':'gzip'}
mn={'nj':'NJ','upgma':'UPGMA','complete':'Complete'}
def piv(df,met,col,fmt=str,cs=comps):
    return df[df.metodo==met].pivot(index='codificacao',columns='compressor',values=col).loc[ordem,cs].map(fmt)
def tab(nome,col,fmt=str,df=r,mets=('nj','upgma','complete')):
    L=[]
    for m in mets:
        p=piv(df,m,col,fmt)
        for k,o in enumerate(ordem):
            pre=f'\\multirow{{5}}{{*}}{{{mn[m]}}}' if k==0 else ''
            L.append(f'{pre} & {rot[o]} & '+' & '.join(p.loc[o])+r' \\')
        L.append(r'\midrule' if m!=mets[-1] else '')
    open(nome,'w',encoding='utf-8').write('\n'.join(L))
tab('t_rf.tex','RF')
tab('t_fortes.tex','RF_suporte')
tab('t_quart.tex','quartetos',lambda v:f'{v:.3f}'.replace('.',','))
tab('t_jack.tex','nRF_jack_media',lambda v:f'{v:.3f}'.replace('.',','))
# NCD_xx: não depende do método
L=[]
for o in ordem:
    s=r[(r.metodo=='nj')&(r.codificacao==o)].set_index('compressor')
    L.append(f'{rot[o]} & '+' & '.join(f"{s.loc[k,'NCD_xx']:.3f}".replace('.',',') for k in comps)+r' \\')
open('t_ncdxx.tex','w',encoding='utf-8').write('\n'.join(L))
# dengue
L=[]
for m in ['nj','upgma','complete']:
    p=piv(d,m,'RF',lambda v:str(int(v)))
    for k,o in enumerate(ordem):
        pre=f'\\multirow{{5}}{{*}}{{{mn[m]}}}' if k==0 else ''
        L.append(f'{pre} & {rot[o]} & '+' & '.join(p.loc[o])+r' \\')
    if m!='complete': L.append(r'\midrule')
open('t_dengue.tex','w',encoding='utf-8').write('\n'.join(L))
dd=d[(d.codificacao=='original')&(d.metodo=='nj')].set_index('compressor')
open('t_dengue_cal.tex','w',encoding='utf-8').write(' & '.join(str(dd.loc[k,'RF']) for k in ['bzip2','zstd','brotli','ppmd','lzma','gzip'])+r' \\')
# pareadas
L=[]
for (a,b),g in c.groupby(['codificacao','contra'],sort=False):
    for k,(_,x) in enumerate(g.iterrows()):
        pre=f'\\multirow{{12}}{{*}}{{\\shortstack{{{rot[a]}\\\\vs.\\\\{rot[b]}}}}}' if k==0 else ''
        L.append(f"{pre} & {cn[x.compressor]} & {mn[x.metodo]} & {x.RF_codificacao} & {x.RF_contra} & {x.replicas_melhor} & {x.replicas_igual} & {x.replicas_pior}"+r' \\')
    L.append(r'\midrule')
open('t_pares.tex','w',encoding='utf-8').write('\n'.join(L[:-1]))
# resumo pares principais
L=[r'\begin{table}[H]\centering',r'\caption{HEV: código PP contra o código neutro, na mesma forma de gravação. Contagem das 48 réplicas do \emph{jackknife} em que o PP teve RF menor / igual / maior que o neutro. Entre parênteses, o RF das árvores completas (PP; neutro).}',r'\label{tab:resumo-pares}',r'\begin{tabular}{llccc}',r'\toprule',r'Forma & Compressor & NJ & UPGMA & Complete \\',r'\midrule']
for a,b,forma in [('pp_texto','neutro_texto','Texto'),('pp_bits','neutro_bits','Binário')]:
    for k,comp in enumerate(comps):
        cells=[]
        for m in ['nj','upgma','complete']:
            x=c[(c.codificacao==a)&(c.contra==b)&(c.compressor==comp)&(c.metodo==m)].iloc[0]
            cells.append(f'{x.replicas_melhor} / {x.replicas_igual} / {x.replicas_pior} ({x.RF_codificacao}; {x.RF_contra})')
        L.append((f'\\multirow{{4}}{{*}}{{{forma}}}' if k==0 else '')+f' & {cn[comp]} & '+' & '.join(cells)+r' \\')
    if forma=='Texto': L.append(r'\midrule')
L+= [r'\bottomrule',r'\end{tabular}',r'\end{table}']
open('t_resumo_pares.tex','w',encoding='utf-8').write('\n'.join(L))
# ---------------- números do passo 4 e do passo 3 ----------------
import sys
sys.path.insert(0, os.path.join(RAIZ, 'scripts'))
import codificacao as C, experimento as E  # noqa: E402
V = json.load(open(os.path.join(RAIZ, 'saidas/verificacoes.json'), encoding='utf-8'))


def br(x, d=1):
    return f'{x:.{d}f}'.replace('.', ',')


# deslocamento
L = [r'\begin{table}[H]\centering',
     r'\caption{NCD entre o genoma 1a (M73218) e ele mesmo sem a primeira base (1) ou sem as duas primeiras (2).}',
     r'\label{tab:desloc}', r'\begin{tabular}{lcccccccc}', r'\toprule',
     r' & \multicolumn{2}{c}{bzip2} & \multicolumn{2}{c}{zstd} & \multicolumn{2}{c}{brotli} & \multicolumn{2}{c}{PPMd} \\',
     r'Codificação & 1 & 2 & 1 & 2 & 1 & 2 & 1 & 2 \\', r'\midrule']
for o in ordem:
    v = [br(x, 2) for comp in comps for x in V['10_deslocamento_sem1_sem2'][f'{o}|{comp}']]
    L.append(f'{rot[o]} & ' + ' & '.join(v) + r' \\')
L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
open('t_desloc.tex', 'w', encoding='utf-8').write('\n'.join(L))

# sensibilidade: RF (NCD(x,x))
s1 = json.load(open(os.path.join(RAIZ, 'saidas/hev/sensibilidade_nj.json'), encoding='utf-8'))
s3 = json.load(open(os.path.join(RAIZ, 'saidas/hev/sensibilidade_simetrizacao_nj.json'), encoding='utf-8'))
base = r[r.metodo == 'nj'].set_index(['compressor', 'codificacao'])
cods = ['original', 'pp_texto', 'neutro_texto']


def cel(chave, comp, c):
    if chave is None:
        return f"{base.loc[(comp, c), 'RF']} ({br(base.loc[(comp, c), 'NCD_xx'], 2)})"
    if chave == 'media':
        return str(s3[f'{comp}|{c}'])
    x = s1.get(f'{chave}|{c}')
    return '---' if x is None else f"{x['RF']} ({br(x['NCD_xx'], 2)})"


def comum(c):
    return [('Separador \\texttt{\\#}', f'{c}_sep_hash'), ('Separador quebra de linha', f'{c}_sep_quebra'),
            ('Sem separador', f'{c}_semsep'), ('Simetrização pela média', 'media'),
            ('Sem a cauda poli-A', f'{c}_sem_poliA')]


linhas = {
    'bzip2': [('Padrão do BSB (nível 9)', None)] + comum('bzip2') + [('Nível 1 (blocos de 100 kB)', 'bzip2_nivel1')],
    'zstd': [('Padrão do BSB (nível 22)', None)] + comum('zstd') + [('Nível 19', 'zstd_nivel19')],
    'brotli': [('Padrão do BSB (qualidade 11)', None)] + comum('brotli') + [('Qualidade 10', 'brotli_q10'), ('Qualidade 9', 'brotli_q9')],
    'ppmd': [('Padrão do BSB (ordem 16)', None)] + comum('ppmd') + [('Ordem 8', 'ppmd_ordem8'), ('Ordem 32', 'ppmd_ordem32'), ('Ordem 64', 'ppmd_ordem64')],
}
L = [r'\begin{table}[H]\centering\small',
     r'\caption{HEV, NJ: RF com variações de configuração (máximo 90); entre parênteses, a NCD média de cada genoma contra ele mesmo (ideal: 0). Padrão do BSB: separador \texttt{\$} e simetrização pelo mínimo; cada linha muda um item. A simetrização pela média reaproveita as matrizes, sem recomprimir. --- indica combinação não calculada.}',
     r'\label{tab:sens}', r'\begin{tabular}{llccc}', r'\toprule',
     r'Compressor & Variação & Original & PP, texto & Neutro, texto \\', r'\midrule']
for comp, ls in linhas.items():
    for k, (nome, chave) in enumerate(ls):
        vals = [cel(chave, comp, c) for c in cods]
        L.append((f'\\multirow{{{len(ls)}}}{{*}}{{{cn[comp]}}}' if k == 0 else '') + f' & {nome} & ' + ' & '.join(vals) + r' \\')
    if comp != 'ppmd':
        L.append(r'\midrule')
L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
open('t_sens.tex', 'w', encoding='utf-8').write('\n'.join(L))

# assimetria e NCD > 1
A = V['11_ncd_maior_1_e_assimetria']
L = [r'\begin{table}[H]\centering\small',
     r'\caption{HEV: diferença entre NCD$(x,y)$ e NCD$(y,x)$ (média / máximo nos 1.128 pares) e número de pares dirigidos com NCD $>1$ (entre parênteses, o maior valor). Em teoria, as duas ordens deveriam dar quase o mesmo valor, e a NCD não deveria passar de 1.}',
     r'\label{tab:assim}', r'\begin{tabular}{lcccc}', r'\toprule', r'Codificação & bzip2 & zstd & brotli & PPMd \\', r'\midrule']
for o in ordem:
    L.append(f'{rot[o]} & ' + ' & '.join(f"{br(A[f'{c}|{o}']['assimetria_media'], 3)} / {br(A[f'{c}|{o}']['assimetria_max'], 3)}" for c in comps) + r' \\')
L.append(r'\midrule')
L.append(r'\multicolumn{5}{l}{Pares dirigidos com NCD $>1$ (maior valor)} \\')
L.append(r'\midrule')
for o in ordem:
    cel1 = []
    for c in comps:
        x = A[f'{c}|{o}']
        cel1.append(f"{x['dirigidos_maior_1']} ({br(x['maximo'], 3)})" if x['dirigidos_maior_1'] else '0')
    L.append(f'{rot[o]} & ' + ' & '.join(cel1) + r' \\')
L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
open('t_assim.tex', 'w', encoding='utf-8').write('\n'.join(L))

# frações de '1' nas codificações em texto
todas = ''.join(E.ler_fasta(os.path.join(RAIZ, 'dados/hev_ictv_48.fasta')).values())
frac = {}
for cod in ('pp_texto', 'neutro_texto'):
    t = C.codificar(todas, cod)
    frac[cod] = t.count(b'1') / (t.count(b'1') + t.count(b'0'))

# macros com os números citados no texto
viz = list(V['5_vizinho_mesmo_genotipo'].values())
mash = V['9_kmers_mash_nj']
d = V['4_ncd_recalculada_maior_diferenca']
mant, expo = f'{d:.0e}'.split('e')


def s1v(chave, campo):
    return s1[chave][campo]


m = {
    'VerPoliA': V['1_tamanhos']['com_cauda_poliA_5_ou_mais'], 'VerPoliAMax': V['1_tamanhos']['maior_cauda_poliA'],
    'VerTamIguais': V['1_tamanhos']['iguais_a_tabela_do_download'],
    'VerAlnMin': br(100 * V['2_alinhamento_x_genomas']['min']) + r'\%',
    'VerAlnMax': br(100 * V['2_alinhamento_x_genomas']['max']) + r'\%',
    'VerNCDdif': (f'${mant}\\times10^{{{int(expo)}}}$' if d > 0 else '0'),
    'VerVizMin': br(100 * min(viz)) + r'\%', 'VerVizMax': br(100 * max(viz)) + r'\%',
    'VerDendro': 'idêntico nas 60' if not V['6_rf_dendropy_divergencias'] else f"{len(V['6_rf_dendropy_divergencias'])} divergências",
    'VerNJ': 'mesma topologia nas 20' if not V['7_nj_proprio_x_biopython_divergencias'] else f"{len(V['7_nj_proprio_x_biopython_divergencias'])} divergências",
    'VerRefDel': V['3_referencia']['delecao_completa_ramos_diferentes'],
    'VerRefDelBoot': br(100 * V['3_referencia']['delecao_completa_maior_bootstrap_dos_diferentes'], 0) + r'\%',
    'VerRefHVR': V['3_referencia']['sem_retirar_hvr_RF'],
    'VerAleatMedia': br(V['8_arvores_sorteadas']['media']), 'VerAleatMin': V['8_arvores_sorteadas']['min'],
    'VerMashMin': min(mash.values()), 'VerMashMax': max(mash.values()),
    'VerMashLista': ', '.join(f'{v} ($k={k[1:]}$)' for k, v in mash.items()),
    'VerAssMax': br(max(A[f'brotli|{o}']['assimetria_max'] for o in ordem), 2),
    'VerNCDmax': br(max(x['maximo'] for x in A.values()), 3),
    'VerUmPP': br(100 * frac['pp_texto'], 0) + r'\%', 'VerUmNeutro': br(100 * frac['neutro_texto'], 0) + r'\%',
    # sensibilidade (passo 3)
    'SensBrotliNoveXX': br(min(s1v('brotli_q9|pp_texto', 'NCD_xx'), s1v('brotli_q9|neutro_texto', 'NCD_xx')), 2),  # menor das duas médias
    'SensBrotliNovePP': s1v('brotli_q9|pp_texto', 'RF'), 'SensBrotliNoveNeutro': s1v('brotli_q9|neutro_texto', 'RF'),
    'SensBrotliNoveOrig': s1v('brotli_q9|original', 'RF'),
    'SensPPMdSessentaQuatroPP': s1v('ppmd_ordem64|pp_texto', 'RF'), 'SensPPMdSessentaQuatroNeutro': s1v('ppmd_ordem64|neutro_texto', 'RF'),
    'SensPPMdSessentaQuatroXX': br(s1v('ppmd_ordem64|pp_texto', 'NCD_xx'), 2),
    'VerPPMdVersao': V['12_ppmd_tamanho_por_ordem']['versao_pyppmd'],
}
_o = V['12_ppmd_tamanho_por_ordem']
assert len({_o['pp_texto'][k] for k in ('16', '20', '32', '64')}) == 1, 'texto do relatório supõe que a ordem efetiva do PPMd é 16'
with open('t_macros.tex', 'w', encoding='utf-8') as f:
    for k, v in m.items():
        f.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')

# faixa de RF (NJ) em todas as variações de configuração, por compressor e codificação
L = [r'\begin{table}[H]\centering',
     r'\caption{HEV, NJ: menor e maior RF entre a configuração do BSB e todas as variações da Tabela~\ref{tab:sens}.}',
     r'\label{tab:faixas}', r'\begin{tabular}{lccc}', r'\toprule', r'Compressor & Original & PP, texto & Neutro, texto \\', r'\midrule']
for comp in comps:
    cels = []
    for c in cods:
        v = [int(base.loc[(comp, c), 'RF'])] + [x['RF'] for k, x in s1.items() if k.startswith(comp + '_') and k.endswith('|' + c)] + [s3[f'{comp}|{c}']]
        cels.append(f'{min(v)} a {max(v)}' if min(v) != max(v) else f'{min(v)}')
    L.append(f'{cn[comp]} & ' + ' & '.join(cels) + r' \\')
L += [r'\bottomrule', r'\end{tabular}', r'\end{table}']
open('t_faixas.tex', 'w', encoding='utf-8').write('\n'.join(L))
