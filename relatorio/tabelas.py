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
    open(nome,'w').write('\n'.join(L))
tab('t_rf.tex','RF')
tab('t_fortes.tex','RF_suporte')
tab('t_quart.tex','quartetos',lambda v:f'{v:.3f}'.replace('.',','))
tab('t_jack.tex','nRF_jack_media',lambda v:f'{v:.3f}'.replace('.',','))
# spearman e NCD_xx: não dependem do método
L=[]
for o in ordem:
    s=r[(r.metodo=='nj')&(r.codificacao==o)].set_index('compressor')
    L.append(f'{rot[o]} & '+' & '.join(f"{s.loc[k,'spearman']:.2f}".replace('.',',') for k in comps)+' & '+' & '.join(f"{s.loc[k,'NCD_xx']:.3f}".replace('.',',') for k in comps)+r' \\')
open('t_spear.tex','w').write('\n'.join(L))
# dengue
L=[]
for m in ['nj','upgma','complete']:
    p=piv(d,m,'RF',lambda v:str(int(v)))
    for k,o in enumerate(ordem):
        pre=f'\\multirow{{5}}{{*}}{{{mn[m]}}}' if k==0 else ''
        L.append(f'{pre} & {rot[o]} & '+' & '.join(p.loc[o])+r' \\')
    if m!='complete': L.append(r'\midrule')
open('t_dengue.tex','w').write('\n'.join(L))
dd=d[(d.codificacao=='original')&(d.metodo=='nj')].set_index('compressor')
open('t_dengue_cal.tex','w').write(' & '.join(str(dd.loc[k,'RF']) for k in ['bzip2','zstd','brotli','ppmd','lzma','gzip'])+r' \\')
# pareadas
L=[]
for (a,b),g in c.groupby(['codificacao','contra'],sort=False):
    for k,(_,x) in enumerate(g.iterrows()):
        pre=f'\\multirow{{12}}{{*}}{{\\shortstack{{{rot[a]}\\\\vs.\\\\{rot[b]}}}}}' if k==0 else ''
        L.append(f"{pre} & {cn[x.compressor]} & {mn[x.metodo]} & {x.RF_codificacao} & {x.RF_contra} & {x.replicas_melhor} & {x.replicas_igual} & {x.replicas_pior}"+r' \\')
    L.append(r'\midrule')
open('t_pares.tex','w').write('\n'.join(L[:-1]))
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
open('t_resumo_pares.tex','w').write('\n'.join(L))
# deslocamento
import sys; sys.path.insert(0,os.path.join(RAIZ,'scripts'))
import ncd as N, codificacao as C, experimento as E
s=E.ler_fasta(os.path.join(RAIZ,'dados/hev_ictv_48.fasta'))['1a_M73218']
L=[r'\begin{table}[H]\centering',r'\caption{NCD entre o genoma 1a (M73218) e ele mesmo sem a primeira base (1) ou sem as duas primeiras (2).}',r'\label{tab:desloc}',r'\begin{tabular}{lcccccccc}',r'\toprule',r' & \multicolumn{2}{c}{bzip2} & \multicolumn{2}{c}{zstd} & \multicolumn{2}{c}{brotli} & \multicolumn{2}{c}{PPMd} \\',r'Codificação & 1 & 2 & 1 & 2 & 1 & 2 & 1 & 2 \\',r'\midrule']
for o in ordem:
    v=[]
    for comp in comps:
        f=N.COMPRESSORES[comp]; x=C.codificar(s,o)
        for k in (1,2):
            y=C.codificar(s[k:],o); v.append(f'{N.ncd(f(x),f(y),f(x+b"$"+y)):.2f}'.replace('.',','))
    L.append(f'{rot[o]} & '+' & '.join(v)+r' \\')
L+= [r'\bottomrule',r'\end{tabular}',r'\end{table}']
open('t_desloc.tex','w').write('\n'.join(L))
# sensibilidade
s1=json.load(open(os.path.join(RAIZ,'saidas/hev/sensibilidade_nj.json')))
s2={}
s3=json.load(open(os.path.join(RAIZ,'saidas/hev/sensibilidade_simetrizacao_nj.json')))
S={**s1,**s2,**s3}
base=r[r.metodo=='nj'].set_index(['compressor','codificacao'])['RF']
cods=['original','pp_texto','neutro_texto']
def g(k,c): return str(S[f'{k}|{c}']) if f'{k}|{c}' in S else '---'
linhas={
 'bzip2':[('Padrão do BSB (nível 9)',None),('Separador \\texttt{\\#}','bzip2_sep_hash'),('Separador quebra de linha','bzip2_sep_quebra'),('Simetrização pela média','bzip2'),('Nível 1 (blocos de 100 kB)','bzip2_nivel1')],
 'zstd':[('Padrão do BSB (nível 22)',None),('Separador \\texttt{\\#}','zstd_sep_hash'),('Separador quebra de linha','zstd_sep_quebra'),('Sem separador','zstd_semsep'),('Simetrização pela média','zstd'),('Nível 19','zstd_nivel19')],
 'brotli':[('Padrão do BSB (qualidade 11)',None),('Separador \\texttt{\\#}','brotli_sep_hash'),('Separador quebra de linha','brotli_sep_quebra'),('Sem separador','brotli_semsep'),('Simetrização pela média','brotli'),('Qualidade 10','brotli_q10'),('Qualidade 9','brotli_q9')],
 'ppmd':[('Padrão do BSB (ordem 16)',None),('Separador \\texttt{\\#}','ppmd_sep_hash'),('Separador quebra de linha','ppmd_sep_quebra'),('Simetrização pela média','ppmd'),('Ordem 8','ppmd_ordem8'),('Ordem 32','ppmd_ordem32')],
}
L=[r'\begin{table}[H]\centering',r'\caption{HEV, NJ: RF com variações de configuração (máximo 90). Padrão do BSB: separador \texttt{\$} e simetrização pelo mínimo; cada linha muda um item. --- indica combinação não calculada.}',r'\label{tab:sens}',r'\begin{tabular}{llccc}',r'\toprule',r'Compressor & Variação & Original & PP, texto & Neutro, texto \\',r'\midrule']
for comp,ls in linhas.items():
    for k,(nome,chave) in enumerate(ls):
        vals=[str(base.loc[(comp,c)]) for c in cods] if chave is None else [g(chave,c) for c in cods]
        L.append((f'\\multirow{{{len(ls)}}}{{*}}{{{cn[comp]}}}' if k==0 else '')+f' & {nome} & '+' & '.join(vals)+r' \\')
    if comp!='ppmd': L.append(r'\midrule')
L+=[r'\bottomrule',r'\end{tabular}',r'\end{table}']
open('t_sens.tex','w').write('\n'.join(L))
# assimetria
import glob, os, sys
sys.path.insert(0,os.path.join(RAIZ,'scripts')); import ncdlib as LL, numpy as np
A={}
for a in glob.glob(os.path.join(RAIZ,'saidas/hev/matrizes/ncd-*.txt')):
    comp,cod=os.path.basename(a)[4:-4].split('-'); _,M=LL.ler_matriz(a)
    A[(cod,comp)]=np.abs(M-M.T)[np.triu_indices(48,1)]
L=[r'\begin{table}[H]\centering',r'\caption{HEV: diferença entre NCD$(x,y)$ e NCD$(y,x)$ (ordem da concatenação), média e máximo nos 1.128 pares. Em teoria as duas deveriam ser quase iguais.}',r'\label{tab:assim}',r'\begin{tabular}{lcccc}',r'\toprule',r'Codificação & bzip2 & zstd & brotli & PPMd \\',r'\midrule']
for o in ordem:
    L.append(f'{rot[o]} & '+' & '.join(f'{A[(o,c)].mean():.3f} / {A[(o,c)].max():.3f}'.replace('.',',') for c in comps)+r' \\')
L+=[r'\bottomrule',r'\end{tabular}',r'\end{table}']
open('t_assim.tex','w').write('\n'.join(L))
