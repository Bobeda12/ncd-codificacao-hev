import os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
import re
s=open('modelo.tex',encoding='utf-8').read()
s=re.sub(r'\\input\{(t_[a-z_]+)\.tex\}',lambda m:open(m.group(1)+'.tex',encoding='utf-8').read().rstrip('\n'),s)
open('relatorio_codificacao_ncd.tex','w',encoding='utf-8').write(s)
