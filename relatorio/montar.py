import os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
import re
s=open('modelo.tex').read()
s=re.sub(r'\\input\{(t_[a-z_]+)\.tex\}',lambda m:open(m.group(1)+'.tex').read().rstrip('\n'),s)
open('relatorio_codificacao_ncd.tex','w').write(s)
