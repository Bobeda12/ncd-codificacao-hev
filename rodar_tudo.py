"""Roda tudo, na ordem: testes, gabarito do HEV, conferência no dengue, HEV.

Uso: python rodar_tudo.py
As matrizes NCD já calculadas ficam em saidas/*/matrizes e são reaproveitadas;
apague essa pasta para recalcular do zero (leva uns 15 min no HEV).
"""
import os
import subprocess
import sys

AQUI = os.path.dirname(os.path.abspath(__file__))
r = subprocess.run([sys.executable, "-m", "pytest", "-q", os.path.join(AQUI, "testes")])
if r.returncode:
    sys.exit("Testes falharam: não confie nos resultados.")
for p in ["passo0_arvore_referencia_hev.py", "passo1_calibracao_dengue.py", "passo2_hev.py",
          "passo4_verificacoes.py"]:
    print(f"\n######## {p} ########", flush=True)
    subprocess.run([sys.executable, os.path.join(AQUI, "scripts", p)], check=True)
