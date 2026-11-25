# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Bianca Funaro
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
"""
Correlation set of the T-dependent 15-15Ti card, run by the Allrun before the solve.

``expansion_law`` of 1515Ti_Tdep_local.yaml (Sobolev | DiMarcello) selects the set; E, k and
cp must be of the same set (one gold per set, never mixed). The fields of each set are kept in
``<law>/output/``, and ``output`` is a link to the selected one, so the case runs and is
checked against its own gold (``<law>/output/non-regression_gold.json``).
"""

import os
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
LAWS = ("Sobolev", "DiMarcello")

with open(os.path.join(HERE, "1515Ti_Tdep_local.yaml")) as fh:
    mat = yaml.safe_load(fh)

law = str(mat["expansion_law"])
if law not in LAWS:
    sys.exit(f"expansion_law: {law}, expected one of {LAWS}")
mixed = [k for k in ("E", "k", "cp") if not str(mat[k]).endswith(f"_{law}")]
if mixed:
    sys.exit(f"{', '.join(mixed)} not of the {law} set: one gold per set, do not mix")

link = os.path.join(HERE, "output")
if os.path.exists(link) and not os.path.islink(link):
    sys.exit("output/ is a folder, not the link to <law>/output: move it into Sobolev/ or DiMarcello/")
os.makedirs(os.path.join(HERE, law, "output"), exist_ok=True)
if os.path.islink(link):
    os.remove(link)
os.symlink(os.path.join(law, "output"), link)
print(f"1515Ti_Tdep set: {law} -> {law}/output")
