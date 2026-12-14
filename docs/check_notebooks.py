#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Run the notebooks of docs/source/tutorials/fenicsx/ and report the ones that fail.

    python3 docs/check_notebooks.py            every notebook
    python3 docs/check_notebooks.py 03 05      notebooks whose name starts with 03 or 05

Each notebook is executed from its first cell into a temporary directory, so
the stored copies are not changed. A cell that raises, the final check of the
notebook included, makes it fail. Needs dolfinx, nbconvert and ipykernel.
Exits non-zero if a notebook failed.
"""

import os
import subprocess
import sys
import tempfile

NOTEBOOKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "source", "tutorials", "fenicsx")

names = sorted(n for n in os.listdir(NOTEBOOKS) if n.endswith(".ipynb"))
if sys.argv[1:]:
    names = [n for n in names if n.startswith(tuple(sys.argv[1:]))]

failed = []
with tempfile.TemporaryDirectory() as tmp:
    for name in names:
        run = subprocess.run(
            [sys.executable, "-m", "nbconvert", "--to", "notebook", "--execute",
             "--ExecutePreprocessor.timeout=600", "--output-dir", tmp,
             os.path.join(NOTEBOOKS, name)],
            capture_output=True, text=True,
        )
        if run.returncode:
            failed.append(name)
            print(f"[FAIL] {name}")
            print("\n".join("       " + line for line in run.stderr.strip().splitlines()[-15:]))
        else:
            print(f"[ ok ] {name}")

print(f"\n{len(names) - len(failed)} of {len(names)} notebooks ran.")
sys.exit(1 if failed or not names else 0)
