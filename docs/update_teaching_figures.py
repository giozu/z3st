#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Copy the figures shown in the teaching READMEs from the case outputs.

A README of z3st/cases/teaching/<case>/ shows the figures stored in
docs/source/images/teaching/<case>/. The cases write the same files to
their output/ directory, which git ignores. Run a case, then this script,
to refresh the stored copies:

    python3 docs/update_teaching_figures.py            every case
    python3 docs/update_teaching_figures.py 04 07      cases whose name starts with 04 or 07

A figure that the case has not written is reported and left as it is.
"""

import os
import re
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = os.path.join(ROOT, "z3st", "cases", "teaching")
IMAGES = os.path.join(ROOT, "docs", "source", "images", "teaching")

missing = 0
for case in sorted(os.listdir(CASES)):
    readme = os.path.join(CASES, case, "README.md")
    if not os.path.isfile(readme):
        continue
    if sys.argv[1:] and not case.startswith(tuple(sys.argv[1:])):
        continue
    with open(readme) as f:
        names = re.findall(rf"images/teaching/{re.escape(case)}/([\w.-]+\.png)", f.read())
    for name in dict.fromkeys(names):
        src = os.path.join(CASES, case, "output", name)
        if not os.path.isfile(src):
            print(f"[missing] {case}/output/{name}: run the case first")
            missing += 1
            continue
        os.makedirs(os.path.join(IMAGES, case), exist_ok=True)
        shutil.copyfile(src, os.path.join(IMAGES, case, name))
        print(f"[copied]  {case}/{name}")

sys.exit(1 if missing else 0)
