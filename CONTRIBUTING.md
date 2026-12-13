<!-- # --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- -->

# Contributing to Z3ST

Contributions are welcome: bug reports, new cases, material cards, physics models and documentation.
The full guide is in the documentation: <https://giozu.github.io/z3st/contributing.html>.
This page gives the short version.

## Issues

Open an issue for a bug, a question or a proposed change. For a bug, give the case (or a minimal
`input.yaml`), the command, the output and the versions of Z3ST and dolfinx. For a major change,
open the issue before the pull request.

## Pull requests

Pull requests target `develop`. `develop` is merged into `main` for a release.

```bash
git clone https://github.com/giozu/z3st.git
cd z3st
git checkout develop
git checkout -b feature/my-change
conda activate z3st                  # environment from z3st_env.yml, see README
pip install -e '.[dev]'
git config core.hooksPath .githooks  # pre-commit hook: static checks, once per clone
```

Before opening the pull request:

1. `python -m z3st.utils.audit_checks` passes (the pre-commit hook runs it).
2. The cases your change touches pass: `cd z3st/cases && ./non-regression_local.sh PATH...`, where `PATH` is a case or a directory of cases such as `verification/thermal`.
   GitHub Actions runs the cases of `cases_ci.txt` on every pull request.
3. A new case follows the layout in `z3st/cases/README.md` and carries a gold
   (`output/non-regression_gold.json`) blessed after the result was reviewed.
4. If a gold changed, the pull request says why.

## Claude Code agents

The repository ships Claude Code subagents in `.claude/agents/`. They are optional: Z3ST does not
need them, and a contribution does not have to use them. With Claude Code they are available in any
clone:

| Agent | What it does |
|---|---|
| `case-runner` | Runs one case end to end (mesh, solve, non-regression) and reports both verdicts. |
| `suite-triage` | Runs the full suite and sorts failures by cause. |
| `code-reviewer` | Read-only review of a change: static checks, then the diff. |
| `physics-reviewer` | Read-only audit for silent physics errors that a passing suite would not catch. |
| `docs-auditor` | Read-only check of the documentation against the code. |
| `comment-auditor` | Trims comments and docstrings; marks borderline cases with `[TBC]`. |

The agents read and run the code. They do not replace the review of results: a gold is blessed by a
person.

## License

Z3ST is released under the Apache License 2.0 (`LICENSE.txt`). Contributions are accepted under the
same license. Contributors are acknowledged in the README.
