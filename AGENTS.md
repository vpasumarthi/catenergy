# catenergy

CatEnergy computes potential-dependent free energies for catalytic reaction networks and writes CatMAP input files. See `README.md` for what it does and `ROADMAP.md` for open work.

## Rules

- Ask the maintainer before writing or changing code in `catenergy/`, `tests/` or `tutorials/`.
- Keep the GPL-3.0 license and the credit to CatHub and the SUNCAT Center in `README.md`.

## Commands

```bash
pip install -e ".[test]"
pytest
```

GitHub Actions runs the tests on Python 3.10 to 3.13 on every push (`.github/workflows/ci.yml`).
