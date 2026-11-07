# Contributing

* Read [docs/DESIGN.md](docs/DESIGN.md) first; it is the interface contract and says who owns which module.
* The trusted core (`rational`, `poly`, `model`, `certificate`, `checker`) uses the standard library only and never touches floats.
* Work on a branch, then open a pull request. Every pull request is reviewed by the owner of each module it touches.
* Before merging: `ruff check .` and `pytest` must pass.

Setup:

```bash
python3 -m venv .venv
.venv/bin/pip install -e ".[dev]"
.venv/bin/pytest
```
