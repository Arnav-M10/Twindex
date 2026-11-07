## Summary

<!-- What does this change and why? -->

## Checklist

- [ ] `ruff check .` and `pytest` pass locally
- [ ] Tests added or updated (every bug fix has a regression test)
- [ ] The trusted core (`rational`, `poly`, `model`, `certificate`, `checker`) still uses the standard library only and no floats
- [ ] `docs/THEORY.md` updated if the checker relies on new mathematics
- [ ] `docs/DESIGN.md` updated if the API or certificate format changed
- [ ] `CHANGELOG.md` updated
