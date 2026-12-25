"""``python -m twindex`` runs the same program as the ``twindex`` command."""
from twindex.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
