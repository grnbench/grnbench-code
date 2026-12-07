"""``python -m grnbench <command>`` is the same as the ``grnbench`` command."""
from grnbench.cli_main import main

if __name__ == "__main__":
    raise SystemExit(main())
