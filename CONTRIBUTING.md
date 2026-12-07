# Contributing to GRNBench

Thank you for helping. This page is for people outside the core team.

1. **Open an issue first** (bug, idea, or a model you want mounted). Say what you ran, what you
   expected and what happened; paste the full error.
2. **Set up** with Python 3.11 and the lock file:
   ```bash
   python -m venv .venv
   python -m pip install -r requirements/lock-py311.txt
   python -m pip install --no-deps -e .
   python -m pytest -q -p no:cacheprovider tests/test_engine.py tests/test_context.py tests/test_simulate.py tests/test_ui.py
   ```
3. **Work on a branch**, never on `main`. Add a test that fails before your change and passes after.
4. **Open a pull request** that says what changed and why, with the test output, and adds one line under
   `## Unreleased` in `CHANGELOG.md`. A maintainer reviews it; changes that alter a result, a
   default or a statistical test need a second look.
5. **Do not commit** data files, credentials, user names, e-mail addresses or personal paths.

Adding your own model: see `docs/models_catalog.md` and the plugin section of the README.

By contributing you agree that your work is released under the repository's MIT licence.
