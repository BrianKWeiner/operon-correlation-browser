# Operating manual: operon-correlation-browser

The work plan is `OPERON_CORRELATION_BROWSER_PLAN.md`. It is authoritative except where the decisions below override it.

## Decisions (2026-11-28)
- Package and CLI name: `ocb` (PyPI name `operon-correlation-browser`). Licence: MIT.
- Automatic flipping of opposite-strand comparison rows: on by default, with a viewer toggle.
- The GitHub repo is intentionally public; pushing at checkpoints is allowed. GitHub Pages and PyPI still need Brian's explicit go-ahead.
- Commits carry Brian as sole author: no Claude co-author trailers.
- Still open: operon track placement (settle at the milestone 1 checkpoint); credit and acknowledgements (needed by milestone 7).

## Rules
- Stop at every milestone checkpoint (plan section 9) and wait for a go-ahead.
- Never commit downloaded genomes, expression data or build outputs (see `.gitignore`).
- Tests run offline against `tests/fixtures/`. Tests that need DIAMOND skip when it is absent.
- Dev environment: `uv venv && uv pip install -e ".[dev]"` in this repo's own `.venv`.
