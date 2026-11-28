# operon-correlation-browser

Build a static, offline web browser that shows, for every gene in a prokaryotic genome, its neighbors, a triangular heat map of their co-expression, predicted operons, and the conserved gene order in up to ten related genomes.

A rebuild of the Operon Correlation Browser from the Tuberculosis Database (TBDB), around 2007 to 2010. Status: early development (milestone 1: viewer on synthetic data).

## Development

```bash
uv venv && uv pip install -e ".[dev]"
.venv/bin/pytest

# Optional: headless viewer tests
uv pip install -e ".[viewer-test]" && .venv/bin/playwright install chromium

# Build the synthetic test site and open site_synthetic/index.html
.venv/bin/python -m ocb.synthetic site_synthetic
```
