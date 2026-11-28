# operon-correlation-browser

Build a static, offline web browser that shows, for every gene in a prokaryotic genome, its neighbors, a triangular heat map of their co-expression, predicted operons, and the conserved gene order in up to ten related genomes.

A rebuild of the Operon Correlation Browser from the Tuberculosis Database (TBDB), around 2007 to 2010. Status: early development (milestone 0).

## Development

```bash
uv venv && uv pip install -e ".[dev]"
.venv/bin/pytest
```
