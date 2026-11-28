"""Write the static browser: viewer files plus a ``data.js`` holding all data.

Data is written as JavaScript assigning ``window.OCB_DATA`` (not JSON fetched at
runtime) so the page works when opened from disk (``file://``). The bundle
schema is documented in ``docs/data_formats.md``.
"""

from __future__ import annotations

import json
import shutil
from importlib import resources
from pathlib import Path

VIEWER_FILES = ("index.html", "viewer.js", "viewer.css")


def write_site(data: dict, outdir: str | Path) -> Path:
    """Copy the viewer into ``outdir`` and write ``data.js`` and ``build_summary.txt``."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    viewer = resources.files("ocb") / "viewer"
    for name in VIEWER_FILES:
        with resources.as_file(viewer / name) as src:
            shutil.copyfile(src, out / name)
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    (out / "data.js").write_text(f"window.OCB_DATA = {payload};\n", encoding="utf-8")
    summary = data.get("meta", {}).get("summary", [])
    (out / "build_summary.txt").write_text("\n".join(summary) + "\n", encoding="utf-8")
    return out / "index.html"
