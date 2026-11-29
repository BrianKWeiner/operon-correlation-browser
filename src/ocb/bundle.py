"""Write the static browser: viewer files plus a ``data.js`` holding all data.

Data is written as JavaScript assigning ``window.OCB_DATA`` (not JSON fetched at
runtime) so the page works when opened from disk (``file://``). The bundle
schema is documented in ``docs/data_formats.md``.
"""

from __future__ import annotations

import html
import json
import re
import shutil
from importlib import resources
from pathlib import Path

VIEWER_FILES = ("index.html", "viewer.js", "viewer.css")
GENE_PAGES_LIST = "gene_pages.txt"
_SAFE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_RESERVED = {"index", "viewer", "data", "build_summary", "gene_pages"}

_STUB = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{title}</title>
<meta name="robots" content="noindex">
<meta http-equiv="refresh" content="0; url=index.html#{id}">
<script>location.replace("index.html#{id}");</script>
</head>
<body>
<p><a href="index.html#{id}">{label}</a></p>
</body>
</html>
"""


def write_gene_pages(data: dict, out: Path) -> int:
    """Write one small redirect page per reference gene (``Rv3504.html`` opens
    ``index.html#Rv3504``), so links to the per-gene pages of older static browsers keep
    working. Pages from an earlier build that are no longer wanted are removed."""
    listing = out / GENE_PAGES_LIST
    old = set(listing.read_text().split()) if listing.exists() else set()
    site_title = data.get("meta", {}).get("title", "Operon Correlation Browser")
    written = []
    for rep in data.get("reference", {}).get("replicons", []):
        for g in rep.get("genes", []):
            gid = g["id"]
            if not _SAFE_ID.match(gid) or gid.lower() in _RESERVED:
                continue
            name = f"{gid} {g['name']}" if g.get("name") and g["name"] != gid else gid
            text = _STUB.format(
                id=gid,
                title=html.escape(f"{name}: {site_title}"),
                label=html.escape(f"{name} in the {site_title}"),
            )
            (out / f"{gid}.html").write_text(text, encoding="utf-8")
            written.append(f"{gid}.html")
    for stale in old - set(written):
        if stale.endswith(".html") and "/" not in stale and stale != "index.html":
            (out / stale).unlink(missing_ok=True)
    listing.write_text("\n".join(written) + ("\n" if written else ""), encoding="utf-8")
    return len(written)


def write_site(data: dict, outdir: str | Path, gene_pages: bool = False) -> Path:
    """Copy the viewer into ``outdir`` and write ``data.js`` and ``build_summary.txt``;
    with ``gene_pages``, also one redirect page per reference gene."""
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
    if gene_pages or (out / GENE_PAGES_LIST).exists():
        write_gene_pages(data if gene_pages else {}, out)
        if not gene_pages:
            (out / GENE_PAGES_LIST).unlink()
    return out / "index.html"
