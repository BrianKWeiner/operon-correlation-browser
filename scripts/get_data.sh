#!/usr/bin/env bash
# Download an example's processed data from the latest GitHub release, check it, and print
# the commands that build the site from it.
#   scripts/get_data.sh [tuberculosis|ecoli|bsubtilis]      (default: tuberculosis)
set -euo pipefail
REPO="BrianKWeiner/operon-correlation-browser"
EXAMPLE="${1:-tuberculosis}"
case "$EXAMPLE" in
  tuberculosis) ASSET="ocb-tuberculosis-data.zip"; SIZE="about 130 MB" ;;
  ecoli)        ASSET="ocb-ecoli-data.zip";        SIZE="about 120 MB" ;;
  bsubtilis)    ASSET="ocb-bsubtilis-data.zip";    SIZE="about 60 MB" ;;
  *) echo "unknown example: $EXAMPLE (try tuberculosis, ecoli or bsubtilis)" >&2; exit 2 ;;
esac
# Resolve the newest release that actually carries this asset, rather than assuming a tag
# or using /latest/. Each organism is published on its own release, so /latest/ would stop
# serving an older organism's data as soon as a newer one appeared.
URL="$(curl -fsSL "https://api.github.com/repos/$REPO/releases" | python3 -c '
import json, sys
asset = sys.argv[1]
for rel in json.load(sys.stdin):          # newest first
    for a in rel.get("assets", []):
        if a["name"] == asset:
            print(a["browser_download_url"]); raise SystemExit
raise SystemExit(f"no release carries {asset}")
' "$ASSET")"
DEST="$(cd "$(dirname "$0")/.." && pwd)/examples/$EXAMPLE"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
echo "Downloading $URL ($SIZE)"
curl -fL --retry 3 -o "$TMP/$ASSET" "$URL"
python3 - "$TMP/$ASSET" "$DEST" <<'PY'
import hashlib, sys, zipfile
from pathlib import Path
zf, dest = zipfile.ZipFile(sys.argv[1]), Path(sys.argv[2]).resolve()
for name in zf.namelist():  # refuse paths that would land outside the example folder
    if not (dest / name).resolve().is_relative_to(dest):
        sys.exit(f"unsafe path in archive: {name}")
zf.extractall(dest)
bad = []
for line in (dest / "SHA256SUMS.txt").read_text().splitlines():
    digest, name = line.split(maxsplit=1)
    if hashlib.sha256((dest / name).read_bytes()).hexdigest() != digest:
        bad.append(name)
if bad:
    sys.exit("checksum mismatch: " + ", ".join(bad))
print(f"Unpacked and checked {len(zf.namelist())} files in {dest}")
PY
cat <<MSG
Build the browser (no DIAMOND or domain databases needed):
  cd examples/$EXAMPLE
  ocb build config.yaml --stage correlate
  ocb build config.yaml --stage operons
  ocb build config.yaml --stage bundle
  ocb serve site
MSG
