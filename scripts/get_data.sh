#!/usr/bin/env bash
# Download the processed M. tuberculosis data from the latest GitHub release into
# examples/tuberculosis/, check it, and print the commands that build the site from it.
#   scripts/get_data.sh
set -euo pipefail
REPO="BrianKWeiner/operon-correlation-browser"
ASSET="ocb-tuberculosis-data.zip"
URL="https://github.com/$REPO/releases/latest/download/$ASSET"
DEST="$(cd "$(dirname "$0")/.." && pwd)/examples/tuberculosis"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
echo "Downloading $URL (about 130 MB)"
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
  cd examples/tuberculosis
  ocb build config.yaml --stage correlate
  ocb build config.yaml --stage operons
  ocb build config.yaml --stage bundle
  ocb serve site
MSG
