#!/usr/bin/env bash
# Download the prebuilt M. tuberculosis demo site from the latest GitHub release and serve it.
#   scripts/get_demo.sh [DEST_DIR]
set -euo pipefail
REPO="BrianKWeiner/operon-correlation-browser"
ASSET="ocb-tuberculosis-site.zip"
DEST="${1:-ocb-tuberculosis-site}"
URL="https://github.com/$REPO/releases/latest/download/$ASSET"
if [ -e "$DEST" ]; then echo "$DEST already exists; remove it or pass another folder." >&2; exit 1; fi
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
echo "Downloading $URL"
curl -fL --retry 3 -o "$TMP/$ASSET" "$URL"
mkdir -p "$DEST"
python3 -c "import sys, zipfile; zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2])" "$TMP/$ASSET" "$DEST"
echo "Unpacked to $DEST. Open $DEST/index.html directly, or serve it:"
exec "$(dirname "$0")/serve.sh" "$DEST"
