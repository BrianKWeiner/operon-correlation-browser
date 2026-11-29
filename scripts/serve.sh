#!/usr/bin/env bash
# Serve a built Operon Correlation Browser site on this computer.
#   scripts/serve.sh [SITE_DIR] [PORT]
# Needs only Python 3. The site also opens without a server (double-click index.html);
# a server is handy for sharing on a network: HOST=0.0.0.0 scripts/serve.sh site 8000
set -euo pipefail
SITE="${1:-site}"
PORT="${2:-8000}"
HOST="${HOST:-127.0.0.1}"
if [ ! -f "$SITE/index.html" ]; then
  echo "No index.html in $SITE. Build a site first (ocb build config.yaml), or run scripts/get_demo.sh." >&2
  exit 1
fi
URL="http://localhost:$PORT/"
echo "Serving $SITE at $URL (Ctrl+C to stop)"
( sleep 1; command -v xdg-open >/dev/null && xdg-open "$URL" >/dev/null 2>&1 || command -v open >/dev/null && open "$URL" ) &
exec python3 -m http.server "$PORT" --bind "$HOST" --directory "$SITE"
