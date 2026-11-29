"""Command-line entry points for ``ocb``."""

from __future__ import annotations

import argparse
import sys

from ocb import __version__
from ocb.config import ConfigError, load_config
from ocb.pipeline import STAGES, run


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ocb",
        description="Build a static operon correlation browser from a configuration file.",
    )
    parser.add_argument("--version", action="version", version=f"ocb {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_build = sub.add_parser("build", help="Run all stages and write the site.")
    p_build.add_argument("config", help="Path to the YAML configuration file.")
    p_build.add_argument("--stage", choices=STAGES, help="Re-run only this stage.")
    p_build.add_argument(
        "--public",
        action="store_true",
        help="Leave out data sets marked 'redistribute: false' (for a public web site).",
    )
    p_build.add_argument("--output", help="Write the site here instead of the configured output.")

    p_val = sub.add_parser("validate", help="Check inputs and report identifier match rates.")
    p_val.add_argument("config", help="Path to the YAML configuration file.")

    p_init = sub.add_parser("init", help="Write a commented example configuration.")
    p_init.add_argument("dir", help="Directory to write the example configuration into.")

    p_serve = sub.add_parser("serve", help="Serve a built site on a local web server.")
    p_serve.add_argument("site", nargs="?", default="site", help="Site folder (default: site).")
    p_serve.add_argument("--port", type=int, default=8000, help="Port (default: 8000).")
    p_serve.add_argument(
        "--host",
        default="127.0.0.1",
        help="Address to listen on (default: this computer only; 0.0.0.0 shares it on a network).",
    )
    p_serve.add_argument("--no-browser", action="store_true", help="Do not open a web browser.")

    return parser


def serve(site: str, host: str, port: int, open_browser: bool) -> int:
    """Serve a built site with Python's standard-library web server."""
    import functools
    import http.server
    import webbrowser
    from pathlib import Path

    root = Path(site)
    if not (root / "index.html").is_file():
        print(f"{root} has no index.html; build a site first (ocb build CONFIG).", file=sys.stderr)
        return 1
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(root))
    try:
        server = http.server.ThreadingHTTPServer((host, port), handler)
    except OSError as e:
        print(f"Cannot listen on {host}:{port}: {e}. Try another --port.", file=sys.stderr)
        return 1
    url = (
        f"http://{'localhost' if host in ('127.0.0.1', '0.0.0.0') else host}:{server.server_port}/"
    )
    print(f"Serving {root.resolve()} at {url}  (Ctrl+C to stop)")
    if open_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print()
    finally:
        server.server_close()
    return 0


def init(directory: str) -> int:
    """Write a commented example configuration and an empty data/ folder."""
    from importlib.resources import files
    from pathlib import Path

    out = Path(directory)
    cfg = out / "config.yaml"
    if cfg.exists():
        print(f"{cfg} already exists; not overwritten.", file=sys.stderr)
        return 1
    (out / "data").mkdir(parents=True, exist_ok=True)
    cfg.write_text(files("ocb").joinpath("templates/config.yaml").read_text())
    print(f"Wrote {cfg}. Put your GenBank and expression files in {out / 'data'},")
    print(f"edit the paths in {cfg.name}, then run: ocb build {cfg}")
    return 0


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "build":
            cfg = load_config(args.config)
            if args.output:
                import dataclasses
                from pathlib import Path

                cfg = dataclasses.replace(cfg, output=Path(args.output).resolve())
            index = run(cfg, args.stage, public=args.public)
            if index:
                print(f"Open {index}")
            return 0
        if args.command == "validate":
            cfg = load_config(args.config)
            print(f"{cfg.path}: configuration is valid")
            print(f"  reference: {cfg.reference.name}")
            for c in cfg.comparisons:
                print(f"  comparison: {c.name}")
            return 0
        if args.command == "init":
            return init(args.dir)
        if args.command == "serve":
            return serve(args.site, args.host, args.port, not args.no_browser)
        print(f"ocb {args.command}: not implemented yet.", file=sys.stderr)
        return 2
    except ConfigError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
