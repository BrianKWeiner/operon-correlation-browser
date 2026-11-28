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

    return parser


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
        print(f"ocb {args.command}: not implemented yet.", file=sys.stderr)
        return 2
    except ConfigError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
