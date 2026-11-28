"""Command-line entry points for ``ocb``.

Subcommands are stubs until their milestones land
(see OPERON_CORRELATION_BROWSER_PLAN.md, section 9).
"""

from __future__ import annotations

import argparse
import sys

from ocb import __version__

STAGES = ("ingest", "orthology", "correlate", "operons", "bundle")


def _not_yet(name: str) -> int:
    print(f"ocb {name}: not implemented yet.", file=sys.stderr)
    return 2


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

    p_val = sub.add_parser("validate", help="Check inputs and report identifier match rates.")
    p_val.add_argument("config", help="Path to the YAML configuration file.")

    p_init = sub.add_parser("init", help="Write a commented example configuration.")
    p_init.add_argument("dir", help="Directory to write the example configuration into.")

    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return _not_yet(args.command)


if __name__ == "__main__":
    raise SystemExit(main())
