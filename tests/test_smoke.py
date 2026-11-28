import subprocess
import sys

import pytest

import ocb
from ocb.cli import build_parser, main


def test_version():
    assert ocb.__version__


def test_parser_accepts_documented_commands():
    parser = build_parser()
    assert parser.parse_args(["build", "c.yaml"]).command == "build"
    assert parser.parse_args(["build", "c.yaml", "--stage", "orthology"]).stage == "orthology"
    assert parser.parse_args(["validate", "c.yaml"]).command == "validate"
    assert parser.parse_args(["init", "out"]).command == "init"


def test_unknown_stage_rejected():
    with pytest.raises(SystemExit):
        build_parser().parse_args(["build", "c.yaml", "--stage", "nope"])


def test_stub_returns_nonzero():
    assert main(["init", "out"]) == 2
    assert main(["validate", "missing.yaml"]) == 1


def test_console_entry_point():
    out = subprocess.run(
        [sys.executable, "-m", "ocb.cli", "--version"], capture_output=True, text=True, check=True
    )
    assert out.stdout.startswith("ocb ")
