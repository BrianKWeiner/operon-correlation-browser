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


def test_validate_missing_config():
    assert main(["validate", "missing.yaml"]) == 1


def test_init_writes_a_loadable_template(tmp_path):
    from ocb.config import load_config

    out = tmp_path / "proj"
    assert main(["init", str(out)]) == 0
    assert (out / "data").is_dir()
    from ocb.config import ConfigError

    with pytest.raises(ConfigError, match="reference.genbank: file not found"):
        load_config(out / "config.yaml")  # a helpful message until the user adds files
    for name in ["reference.gbk.gz", "relative1.gbk.gz", "relative2.gbk.gz", "expression.tsv.gz"]:
        (out / "data" / name).write_bytes(b"")
    cfg = load_config(out / "config.yaml")  # the template itself is a valid configuration
    assert cfg.reference.key == "ref" and [c.key for c in cfg.comparisons] == ["rel1", "rel2"]
    assert main(["init", str(out)]) == 1  # never overwrites


def test_console_entry_point():
    out = subprocess.run(
        [sys.executable, "-m", "ocb.cli", "--version"], capture_output=True, text=True, check=True
    )
    assert out.stdout.startswith("ocb ")
