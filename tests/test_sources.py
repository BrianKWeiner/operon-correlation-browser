"""The shared source-conversion helpers in ocb.sources.

These cover the traps that actually cost time when wiring up a new organism: identifiers
that arrive in several spellings at once, provenance that must notice a changed file, and
attribute values that contain commas.
"""

from __future__ import annotations

import csv
from pathlib import Path

from ocb.sources import (
    GeneMap,
    Liftover,
    Provenance,
    based_on,
    parse_gff_attrs,
    read_gff,
    write_operon_set,
    write_site_set,
)


def _genes(tmp_path: Path) -> Path:
    p = tmp_path / "genes.tsv"
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "replicon",
                "id",
                "name",
                "product",
                "start",
                "end",
                "strand",
                "type",
                "pseudo",
                "aliases",
            ]
        )
        for n, (gid, alias) in enumerate(
            [
                ("BSU00010", "BSU_00010;dnaA"),
                ("BSU00020", "BSU_00020;dnaN"),
                ("BSU00030", "BSU_00030;rlbA"),
            ]
        ):
            w.writerow(
                ["NC_000964.3", gid, "", "", n * 100 + 1, n * 100 + 99, "+", "CDS", 0, alias]
            )
    return p


def test_genemap_resolves_every_spelling_a_source_might_use(tmp_path):
    gm = GeneMap(_genes(tmp_path))
    assert gm("BSU00010") == "BSU00010"  # exact
    assert gm("bsu00010") == "BSU00010"  # case
    assert gm("BSU_00010") == "BSU00010"  # alias: the current RefSeq tag
    assert gm("dnaA") == "BSU00010"  # alias: the gene name
    assert gm("BSU99999") is None  # absent, not guessed at
    assert gm.how["exact"] == 1 and gm.how["alias"] == 2


def test_genemap_variants_hook_is_organism_specific(tmp_path):
    """TB needs a trailing-c rule; nothing else should pay for it."""
    gm = GeneMap(_genes(tmp_path), variants=lambda lo: [lo.rstrip("c")])
    assert gm("BSU00010c") == "BSU00010"
    assert gm.how["spelling variant"] == 1


def test_operon_members_come_out_in_chromosomal_order(tmp_path):
    """The viewer draws one bar per unit, so a scrambled member list must not make a gap."""
    gm = GeneMap(_genes(tmp_path))
    out = tmp_path / "operons"
    stats = write_operon_set(out, "k", [("U1", ["BSU00030", "BSU00010", "BSU00020"], "")], gm)
    rows = list(csv.DictReader(open(out / "k.tsv"), delimiter="\t"))
    assert [r["gene"] for r in rows] == ["BSU00010", "BSU00020", "BSU00030"]
    assert stats["units"] == 1 and stats["units_2plus"] == 1 and stats["genes_covered"] == 3


def test_unmappable_members_are_recorded_not_dropped(tmp_path):
    gm = GeneMap(_genes(tmp_path))
    out = tmp_path / "operons"
    stats = write_operon_set(out, "k", [("U1", ["BSU00010", "ZZZ1"], ""), ("U2", ["ZZZ2"], "")], gm)
    assert stats["units"] == 1  # U2 had no mappable member
    bad = {r["source_id"] for r in csv.DictReader(open(out / "k.unmapped.tsv"), delimiter="\t")}
    assert "ZZZ1" in bad and "ZZZ2" in bad and "U2" in bad  # the dropped unit is named too


def test_duplicate_members_collapse(tmp_path):
    gm = GeneMap(_genes(tmp_path))
    out = tmp_path / "operons"
    # BSU_00010 and dnaA are the same gene under two names.
    stats = write_operon_set(out, "k", [("U1", ["BSU00010", "BSU_00010", "dnaA"], "")], gm)
    assert stats["rows"] == 1


def test_gff_attribute_values_keep_their_commas(tmp_path):
    """BSGatlas writes locus_tag=BSU_00010,BSU00010 and Parent=a,b; splitting on commas
    here would silently lose members."""
    a = parse_gff_attrs(
        'ID=x;locus_tag=BSU_00010,BSU00010;Parent=op-1,gene-4;comment="Based on: A,B"'
    )
    assert a["locus_tag"] == "BSU_00010,BSU00010"
    assert a["Parent"].split(",") == ["op-1", "gene-4"]
    assert a["comment"] == "Based on: A,B"


def test_based_on_lists_sources_and_ignores_pubmed_ids(tmp_path):
    assert based_on("Sigma: A, Resolution: 0, Based on: DBTBS,BsubCyc, PubMed: 123,456") == {
        "DBTBS",
        "BsubCyc",
    }
    assert based_on("no provenance here") == set()


def test_read_gff_filters_by_type_and_parses_coordinates(tmp_path):
    p = tmp_path / "x.gff"
    p.write_text(
        "##gff-version 3\n"
        "basu168\tBSGatlas\tgene\t24\t297\t.\t-\t.\tID=g1;locus_tag=BSU00010\n"
        "basu168\tBSGatlas\toperon\t1\t99\t.\t+\t.\tID=o1\n"
    )
    feats = read_gff(p, want={"gene"})
    assert len(feats) == 1
    assert feats[0]["start"] == 24 and feats[0]["end"] == 297 and feats[0]["strand"] == "-"


def test_provenance_flags_a_changed_file(tmp_path, capsys):
    prov = Provenance(tmp_path / "PROVENANCE.tsv")
    d = tmp_path / "raw"
    d.mkdir()
    (d / "f.txt").write_text("one")
    prov.rows[("k", "f.txt")] = {
        "key": "k",
        "file": "raw/k/f.txt",
        "url": "u",
        "accessed": "2026-01-01",
        "sha256": "stale",
        "bytes": "3",
        "note": "",
    }
    prov.fetch("k", "f.txt", "u", d)  # exists, so no download; checksum differs
    assert "checksum changed" in capsys.readouterr().err
    prov.write()
    assert (tmp_path / "PROVENANCE.tsv").exists()


def test_site_set_counts_by_type(tmp_path):
    out = tmp_path / "sites"
    stats = write_site_set(
        out,
        "k",
        [
            ["NC_000913.3", 114, "+", "start", "internal", "exponential", 0.78],
            ["NC_000913.3", 980, "-", "end", "primary", "exponential", 1.2],
        ],
    )
    assert stats["sites"] == 2 and stats["n_start"] == 1 and stats["n_end"] == 1


def test_based_on_handles_the_real_bsgatlas_comment_format(tmp_path):
    """A TSS comment carries sigma, resolution and a PubMed list around the sources."""
    got = based_on(
        "Sigma: A, Resolution: 0, Based on: DBTBS,BsubCyc,Nicolas et al., "
        "PubMed: 2846289,2987848,17962296"
    )
    assert got == {"DBTBS", "BsubCyc", "Nicolas et al"}


def test_liftover_places_positions_across_an_indel():
    """The real case: two assemblies differing by a small insertion, so one global offset
    is wrong on one side of it."""
    import random

    random.seed(1)
    ref_left = "".join(random.choice("ACGT") for _ in range(3000))
    ref_right = "".join(random.choice("ACGT") for _ in range(3000))
    src = ref_left + ref_right
    ref = ref_left + "GGGGGGGGGGTTTTTTTTTT" + ref_right  # 20 nt inserted in the middle
    lift = Liftover(src, ref)
    assert lift(500) == 500  # before the insertion: unchanged
    assert lift(4000) == 4000 + 20  # after it: shifted by the insert
    assert lift.dropped == 0


def test_liftover_drops_rather_than_guesses():
    """A position whose flanks are not unique is dropped. A site in the wrong place is
    worse than a missing one, because nothing downstream can tell it is wrong."""
    unit = "ACGT" * 400
    lift = Liftover(unit, unit + unit)  # every flank occurs twice
    assert lift(800) is None and lift.dropped == 1
