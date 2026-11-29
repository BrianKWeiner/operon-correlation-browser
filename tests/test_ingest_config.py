import gzip
import json
from types import SimpleNamespace

import numpy as np

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from ocb.cli import main
from ocb.config import ConfigError, Genome, load_config
from ocb.ingest import read_genome, read_tables, write_tables


def _feat(ftype, start, end, strand, **q):
    return SeqFeature(FeatureLocation(start, end, strand), type=ftype,
                      qualifiers={k: [v] for k, v in q.items()})  # fmt: skip


def _write_genbank(path):
    chrom = SeqRecord(Seq("A" * 3000), id="TST_CHR.1", name="TST_CHR", description="test")
    chrom.annotations.update(molecule_type="DNA", topology="linear")
    chrom.features = [
        _feat("source", 0, 3000, 1, chromosome="1"),
        _feat("gene", 99, 400, 1, locus_tag="T_RS1", old_locus_tag="T0001", gene="abcA"),
        _feat(
            "CDS",
            99,
            400,
            1,
            locus_tag="T_RS1",
            old_locus_tag="T0001",
            product="first",
            translation="MAAA",
        ),
        _feat("gene", 499, 700, -1, locus_tag="T_RS2", old_locus_tag="T0002 T0002b"),
        _feat(
            "CDS",
            499,
            700,
            -1,
            locus_tag="T_RS2",
            old_locus_tag="T0002 T0002b",
            product="second",
            translation="MBBB",
        ),
        _feat("tRNA", 799, 870, 1, locus_tag="T_RS3", product="tRNA-Ala"),
        _feat("gene", 899, 1200, 1, locus_tag="T_RS4", old_locus_tag="T0004", pseudo=""),
        _feat("CDS", 1299, 1500, 1, locus_tag="T_RS5", old_locus_tag="T0001", product="dup"),
        _feat("CDS", 1599, 1800, 1, product="no tag", translation="MCCC"),
    ]
    span = SeqFeature(
        CompoundLocation([FeatureLocation(2899, 3000, 1), FeatureLocation(0, 50, 1)]),
        type="CDS",
        qualifiers={"locus_tag": ["T_RS6"], "translation": ["MDDD"]},
    )
    chrom.features.append(span)
    plasmid = SeqRecord(Seq("A" * 500), id="TST_PL.1", name="TST_PL", description="plasmid")
    plasmid.annotations.update(molecule_type="DNA", topology="circular")
    plasmid.features = [_feat("source", 0, 500, 1, plasmid="pT1"),
                        _feat("CDS", 9, 300, 1, locus_tag="T_RS7", translation="MEEE")]  # fmt: skip
    with gzip.open(path, "wt") as fh:
        SeqIO.write([chrom, plasmid], fh, "genbank")


@pytest.fixture
def gbk(tmp_path):
    p = tmp_path / "test.gbk.gz"
    _write_genbank(p)
    return p


def test_ingest_ids_types_and_replicons(gbk):
    g = Genome(
        "t", "Test", [gbk], ["old_locus_tag", "locus_tag"], topology={"TST_CHR.1": "circular"}
    )
    reps, report = read_genome(g)
    assert [r.id for r in reps] == ["TST_CHR.1", "TST_PL.1"]
    assert reps[0].topology == "circular"  # override beats the record
    assert reps[1].name == "plasmid pT1"
    genes = {x.id: x for x in reps[0].genes}
    assert genes["T0001"].name == "abcA" and genes["T0001"].protein == "MAAA"
    assert "T_RS1" in genes["T0001"].aliases
    assert genes["T0002"].strand == "-" and "T0002b" in genes["T0002"].aliases
    assert genes["T_RS3"].type == "tRNA"  # falls back to locus_tag
    assert genes["T0004"].pseudo and genes["T0004"].protein == ""
    assert "T0001_2" in genes  # duplicate renamed, not dropped
    assert any(i.startswith("TST_CHR.1:") for i in genes)  # placeholder, not dropped
    span = genes["T_RS6"]
    assert (span.start, span.end) == (2900, 50)
    assert report.duplicates and report.placeholders and report.multi_valued
    starts = [x.start for x in reps[0].genes]
    assert starts == sorted(starts)


def test_protein_coding_row_and_rewrite(gbk):
    g = Genome("t", "Test", [gbk], ["old_locus_tag", "locus_tag"], id_rewrite=[("^T0", "X")],
               gene_row="protein_coding")  # fmt: skip
    reps, _ = read_genome(g)
    ids = [x.id for x in reps[0].genes]
    assert "X001" in ids and "T_RS3" not in ids and "X004" not in ids


def test_tables_round_trip(gbk, tmp_path):
    g = Genome("t", "Test", [gbk], ["locus_tag"])
    reps, _ = read_genome(g)
    write_tables(reps, tmp_path / "work", "t")
    back = read_tables(tmp_path / "work", "t")
    assert [len(r.genes) for r in back] == [len(r.genes) for r in reps]
    assert back[0].genes[0].aliases == reps[0].genes[0].aliases
    assert (tmp_path / "work" / "t.proteins.faa").read_text().count(">") == 5


def _config(tmp_path, gbk, extra=""):
    p = tmp_path / "config.yaml"
    p.write_text(f"""
reference: {{name: Test, genbank: {gbk.name}}}
comparisons:
  - {{name: Other, genbank: {gbk.name}, id_qualifiers: [old_locus_tag, locus_tag]}}
{extra}
""")
    return p


def test_config_errors_name_the_problem(tmp_path, gbk):
    with pytest.raises(ConfigError, match="genes_in_view"):
        load_config(_config(tmp_path, gbk, "display: {genes_in_view: 14}"))
    with pytest.raises(ConfigError, match="maximum is 1"):
        cfg_path = tmp_path / "many.yaml"
        cfg_path.write_text(
            f"reference: {{name: R, genbank: {gbk.name}}}\ncomparisons:\n"
            + "".join(f"  - {{name: C{i}, genbank: {gbk.name}}}\n" for i in range(2))
        )
        load_config(cfg_path, max_comparisons=1)
    bad = tmp_path / "bad.yaml"
    bad.write_text("reference: {name: R, genbank: missing.gbk}\n")
    with pytest.raises(ConfigError, match="missing.gbk"):
        load_config(bad)


def test_build_end_to_end(tmp_path, gbk, capsys):
    (tmp_path / "orth.tsv").write_text("reference\tother\nT_RS1\tT0001\nT_RS2\tT0002\n")
    cfg = _config(tmp_path, gbk, "orthology: {table: orth.tsv}")
    assert main(["build", str(cfg)]) == 0
    site = tmp_path / "site"
    assert (site / "data.js").exists() and (site / "index.html").exists()
    assert main(["build", str(cfg), "--stage", "bundle"]) == 0
    out = capsys.readouterr().out
    assert "Other: 2 orthologs" in out


def test_build_with_expression_writes_scatter_data(tmp_path, gbk):
    (tmp_path / "orth.tsv").write_text("reference\tother\n")
    ids = ["T_RS1", "T_RS2", "T_RS3", "T_RS5", "T_RS6"]
    cols = [f"s{i}" for i in range(8)]
    rows = [
        "\t".join([g] + [str((i * 7 + j * 3) % 5) for j in range(8)]) for i, g in enumerate(ids)
    ]
    (tmp_path / "e.tsv").write_text("gene\t" + "\t".join(cols) + "\n" + "\n".join(rows) + "\n")
    (tmp_path / "s.tsv").write_text("gsm\tgse\n" + "".join(f"s{i}\tG{i // 4}\n" for i in range(8)))
    (tmp_path / "c.tsv").write_text(
        "sample\tgse\tcategory\ttitle\n"
        + "".join(f"s{i}\tG{i // 4}\t{'AB'[i % 2]}\tt{i}\n" for i in range(8))
    )
    extra = (
        "orthology: {table: orth.tsv}\n"
        "expression:\n"
        "  - {key: ex, name: Ex, matrix: e.tsv, samples: s.tsv, center_by: gse, scale: zscore,\n"
        "     min_group_size: 3, min_shared_samples: 3, categories: c.tsv}\n"
    )
    assert main(["build", str(_config(tmp_path, gbk, extra))]) == 0
    site = tmp_path / "site"
    assert (
        (site / "expr" / "ex" / "chunk_0000.js")
        .read_text()
        .startswith('window.OCB_EXPR_CHUNK("ex",0,')
    )
    samples = (site / "expr" / "ex" / "samples.js").read_text()
    assert '"categories":["A","B"]' in samples and '"title":["t0"' in samples
    assert '"scatter":{"chunk":100' in (site / "data.js").read_text()


def test_build_with_operon_sets(tmp_path, gbk):
    (tmp_path / "orth.tsv").write_text("reference\tother\n")
    (tmp_path / "ops.tsv").write_text(
        "gene\toperon\tcondition\nT_RS1\tu1\texp\nT_RS2\tu1\texp\nT_RS2\tu2\tstat\nNOPE\tu3\texp\n"
    )
    extra = (
        "orthology: {table: orth.tsv}\n"
        "operon_sets:\n"
        "  - {key: a, name: All, file: ops.tsv}\n"
        "  - {key: e, name: Exp, file: ops.tsv, condition: exp}\n"
    )
    assert main(["build", str(_config(tmp_path, gbk, extra))]) == 0
    js = (tmp_path / "site" / "data.js").read_text()
    data = json.loads(js[js.index("{") : js.rindex("}") + 1])
    sets = {s["key"]: s for s in data["operon_sets"]}
    assert [u["genes"] for u in sets["a"]["units"]] == [["T_RS1", "T_RS2"], ["T_RS2"]]
    assert [u["id"] for u in sets["e"]["units"]] == ["u1"]


def test_annotate_stage_skips_or_reuses(tmp_path, gbk):
    (tmp_path / "orth.tsv").write_text("reference\tother\n")
    cfg_path = _config(tmp_path, gbk, "orthology: {table: orth.tsv}\n")
    logs = []
    assert main(["build", str(cfg_path), "--stage", "ingest"]) == 0
    from ocb.config import load_config
    from ocb.pipeline import stage_annotate

    stage_annotate(load_config(cfg_path), logs.append)
    assert "skipped" in logs[-1]
    cfg_path.write_text(cfg_path.read_text() + "annotation: {pfam: true, cog: true}\n")
    cfg = load_config(cfg_path)
    for key in [cfg.reference.key] + [c.key for c in cfg.comparisons]:
        (cfg.work_dir / f"{key}.pfam.tsv").write_text("gene\n")
        (cfg.work_dir / f"{key}.cog.tsv").write_text("gene\n")
    stage_annotate(cfg, logs.append)  # outputs newer than proteins: nothing to download or run
    assert "up to date" in logs[-1]
    bad = cfg_path.read_text().replace(
        "annotation: {pfam: true, cog: true}", "annotation: {bogus: 1}"
    )
    cfg_path.write_text(bad)
    with pytest.raises(ConfigError, match="bogus"):
        stage_annotate(load_config(cfg_path), logs.append)


def test_public_build_leaves_out_private_sets(tmp_path, gbk):
    (tmp_path / "orth.tsv").write_text("reference\tother\n")
    (tmp_path / "ops.tsv").write_text("gene\toperon\nT_RS1\tu1\nT_RS2\tu1\n")
    extra = (
        "orthology: {table: orth.tsv}\n"
        "operon_sets:\n"
        "  - {key: open, name: Open, file: ops.tsv, pmid: 17652327}\n"
        "  - {key: closed, name: Closed, file: ops.tsv, redistribute: false}\n"
    )
    cfg = _config(tmp_path, gbk, extra)
    assert main(["build", str(cfg)]) == 0
    assert (
        main(
            ["build", str(cfg), "--stage", "bundle", "--public", "--output", str(tmp_path / "pub")]
        )
        == 0
    )
    full = (tmp_path / "site" / "data.js").read_text()
    pub = (tmp_path / "pub" / "data.js").read_text()
    assert '"key":"closed"' in full.replace(" ", "") and '"key":"closed"' not in pub.replace(
        " ", ""
    )
    assert "pubmed.ncbi.nlm.nih.gov/17652327" in pub


def test_build_with_site_sets(tmp_path, gbk):
    (tmp_path / "orth.tsv").write_text("reference\tother\n")
    (tmp_path / "s.tsv").write_text(
        "replicon\tposition\tstrand\ttype\tclass\tcondition\tscore\n"
        "REPLACE\t150\t+\tstart\tinternal\texp\t3.5\n"
        "REPLACE\t900\t-\tend\t\t\t\n"
        "NOPE.1\t10\t+\tstart\t\t\t\n"
    )
    extra = "orthology: {table: orth.tsv}\nsite_sets:\n  - {key: t, name: T, file: s.tsv, pmid: 24268774}\n"
    cfg = _config(tmp_path, gbk, extra)
    assert main(["build", str(cfg), "--stage", "ingest"]) == 0
    from ocb.config import load_config as _lc

    c = _lc(cfg)
    rep = read_tables(c.work_dir, c.reference.key)[0].id
    (tmp_path / "s.tsv").write_text(
        (tmp_path / "s.tsv").read_text().replace("REPLACE", rep.split(".")[0])
    )
    assert main(["build", str(cfg)]) == 0
    js = (tmp_path / "site" / "data.js").read_text()
    data = json.loads(js[js.index("{") : js.rindex("}") + 1])
    sites = data["site_sets"][0]["sites"]
    assert [s["position"] for s in sites] == [
        150,
        900,
    ]  # unversioned accession matched, unknown dropped
    assert sites[0]["replicon"] == rep and sites[0]["score"] == 3.5 and "class" not in sites[1]
    assert data["site_sets"][0]["url"].endswith("/24268774/")


def test_build_with_junctions_gene_tables_and_flags(tmp_path, gbk):
    (tmp_path / "orth.tsv").write_text("reference\tother\n")
    extra = "orthology: {table: orth.tsv}\n"
    cfg = _config(tmp_path, gbk, extra)
    assert main(["build", str(cfg), "--stage", "ingest"]) == 0
    from ocb.config import load_config as _lc

    c = _lc(cfg)
    genes = read_tables(c.work_dir, c.reference.key)[0].genes
    a, b = genes[0].id, genes[1].id
    (tmp_path / "j.tsv").write_text(
        "# comment\nupstream\tdownstream\tstart\tantisense\tterminator\tterminator_mfe\treadthrough\treadthrough_n\n"
        f"{a}\t{b}\tleaderless\t1\tcanonical\t-14.2\t0.25\t40\n"
        "NOPE\tNOPE2\tnone\t0\tnone\t\t\t\n"
    )
    (tmp_path / "g.tsv").write_text(f"gene\tcall\tnote\n{a}\tessential\tsee this\n{b}\t\t\n")
    cfg.write_text(
        cfg.read_text()
        + "junctions: {file: j.tsv, redistribute: false, sources: {start: S}}\n"
        + "gene_tables:\n  - {key: ess, name: Ess, file: g.tsv, columns: {call: Call}}\n"
    )
    assert main(["build", str(cfg)]) == 0
    js = (tmp_path / "site" / "data.js").read_text()
    data = json.loads(js[js.index("{") : js.rindex("}") + 1])
    j = data["junctions"]
    assert j["features"] == ["start", "antisense", "terminator", "readthrough"]
    assert j["rows"] == {
        f"{a}|{b}": {"s": "leaderless", "a": 1, "t": "canonical", "tm": -14.2, "rt": 0.25, "rn": 40}
    }
    assert j["sources"] == {"start": "S"}
    t = data["gene_tables"][0]
    assert t["columns"] == ["Call"] and t["rows"] == {a: ["essential", "see this"]}
    assert isinstance(data["similar_pairs"], list)
    assert main(["build", str(cfg), "--stage", "bundle", "--public"]) == 0
    js = (tmp_path / "site" / "data.js").read_text()
    assert json.loads(js[js.index("{") : js.rindex("}") + 1])["junctions"] is None


def test_gene_pages_redirect_and_cleanup(tmp_path):
    """gene_pages writes one redirect page per reference gene, skips unsafe or reserved IDs,
    and removes its pages again when turned off."""
    from ocb.bundle import write_site

    genes = [{"id": x, "name": n} for x, n in
             [("Rv0001", "dnaA"), ("Rv3504", ""), ("index", ""), ("bad/id", ""), ("Rv0002", "Rv0002")]]  # fmt: skip
    data = {"meta": {"title": "Test <Browser>"}, "reference": {"replicons": [{"genes": genes}]}}
    write_site(data, tmp_path, gene_pages=True)
    page = (tmp_path / "Rv0001.html").read_text()
    assert 'url=index.html#Rv0001"' in page and 'location.replace("index.html#Rv0001")' in page
    assert "Rv0001 dnaA: Test &lt;Browser&gt;" in page
    assert (tmp_path / "Rv3504.html").exists() and (tmp_path / "Rv0002.html").exists()
    assert "index.html#index" not in (tmp_path / "index.html").read_text()
    assert not list(tmp_path.glob("bad*"))
    assert (tmp_path / "gene_pages.txt").read_text().split() == [
        "Rv0001.html",
        "Rv3504.html",
        "Rv0002.html",
    ]
    data["reference"]["replicons"][0]["genes"] = genes[:1]
    write_site(data, tmp_path, gene_pages=True)
    assert not (tmp_path / "Rv3504.html").exists() and (tmp_path / "Rv0001.html").exists()
    write_site(data, tmp_path, gene_pages=False)
    assert not (tmp_path / "Rv0001.html").exists() and not (tmp_path / "gene_pages.txt").exists()
    assert (tmp_path / "index.html").exists()


def test_build_with_regulators(tmp_path, monkeypatch):
    """A regulators block loads targets and motifs, computes regulator-to-target correlations
    from the expression values, and leaves a regulator's correlation with itself out."""
    from ocb.pipeline import _read_regulators

    work = tmp_path / "work"
    work.mkdir()
    genes = [f"G{i:03d}" for i in range(6)]
    rows = np.array([
        [1.0, 2.0, 3.0, 4.0],
        [1.0, 2.0, 3.0, 4.0],      # G001 tracks G000 exactly
        [4.0, 3.0, 2.0, 1.0],      # G002 is its mirror
        [1.0, 1.0, 1.0, 1.0],
        [2.0, 1.0, 4.0, 3.0],
        [0.0, 1.0, 0.0, 1.0],
    ])  # fmt: skip
    np.savez(work / "ds.values.npz", values=rows, genes=np.array(genes),
             samples=np.array(["s1", "s2", "s3", "s4"]))  # fmt: skip

    d = tmp_path / "data"
    d.mkdir()
    (d / "targets.tsv").write_text(
        "# header comment\n"
        "regulator\ttarget\tdistance\teffect\teffect_size\teffect_p\n"
        "G000\tG000\t-5\tno\t0.1\t0.9\n"
        "G000\tG001\t-40\tIND\t2.5\t0.001\n"
        "G000\tG002\t12\tREP\t-1.5\t0.004\n"
        "G000\tNOPE\t3\tno\t0\t1\n"
    )
    (d / "motifs.tsv").write_text(
        "regulator\tconsensus\te_value\tn_sites\tpwm\n"
        "G000\tACGT\t1e-9\t12\t0.9,0.03,0.03,0.04;0.03,0.9,0.03,0.04\n"
        "G004\tttGACA\t0.004\t7\t\n"
    )
    cfg = SimpleNamespace(
        path=tmp_path / "config.yaml", work_dir=work,
        raw={"regulators": {"name": "Binding", "file": "data/targets.tsv",
                            "motifs": "data/motifs.tsv", "source": "synthetic"}},
    )  # fmt: skip
    rep = SimpleNamespace(genes=[SimpleNamespace(id=g) for g in genes])
    out = _read_regulators(cfg, [rep], [{"key": "ds", "name": "DS"}], log=lambda *a: None)

    assert set(out["tfs"]) == {"G000", "G004"}
    t = {x["g"]: x for x in out["tfs"]["G000"]["targets"]}
    assert set(t) == {"G000", "G001", "G002"}, "a target outside the reference is dropped"
    assert t["G001"]["r"]["ds"] == 1.0
    assert t["G002"]["r"]["ds"] == -1.0
    assert t["G000"]["r"] == {}, "no correlation of a regulator with itself"
    assert t["G001"]["e"] == "IND" and t["G001"]["lfc"] == 2.5
    assert out["tfs"]["G000"]["targets"][0]["g"] == "G001", "induced targets sort first"
    assert len(out["tfs"]["G000"]["motif"]["pwm"]) == 2
    assert "pwm" not in out["tfs"]["G004"]["motif"]
    assert out["tfs"]["G004"]["motif"]["consensus"] == "ttGACA"
