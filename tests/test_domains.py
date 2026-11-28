"""Pfam and COG annotation: parsing and clan-overlap resolution (offline)."""

import random

import pytest

from ocb import domains as D


def dom(gene, acc, clan, start, end, evalue, score=50.0):
    return D.Domain(gene, 300, acc, acc.lower(), "", clan, start, end, 1, 50, 50, score, evalue)


def test_same_clan_overlap_keeps_lower_evalue():
    hits = [
        dom("g1", "PF1", "CL1", 10, 100, 1e-10),
        dom("g1", "PF2", "CL1", 50, 140, 1e-20),  # better, overlaps PF1
        dom("g1", "PF3", "CL2", 60, 120, 1e-5),  # other clan: kept despite overlap
        dom("g1", "PF4", "", 70, 90, 1e-3),  # no clan: kept
        dom("g1", "PF5", "CL1", 150, 200, 1e-4),  # same clan, no overlap: kept
        dom("g2", "PF1", "CL1", 10, 100, 1e-10),  # other protein: independent
    ]
    kept = D.resolve_clan_overlaps(hits)
    assert [(d.gene, d.pfam_acc) for d in kept] == [
        ("g1", "PF2"), ("g1", "PF3"), ("g1", "PF4"), ("g1", "PF5"), ("g2", "PF1"),
    ]  # fmt: skip


def test_adjacent_domains_do_not_overlap():
    kept = D.resolve_clan_overlaps(
        [dom("g", "PF1", "CL1", 1, 50, 1e-9), dom("g", "PF2", "CL1", 51, 90, 1e-3)]
    )
    assert len(kept) == 2


def test_clans_and_versions(tmp_path):
    p = tmp_path / "clans.tsv"
    p.write_text("PF00109\tCL0046\tThiolase\tketoacyl-synt\tdesc\nPF00550\t\t\tPP-binding\td\n")
    assert D.read_clans(p) == {"PF00109": "CL0046"}
    assert D.strip_version("PF00109.32") == "PF00109"


def test_cog_tables_both_releases(tmp_path):
    d20 = tmp_path / "cog-20.def.tab"
    d20.write_bytes(b"COG0001\tH\tGlutamate-1-semialdehyde aminotransferase\tHemL\t\t\t\n"
                    b"COG0002\tE\tN-acetyl \x96 reductase\tArgC\t\t\t\n")  # fmt: skip
    d24 = tmp_path / "cog-24.def.tab"
    d24.write_text("COG0002\tEH\tNew name\tArgC\t\t\t\n")
    defs = D.read_cog_defs([d24, d20])
    assert defs["COG0002"].categories == "EH" and defs["COG0002"].name == "New name"
    assert defs["COG0001"].categories == "H"
    f20 = tmp_path / "fun-20.tab"
    f20.write_text("J\tFCCCFC\tTranslation, ribosomal structure and biogenesis\n")
    f24 = tmp_path / "cog-24.fun.tab"
    f24.write_text(
        "1\tINFORMATION STORAGE AND PROCESSING\nX\t2\tMobilome: prophages, transposons\n"
    )
    cats = D.read_cog_categories([f24, f20])
    assert cats == {"J": "Translation, ribosomal structure and biogenesis",
                    "X": "Mobilome: prophages, transposons"}  # fmt: skip


def test_cdd_title_fallback():
    cats = {"H": "Coenzyme transport and metabolism", "I": "Lipid transport and metabolism"}
    title = (
        "COG9999, AbcD, Some enzyme, family 2 [Lipid transport and metabolism, "
        "Coenzyme transport and metabolism].  Some text."
    )
    cog, d = D.parse_cdd_title(title, cats)
    assert cog == "COG9999" and d.categories == "IH" and d.name == "Some enzyme, family 2"


def test_rpsblast_best_hit_per_protein():
    lines = [
        "q0\tCOG0001, HemL, x [y].\t1e-30\t120.0",
        "q0\tCOG0002, ArgC, x [y].\t1e-40\t150.0",  # best for q0
        "q1\tCOG0003, ArsA, x [y].\t1e-3\t40.0",  # fails the E-value cut
        "q2\tCOG0004, Foo, x [y].\t1e-8\t60.0",
    ]
    hits = D.parse_rpsblast(lines, ["a", "b", "c"], 1e-5)
    assert [(h.gene, h.cog, h.score) for h in hits] == [
        ("a", "COG0002", 150.0),
        ("c", "COG0004", 60.0),
    ]
    rows = D.cog_rows(hits, {"COG0002": D.CogDef("E", "N-acetyl")}, {})
    assert rows[0] == ["a", "COG0002", "E", "N-acetyl", "1.00e-40", "150.0"]
    assert rows[1][:4] == ["c", "COG0004", "", "x"]  # unknown COG: name from the CDD title


# ------------------------------------------------- end to end with tiny HMMs

AA = "ACDEFGHIKLMNPQRSTVWY"


def _mutate(rng, seq, n):
    s = list(seq)
    for i in rng.sample(range(len(s)), n):
        s[i] = rng.choice(AA)
    return "".join(s)


def _build(name, acc, members, alphabet):
    from pyhmmer.easel import TextMSA, TextSequence
    from pyhmmer.plan7 import Background, Builder

    msa = TextMSA(
        name=name.encode(),
        sequences=[TextSequence(name=f"s{i}".encode(), sequence=m) for i, m in enumerate(members)],
    )
    hmm, _, _ = Builder(alphabet).build_msa(msa.digitize(alphabet), Background(alphabet))
    hmm.accession = acc
    hmm.description = f"{name} family"
    hmm.cutoffs.gathering = (15.0, 15.0)
    return hmm


def test_search_pfam_with_tiny_hmms():
    pytest.importorskip("pyhmmer")
    from pyhmmer.easel import Alphabet

    rng = random.Random(7)
    alphabet = Alphabet.amino()
    motif_a = "".join(rng.choice(AA) for _ in range(60))
    motif_b = "".join(rng.choice(AA) for _ in range(60))
    hmms = [
        _build("FamA", "PF90001.1", [_mutate(rng, motif_a, 3) for _ in range(6)], alphabet),
        # same region, noisier alignment: a weaker hit of the same clan
        _build("FamA2", "PF90002.1", [_mutate(rng, motif_a, 20) for _ in range(6)], alphabet),
        _build("FamB", "PF90003.1", [_mutate(rng, motif_b, 3) for _ in range(6)], alphabet),
    ]
    flank = "".join(rng.choice(AA) for _ in range(40))
    protein = flank + motif_a + flank + motif_b + flank
    random_protein = "".join(rng.choice(AA) for _ in range(200))
    proteomes = {"g": [("p1", protein + "*"), ("p2", random_protein)]}
    clans = {"PF90001": "CL9", "PF90002": "CL9"}

    out = D.search_pfam(proteomes, hmms, clans, cpus=1)["g"]
    assert [(d.gene, d.pfam_acc) for d in out] == [("p1", "PF90001"), ("p1", "PF90003")]
    a, b = out
    assert a.length == len(protein) and a.clan == "CL9" and b.clan == ""
    assert abs(a.start - 41) <= 3 and abs(a.end - 100) <= 3  # envelope, 1-based
    assert a.hmm_length == 60 and 1 <= a.hmm_start < a.hmm_end <= 60
    assert a.pfam_name == "FamA" and a.description == "FamA family"

    # without the clan the weaker overlapping family survives
    out = D.search_pfam(proteomes, hmms, {}, cpus=1)["g"]
    assert {d.pfam_acc for d in out} == {"PF90001", "PF90002", "PF90003"}
