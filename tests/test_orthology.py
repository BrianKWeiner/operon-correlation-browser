import shutil

import pytest

from ocb.orthology import (
    Hit,
    Thresholds,
    best_hits,
    compute,
    read_table,
    reciprocal_best_hits,
    write_table,
)


def h(q, s, bits, pid=60.0, ln=100, ql=100, sl=100, ev=1e-30):
    return Hit(q, s, pid, ln, ql, sl, ev, bits)


def test_best_hit_and_thresholds():
    th = Thresholds(min_identity=30, min_coverage=50)
    hits = [
        h("a", "x", 200), h("a", "y", 300),       # y wins on bit score
        h("b", "x", 500, pid=20),                  # fails identity
        h("c", "x", 500, ln=40),                   # fails coverage
        h("d", "z", 100), h("d", "w", 100),        # tie: lower id wins
    ]  # fmt: skip
    assert best_hits(hits, th) == {"a": "y", "d": "w"}


def test_reciprocal_best_hits():
    assert reciprocal_best_hits({"a": "x", "b": "y"}, {"x": "a", "y": "c"}) == {"a": "x"}


def test_table_round_trip(tmp_path):
    p = tmp_path / "o.tsv"
    write_table(p, ["r1", "r2", "r3"], {"c1": {"r1": "x1"}, "c2": {"r2": "y2"}}, "ref")
    back = read_table(p, {"r1", "r2", "r3"}, {"c1": {"x1"}, "c2": {"y2"}}, log=lambda m: None)
    assert back == {"c1": {"r1": "x1"}, "c2": {"r2": "y2"}}


@pytest.mark.skipif(shutil.which("diamond") is None, reason="DIAMOND not installed")
def test_diamond_toy_proteomes(tmp_path):
    # Two reference proteins with clear counterparts, one decoy with no match.
    p1 = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAACRESVPALL"
    p2 = "MSDNGPQNQRNAPRITFGGPSDSTGSNQNGERSGARSKQRRPQGLPNNTASWFTALTQHGKEDLKFPRGQGVPINTNSSPDDQIGYYRRATRRIRGGDGKMKDLSPRWYFYYLGTGPEAGLPYGANKDGIIWVATEGALNTPKDHIGTRNPANNAAIVLQLPQGTTLPKGFYAEGSRGGSQASSRSSSRSRNSSRNSTPGSSRGTSPARMAGNGGDAALALLLLDRLNQLESKMSGKGQQQQGQTVTKKSAAEASKKPRQKRTATKAYNVTQAFGRRGPEQTQGNFGDQELIRQGTDYKHWPQIAQFAPSASAFFGMSRIGMEVTPSGTWLTYTGAIKLDDKDPNFKDQVILLNKHIDAYKTFPPTEPKKDKKKKADETQALPQRQKKQQTVTLLPAADLDDFSKQLQQSMSSADSTQA"
    decoy = "MGGGGSGGGGSGGGGSGGGGSGGGGSGGGGSGGGGSGGGGSGGGGSGGGGSGGGGSGGGGSGGGGS"

    def mutate(seq, every=9):
        return "".join("A" if i % every == 0 and c != "A" else c for i, c in enumerate(seq))

    ref = tmp_path / "ref.faa"
    ref.write_text(f">R1\n{p1}\n>R2\n{p2}\n>R3\n{decoy}\n")
    cmp_ = tmp_path / "cmp.faa"
    cmp_.write_text(f">C2\n{mutate(p2)}\n>C1\n{mutate(p1)}\n")
    out, _ = compute(ref, [("c", cmp_)], tmp_path, Thresholds(), log=lambda m: None)
    assert out == {"c": {"R1": "C1", "R2": "C2"}}


def test_synteny_rescue_and_correct():
    from types import SimpleNamespace as NS

    from ocb.orthology import Layout, synteny_assign

    def layout(prefix, n, extra=()):
        genes = [NS(id=f"{prefix}{i}") for i in range(n)] + [NS(id=e) for e in extra]
        return Layout.from_replicons([NS(id="r", topology="linear", genes=genes)])

    ref = layout("g", 20)
    cmp_ = layout("h", 20, extra=[f"x{i}" for i in range(20)] + ["far1", "far2", "far3"])
    rbh = {f"g{i}": f"h{i}" for i in range(20) if i not in (5, 12)}
    rbh["g12"] = "far2"  # best hit is an isolated paralog
    hits_fwd = [
        h("g5", "far1", 300), h("g5", "h5", 120),  # stronger hit far away, weaker one in place
        h("g12", "far2", 200), h("g12", "h12", 150),
        h("g12", "far3", 190),
    ]  # fmt: skip
    th = Thresholds()
    orth, method = synteny_assign(rbh, hits_fwd, [], ref, cmp_, th)
    assert orth["g5"] == "h5" and method["g5"] == "synteny_rescue"
    assert orth["g12"] == "h12" and method["g12"] == "synteny_correct"
    assert method["g0"] == "rbh"

    off = Thresholds(synteny_rescue=False, synteny_correct=False)
    orth, _ = synteny_assign(rbh, hits_fwd, [], ref, cmp_, off)
    assert "g5" not in orth and orth["g12"] == "far2"

    strict = Thresholds(synteny_min_score_ratio=0.9)  # 150 < 0.9 * 200: keep the best hit
    orth, _ = synteny_assign(rbh, hits_fwd, [], ref, cmp_, strict)
    assert orth["g12"] == "far2"
