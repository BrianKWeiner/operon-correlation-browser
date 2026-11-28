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
    out = compute(ref, [("c", cmp_)], tmp_path, Thresholds(), log=lambda m: None)
    assert out == {"c": {"R1": "C1", "R2": "C2"}}
