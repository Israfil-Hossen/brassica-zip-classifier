"""Sanity tests for BST classifier."""

from bzc.classifier import (
    ROGERS_POSITIONS,
    STRICTLY_INVARIANT,
    PROPERTY_GROUPS,
    get_property,
    classify_novel,
    lookup_classification,
    load_reference_alignment,
    load_reference_classification,
    load_bst_calibration,
)


def test_rogers_positions_has_12():
    assert len(ROGERS_POSITIONS) == 12


def test_strictly_invariant_has_4():
    assert STRICTLY_INVARIANT == {96: "H", 198: "S", 224: "H", 295: "Y"}


def test_property_groups_cover_all_amino_acids():
    standard = set("ACDEFGHIKLMNPQRSTVWY")
    covered = set()
    for residues in PROPERTY_GROUPS.values():
        covered.update(residues)
    assert standard.issubset(covered)


def test_get_property():
    assert get_property("D") == "carboxylate"
    assert get_property("H") == "histidine"
    assert get_property("S") == "hydroxyl"
    assert get_property("-") == "gap"


def test_reference_alignment_has_55_sequences():
    aln = load_reference_alignment()
    assert len(aln) == 55, "Expected 55 sequences (1 BbZIP + 16 AtZIPs + 38 BnZIPs)"
    assert "AtIRT1" in aln
    assert "BbZIP" in aln


def test_reference_classification_has_38_bnzips():
    df = load_reference_classification()
    assert len(df) == 38


def test_atirt1_residues_in_calibration_table():
    """AtIRT1 must show H/D/E at R96/R100/R103 in the BST table."""
    df = load_bst_calibration()
    row = df[df["Sequence"] == "AtIRT1"].iloc[0]
    assert row["R96"] == "H"
    assert row["R100"] == "D"
    assert row["R103"] == "E"
    assert row["R136"] == "D"
    assert row["R198"] == "S"
    assert row["R224"] == "H"
    assert row["R228"] == "E"
    assert row["R295"] == "Y"


def test_lookup_known_bnzip():
    result = lookup_classification("BnaA02g07030D")
    assert result is not None
    assert "BROAD" in result.bst_classification


def test_lookup_unknown_returns_none():
    assert lookup_classification("Bna_doesnt_exist_999") is None


def test_short_sequence_classified_as_fragment():
    short = "MAAA" * 30  # 120 aa
    result = classify_novel(short, sequence_id="short_test")
    assert result.bst_classification == "PSEUDOGENE_OR_FRAGMENT"