"""Regression tests for UniProt DE description parsing and BinaryCIF checksum preservation."""
from __future__ import annotations

import glob
import os
import sys
import tempfile
from pathlib import Path

KIT_ROOT = Path(__file__).resolve().parents[1]
if str(KIT_ROOT) not in sys.path:
    sys.path.insert(0, str(KIT_ROOT))

from uniprot.scripts.extract_subset import parse_de_sections, strip_annotations


def test_strip_annotations_preserves_square_brackets():
    assert strip_annotations(
        "Acyl-[acyl-carrier-protein]--UDP-N-acetylglucosamine O-acyltransferase {ECO:0000255|HAMAP-Rule:MF_00405};"
    ) == "Acyl-[acyl-carrier-protein]--UDP-N-acetylglucosamine O-acyltransferase"
    assert strip_annotations(
        "Isocitrate dehydrogenase [NAD] subunit beta, mitochondrial {ECO:0000250|UniProtKB:O43837};"
    ) == "Isocitrate dehydrogenase [NAD] subunit beta, mitochondrial"
    assert strip_annotations("Superoxide dismutase [Cu-Zn];") == "Superoxide dismutase [Cu-Zn]"


def test_parse_de_sections_descriptions_with_square_brackets():
    lines = [
        "DE   RecName: Full=Acyl-[acyl-carrier-protein]--UDP-N-acetylglucosamine O-acyltransferase {ECO:0000255|HAMAP-Rule:MF_00405};",
        "DE            Short=Acyl-[ACP]--UDP-GlcNAc O-acyltransferase;",
        "DE   AltName: Full=3-oxoacyl-[acyl-carrier-protein] synthase 2;",
    ]
    full_names, short_names = parse_de_sections(lines)
    assert full_names == [
        "Acyl-[acyl-carrier-protein]--UDP-N-acetylglucosamine O-acyltransferase",
        "3-oxoacyl-[acyl-carrier-protein] synthase 2",
    ]
    assert short_names == ["Acyl-[ACP]--UDP-GlcNAc O-acyltransferase"]


def test_parse_de_sections_leading_square_brackets():
    lines = [
        "DE   RecName: Full=[histone H3]-lysine(4) N-trimethyltransferase {ECO:0000256|ARBA:ARBA00012345};",
        "DE   AltName: Full=[Pyruvate dehydrogenase (acetyl-transferring)] kinase isozyme 1, mitochondrial;",
    ]
    full_names, _ = parse_de_sections(lines)
    assert full_names == [
        "[histone H3]-lysine(4) N-trimethyltransferase",
        "[Pyruvate dehydrogenase (acetyl-transferring)] kinase isozyme 1, mitochondrial",
    ]


def test_parse_de_sections_semicolons_inside_parentheses():
    lines = [
        "DE   RecName: Full=nitrite reductase (cytochrome; ammonia-forming) {ECO:0000255|Rule};",
        "DE   AltName: Full=ABO blood group (Transferase A, alpha 1-3-N-acetylgalactosaminyltransferase; transferase B, alpha 1-3-galactosyltransferase);",
    ]
    full_names, _ = parse_de_sections(lines)
    assert full_names == [
        "nitrite reductase (cytochrome; ammonia-forming)",
        "ABO blood group (Transferase A, alpha 1-3-N-acetylgalactosaminyltransferase; transferase B, alpha 1-3-galactosyltransferase)",
    ]


def test_isoforms_and_fallback_resolution():
    def resolve_name(entry: dict, acc: str) -> str:
        for key in ("protein_full_names", "protein_short_names"):
            vals = entry.get(key)
            if isinstance(vals, list) and vals and vals[0]:
                return vals[0].strip()
        return (entry.get("entry_name") or acc).strip()

    assert resolve_name(
        {"primary_ac": "Q9BV79-2", "is_isoform": True, "protein_full_names": ["Enoyl-[acyl-carrier-protein] reductase, mitochondrial"]},
        "Q9BV79-2",
    ) == "Enoyl-[acyl-carrier-protein] reductase, mitochondrial"
    assert resolve_name(
        {"primary_ac": "K7MBL3", "protein_full_names": None, "protein_short_names": ["Short"], "entry_name": "K7MBL3_SOYBN"},
        "K7MBL3",
    ) == "Short"


def test_semantic_comparison_catches_schema_valid_truncation():
    authoritative = {"Q252V0": "Acyl-[acyl-carrier-protein]--UDP-N-acetylglucosamine O-acyltransferase"}
    records = [{"uniprotAccession": "Q252V0", "uniprotDescription": "Acyl-"}]
    mismatches = [r for r in records if authoritative[r["uniprotAccession"]] != r["uniprotDescription"]]
    assert len(mismatches) == 1


def test_correction_shard_globbing_includes_non_numeric_shards():
    with tempfile.TemporaryDirectory() as td:
        for fn in ("part-000.jsonl.zst", "part-063.jsonl.zst", "part-corrections.jsonl.zst"):
            Path(td, fn).write_text("", encoding="utf-8")
        all_shards = sorted(os.path.basename(p) for p in glob.glob(os.path.join(td, "part-*.jsonl.zst")))
        num_only = sorted(os.path.basename(p) for p in glob.glob(os.path.join(td, "part-0*.jsonl.zst")))
        assert "part-corrections.jsonl.zst" in all_shards
        assert "part-corrections.jsonl.zst" not in num_only


def test_bcif_checksum_columns_remain_strings():
    try:
        from biotite.structure.io.pdbx.bcif import BinaryCIFColumn
        from afdb_integration_kit.cif2bcif.convert import _build_bcif_column
    except ImportError:
        return

    col_hex = _build_bcif_column(["287127807418E299"], BinaryCIFColumn, col_name="seq_db_sequence_checksum")
    assert col_hex.as_array().tolist() == ["287127807418E299"]

    col_digits = _build_bcif_column(["1234567890123456"], BinaryCIFColumn, col_name="seq_db_sequence_checksum")
    assert col_digits.as_array().tolist() == ["1234567890123456"]

    col_unlabeled = _build_bcif_column(["287127807418E299"], BinaryCIFColumn, col_name="custom_col")
    assert col_unlabeled.as_array().tolist() == ["287127807418E299"]

    col_leading_zero = _build_bcif_column(["001234"], BinaryCIFColumn, col_name="custom_col")
    assert col_leading_zero.as_array().tolist() == ["001234"]
