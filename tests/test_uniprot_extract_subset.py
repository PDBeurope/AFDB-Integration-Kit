import pytest

from uniprot.scripts.extract_subset import (
    build_entry_payload,
    parse_de_sections,
    parse_var_seq,
    strip_annotations,
    shard_key_for_target,
    stable_shard_for_accession,
    stable_shard_for_target,
)


def test_parse_de_sections_includes_subname_full() -> None:
    lines = [
        "ID   Q64890_ADEM1            Unreviewed;        97 AA.",
        "AC   Q64890;",
        "DE   SubName: Full=Adenovirus type 1 early regions 1A and 1B DNA {ECO:0000313|EMBL:AAA42426.1};",
    ]

    full_names, short_names = parse_de_sections(lines)

    assert full_names == ["Adenovirus type 1 early regions 1A and 1B DNA"]
    assert short_names == []


def test_parse_de_sections_prefers_recname_before_altname() -> None:
    lines = [
        "DE   RecName: Full=Genome polyprotein;",
        "DE   AltName: Full=Core protein;",
        "DE   RecName: Short=NS1;",
    ]

    full_names, short_names = parse_de_sections(lines)

    assert full_names[0] == "Genome polyprotein"
    assert "Core protein" in full_names
    assert short_names == ["NS1"]


def test_parse_de_sections_includes_alt_special_name_fields() -> None:
    lines = [
        "DE   AltName: Allergen=Api m 1;",
        "DE   AltName: Biotech=Etanercept;",
        "DE   AltName: CD_antigen=CD177;",
        "DE   AltName: INN=Adalimumab;",
    ]

    full_names, short_names = parse_de_sections(lines)

    assert full_names == ["Api m 1", "Etanercept", "CD177", "Adalimumab"]
    assert short_names == []


def test_build_entry_payload_skips_external_isoforms() -> None:
    lines = [
        "ID   TEST_HUMAN              Reviewed;         5 AA.",
        "AC   P12345;",
        "DE   RecName: Full=Test protein;",
        "SQ   SEQUENCE   5 AA;  500 MW;  ABCDEF1234567890 CRC64;",
        "     MTEST",
        "CC   -!- ALTERNATIVE PRODUCTS:",
        "CC       Event=Alternative splicing; Named isoforms=2;",
        "CC         Name=1;",
        "CC           IsoId=P12345-1; Sequence=Displayed;",
        "CC         Name=2;",
        "CC           IsoId=P12345-2; Sequence=External;",
    ]

    rows = build_entry_payload(lines, ["P12345"], "2025_04", reviewed=True)
    accessions = [row["primary_ac"] for row in rows]

    assert "P12345-1" in accessions
    assert "P12345-2" not in accessions


def test_parse_var_seq_multiline_note_preserves_full_replacement() -> None:
    lines = [
        "FT   VAR_SEQ         1056..1097",
        "FT                   /note=\"SPLRHDGTPVPARRRPLGHGFGLAHPGMMQELQARLGRPKPQ -> RWEDRL",
        "FT                   RPGVRDQPGQHSKIPIF (in isoform 3)\"",
        "FT                   /id=\"VSP_060194\"",
    ]

    varseqs = parse_var_seq(lines)

    assert varseqs["VSP_060194"] == (1056, 1097, "RWEDRLRPGVRDQPGQHSKIPIF")


def test_parse_var_seq_single_position() -> None:
    lines = [
        "FT   VAR_SEQ         339",
        "FT                   /note=\"L -> MPIARLNSAPLNSHFWRPVWGASPSSV (in isoform 2)\"",
        "FT                   /id=\"VSP_053046\"",
    ]

    varseqs = parse_var_seq(lines)

    assert varseqs["VSP_053046"] == (339, 339, "MPIARLNSAPLNSHFWRPVWGASPSSV")


def test_build_entry_payload_keeps_isoform_with_single_position_varseq() -> None:
    lines = [
        "ID   Q1LVW0_TEST            Reviewed;        1021 AA.",
        "AC   Q1LVW0; Q1MTD0;",
        "DE   RecName: Full=Ankyrin repeat and BTB domain-containing protein 4;",
        "CC   -!- ALTERNATIVE PRODUCTS:",
        "CC         IsoId=Q1LVW0-1; Sequence=Displayed;",
        "CC         IsoId=Q1LVW0-2; Sequence=VSP_053045, VSP_053046;",
        "FT   VAR_SEQ         1..338",
        "FT                   /note=\"Missing (in isoform 2)\"",
        "FT                   /id=\"VSP_053045\"",
        "FT   VAR_SEQ         339",
        "FT                   /note=\"L -> MPIARLNSAPLNSHFWRPVWGASPSSV (in isoform 2)\"",
        "FT                   /id=\"VSP_053046\"",
        "SQ   SEQUENCE   1021 AA;  0 MW;  0000000000000000 CRC64;",
        f"     {'A' * 338}{'L'}{'B' * (1021 - 339)}",
    ]

    rows = build_entry_payload(lines, ["Q1LVW0", "Q1MTD0"], "2025_04", reviewed=True)
    by_ac = {row["primary_ac"]: row for row in rows}

    assert "Q1LVW0-2" in by_ac
    assert by_ac["Q1LVW0-2"]["is_isoform"] is True
    assert by_ac["Q1LVW0-2"]["length"] == 709


def test_isoform_targets_route_by_canonical_shard_key() -> None:
    isoform = "Q1LVW0-2"
    canonical = "Q1LVW0"

    assert shard_key_for_target(isoform) == canonical
    assert stable_shard_for_target(isoform, 8) == stable_shard_for_accession(canonical, 8)
    assert stable_shard_for_target(isoform, 64) == stable_shard_for_accession(canonical, 64)


# Cases from PR #35 (leading brackets, nested semicolons, trailing evidence tags).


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


def test_parse_de_sections_keeps_braces_inside_names() -> None:
    lines = [
        "DE   RecName: Full=(4-{4-[2-(gamma-L-glutamylamino)ethyl]phenoxymethyl}furan-2-yl)methanamine synthase {ECO:0000255|HAMAP-Rule:MF_00681};",
    ]

    full_names, _ = parse_de_sections(lines)

    assert full_names == ["(4-{4-[2-(gamma-L-glutamylamino)ethyl]phenoxymethyl}furan-2-yl)methanamine synthase"]


def test_parse_de_sections_strips_every_trailing_evidence_tag() -> None:
    lines = ["DE   RecName: Full=Foo protein {ECO:0000256|ARBA:ARBA00000001} {ECO:0000313|EMBL:AAA00001.1};"]

    assert parse_de_sections(lines) == (["Foo protein"], [])


def test_parse_de_sections_entry_names_come_before_contains_and_includes() -> None:
    lines = [
        "DE   SubName: Full=Genome polyprotein {ECO:0000313|EMBL:AAA00001.1};",
        "DE   Contains:",
        "DE     RecName: Full=Capsid protein C;",
        "DE   Includes:",
        "DE     RecName: Full=Serine protease NS3;",
        "DE              Short=NS3;",
        "DE   Flags: Precursor;",
    ]

    full_names, short_names = parse_de_sections(lines)

    assert full_names == ["Genome polyprotein", "Capsid protein C", "Serine protease NS3"]
    assert short_names == ["NS3"]


def test_parse_de_sections_multiple_fields_on_one_line() -> None:
    lines = [
        "DE   RecName: Full=Alpha; Short=A; Short=AL;",
        "DE   AltName: Allergen=Der p 1;",
        "DE   AltName: CD_antigen=CD4;",
        "DE   AltName: INN=Insulin glargine;",
        "DE   AltName: Biotech=Sample biotech name;",
    ]

    full_names, short_names = parse_de_sections(lines)

    assert full_names == ["Alpha", "Der p 1", "CD4", "Insulin glargine", "Sample biotech name"]
    assert short_names == ["A", "AL"]



# One synthetic name per special character seen in UniProt descriptions.
@pytest.mark.parametrize(
    "name",
    [
        "Synthetic protein alpha, beta subunit",
        "Synthetic kinase/phosphatase",
        "Synthetic protein (fragment of test domain)",
        "Synthetic 5'-nucleotidase",
        "Synthetic [test]-ligase",
        "Synthetic protein (test site; second site)",
        "Synthetic protein: test domain",
        "Synthetic Na(+)/H(+) exchanger",
        "Synthetic N-test-transferase",
        "Synthetic antigen (A*0101TEST)",
        "Synthetic <test> protein",
        "Synthetic TST@ protein",
        "Synthetic hydrolasewith=TestDB:TST0001",
        "Synthetic modules 1 & 2",
        "Synthetic autolysin (1e-10,50%,60%,100-200)",
        "Similar to tr|TEST01|TEST01_SYNTH synthetic protein",
    ],
)
def test_parse_de_sections_keeps_special_characters(name: str) -> None:
    lines = [
        f"DE   SubName: Full={name} {{ECO:0000313|EMBL:TEST0001.1}};",
        f"DE            Short={name};",
    ]
    assert parse_de_sections(lines) == ([name], [name])


def test_parse_de_sections_keeps_top_level_semicolon_inside_name() -> None:
    lines = [
        "DE   SubName: Full=Synthetic transferase 3; second synthetic transferase 3 {ECO:0000313|EMBL:TEST0002.1};",
    ]
    assert parse_de_sections(lines) == (
        ["Synthetic transferase 3; second synthetic transferase 3"],
        [],
    )


def test_parse_de_sections_unbalanced_bracket_does_not_swallow_next_field() -> None:
    lines = [
        "DE   RecName: Full=Synthetic enzyme [Testgenus {ECO:0000313|EMBL:TEST0003.1}; Short=SE;",
    ]
    assert parse_de_sections(lines) == (["Synthetic enzyme [Testgenus"], ["SE"])
