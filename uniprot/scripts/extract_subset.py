#!/usr/bin/env python3
"""
Stream a UniProt flat-file release, keep a target subset, and materialize Parquet tables.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import logging
import re
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence

import pyarrow as pa
import pyarrow.parquet as pq
from tqdm import tqdm

AC_PREFIX = "AC"
DE_PREFIX = "DE"
GN_PREFIX = "GN"
ID_PREFIX = "ID"
DT_PREFIX = "DT"
OS_PREFIX = "OS"
OX_PREFIX = "OX"
SQ_PREFIX = "SQ"
KW_PREFIX = "KW"

RE_DE_FIELD_START = re.compile(r"(Full|Short|Allergen|Biotech|CD_antigen|INN)=")
RE_TAXID = re.compile(r"NCBI_TaxID=(\d+)")
RE_SQ_LEN = re.compile(r"(\d+)\s+AA;")
RE_ISOFORM_ID = re.compile(r"IsoId=([^;]+)")
RE_ISOFORM_SEQUENCE = re.compile(r"Sequence=([^;]+)")
RE_CC_FIELD = re.compile(r"([A-Za-z]+)=([^;]*);")


def stable_shard_for_accession(accession: str, shard_count: int) -> int:
    digest = hashlib.md5(accession.encode("utf-8")).digest()
    return int.from_bytes(digest[:8], "big") % shard_count


def shard_key_for_target(accession: str) -> str:
    """
    Return the key used to route target accessions to shard files.

    UniProt shard files are written by primary accession (canonical). Isoform
    accessions use a suffix like `-2`, so they must be routed by their
    canonical accession to land in the same shard as the parent record.
    """
    if "-" in accession:
        return accession.split("-", 1)[0]
    return accession


def stable_shard_for_target(accession: str, shard_count: int) -> int:
    return stable_shard_for_accession(shard_key_for_target(accession), shard_count)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Filter UniProt flat-files by accession list and emit Parquet tables."
    )
    parser.add_argument(
        "-t",
        "--targets",
        type=Path,
        help="Path to targets.txt (one accession per line).",
    )
    parser.add_argument(
        "-m",
        "--mapping",
        type=Path,
        help="CSV/TSV mapping file that contains a 'uniprot_ac' column to select accessions.",
    )
    parser.add_argument(
        "-o",
        "--outdir",
        required=True,
        type=Path,
        help="Output directory for parquet files.",
    )
    parser.add_argument(
        "-r",
        "--release",
        required=True,
        help="Release tag stored with each entry row (e.g., 2025_03).",
    )
    parser.add_argument(
        "inputs",
        nargs="+",
        type=Path,
        help="One or more UniProt *.dat.gz files to stream.",
    )
    parser.add_argument(
        "-b",
        "--batch-size",
        type=int,
        default=1000,
        help="Number of rows to buffer before flushing to Parquet.",
    )
    parser.add_argument(
        "--log-level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="Logging verbosity.",
    )
    parser.add_argument(
        "--shard-count",
        type=int,
        help="Total shard count used to partition accessions (pairs with --shard-index).",
    )
    parser.add_argument(
        "--shard-index",
        type=int,
        help="Shard index (0-based) to process when running over sharded inputs.",
    )
    return parser.parse_args()


def load_targets(path: Path) -> set[str]:
    targets: set[str] = set()
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            token = line.strip()
            if token:
                targets.add(token)
    return targets


def load_targets_from_mapping(path: Path) -> set[str]:
    import csv

    delimiter = "," if path.suffix.lower() != ".tsv" else "\t"
    targets: set[str] = set()
    with path.open("r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if reader.fieldnames is None or "uniprot_ac" not in [name.strip() for name in reader.fieldnames]:
            raise ValueError(
                f"Mapping file {path} must contain a 'uniprot_ac' column."
            )
        for row in reader:
            accession = (row.get("uniprot_ac") or "").strip()
            if accession:
                targets.add(accession)
    return targets


def iter_records(path: Path) -> Iterable[List[str]]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        current: List[str] = []
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line == "//":
                if current:
                    yield current
                current = []
                continue
            current.append(line)
        if current:
            logging.warning("File %s ended without record terminator.", path)


def extract_accessions(lines: Sequence[str]) -> List[str]:
    accessions: List[str] = []
    for line in lines:
        if not line.startswith(AC_PREFIX):
            continue
        content = line[5:].strip()
        if not content:
            continue
        tokens = [token.strip() for token in content.split(";") if token.strip()]
        accessions.extend(tokens)
    return accessions


def strip_annotations(value: str) -> str:
    """Remove trailing {ECO:...} evidence tags; keep () and [] that belong to the name."""
    cleaned = value.strip().rstrip(";").strip()
    while True:
        updated = re.sub(r"\s*\{[^{}]*\}\s*$", "", cleaned).strip()
        if updated == cleaned:
            break
        cleaned = updated
    return cleaned.rstrip(";").strip()


def iter_de_fields(content: str) -> Iterable[tuple[str, str]]:
    """Yield (kind, raw value) for each name field on one DE line.

    A ";" ends a field only when it sits outside an {ECO:...} evidence tag and
    is followed by the end of the line or by the next field (e.g. "Short=").
    Semicolons inside names, as in "nitrite reductase (cytochrome; ammonia-
    forming)" or "Galactoside O-acetyltransferase 3; maltose O-acetyltransferase
    3", are kept, and an unbalanced "(" or "[" in the source cannot swallow the
    fields after it.
    """

    position = 0
    while True:
        match = RE_DE_FIELD_START.search(content, position)
        if not match:
            break
        kind = match.group(1)
        start = match.end()
        brace_depth = 0
        end = start
        while end < len(content):
            char = content[end]
            if char == "{":
                brace_depth += 1
            elif char == "}" and brace_depth:
                brace_depth -= 1
            elif char == ";" and brace_depth == 0:
                rest = content[end + 1:].lstrip()
                if not rest or RE_DE_FIELD_START.match(rest):
                    break
            end += 1
        yield kind, content[start:end]
        position = end + 1


@dataclass(frozen=True)
class IsoformGroup:
    """One isoform block of a CC ALTERNATIVE PRODUCTS comment.

    ``isoid`` is the isoform ID owned by this entry; ``synonyms`` are the other
    IDs listed in the same ``IsoId=`` field. After UniProt merges entries, the
    synonyms are legacy isoform IDs (e.g. ``A3R4N1-1``) that are shared by every
    entry the old accession was merged into, so they must not become rows.
    """

    isoid: str
    synonyms: tuple[str, ...]
    tokens: tuple[str, ...]


def _iso_base(isoform_id: str) -> str:
    return isoform_id.rsplit("-", 1)[0]


def parse_alt_product_groups(
    lines: Sequence[str], primary_ac: Optional[str] = None
) -> List[IsoformGroup]:
    """
    Parse the CC ALTERNATIVE PRODUCTS block into isoform groups.

    ``IsoId=`` and ``Sequence=`` sit on separate (possibly wrapped) CC lines and
    ``IsoId=`` may hold several comma-separated IDs, so the block is joined and
    scanned field by field. Isoforms with ``Sequence=External`` are skipped: they
    are cross-references to isoforms stored in another entry.
    """

    block_lines: List[str] = []
    in_block = False
    for raw in lines:
        if not raw.startswith("CC"):
            continue
        content = raw[5:].strip()
        if content.startswith("-!- ALTERNATIVE PRODUCTS:"):
            in_block = True
            continue
        if in_block and content.startswith("-!- "):
            break
        if in_block and content:
            block_lines.append(content)
    if not block_lines:
        return []

    groups: List[IsoformGroup] = []
    current_ids: List[str] = []
    for match in RE_CC_FIELD.finditer(" ".join(block_lines)):
        key, value = match.group(1), match.group(2).strip()
        if key == "Name":
            current_ids = []
        elif key == "IsoId":
            current_ids = [tok.strip() for tok in value.split(",") if tok.strip()]
        elif key == "Sequence" and current_ids:
            tokens = tuple(tok.strip() for tok in value.split(",") if tok.strip())
            ids = current_ids
            current_ids = []
            if any(tok.lower() == "external" for tok in tokens):
                continue
            owned = None
            if primary_ac:
                owned = next((i for i in ids if _iso_base(i) == primary_ac), None)
            owned = owned or ids[0]
            synonyms = tuple(i for i in ids if i != owned)
            groups.append(IsoformGroup(owned, synonyms, tokens))
    return groups


def parse_alt_products(
    lines: Sequence[str], primary_ac: Optional[str] = None
) -> Dict[str, List[str]]:
    """
    Map each isoform ID owned by this entry to its VSP ids (or ["Displayed"]).

    Legacy synonym IDs and External isoforms are excluded; see
    :func:`parse_alt_product_groups`.
    """

    return {g.isoid: list(g.tokens) for g in parse_alt_product_groups(lines, primary_ac)}


def parse_var_seq(lines: Sequence[str]) -> Dict[str, tuple[int, int, str]]:
    """
    Parse FT VAR_SEQ features into a mapping of VSP id -> (start, end, replacement).
    """

    varseqs: Dict[str, tuple[int, int, str]] = {}
    total_lines = len(lines)
    idx = 0
    while idx < total_lines:
        line = lines[idx]
        if not line.startswith("FT"):
            idx += 1
            continue
        content = line[5:].strip()
        if not content.startswith("VAR_SEQ"):
            idx += 1
            continue
        parts = content.split()
        if len(parts) < 2:
            idx += 1
            continue
        range_token = parts[1]
        try:
            if ".." in range_token:
                start_str, end_str = range_token.split("..", 1)
            else:  # single-residue feature, e.g. "VAR_SEQ 163"
                start_str = end_str = range_token
            start, end = int(start_str), int(end_str)
        except ValueError:
            idx += 1
            continue

        replacement = ""
        vsp_id: Optional[str] = None
        idx += 1
        # Qualifiers wrap across FT lines; wrapped residue runs carry no space, so
        # continuation lines are concatenated without a separator.
        qualifiers: List[List[str]] = []
        while idx < total_lines:
            cont = lines[idx]
            if not cont.startswith("FT"):
                break
            cont_content = cont[5:].strip()
            # New feature starts when column 6 is not space (continuation lines have a space here)
            if cont_content and not cont[5].isspace():
                break
            if cont_content.startswith("/"):
                qualifiers.append([cont_content])
            elif cont_content and qualifiers:
                qualifiers[-1].append(cont_content)
            idx += 1
        for parts_q in qualifiers:
            text = "".join(parts_q)
            if text.startswith("/note="):
                note = text[len("/note="):].strip().strip('"')
                if "->" in note:
                    replacement = re.split(r"\s*\(", note.split("->", 1)[1].strip(), 1)[0].strip()
                elif note.lower().startswith("missing"):
                    replacement = ""
                else:
                    replacement = re.split(r"\s*\(", note, 1)[0].strip()
            elif text.startswith("/id="):
                vsp_id = text[len("/id="):].strip().strip('"')
        if vsp_id:
            varseqs[vsp_id] = (start, end, replacement)
    return varseqs


def apply_var_seq_edits(sequence: str, edits: List[tuple[int, int, str]]) -> str:
    """
    Apply a list of VAR_SEQ edits (start, end, replacement) to a sequence.

    Edits are applied from highest start coordinate to lowest to avoid offset shifts.
    """

    if not edits:
        return sequence
    patched = sequence
    for start, end, replacement in sorted(edits, key=lambda item: item[0], reverse=True):
        # UniProt coordinates are 1-based inclusive
        left = patched[: start - 1]
        right = patched[end:]
        patched = f"{left}{replacement}{right}"
    return patched


def parse_de_sections(lines: Sequence[str]) -> tuple[List[str], List[str]]:
    """Return (full_names, short_names) from DE lines, most authoritative first.

    Order: RecName, SubName, AltName, other name types, then names from
    Contains:/Includes: blocks (chains and domains of the entry). Every name
    field (Full, Short, Allergen, Biotech, CD_antigen, INN) is captured; only
    Short goes to short_names. Brackets, braces and semicolons inside a name
    are kept; trailing {ECO:...} evidence tags are removed.
    """
    sections = ("RecName", "SubName", "AltName", None)
    full: Dict[tuple[bool, Optional[str]], List[str]] = {}
    short: Dict[tuple[bool, Optional[str]], List[str]] = {}
    current_section: Optional[str] = None
    nested = False

    def unique(values: Sequence[str]) -> List[str]:
        return list(dict.fromkeys(values))

    for line in lines:
        if not line.startswith(DE_PREFIX):
            continue
        content = line[5:].strip()
        if not content:
            continue
        if re.match(r"(Contains|Includes)\s*:", content):
            nested = True
            current_section = None
            continue
        if re.match(r"Flags\s*:", content):
            current_section = None
            continue
        section_match = re.match(r"(RecName|SubName|AltName)\s*:\s*(.*)", content)
        if section_match:
            current_section = section_match.group(1)
            content = section_match.group(2).strip()
        else:
            other_match = re.match(r"[A-Za-z]+Name\s*:\s*(.*)", content)
            if other_match:
                current_section = None
                content = other_match.group(1).strip()
        for kind, raw_val in iter_de_fields(content):
            value = strip_annotations(raw_val)
            if not value:
                continue
            bucket = short if kind == "Short" else full
            bucket.setdefault((nested, current_section), []).append(value)

    order = [(is_nested, section) for is_nested in (False, True) for section in sections]
    full_names = unique([name for key in order for name in full.get(key, [])])
    short_names = unique([name for key in order for name in short.get(key, [])])
    return full_names, short_names


# OS line: "Scientific name (Common name) (Synonym)." The scientific name keeps
# strain/isolate qualifiers, e.g. "Escherichia coli (strain K12)".
OS_STRAIN_QUALIFIERS = (
    "strain", "strains", "isolate", "isolates", "subsp.", "var.", "serotype", "serovar",
    "biovar", "pathovar", "pv.", "cultivar", "cv.", "ecotype", "clone", "subtype", "genotype",
)
# Abbreviations whose dot belongs to the name; UniProt does not add a second dot as the
# OS terminator ("Streptomyces sp.").
OS_DOTTED_ABBREVIATIONS = {
    "sp", "spp", "subsp", "var", "cf", "aff", "str", "pv", "cv", "bv", "sv", "f", "gen",
    "nov", "sect", "ser", "subg", "nr",
}


def _trailing_group_spans(text: str) -> List[tuple[int, int]]:
    """Spans of the balanced (...) groups at the end of text, left to right."""
    spans: List[tuple[int, int]] = []
    end = len(text.rstrip())
    while end and text[end - 1] == ")":
        depth = 0
        start: Optional[int] = None
        for i in range(end - 1, -1, -1):
            if text[i] == ")":
                depth += 1
            elif text[i] == "(":
                depth -= 1
                if depth == 0:
                    start = i
                    break
        if start is None:
            break
        spans.insert(0, (start, end))
        end = len(text[:start].rstrip())
    return spans


def _is_strain_group(group: str) -> bool:
    lowered = group.lower()
    return any(lowered == q or lowered.startswith(q + " ") for q in OS_STRAIN_QUALIFIERS)


def parse_organism(raw: str) -> tuple[Optional[str], List[str], List[str]]:
    """Parse OS lines into scientific name, common names, and synonyms.

    A single trailing group cannot be told apart as common name or synonym from
    the OS line alone; it is returned as the common name.
    """

    value = " ".join(raw.split())
    if value.endswith("."):
        last_word = value[:-1].rsplit(" ", 1)[-1].lower()
        if last_word not in OS_DOTTED_ABBREVIATIONS:
            value = value[:-1]
    if not value:
        return None, [], []
    spans = _trailing_group_spans(value)
    scientific_end = spans[0][0] if spans else len(value)
    index = 0
    while index < len(spans) and _is_strain_group(value[spans[index][0] + 1 : spans[index][1] - 1].strip()):
        scientific_end = spans[index][1]
        index += 1
    names = [value[start + 1 : end - 1].strip() for start, end in spans[index:]]
    names = [name for name in names if name]
    return value[:scientific_end].strip() or None, names[:1], names[1:]


def build_entry_payload(
    lines: Sequence[str],
    accessions: Sequence[str],
    release: str,
    reviewed: bool,
) -> List[Dict[str, object]]:
    entry_name: Optional[str] = None
    protein_full_names, protein_short_names = parse_de_sections(lines)
    gene_name: Optional[str] = None
    gene_synonyms: List[str] = []
    gene_ordered_locus_names: List[str] = []
    gene_orf_names: List[str] = []
    organism: Optional[str] = None
    organism_common_names: List[str] = []
    organism_synonyms: List[str] = []
    taxid: Optional[int] = None
    length: Optional[int] = None
    sequence_version_date: Optional[str] = None
    is_reference_proteome = False
    seq_chunks: List[str] = []
    in_sequence = False
    gn_lines: List[str] = []
    os_lines: List[str] = []

    def flush_gene_block(
        name: Optional[str],
        synonyms: List[str],
        locus_names: List[str],
        orf_names: List[str],
    ) -> tuple[Optional[str], List[str], List[str], List[str]]:
        primary = name or (synonyms[0] if synonyms else None) or (
            locus_names[0] if locus_names else (orf_names[0] if orf_names else None)
        )
        return primary, synonyms, locus_names, orf_names

    for line in lines:
        prefix = line[:2]
        if prefix == ID_PREFIX and entry_name is None:
            remainder = line[5:].strip()
            if remainder:
                entry_name = remainder.split()[0]
        elif prefix == GN_PREFIX:
            gn_lines.append(line[5:].strip())
        elif prefix == OS_PREFIX:
            os_lines.append(line[5:].strip())
        elif prefix == OX_PREFIX and taxid is None:
            match = RE_TAXID.search(line)
            if match:
                taxid = int(match.group(1))
        elif prefix == DT_PREFIX and sequence_version_date is None and "sequence version" in line:
            date_token = line[5:].split(",", 1)[0].strip()
            try:
                sequence_version_date = datetime.strptime(date_token, "%d-%b-%Y").date().isoformat()
            except ValueError:
                sequence_version_date = date_token
        elif prefix == KW_PREFIX and not is_reference_proteome:
            if "Reference proteome" in line:
                is_reference_proteome = True
        elif prefix == SQ_PREFIX:
            in_sequence = True
            if length is None:
                len_match = RE_SQ_LEN.search(line)
                if len_match:
                    length = int(len_match.group(1))
            continue
        elif in_sequence:
            aa_only = "".join(ch for ch in line if ch.isalpha())
            if aa_only:
                seq_chunks.append(aa_only)

    if gn_lines:
        current_name: Optional[str] = None
        current_synonyms: List[str] = []
        current_locus: List[str] = []
        current_orf: List[str] = []
        tokens = []
        for raw in gn_lines:
            raw_clean = raw.rstrip(".")
            tokens.extend([token.strip() for token in raw_clean.split(";") if token.strip()])
        for token in tokens:
            if token.lower() == "and":
                gene_name, gene_synonyms, gene_ordered_locus_names, gene_orf_names = flush_gene_block(
                    current_name, current_synonyms, current_locus, current_orf
                )
                current_name, current_synonyms, current_locus, current_orf = None, [], [], []
                continue
            if "=" not in token:
                continue
            key, value = token.split("=", 1)
            key = key.strip()
            values = [strip_annotations(val) for val in value.split(",")]
            values = [val for val in values if val]
            if key == "Name":
                if current_name is None and values:
                    current_name = values[0]
            elif key == "Synonyms":
                for synonym in values:
                    if synonym and synonym not in current_synonyms:
                        current_synonyms.append(synonym)
            elif key == "OrderedLocusNames":
                for locus in values:
                    if locus and locus not in current_locus:
                        current_locus.append(locus)
            elif key == "ORFNames":
                for orf in values:
                    if orf and orf not in current_orf:
                        current_orf.append(orf)
        if gene_name is None:
            gene_name, gene_synonyms, gene_ordered_locus_names, gene_orf_names = flush_gene_block(
                current_name, current_synonyms, current_locus, current_orf
            )

    if os_lines:
        organism_value, common_names, synonyms = parse_organism(" ".join(os_lines))
        organism = organism or organism_value
        organism_common_names = common_names
        organism_synonyms = synonyms

    seq_str = "".join(seq_chunks) if seq_chunks else None
    seq_md5 = hashlib.md5(seq_str.encode("utf-8")).hexdigest() if seq_str else None
    primary_ac = accessions[0]
    base_row: Dict[str, object] = {
        "primary_ac": primary_ac,
        "entry_name": entry_name,
        "reviewed": reviewed,
        "protein_full_names": protein_full_names or None,
        "protein_short_names": protein_short_names or None,
        "gene_names": gene_name,
        "gene_synonyms": gene_synonyms or None,
        "gene_ordered_locus_names": gene_ordered_locus_names or None,
        "gene_orf_names": gene_orf_names or None,
        "organism": organism,
        "organism_common_names": organism_common_names or None,
        "organism_synonyms": organism_synonyms or None,
        "taxid": taxid,
        "length": length,
        "sequence_version_date": sequence_version_date,
        "is_uniprot_reference_proteome": is_reference_proteome,
        "md5": seq_md5,
        "sequence": seq_str,
        "release": release,
        "is_isoform": False,
    }

    rows: List[Dict[str, object]] = [base_row]

    if not seq_str:
        return rows

    isoform_map = parse_alt_products(lines, primary_ac)
    varseqs = parse_var_seq(lines)

    for isoform_id, tokens in isoform_map.items():
        if isoform_id == primary_ac:
            continue
        if not tokens:
            continue
        if len(tokens) == 1 and tokens[0].lower() == "displayed":
            iso_seq = seq_str
        else:
            edits: List[tuple[int, int, str]] = []
            missing_vsp: List[str] = []
            for token in tokens:
                vsp = token.strip()
                if vsp not in varseqs:
                    missing_vsp.append(vsp)
                    continue
                edits.append(varseqs[vsp])
            if missing_vsp:
                logging.debug(
                    "Skipping isoform %s due to missing VSP ids: %s",
                    isoform_id,
                    ", ".join(missing_vsp),
                )
                continue
            iso_seq = apply_var_seq_edits(seq_str, edits)
        iso_row = dict(base_row)
        iso_row["primary_ac"] = isoform_id
        iso_row["sequence"] = iso_seq
        iso_row["length"] = len(iso_seq)
        iso_row["md5"] = hashlib.md5(iso_seq.encode("utf-8")).hexdigest()
        iso_row["is_isoform"] = True
        rows.append(iso_row)

    return rows


def process_inputs(
    inputs: Sequence[Path],
    targets: set[str],
    release: str,
    entry_writer: ParquetBufferWriter,
) -> None:
    total = kept = 0
    remaining = set(targets)
    total_targets = len(remaining)
    pbar = tqdm(total=total_targets, desc="Matched targets", unit="acc", leave=False) if total_targets else None
    try:
        for input_path in inputs:
            reviewed = "sprot" in input_path.name.lower()
            logging.info("Scanning %s (reviewed=%s)", input_path, reviewed)
            for record_lines in iter_records(input_path):
                total += 1
                accessions = extract_accessions(record_lines)
                if not accessions:
                    continue
                isoform_ids = list(parse_alt_products(record_lines, accessions[0]).keys())
                candidate_ids = accessions + isoform_ids
                matching = [ac for ac in candidate_ids if ac in remaining]
                if not matching:
                    continue
                kept += 1
                entry_rows = build_entry_payload(record_lines, accessions, release, reviewed)
                for row in entry_rows:
                    entry_writer.append(row)
                for ac in matching:
                    remaining.discard(ac)
                if pbar:
                    pbar.update(len(matching))
                if not remaining:
                    logging.info("All target accessions processed; stopping early.")
                    break
            if not remaining:
                break
    finally:
        if pbar:
            pbar.close()
    logging.info("Processed %d records, kept %d matching targets.", total, kept)


def ensure_output_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def get_entry_schema() -> pa.Schema:
    return pa.schema(
        [
            ("primary_ac", pa.string()),
            ("entry_name", pa.string()),
            ("reviewed", pa.bool_()),
            ("protein_full_names", pa.list_(pa.string())),
            ("protein_short_names", pa.list_(pa.string())),
            ("gene_names", pa.string()),
            ("gene_synonyms", pa.list_(pa.string())),
            ("gene_ordered_locus_names", pa.list_(pa.string())),
            ("gene_orf_names", pa.list_(pa.string())),
            ("organism", pa.string()),
            ("organism_common_names", pa.list_(pa.string())),
            ("organism_synonyms", pa.list_(pa.string())),
            ("taxid", pa.int64()),
            ("length", pa.int32()),
            ("sequence_version_date", pa.string()),
            ("is_uniprot_reference_proteome", pa.bool_()),
            ("md5", pa.string()),
            ("sequence", pa.string()),
            ("release", pa.string()),
            ("is_isoform", pa.bool_()),
        ]
    )


def main() -> int:
    args = parse_args()
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(levelname)s %(message)s",
    )
    if (args.shard_count is None) ^ (args.shard_index is None):
        logging.error("Provide both --shard-count and --shard-index to enable shard filtering.")
        return 1
    if args.shard_count is not None and args.shard_count < 1:
        logging.error("--shard-count must be at least 1.")
        return 1
    if args.shard_index is not None and args.shard_index < 0:
        logging.error("--shard-index must be non-negative.")
        return 1

    targets: set[str] = set()
    if args.targets:
        targets |= load_targets(args.targets)
    if args.mapping:
        targets |= load_targets_from_mapping(args.mapping)
    initial_target_count = len(targets)
    if initial_target_count == 0:
        logging.error("No accessions provided. Use --targets and/or --mapping.")
        return 1

    if args.shard_count is not None and args.shard_index is not None:
        if args.shard_index >= args.shard_count:
            logging.error("--shard-index must be less than --shard-count.")
            return 1
        targets = {
            ac for ac in targets if stable_shard_for_target(ac, args.shard_count) == args.shard_index
        }
        logging.info(
            "Filtered targets to shard %d of %d (%d of %d accessions).",
            args.shard_index,
            args.shard_count,
            len(targets),
            initial_target_count,
        )
        if not targets:
            ensure_output_dir(args.outdir)
            entry_writer = ParquetBufferWriter(args.outdir / "entry.parquet", get_entry_schema(), args.batch_size)
            entry_writer.close()
            logging.info(
                "No targets fall into shard %d of %d; wrote empty parquet and exiting.",
                args.shard_index,
                args.shard_count,
            )
            return 0

    logging.info("Loaded %d unique target accessions.", len(targets))
    ensure_output_dir(args.outdir)
    entry_schema = get_entry_schema()

    entry_writer = ParquetBufferWriter(args.outdir / "entry.parquet", entry_schema, args.batch_size)

    try:
        process_inputs(
            args.inputs,
            targets,
            args.release,
            entry_writer,
        )
    finally:
        entry_writer.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
