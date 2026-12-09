#!/usr/bin/env python3

import argparse
import csv
import json
import math
import sys
from pathlib import Path

# Increase CSV field size limit for large annotations
max_int = sys.maxsize
while True:
    try:
        csv.field_size_limit(max_int)
        break
    except OverflowError:
        max_int = int(max_int / 10)

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_COLUMNS_FILE = REPO_ROOT / "headers" / "str_merged_columns.txt"
DEFAULT_STRCHIVE_JSON = REPO_ROOT / "catalogs" / "STRchive-loci.json"

STRCHIVE_FIELDS = [
    "STRchive_ID",
    "STRchive_Disease_ID",
    "STRchive_Inheritance",
    "STRchive_CLINICAL_FLAG",
    "STRchive_H1_MOTIF_STATUS",
    "STRchive_H2_MOTIF_STATUS",
    "STRchive_H1_LPS_CLASS",
    "STRchive_H2_LPS_CLASS",
    "STRchive_H1_TL_CLASS",
    "STRchive_H2_TL_CLASS",
    "STRchive_Pathogenic_Motif",
    "STRchive_Benign_Max",
    "STRchive_Intermediate_Range",
    "STRchive_Pathogenic_Min",
]

IUPAC_MAP = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"},
    "K": {"G", "T"}, "M": {"A", "C"},
    "B": {"C", "G", "T"}, "D": {"A", "G", "T"},
    "H": {"A", "C", "T"}, "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}
COMP_TABLE = str.maketrans("ACGTMRWSYKVHDBNacgtmrwsykvhdbn", "TGCAKYWSRMBDHVNtgcakywsrmbdhvn")

SEVERITY_RANK = {
    "Pathogenic": 1,
    "Unknown_Motif_Pathogenic_Size": 2,
    "Intermediate": 3,
    "Unknown_Motif_Intermediate_Size": 4,
    "Uncertain": 5,
    "Unknown_Motif": 6,
    "Benign": 7,
    "Benign_Motif": 8,
    "Below_Pathogenic": 9,
    "No_Threshold": 10,
}


def safe_float(x):
    try:
        if x in ("", ".", None, "NA", "nan", "None"):
            return float("nan")
        return float(x)
    except Exception:
        return float("nan")


def safe_int(x):
    try:
        if x in ("", ".", None, "NA", "None"):
            return None
        return int(float(x))
    except Exception:
        return None


def reverse_complement(seq):
    return seq.translate(COMP_TABLE)[::-1]


def rotations(seq):
    return [seq[i:] + seq[:i] for i in range(len(seq))] if seq else []


def iupac_equal(a, b):
    """Return True if two equal-length DNA/IUPAC strings are base-compatible at every position."""
    if len(a) != len(b):
        return False
    for ca, cb in zip(a, b):
        sa = IUPAC_MAP.get(ca)
        sb = IUPAC_MAP.get(cb)
        if not sa or not sb or not (sa & sb):
            return False
    return True


def motif_matches_any(query_motif, motif_list):
    """Check circular rotation + reverse-complement IUPAC-compatible match against a motif list."""
    if not query_motif or query_motif in (".", "NA") or not motif_list:
        return False
    q = query_motif.strip().upper()
    if not q:
        return False
    q_variants = rotations(q) + rotations(reverse_complement(q))
    for target in motif_list:
        if not target:
            continue
        t = target.strip().upper()
        if len(t) != len(q):
            continue
        for qv in q_variants:
            if iupac_equal(qv, t):
                return True
    return False


def load_strchive(json_path):
    """Load STRchive-loci.json and index entries by chromosome (both with/without 'chr') and ID."""
    with open(json_path, "r", encoding="utf-8") as f:
        entries = json.load(f)

    by_chrom = {}
    by_id = {}
    for entry in entries:
        eid = entry.get("id")
        if eid:
            by_id[eid] = entry
        chrom = entry.get("chrom")
        if chrom:
            by_chrom.setdefault(chrom, []).append(entry)
            nochr = chrom[3:] if chrom.startswith("chr") else chrom
            by_chrom.setdefault(nochr, []).append(entry)
            by_chrom.setdefault(f"chr{nochr}", []).append(entry)

    return {"entries": entries, "by_chrom": by_chrom, "by_id": by_id}


def match_strchive_entry(row, strchive_idx, max_pad=50):
    """Match a TSV row to a STRchive entry by ID or hg38 coordinate overlap (within max_pad bp)."""
    row_id = (row.get("ID") or "").strip()
    if row_id in strchive_idx["by_id"]:
        return strchive_idx["by_id"][row_id]

    chrom = (row.get("#CHROM") or row.get("CHROM") or row.get("SV_chrom") or "").strip()
    start = safe_int(row.get("START"))
    if start is None:
        start = safe_int(row.get("POS"))
    end = safe_int(row.get("END"))
    if end is None:
        end = start

    if not chrom or start is None or end is None:
        return None

    candidates = strchive_idx["by_chrom"].get(chrom, [])
    best_entry = None
    best_score = None

    for entry in candidates:
        s_hg38 = entry.get("start_hg38")
        e_hg38 = entry.get("stop_hg38")
        if s_hg38 is None or e_hg38 is None:
            continue
        if end < s_hg38 - max_pad or start > e_hg38 + max_pad:
            continue

        # Positive overlap length, or negative distance if within padding
        overlap = min(end, e_hg38) - max(start, s_hg38)
        dist = abs(start - s_hg38) + abs(end - e_hg38)
        score = (overlap, -dist)
        if best_score is None or score > best_score:
            best_score = score
            best_entry = entry

    return best_entry


def classify_motif(motif, entry):
    if not motif or motif in (".", "NA"):
        return "."
    if motif_matches_any(motif, entry.get("pathogenic_motif_reference_orientation") or []):
        return "Pathogenic_Motif"
    if motif_matches_any(motif, entry.get("benign_motif_reference_orientation") or []):
        return "Benign_Motif"
    if motif_matches_any(motif, entry.get("unknown_motif_reference_orientation") or []):
        return "Unknown_Motif"
    if motif_matches_any(motif, entry.get("reference_motif_reference_orientation") or []):
        return "Benign_Ref_Motif"
    return "Novel_Unlisted_Motif"


def classify_size(val, entry):
    if math.isnan(val):
        return "."

    b_min = entry.get("benign_min")
    b_max = entry.get("benign_max")
    i_min = entry.get("intermediate_min")
    i_max = entry.get("intermediate_max")
    p_min = entry.get("pathogenic_min")
    p_max = entry.get("pathogenic_max")

    # Contraction disorder (e.g. CHNG3_MIR7-2 where pathogenic_max=3 < benign_min=4)
    if p_max is not None and b_min is not None and p_max < b_min:
        if val <= p_max:
            return "Pathogenic"
        if val >= b_min:
            return "Benign"
        return "Uncertain"

    # Standard expansion disorder
    if p_min is not None:
        if val >= p_min:
            return "Pathogenic"
        if i_min is not None and i_max is not None and i_min <= val <= i_max:
            return "Intermediate"
        if b_max is not None:
            if val <= b_max:
                return "Benign"
            return "Uncertain"
        return "Below_Pathogenic"

    # Loci without a numeric pathogenic_min (e.g. CEL, MUC1, POLG, VWA1)
    if b_max is not None and val <= b_max:
        return "Benign"
    return "No_Threshold"


def combine_motif_and_size(size_class, motif_status):
    if size_class == ".":
        return "."
    if motif_status in ("Pathogenic_Motif", "."):
        return size_class
    if motif_status in ("Benign_Motif", "Benign_Ref_Motif"):
        return "Benign_Motif"
    # Unknown_Motif or Novel_Unlisted_Motif
    if size_class == "Pathogenic":
        return "Unknown_Motif_Pathogenic_Size"
    if size_class == "Intermediate":
        return "Unknown_Motif_Intermediate_Size"
    return "Unknown_Motif"


def parse_pair_fallback(raw_str, idx):
    if not raw_str or raw_str in (".", ".,."):
        return float("nan")
    parts = raw_str.split(",")
    if idx < len(parts):
        return safe_float(parts[idx])
    if len(parts) == 1:
        return safe_float(parts[0])
    return float("nan")


def parse_motif_fallback(row, hap_num):
    m = (row.get(f"TR_H{hap_num}_LPS_MOTIF") or "").strip()
    if m and m != ".":
        return m
    lpm = (row.get("SAMPLE__LPM") or "").strip()
    if lpm and lpm not in (".", ".,."):
        parts = lpm.split(",")
        idx = hap_num - 1
        tok = parts[idx].strip() if idx < len(parts) else parts[0].strip()
        if tok and tok != ".":
            return tok
    ref_m = (row.get("MOTIF") or "").strip()
    return ref_m if ref_m and ref_m != "." else ""


def annotate_row_strchive(row, strchive_idx):
    out = {k: "." for k in STRCHIVE_FIELDS}
    entry = match_strchive_entry(row, strchive_idx)
    if entry is None:
        return out

    out["STRchive_ID"] = entry.get("id") or "."
    out["STRchive_Disease_ID"] = entry.get("disease_id") or "."
    inh = entry.get("inheritance") or []
    out["STRchive_Inheritance"] = ",".join(inh) if isinstance(inh, list) and inh else "."
    pm = entry.get("pathogenic_motif_reference_orientation") or []
    out["STRchive_Pathogenic_Motif"] = ",".join(pm) if pm else "."
    out["STRchive_Benign_Max"] = str(entry["benign_max"]) if entry.get("benign_max") is not None else "."
    if entry.get("intermediate_min") is not None and entry.get("intermediate_max") is not None:
        out["STRchive_Intermediate_Range"] = f"{entry['intermediate_min']}-{entry['intermediate_max']}"
    out["STRchive_Pathogenic_Min"] = str(entry["pathogenic_min"]) if entry.get("pathogenic_min") is not None else "."

    # Extract H1/H2 LPS and TL repeat counts
    lps_vals = [
        safe_float(row.get("TR_H1_LPS")),
        safe_float(row.get("TR_H2_LPS")),
    ]
    for i in range(2):
        if math.isnan(lps_vals[i]):
            lps_vals[i] = safe_float(row.get(f"TR_H{i+1}_ATARVA_LPS"))
        if math.isnan(lps_vals[i]):
            lps_vals[i] = parse_pair_fallback(row.get("SAMPLE__LPS", ""), i)

    tl_vals = [
        safe_float(row.get("TR_H1_TL_REPCN")),
        safe_float(row.get("TR_H2_TL_REPCN")),
    ]
    for i in range(2):
        if math.isnan(tl_vals[i]):
            tl_vals[i] = parse_pair_fallback(row.get("SAMPLE__CN", ""), i)

    classes = []
    for i in range(2):
        hnum = i + 1
        allele_present = not (math.isnan(lps_vals[i]) and math.isnan(tl_vals[i]))
        if not allele_present:
            continue

        motif = parse_motif_fallback(row, hnum)
        m_status = classify_motif(motif, entry)
        out[f"STRchive_H{hnum}_MOTIF_STATUS"] = m_status

        lps_cls = combine_motif_and_size(classify_size(lps_vals[i], entry), m_status)
        tl_cls = combine_motif_and_size(classify_size(tl_vals[i], entry), m_status)
        out[f"STRchive_H{hnum}_LPS_CLASS"] = lps_cls
        out[f"STRchive_H{hnum}_TL_CLASS"] = tl_cls
        for c in (lps_cls, tl_cls):
            if c != ".":
                classes.append(c)

    if classes:
        out["STRchive_CLINICAL_FLAG"] = min(classes, key=lambda c: SEVERITY_RANK.get(c, 99))

    return out


def discover_columns(input_paths):
    """Discover all unique column names across input TSVs, preserving first-seen order."""
    available = []
    seen = set()
    for p in input_paths:
        with open(p, "r", encoding="utf-8", errors="replace", newline="") as f:
            reader = csv.reader(f, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration:
                continue
            for col in header:
                col = col.strip()
                if col and col not in seen:
                    seen.add(col)
                    available.append(col)
    return available


def load_selected_columns(columns_path, available_cols):
    """
    Read desired output columns (one per line) from columns_path.
    - Blank lines and '#' comments are ignored, except literal header names
      starting with '#' that exist in input files (e.g. '#CHROM').
    - Columns not present in any input TSV are skipped with a warning.
    - Unlisted input columns are dropped.
    """
    available_set = set(available_cols)
    selected = []
    seen = set()
    missing = []

    with open(columns_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            col = line.strip()
            if not col:
                continue
            if col.startswith("#") and col not in available_set:
                continue
            if col in seen:
                print(f"WARNING: Duplicate column '{col}' in {columns_path}; keeping first occurrence.", file=sys.stderr)
                continue
            seen.add(col)
            if col in available_set:
                selected.append(col)
            else:
                missing.append(col)

    if missing:
        print(
            f"WARNING: Skipping {len(missing)} column(s) listed in {columns_path} not found in any input TSV: "
            + ", ".join(missing),
            file=sys.stderr,
        )

    dropped_count = len(available_set - set(selected))
    print(
        f"Column filter ({columns_path}): keeping {len(selected)} ordered columns "
        f"(dropped {dropped_count} unlisted, skipped {len(missing)} missing).",
        file=sys.stderr,
    )
    return selected


def main():
    parser = argparse.ArgumentParser(
        description="Merge multiple TSV reports by column name, with optional STRchive pathogenicity annotation and column ordering."
    )
    parser.add_argument("-o", "--out", required=True, help="Output merged TSV file")
    parser.add_argument(
        "-c", "--columns",
        default=None,
        help=f"Optional plain-text file listing output columns (one per line, in desired order). "
             f"Defaults to {DEFAULT_COLUMNS_FILE} if present.",
    )
    parser.add_argument(
        "--all-columns",
        action="store_true",
        help="Ignore the default columns file and include all columns discovered across input files.",
    )
    parser.add_argument(
        "--strchive",
        default=None,
        help=f"Optional path to STRchive-loci.json for pathogenic range annotation. "
             f"Defaults to {DEFAULT_STRCHIVE_JSON} if present.",
    )
    parser.add_argument(
        "--no-strchive",
        action="store_true",
        help="Disable STRchive pathogenicity annotation.",
    )
    parser.add_argument("inputs", nargs="+", help="Input TSV files to merge")
    args = parser.parse_args()

    input_paths = [Path(p) for p in args.inputs if Path(p).exists() and Path(p).stat().st_size > 0]
    if not input_paths:
        sys.exit("ERROR: No non-empty input TSV files found to merge.")

    # 1. Discover all available column names across inputs
    available_cols = discover_columns(input_paths)
    if not available_cols:
        sys.exit("ERROR: No valid header columns found in any input file.")

    # 2. Load STRchive reference JSON if enabled and available
    strchive_idx = None
    strchive_path = None
    if not args.no_strchive:
        if args.strchive is not None:
            strchive_path = Path(args.strchive)
            if not strchive_path.exists():
                sys.exit(f"ERROR: STRchive JSON file not found: {strchive_path}")
        elif DEFAULT_STRCHIVE_JSON.exists():
            strchive_path = DEFAULT_STRCHIVE_JSON

    if strchive_path is not None:
        strchive_idx = load_strchive(strchive_path)
        for col in STRCHIVE_FIELDS:
            if col not in available_cols:
                available_cols.append(col)
        print(
            f"Loaded STRchive reference ({len(strchive_idx['entries'])} loci) from: {strchive_path}",
            file=sys.stderr,
        )

    # 3. Apply column selection & ordering if a columns file is active
    columns_path = None
    if args.columns is not None:
        columns_path = Path(args.columns)
        if not columns_path.exists():
            sys.exit(f"ERROR: Columns file not found: {columns_path}")
    elif not args.all_columns and DEFAULT_COLUMNS_FILE.exists():
        columns_path = DEFAULT_COLUMNS_FILE

    if columns_path is not None:
        fieldnames = load_selected_columns(columns_path, available_cols)
        if not fieldnames:
            sys.exit(f"ERROR: None of the columns listed in {columns_path} matched any input TSV column.")
    else:
        fieldnames = available_cols

    # 4. Write merged output
    total_rows = 0
    matched_strchive = 0
    with open(args.out, "w", encoding="utf-8", newline="") as fout:
        writer = csv.DictWriter(
            fout,
            fieldnames=fieldnames,
            delimiter="\t",
            restval=".",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()

        for p in input_paths:
            with open(p, "r", encoding="utf-8", errors="replace", newline="") as fin:
                reader = csv.DictReader(fin, delimiter="\t")
                for row in reader:
                    clean_row = {k.strip(): v for k, v in row.items() if k is not None}
                    if strchive_idx is not None:
                        ann = annotate_row_strchive(clean_row, strchive_idx)
                        if ann["STRchive_ID"] != ".":
                            matched_strchive += 1
                        clean_row.update(ann)
                    writer.writerow(clean_row)
                    total_rows += 1

    if strchive_idx is not None:
        print(
            f"STRchive annotated {matched_strchive}/{total_rows} rows.",
            file=sys.stderr,
        )
    print(
        f"Successfully merged {len(input_paths)} files ({total_rows} total rows, {len(fieldnames)} columns) into: {args.out}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
