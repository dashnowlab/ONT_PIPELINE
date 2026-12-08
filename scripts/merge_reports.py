#!/usr/bin/env python3

import argparse
import csv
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

DEFAULT_COLUMNS_FILE = Path(__file__).resolve().parent.parent / "headers" / "str_merged_columns.txt"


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
            # Treat '#' lines as comments unless the literal string is a real column (e.g. #CHROM)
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
        description="Merge multiple TSV reports by column name, with optional column selection and ordering."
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
    parser.add_argument("inputs", nargs="+", help="Input TSV files to merge")
    args = parser.parse_args()

    input_paths = [Path(p) for p in args.inputs if Path(p).exists() and Path(p).stat().st_size > 0]
    if not input_paths:
        sys.exit("ERROR: No non-empty input TSV files found to merge.")

    # 1. Discover all available column names across inputs
    available_cols = discover_columns(input_paths)
    if not available_cols:
        sys.exit("ERROR: No valid header columns found in any input file.")

    # 2. Apply column selection & ordering if a columns file is active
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

    # 3. Write merged output
    total_rows = 0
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
                    writer.writerow(clean_row)
                    total_rows += 1

    print(
        f"Successfully merged {len(input_paths)} files ({total_rows} total rows, {len(fieldnames)} columns) into: {args.out}",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
