#!/usr/bin/env python3

import argparse
import csv
import sqlite3
import sys
import tempfile
from pathlib import Path

# Increase CSV field size limit for long STR allele sequences / AnnotSV fields
max_int = sys.maxsize
while True:
    try:
        csv.field_size_limit(max_int)
        break
    except OverflowError:
        max_int = int(max_int / 10)

KEY_SEP = "\x1f"


def deduplicate_header(cols):
    """Match pandas.read_csv duplicate column renaming: col, col.1, col.2, ..."""
    out = []
    counts = {}
    for raw in cols:
        c = raw.strip()
        if c not in counts:
            counts[c] = 0
            out.append(c)
        else:
            counts[c] += 1
            candidate = f"{c}.{counts[c]}"
            while candidate in counts:
                counts[c] += 1
                candidate = f"{c}.{counts[c]}"
            counts[candidate] = 0
            out.append(candidate)
    return out


def validate_file(path):
    p = Path(path)
    if not p.exists():
        sys.exit(f"ERROR: File does not exist: {p}")
    if p.stat().st_size == 0:
        sys.exit(f"ERROR: File is empty: {p}")
    return p


def resolve_key_indices(header, keys, label, file_path):
    missing = [k for k in keys if k not in header]
    if missing:
        sys.exit(
            f"ERROR: Missing key column(s) in {label} file: {missing}\n"
            f"File: {file_path}\n"
            f"Available columns:\n{header}"
        )
    return [header.index(k) for k in keys]


def make_key(row, key_indices):
    if len(key_indices) == 1:
        idx = key_indices[0]
        return row[idx].strip() if idx < len(row) else ""
    return KEY_SEP.join(row[i].strip() if i < len(row) else "" for i in key_indices)


def iter_rows(fh, sep):
    """Fast line-split reader for TSV (immune to stray quotes in AnnotSV text); csv.reader for CSV."""
    if sep == "\t":
        for line in fh:
            line = line.rstrip("\r\n")
            if line:
                yield line.split("\t")
    else:
        for row in csv.reader(fh, delimiter=sep):
            if row:
                yield row


def pad_or_extract(row, indices, sep):
    n = len(row)
    return sep.join(row[i] if i < n else "" for i in indices)


class MemoryRightIndex:
    """Compact in-memory right index storing 1 joined string per right row."""

    def __init__(self, deduplicate):
        self.deduplicate = deduplicate
        self.data = {}
        self.total_rows = 0
        self.dup_keys = 0

    def add(self, key, val):
        self.total_rows += 1
        existing = self.data.get(key)
        if existing is None:
            self.data[key] = val
        elif self.deduplicate:
            return
        elif isinstance(existing, list):
            existing.append(val)
        else:
            self.dup_keys += 1
            self.data[key] = [existing, val]

    def finalize(self):
        pass

    def get(self, key):
        v = self.data.get(key)
        if v is None:
            return None
        if isinstance(v, list):
            return v
        return (v,)

    def close(self):
        self.data.clear()


class SqliteRightIndex:
    """Out-of-core temporary SQLite index for multi-million-row right tables."""

    def __init__(self, deduplicate, batch_size=50000):
        self.deduplicate = deduplicate
        self.batch_size = batch_size
        self.tmpdir = tempfile.TemporaryDirectory(prefix="left_join_idx_")
        self.db_path = Path(self.tmpdir.name) / "right_index.sqlite"
        self.conn = sqlite3.connect(str(self.db_path))
        self.conn.execute("PRAGMA synchronous = OFF")
        self.conn.execute("PRAGMA journal_mode = OFF")
        self.conn.execute("PRAGMA temp_store = MEMORY")
        self.conn.execute("PRAGMA cache_size = -131072")  # ~128 MB page cache
        if deduplicate:
            self.conn.execute("CREATE TABLE r (k TEXT PRIMARY KEY, v TEXT)")
            self._insert_sql = "INSERT OR IGNORE INTO r (k, v) VALUES (?, ?)"
        else:
            self.conn.execute("CREATE TABLE r (k TEXT, v TEXT)")
            self._insert_sql = "INSERT INTO r (k, v) VALUES (?, ?)"
        self.batch = []
        self.total_rows = 0
        self.dup_keys = 0

    def add(self, key, val):
        self.total_rows += 1
        self.batch.append((key, val))
        if len(self.batch) >= self.batch_size:
            self.conn.executemany(self._insert_sql, self.batch)
            self.batch.clear()

    def finalize(self):
        if self.batch:
            self.conn.executemany(self._insert_sql, self.batch)
            self.batch.clear()
        if not self.deduplicate:
            self.conn.execute("CREATE INDEX idx_k ON r(k)")
            cur = self.conn.execute("SELECT COUNT(*) FROM (SELECT k FROM r GROUP BY k HAVING COUNT(*) > 1)")
            self.dup_keys = cur.fetchone()[0]
        self.conn.commit()

    def get(self, key):
        cur = self.conn.execute("SELECT v FROM r WHERE k = ?", (key,))
        rows = cur.fetchall()
        if not rows:
            return None
        return [r[0] for r in rows]

    def close(self):
        try:
            self.conn.close()
        finally:
            self.tmpdir.cleanup()


def main():
    parser = argparse.ArgumentParser(
        description="Streaming low-memory left join of two TSV/CSV files by key columns (stdlib only)."
    )
    parser.add_argument("left_file", help="Path to the left input file")
    parser.add_argument("right_file", help="Path to the right input file")
    parser.add_argument(
        "--left_key",
        required=True,
        help="Column name(s) in left file; comma-separated if multiple",
    )
    parser.add_argument(
        "--right_key",
        required=True,
        help="Column name(s) in right file; comma-separated if multiple",
    )
    parser.add_argument(
        "--out",
        default="joined_output.tsv",
        help="Output file name",
    )
    parser.add_argument(
        "--sep",
        default="\t",
        help="Delimiter for input/output files",
    )
    parser.add_argument(
        "--right_suffix",
        default="_AnnotSV",
        help="Suffix for overlapping right-side column names",
    )
    parser.add_argument(
        "--deduplicate_right",
        action="store_true",
        help="Keep only first row per right key",
    )
    parser.add_argument(
        "--sqlite_threshold_mb",
        type=float,
        default=150.0,
        help="Use temporary on-disk SQLite index when right file exceeds this size in MB (default: 150)",
    )

    args = parser.parse_args()
    sep = args.sep

    left_keys = [k.strip() for k in args.left_key.split(",")]
    right_keys = [k.strip() for k in args.right_key.split(",")]
    if len(left_keys) != len(right_keys):
        sys.exit(
            "ERROR: Number of left and right keys must match.\n"
            f"Left keys: {left_keys}\n"
            f"Right keys: {right_keys}"
        )

    left_path = validate_file(args.left_file)
    right_path = validate_file(args.right_file)

    # Read headers first
    with open(left_path, "r", encoding="utf-8", errors="replace", newline="") as lf:
        left_iter = iter_rows(lf, sep)
        try:
            left_header = deduplicate_header(next(left_iter))
        except StopIteration:
            sys.exit(f"ERROR: Left file has no header: {left_path}")

    with open(right_path, "r", encoding="utf-8", errors="replace", newline="") as rf:
        right_iter = iter_rows(rf, sep)
        try:
            right_header = deduplicate_header(next(right_iter))
        except StopIteration:
            sys.exit(f"ERROR: Right file has no header: {right_path}")

    left_key_indices = resolve_key_indices(left_header, left_keys, "left", left_path)
    right_key_indices = resolve_key_indices(right_header, right_keys, "right", right_path)

    # Match pandas.merge(how='left', suffixes=('', right_suffix)) column selection:
    # Drop right key columns that share the exact same name as their corresponding left key.
    left_header_set = set(left_header)
    drop_right_key_names = {rk for lk, rk in zip(left_keys, right_keys) if lk == rk}

    right_keep_indices = []
    right_out_names = []
    for idx, col in enumerate(right_header):
        if col in drop_right_key_names:
            continue
        right_keep_indices.append(idx)
        out_name = f"{col}{args.right_suffix}" if col in left_header_set else col
        right_out_names.append(out_name)

    out_header = left_header + right_out_names
    empty_right = sep.join("" for _ in right_keep_indices)
    n_left_cols = len(left_header)

    # Build right-side index (in-memory for small/medium files, temp SQLite for huge files)
    right_size_mb = right_path.stat().st_size / (1024 * 1024)
    use_sqlite = right_size_mb >= args.sqlite_threshold_mb
    index = SqliteRightIndex(args.deduplicate_right) if use_sqlite else MemoryRightIndex(args.deduplicate_right)

    try:
        if use_sqlite:
            print(
                f"Right file is {right_size_mb:.1f} MB (>= {args.sqlite_threshold_mb:.0f} MB); "
                f"using temporary SQLite index for low-memory join.",
                file=sys.stderr,
            )

        with open(right_path, "r", encoding="utf-8", errors="replace", newline="") as rf:
            right_iter = iter_rows(rf, sep)
            next(right_iter)  # skip header
            for row in right_iter:
                key = make_key(row, right_key_indices)
                val = pad_or_extract(row, right_keep_indices, sep)
                index.add(key, val)

        index.finalize()

        if index.dup_keys > 0 and not args.deduplicate_right:
            print(
                f"WARNING: right file has {index.dup_keys} duplicated key(s). "
                f"This can increase output row count. Use --deduplicate_right if needed.",
                file=sys.stderr,
            )

        # Stream left file directly to output
        left_rows = 0
        out_rows = 0
        with open(left_path, "r", encoding="utf-8", errors="replace", newline="") as lf, \
             open(args.out, "w", encoding="utf-8", newline="") as fout:
            fout.write(sep.join(out_header) + "\n")
            left_iter = iter_rows(lf, sep)
            next(left_iter)  # skip header

            for row in left_iter:
                left_rows += 1
                key = make_key(row, left_key_indices)
                # Ensure left row has exact column count
                if len(row) < n_left_cols:
                    left_str = sep.join(row + [""] * (n_left_cols - len(row)))
                elif len(row) > n_left_cols:
                    left_str = sep.join(row[:n_left_cols])
                else:
                    left_str = sep.join(row)

                matches = index.get(key)
                if matches is None:
                    if right_keep_indices:
                        fout.write(f"{left_str}{sep}{empty_right}\n")
                    else:
                        fout.write(f"{left_str}\n")
                    out_rows += 1
                else:
                    for rval in matches:
                        if right_keep_indices:
                            fout.write(f"{left_str}{sep}{rval}\n")
                        else:
                            fout.write(f"{left_str}\n")
                        out_rows += 1

        print(f"Left file rows:  {left_rows}", file=sys.stderr)
        print(f"Right file rows: {index.total_rows}", file=sys.stderr)
        print(f"Output rows:     {out_rows}", file=sys.stderr)
        print(f"Left join completed: {args.out}", file=sys.stderr)
    finally:
        index.close()


if __name__ == "__main__":
    main()
