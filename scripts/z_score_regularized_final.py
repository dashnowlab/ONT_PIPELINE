#!/usr/bin/env python3

import sys
import math
import argparse
import re


THREE_CONSECUTIVE_KMER_RE = re.compile(r"\b(\w+)\s+\1\b\s\1\b")


def parse_info(info_str):
    d = {}
    if info_str in ("", "."):
        return d
    for item in info_str.split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
        else:
            d[item] = True
    return d


def info_to_string(info_dict):
    if not info_dict:
        return "."
    out = []
    for k, v in info_dict.items():
        if v is True:
            out.append(k)
        else:
            out.append(f"{k}={v}")
    return ";".join(out)


def parse_format_sample(fmt_str, sample_str):
    keys = fmt_str.split(":") if fmt_str not in ("", ".") else []
    vals = sample_str.split(":") if sample_str not in ("", ".") else []
    if len(vals) < len(keys):
        vals += [""] * (len(keys) - len(vals))
    return dict(zip(keys, vals))


def parse_gt(gt):
    if gt in ("", ".", "./.", ".|."):
        return [None, None], None

    sep = "|" if "|" in gt else "/"
    parts = gt.split(sep)

    alleles = []
    for p in parts[:2]:
        if p in ("", "."):
            alleles.append(None)
        else:
            try:
                alleles.append(int(p))
            except ValueError:
                alleles.append(None)

    while len(alleles) < 2:
        alleles.append(None)

    return alleles, sep


def safe_float(x):
    try:
        if x in ("", ".", None):
            return float("nan")
        return float(x)
    except Exception:
        return float("nan")


def fmt_num(x, digits=6):
    if x is None or not isinstance(x, (int, float)) or math.isnan(x):
        return "."
    x = float(x)
    if abs(x) > 0 and abs(x) < 10 ** (-digits):
        return f"{x:.{digits}e}"
    return f"{x:.{digits}f}".rstrip("0").rstrip(".")


def rotate_motif(s):
    return {s[i:] + s[:i] for i in range(len(s))} if s else set()


def reverse_complement(seq):
    comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(comp)[::-1]


def motif_matches(query_motif, anno_motif):
    if not query_motif or not anno_motif:
        return 0

    query_motif = query_motif.upper()
    anno_motif = anno_motif.upper()

    if query_motif == anno_motif:
        return 2

    q_rots = rotate_motif(query_motif)
    a_rots = rotate_motif(anno_motif)

    if q_rots & a_rots:
        return 1

    rc_rots = rotate_motif(reverse_complement(query_motif))
    if rc_rots & a_rots:
        return 1

    return 0


def split_pipe_field(info_dict, key):
    raw = info_dict.get(key, ".")
    if raw in ("", ".", None):
        return []
    return raw.split("|")


def get_pipe_value(info_dict, key, idx):
    arr = split_pipe_field(info_dict, key)
    if idx is None or idx >= len(arr):
        return None
    val = arr[idx]
    if val in ("", ".", None):
        return None
    return val


def select_motif_index(info_dict, vcf_motif):
    motifs = split_pipe_field(info_dict, "stranno_motif")
    if not motifs:
        return None

    statuses = split_pipe_field(info_dict, "stranno_motif_status")

    if not vcf_motif:
        return None

    best_idx = None
    best_score = -1

    for i, motif in enumerate(motifs):
        status = statuses[i] if i < len(statuses) else ""
        match_score = motif_matches(vcf_motif, motif)

        if match_score == 2:
            score = 100
        elif match_score == 1:
            score = 50
        else:
            continue

        if status == "E":
            score += 10
        elif status == "R":
            score += 5

        if score > best_score:
            best_score = score
            best_idx = i

    return best_idx


def primitive_motif(motif):
    """Reduce a repeated motif such as CAGCAG to its shortest unit."""
    motif = (motif or "").upper()
    for size in range(1, len(motif) + 1):
        if len(motif) % size == 0:
            unit = motif[:size]
            if unit * (len(motif) // size) == motif:
                return unit
    return motif


def parse_reference_motifs(info_dict, fallback_motif=""):
    """Get reference motifs in the form expected by the AoU LPS algorithm."""
    raw = info_dict.get("MOTIFS") or info_dict.get("MOTIF") or fallback_motif
    if not raw or raw == ".":
        return []
    return [m.upper() for m in raw.split(",") if m and m != "."]


def find_aou_lps_for_allele(allele, ref_motifs):
    """
    Find the longest perfect sequence using the AoU calculateLPS.py algorithm.

    Returns its length in base pairs and its motif. Reference motifs are searched
    first. If none dominates, novel motifs of 1-20 bp occurring at least three
    times consecutively are considered.
    """
    if not allele or allele == ".":
        return -1, None

    allele = allele.upper()
    span_covered = 0
    top_lps_length = 0
    top_lps_motif = None

    for motif in ref_motifs:
        motif = motif.upper()
        if not motif:
            continue
        matches = re.findall(f"(?:{re.escape(motif)})+", allele)
        if not matches:
            continue

        current_max_match = max(matches, key=len)
        if len(current_max_match) > 0.5 * len(allele):
            return len(current_max_match), primitive_motif(motif)

        span_covered += sum(len(match) for match in matches)
        if len(current_max_match) > top_lps_length:
            top_lps_length = len(current_max_match)
            top_lps_motif = primitive_motif(motif)

    if (len(allele) - span_covered) > top_lps_length:
        max_kmer_len = min(20, len(allele) // 3)
        for kmer_len in range(1, max_kmer_len + 1):
            words = " ".join(re.findall("." * kmer_len, allele))
            novel_motifs = THREE_CONSECUTIVE_KMER_RE.findall(words)

            for motif in set(novel_motifs):
                matches = re.findall(f"(?:{re.escape(motif)})+", allele)
                if not matches:
                    continue

                current_max_match = max(matches, key=len)
                simple_motif = primitive_motif(motif)
                if len(current_max_match) > 0.5 * len(allele):
                    return len(current_max_match), simple_motif

                if len(current_max_match) > top_lps_length:
                    top_lps_length = len(current_max_match)
                    top_lps_motif = simple_motif

    return top_lps_length, top_lps_motif


def lps_repeat_count(lps_bp, motif):
    if lps_bp is None or lps_bp <= 0 or not motif:
        return float("nan")
    return lps_bp / len(motif)


def get_motif_specific_counts(info_dict, motif_idx):
    token = get_pipe_value(info_dict, "stranno_motif_counts", motif_idx)
    if token is None:
        return None

    counts = []
    for p in token.split(","):
        counts.append(safe_float(p))
    return counts


def get_motif_specific_stat(info_dict, key, motif_idx):
    token = get_pipe_value(info_dict, key, motif_idx)
    return safe_float(token)


def get_allele_seq(ref, alt_list, allele_index):
    if allele_index is None:
        return None
    if allele_index == 0:
        return ref

    alt_pos = allele_index - 1
    if 0 <= alt_pos < len(alt_list):
        return alt_list[alt_pos]

    return None


def get_repeat_count_from_sequence(ref, alt_list, allele_index, period):
    seq = get_allele_seq(ref, alt_list, allele_index)
    if seq is None or math.isnan(period) or period <= 0:
        return float("nan")
    return len(seq) / period


def zscore(v, mu, sd, period=None,
           lambda_sd=0.5,
           min_sd=0.5,
           min_repeat_diff=1.0):
    """
    Final adaptive regularized z-score.

    Regularization depends on:
      * minimum SD floor
      * observed SD
      * population median repeat count
    """
    v = safe_float(v)
    mu = safe_float(mu)
    sd = safe_float(sd)

    if any(math.isnan(x) for x in (v, mu, sd)):
        return float("nan")

    if abs(v - mu) < min_repeat_diff:
        return 0.0

    sd = max(sd, min_sd)

    # Scale regularization with the locus size (median repeat count)
    median_lambda = max(lambda_sd, 0.05 * abs(mu))

    # Also prevent unrealistically small SDs
    sd_lambda = 0.25 * sd

    adaptive_lambda = max(median_lambda, sd_lambda)

    effective_sd = math.sqrt(sd * sd + adaptive_lambda * adaptive_lambda)

    return (v - mu) / effective_sd


def norm_sf(z):
    """Two-sided p-value from regularized z-score."""
    z = safe_float(z)
    if math.isnan(z):
        return float("nan")
    z = abs(z)
    return math.erfc(z / math.sqrt(2.0))


def p_adj_bh(values):
    vals = list(values)
    out = vals.copy()

    finite = [
        (i, v)
        for i, v in enumerate(vals)
        if isinstance(v, (int, float)) and math.isfinite(v)
    ]

    if not finite:
        return out

    finite_sorted = sorted(finite, key=lambda x: x[1])
    m = len(finite_sorted)

    adj = [float("nan")] * len(vals)
    prev = 1.0

    for rank_rev, (orig_idx, p) in enumerate(reversed(finite_sorted), start=1):
        rank = m - rank_rev + 1
        val = min(1.0, p * m / rank)
        prev = min(prev, val)
        adj[orig_idx] = prev

    for i, v in enumerate(vals):
        if isinstance(v, (int, float)) and math.isfinite(v):
            out[i] = adj[i]

    return out


def get_sample_col_idx(header_fields, sample_name):
    if sample_name in header_fields:
        return header_fields.index(sample_name)

    # If exact sample name does not match but VCF has exactly one sample column,
    # use it. This helps ATaRVa where header sample may be CD00014 instead of CD00014.URfixed.
    if len(header_fields) == 10:
        actual_sample = header_fields[9]
        print(
            f"WARNING: Sample '{sample_name}' not found. Using the only VCF sample column: '{actual_sample}'",
            file=sys.stderr
        )
        return 9

    sys.exit(
        f"ERROR: Sample '{sample_name}' not found in VCF header.\n"
        f"Available sample columns: {header_fields[9:]}"
    )


def get_vcf_motif_and_period(info):
    motif = info.get("MOTIF", "")

    if not motif:
        motifs = split_pipe_field(info, "stranno_motif")
        if len(motifs) == 1:
            motif = motifs[0]

    period = safe_float(info.get("PERIOD", "."))

    if math.isnan(period) or period <= 0:
        if motif:
            period = float(len(motif))

    return motif, period


def parse_two_values(val_str):
    if not val_str or val_str in (".", ".,."):
        return float("nan"), float("nan")
    parts = val_str.split(",")
    v1 = safe_float(parts[0]) if len(parts) >= 1 else float("nan")
    v2 = safe_float(parts[1]) if len(parts) >= 2 else v1
    return v1, v2


def get_pop_median(info_dict, pop_prefix, motif_idx):
    val = get_motif_specific_stat(info_dict, f"stranno_{pop_prefix}_median_adjusted", motif_idx)
    if math.isnan(val):
        val = get_motif_specific_stat(info_dict, f"stranno_{pop_prefix}_median", motif_idx)
    return val


def main():
    parser = argparse.ArgumentParser(
        description="Annotate ATaRVa VCF with AoU-style sequence-derived LPS, adaptive regularized z-scores, and p-values."
    )
    parser.add_argument("input_vcf", help="Path to input VCF file")
    parser.add_argument("sample_name", help="Sample name in VCF header")
    parser.add_argument("output_vcf", help="Path to output VCF file")
    parser.add_argument(
        "--lps",
        default=None,
        required=False,
        help="Optional/deprecated (LPS values are calculated from allele sequences)"
    )

    args = parser.parse_args()

    input_vcf = args.input_vcf
    sample_name = args.sample_name
    output_vcf = args.output_vcf

    new_headers = [
        '##INFO=<ID=TR_MATCHED_MOTIF_INDEX,Number=1,Type=Integer,Description="Shared allele index in stranno_motif used for count/stat lookup; omitted when alleles differ">',
        '##INFO=<ID=TR_MATCHED_MOTIF,Number=1,Type=String,Description="Shared allele motif from stranno_motif used for count/stat lookup; omitted when alleles differ">',
        '##INFO=<ID=TR_H1_MATCHED_MOTIF_INDEX,Number=1,Type=Integer,Description="Allele 1 index in stranno_motif matched to sequence-derived LPS motif">',
        '##INFO=<ID=TR_H2_MATCHED_MOTIF_INDEX,Number=1,Type=Integer,Description="Allele 2 index in stranno_motif matched to sequence-derived LPS motif">',
        '##INFO=<ID=TR_H1_MATCHED_MOTIF,Number=1,Type=String,Description="Allele 1 motif from stranno_motif matched to sequence-derived LPS motif">',
        '##INFO=<ID=TR_H2_MATCHED_MOTIF,Number=1,Type=String,Description="Allele 2 motif from stranno_motif matched to sequence-derived LPS motif">',
        '##INFO=<ID=TR_H1_REPCN,Number=1,Type=Float,Description="Allele 1 AoU-style longest perfect sequence length in repeat units">',
        '##INFO=<ID=TR_H2_REPCN,Number=1,Type=Float,Description="Allele 2 AoU-style longest perfect sequence length in repeat units">',

        '##INFO=<ID=LPS,Number=.,Type=String,Description="Longest pure motif repeat count from ATaRVa FORMAT/LPS (e.g. 2,2 or 22,19)">',
        '##INFO=<ID=TR_H1_ATARVA_LPS,Number=1,Type=Float,Description="Allele 1 original longest pure repeat count from ATaRVa FORMAT/LPS">',
        '##INFO=<ID=TR_H2_ATARVA_LPS,Number=1,Type=Float,Description="Allele 2 original longest pure repeat count from ATaRVa FORMAT/LPS">',
        '##INFO=<ID=TR_H1_LPS_BP,Number=1,Type=Integer,Description="Allele 1 AoU-style longest perfect sequence length in base pairs">',
        '##INFO=<ID=TR_H2_LPS_BP,Number=1,Type=Integer,Description="Allele 2 AoU-style longest perfect sequence length in base pairs">',
        '##INFO=<ID=TR_H1_LPS_MOTIF,Number=1,Type=String,Description="Allele 1 motif identified by AoU-style longest perfect sequence calculation">',
        '##INFO=<ID=TR_H2_LPS_MOTIF,Number=1,Type=String,Description="Allele 2 motif identified by AoU-style longest perfect sequence calculation">',
        '##INFO=<ID=TR_H1_LPS,Number=1,Type=Float,Description="Allele 1 AoU-style longest perfect sequence length in repeat units">',
        '##INFO=<ID=TR_H2_LPS,Number=1,Type=Float,Description="Allele 2 AoU-style longest perfect sequence length in repeat units">',

        '##INFO=<ID=TR_TENK10K_H1_Z,Number=1,Type=Float,Description="Allele 1 z-score using stranno_tenk10k median/stdev">',
        '##INFO=<ID=TR_TENK10K_H2_Z,Number=1,Type=Float,Description="Allele 2 z-score using stranno_tenk10k median/stdev">',
        '##INFO=<ID=TR_TENK10K_H1_P,Number=1,Type=Float,Description="Allele 1 two-sided p-value">',
        '##INFO=<ID=TR_TENK10K_H2_P,Number=1,Type=Float,Description="Allele 2 two-sided p-value">',
        '##INFO=<ID=TR_TENK10K_H1_PADJ,Number=1,Type=Float,Description="Allele 1 BH-adjusted p-value">',
        '##INFO=<ID=TR_TENK10K_H2_PADJ,Number=1,Type=Float,Description="Allele 2 BH-adjusted p-value">',

        '##INFO=<ID=TR_AOU1027_H1_Z,Number=1,Type=Float,Description="Allele 1 z-score using stranno_aou1027 median/stdev">',
        '##INFO=<ID=TR_AOU1027_H2_Z,Number=1,Type=Float,Description="Allele 2 z-score using stranno_aou1027 median/stdev">',
        '##INFO=<ID=TR_AOU1027_H1_P,Number=1,Type=Float,Description="Allele 1 two-sided p-value">',
        '##INFO=<ID=TR_AOU1027_H2_P,Number=1,Type=Float,Description="Allele 2 two-sided p-value">',
        '##INFO=<ID=TR_AOU1027_H1_PADJ,Number=1,Type=Float,Description="Allele 1 BH-adjusted p-value">',
        '##INFO=<ID=TR_AOU1027_H2_PADJ,Number=1,Type=Float,Description="Allele 2 BH-adjusted p-value">',

        '##INFO=<ID=TR_HPRC256_H1_Z,Number=1,Type=Float,Description="Allele 1 z-score using stranno_hprc256 median/stdev">',
        '##INFO=<ID=TR_HPRC256_H2_Z,Number=1,Type=Float,Description="Allele 2 z-score using stranno_hprc256 median/stdev">',
        '##INFO=<ID=TR_HPRC256_H1_P,Number=1,Type=Float,Description="Allele 1 two-sided p-value">',
        '##INFO=<ID=TR_HPRC256_H2_P,Number=1,Type=Float,Description="Allele 2 two-sided p-value">',
        '##INFO=<ID=TR_HPRC256_H1_PADJ,Number=1,Type=Float,Description="Allele 1 BH-adjusted p-value">',
        '##INFO=<ID=TR_HPRC256_H2_PADJ,Number=1,Type=Float,Description="Allele 2 BH-adjusted p-value">',

        '##INFO=<ID=TR_H1_AL,Number=1,Type=Float,Description="Allele 1 length in base pairs from FORMAT/AL">',
        '##INFO=<ID=TR_H2_AL,Number=1,Type=Float,Description="Allele 2 length in base pairs from FORMAT/AL">',
        '##INFO=<ID=TR_H1_TL_REPCN,Number=1,Type=Integer,Description="Allele 1 total length in repeat units, calculated as floor(FORMAT/AL divided by motif length)">',
        '##INFO=<ID=TR_H2_TL_REPCN,Number=1,Type=Integer,Description="Allele 2 total length in repeat units, calculated as floor(FORMAT/AL divided by motif length)">',
        '##INFO=<ID=TR_HPRC256_TL_H1_Z,Number=1,Type=Float,Description="Allele 1 total length z-score using AL-derived repeat count and stranno_hprc256totallength median/stdev in repeat units">',
        '##INFO=<ID=TR_HPRC256_TL_H2_Z,Number=1,Type=Float,Description="Allele 2 total length z-score using AL-derived repeat count and stranno_hprc256totallength median/stdev in repeat units">',
        '##INFO=<ID=TR_HPRC256_TL_H1_P,Number=1,Type=Float,Description="Allele 1 total length two-sided p-value">',
        '##INFO=<ID=TR_HPRC256_TL_H2_P,Number=1,Type=Float,Description="Allele 2 total length two-sided p-value">',
        '##INFO=<ID=TR_HPRC256_TL_H1_PADJ,Number=1,Type=Float,Description="Allele 1 total length BH-adjusted p-value">',
        '##INFO=<ID=TR_HPRC256_TL_H2_PADJ,Number=1,Type=Float,Description="Allele 2 total length BH-adjusted p-value">',
    ]

    meta_lines = []
    header_line = None
    records = []
    sample_col_idx = None

    with open(input_vcf) as fin:
        for line in fin:
            if line.startswith("##"):
                meta_lines.append(line)
                continue

            if line.startswith("#CHROM"):
                header_fields = line.rstrip("\n").split("\t")
                sample_col_idx = get_sample_col_idx(header_fields, sample_name)
                header_line = line
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue

            chrom, pos, vid, ref, alt, qual, flt, info_str, fmt = fields[:9]
            sample_str = fields[sample_col_idx]

            fmt_dict = parse_format_sample(fmt, sample_str)
            gt = fmt_dict.get("GT", "")

            alleles, sep = parse_gt(gt)

            # Skip fully missing calls, but allow partial calls like STRdust 1|.
            if alleles[0] is None and alleles[1] is None:
                continue

            # Keep 0/0 records too if they have useful stranno statistics.
            # If you want to remove homozygous reference calls later, filter final TSV.
            info = parse_info(info_str)

            vcf_motif, period = get_vcf_motif_and_period(info)
            alt_list = [] if alt in ("", ".") else alt.split(",")

            motif_indices = [None, None]
            matched_motifs = [None, None]

            # Preserve the original ATaRVa FORMAT/LPS values for comparison.
            raw_lps = fmt_dict.get("LPS", "")
            atarva_lps_h1, atarva_lps_h2 = parse_two_values(raw_lps)

            if alleles[0] is None:
                atarva_lps_h1 = float("nan")
            if alleles[1] is None:
                atarva_lps_h2 = float("nan")

            if raw_lps and raw_lps not in ("", ".", ".,."):
                info["LPS"] = raw_lps
            if not math.isnan(atarva_lps_h1):
                info["TR_H1_ATARVA_LPS"] = fmt_num(atarva_lps_h1)
            if not math.isnan(atarva_lps_h2):
                info["TR_H2_ATARVA_LPS"] = fmt_num(atarva_lps_h2)

            # Recalculate LPS directly from each genotype allele sequence using the
            # AoU calculateLPS.py algorithm, including novel motif discovery.
            ref_motifs = parse_reference_motifs(info, vcf_motif)
            allele_seqs = [
                get_allele_seq(ref, alt_list, alleles[0]),
                get_allele_seq(ref, alt_list, alleles[1]),
            ]
            lps_results = [
                find_aou_lps_for_allele(allele_seqs[0], ref_motifs),
                find_aou_lps_for_allele(allele_seqs[1], ref_motifs),
            ]
            lps_bp = [lps_results[0][0], lps_results[1][0]]
            lps_motifs = [lps_results[0][1], lps_results[1][1]]
            repeat_counts = [
                lps_repeat_count(lps_bp[0], lps_motifs[0]),
                lps_repeat_count(lps_bp[1], lps_motifs[1]),
            ]
            a1_rep, a2_rep = repeat_counts

            if lps_bp[0] > 0:
                info["TR_H1_LPS_BP"] = str(lps_bp[0])
            if lps_bp[1] > 0:
                info["TR_H2_LPS_BP"] = str(lps_bp[1])
            if lps_motifs[0]:
                info["TR_H1_LPS_MOTIF"] = lps_motifs[0]
            if lps_motifs[1]:
                info["TR_H2_LPS_MOTIF"] = lps_motifs[1]
            if not math.isnan(a1_rep):
                info["TR_H1_LPS"] = fmt_num(a1_rep)
            if not math.isnan(a2_rep):
                info["TR_H2_LPS"] = fmt_num(a2_rep)

            z_values = {
                "tenk_h1": float("nan"),
                "tenk_h2": float("nan"),
                "aou_h1": float("nan"),
                "aou_h2": float("nan"),
                "hprc_h1": float("nan"),
                "hprc_h2": float("nan"),
            }

            has_stranno = "stranno_motif" in info and "stranno_motif_counts" in info

            if has_stranno:
                for hap_idx in range(2):
                    motif_indices[hap_idx] = select_motif_index(info, lps_motifs[hap_idx])
                    motif_idx = motif_indices[hap_idx]
                    if motif_idx is None:
                        continue

                    matched_motifs[hap_idx] = get_pipe_value(info, "stranno_motif", motif_idx)
                    hap = f"h{hap_idx + 1}"
                    observed = repeat_counts[hap_idx]
                    stats = {
                        "tenk": (
                            get_pop_median(info, "tenk10k", motif_idx),
                            get_motif_specific_stat(info, "stranno_tenk10k_stdev", motif_idx),
                        ),
                        "aou": (
                            get_pop_median(info, "aou1027", motif_idx),
                            get_motif_specific_stat(info, "stranno_aou1027_stdev", motif_idx),
                        ),
                        "hprc": (
                            get_pop_median(info, "hprc256", motif_idx),
                            get_motif_specific_stat(info, "stranno_hprc256_stdev", motif_idx),
                        ),
                    }

                    for pop, (med, sd) in stats.items():
                        z_values[f"{pop}_{hap}"] = zscore(observed, med, sd)

            # Parse Allele Lengths (AL in base pairs) from FORMAT
            a1_al, a2_al = parse_two_values(fmt_dict.get("AL", ""))
            if alleles[0] is None:
                a1_al = float("nan")
            if alleles[1] is None:
                a2_al = float("nan")

            if not math.isnan(a1_al):
                info["TR_H1_AL"] = fmt_num(a1_al)
            if not math.isnan(a2_al):
                info["TR_H2_AL"] = fmt_num(a2_al)

            # TRExplorer HPRC256:Length is floor(total allele bp / motif bp).
            # Convert ATaRVa AL to the same repeat-count definition before comparison.
            tl_repeat_counts = [float("nan"), float("nan")]
            for hap_idx, allele_length in enumerate((a1_al, a2_al)):
                matched_motif = matched_motifs[hap_idx]
                if matched_motif and not math.isnan(allele_length):
                    tl_repeat_counts[hap_idx] = math.floor(allele_length / len(matched_motif))
            a1_tl_repcn, a2_tl_repcn = tl_repeat_counts

            # Calculate HPRC256 Total Length z-score in repeat-count units.
            z_tl_h1 = float("nan")
            z_tl_h2 = float("nan")

            if has_stranno:
                tl_zscores = [float("nan"), float("nan")]
                for hap_idx in range(2):
                    motif_idx = motif_indices[hap_idx]
                    if motif_idx is None:
                        continue
                    med_tl = get_pop_median(info, "hprc256totallength", motif_idx)
                    sd_tl = get_motif_specific_stat(info, "stranno_hprc256totallength_stdev", motif_idx)
                    tl_zscores[hap_idx] = zscore(
                        tl_repeat_counts[hap_idx], med_tl, sd_tl,
                        lambda_sd=0.5, min_sd=0.5, min_repeat_diff=1.0,
                    )
                z_tl_h1, z_tl_h2 = tl_zscores

            rec = {
                "fields": fields,
                "info": info,
                "motif_indices": motif_indices,
                "matched_motifs": matched_motifs,
                "lps_bp": lps_bp,
                "lps_motifs": lps_motifs,
                "atarva_lps_h1": atarva_lps_h1,
                "atarva_lps_h2": atarva_lps_h2,
                "a1_rep": a1_rep,
                "a2_rep": a2_rep,
                "a1_al": a1_al,
                "a2_al": a2_al,
                "a1_tl_repcn": a1_tl_repcn,
                "a2_tl_repcn": a2_tl_repcn,
                "hprc_tl_h1": z_tl_h1,
                "hprc_tl_h2": z_tl_h2,
                **z_values,
            }

            records.append(rec)

    if header_line is None:
        sys.exit("ERROR: VCF header not found")

    for rec in records:
        for pop in ["tenk", "aou", "hprc"]:
            rec[f"p_{pop}_h1"] = norm_sf(rec[f"{pop}_h1"])
            rec[f"p_{pop}_h2"] = norm_sf(rec[f"{pop}_h2"])
        rec["p_hprc_tl_h1"] = norm_sf(rec["hprc_tl_h1"])
        rec["p_hprc_tl_h2"] = norm_sf(rec["hprc_tl_h2"])

    for pop in ["tenk", "aou", "hprc"]:
        padj_h1 = p_adj_bh([r[f"p_{pop}_h1"] for r in records])
        padj_h2 = p_adj_bh([r[f"p_{pop}_h2"] for r in records])

        for i, rec in enumerate(records):
            rec[f"padj_{pop}_h1"] = padj_h1[i]
            rec[f"padj_{pop}_h2"] = padj_h2[i]

    padj_tl_h1 = p_adj_bh([r["p_hprc_tl_h1"] for r in records])
    padj_tl_h2 = p_adj_bh([r["p_hprc_tl_h2"] for r in records])
    for i, rec in enumerate(records):
        rec["padj_hprc_tl_h1"] = padj_tl_h1[i]
        rec["padj_hprc_tl_h2"] = padj_tl_h2[i]

    with open(output_vcf, "w") as fout:
        existing_header_ids = set()

        for line in meta_lines:
            fout.write(line)
            if line.startswith("##INFO=<ID="):
                try:
                    existing_header_ids.add(line.split("ID=", 1)[1].split(",", 1)[0])
                except Exception:
                    pass

        for h in new_headers:
            try:
                hid = h.split("ID=", 1)[1].split(",", 1)[0]
            except Exception:
                hid = None

            if hid and hid not in existing_header_ids:
                fout.write(h + "\n")

        fout.write(header_line)

        for rec in records:
            info = rec["info"]

            motif_indices = rec["motif_indices"]
            matched_motifs = rec["matched_motifs"]
            if motif_indices[0] is not None:
                info["TR_H1_MATCHED_MOTIF_INDEX"] = str(motif_indices[0])
            if motif_indices[1] is not None:
                info["TR_H2_MATCHED_MOTIF_INDEX"] = str(motif_indices[1])
            if matched_motifs[0] is not None:
                info["TR_H1_MATCHED_MOTIF"] = matched_motifs[0]
            if matched_motifs[1] is not None:
                info["TR_H2_MATCHED_MOTIF"] = matched_motifs[1]

            # Preserve the legacy record-level fields only when both called
            # alleles use the same population motif.
            called_pairs = [
                (idx, motif) for idx, motif in zip(motif_indices, matched_motifs)
                if idx is not None and motif is not None
            ]
            if called_pairs and all(pair == called_pairs[0] for pair in called_pairs):
                info["TR_MATCHED_MOTIF_INDEX"] = str(called_pairs[0][0])
                info["TR_MATCHED_MOTIF"] = called_pairs[0][1]

            info["TR_H1_REPCN"] = fmt_num(rec["a1_rep"])
            info["TR_H2_REPCN"] = fmt_num(rec["a2_rep"])

            info["TR_TENK10K_H1_Z"] = fmt_num(rec["tenk_h1"])
            info["TR_TENK10K_H2_Z"] = fmt_num(rec["tenk_h2"])
            info["TR_TENK10K_H1_P"] = fmt_num(rec["p_tenk_h1"])
            info["TR_TENK10K_H2_P"] = fmt_num(rec["p_tenk_h2"])
            info["TR_TENK10K_H1_PADJ"] = fmt_num(rec["padj_tenk_h1"])
            info["TR_TENK10K_H2_PADJ"] = fmt_num(rec["padj_tenk_h2"])

            info["TR_AOU1027_H1_Z"] = fmt_num(rec["aou_h1"])
            info["TR_AOU1027_H2_Z"] = fmt_num(rec["aou_h2"])
            info["TR_AOU1027_H1_P"] = fmt_num(rec["p_aou_h1"])
            info["TR_AOU1027_H2_P"] = fmt_num(rec["p_aou_h2"])
            info["TR_AOU1027_H1_PADJ"] = fmt_num(rec["padj_aou_h1"])
            info["TR_AOU1027_H2_PADJ"] = fmt_num(rec["padj_aou_h2"])

            info["TR_HPRC256_H1_Z"] = fmt_num(rec["hprc_h1"])
            info["TR_HPRC256_H2_Z"] = fmt_num(rec["hprc_h2"])
            info["TR_HPRC256_H1_P"] = fmt_num(rec["p_hprc_h1"])
            info["TR_HPRC256_H2_P"] = fmt_num(rec["p_hprc_h2"])
            info["TR_HPRC256_H1_PADJ"] = fmt_num(rec["padj_hprc_h1"])
            info["TR_HPRC256_H2_PADJ"] = fmt_num(rec["padj_hprc_h2"])

            info["TR_H1_TL_REPCN"] = fmt_num(rec["a1_tl_repcn"])
            info["TR_H2_TL_REPCN"] = fmt_num(rec["a2_tl_repcn"])
            info["TR_HPRC256_TL_H1_Z"] = fmt_num(rec["hprc_tl_h1"])
            info["TR_HPRC256_TL_H2_Z"] = fmt_num(rec["hprc_tl_h2"])
            info["TR_HPRC256_TL_H1_P"] = fmt_num(rec["p_hprc_tl_h1"])
            info["TR_HPRC256_TL_H2_P"] = fmt_num(rec["p_hprc_tl_h2"])
            info["TR_HPRC256_TL_H1_PADJ"] = fmt_num(rec["padj_hprc_tl_h1"])
            info["TR_HPRC256_TL_H2_PADJ"] = fmt_num(rec["padj_hprc_tl_h2"])

            rec["fields"][7] = info_to_string(info)
            fout.write("\t".join(rec["fields"]) + "\n")

    print(f"Input records retained: {len(records)}", file=sys.stderr)
    print(f"Done. Wrote annotated VCF: {output_vcf}", file=sys.stderr)


if __name__ == "__main__":
    main()
