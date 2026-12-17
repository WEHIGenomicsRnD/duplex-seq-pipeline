#!/usr/bin/env python3
"""
Turn the output of the duplex-errors scanner (counts, events, blocks and QC files) into per-base
duplex error rates with intervals, the rates per bin of each breakdown, and the substitution spectrum.

Every rate is mismatching duplex bases over counted duplex bases in the negative space. The overall
rate is given three ways, because errors cluster at recurring positions and a Poisson interval that
assumes independent errors is then too narrow:

    * all events: every mismatching base, with an exact Poisson interval (assumes independence),
    * one per site-allele: each distinct position and alt base counted once, same denominator,
        with an exact Poisson interval (a rate that a few hotspots do not dominate),
    * block bootstrap: every mismatching base, with a percentile interval from resampling the
        1 kb negative-space blocks (the headline interval).

The headline interval is never narrower than the all-events Poisson interval: each bound is the wider
of the two. With fewer than --min_bootstrap_blocks blocks that have bases, the bootstrap is not run
and the headline interval is the Poisson one (error_rate_interval says which was used): with few
blocks the resamples barely vary, and a single block, or no mismatches at all, gives a zero-width
interval.

The rates per bin of each breakdown and of two two-way tables (cycle by family size, family size by
weaker-strand depth) have the all-events interval. The 12 reference-strand substitution classes get
rates; the 96-channel trinucleotide profile (pyrimidine-centred counts) is only given with at least
--min_events_for_profile events in its channels (events with an N in their context are not counted),
as smaller counts leave most channels near empty.

Writes <out_prefix>.summary.tsv (one row: the sample's summary fields), <out_prefix>.breakdowns.tsv
(one row per bin) and <out_prefix>.json (all of it, for the duplex-multiqc plugin).
"""

import csv
import gzip
import json
import math
from argparse import ArgumentParser
from collections import defaultdict

import numpy as np
from scipy.stats import chi2

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
# the breakdowns of the count table: column and the header line that lists its bins
BREAKDOWNS = [
    ("cycle", "cycle_bins"),
    ("frag_end", "frag_end_bins"),
    ("family", "family_bins"),
    ("weak_depth", "strand_depth_bins"),
    ("strong_depth", "strand_depth_bins"),
    ("agreement", "agreement_bins"),
    ("repeat_class", "repeat_classes"),
    ("ref", None),
]
TWO_WAY = [("cycle", "family"), ("family", "weak_depth")]
SUBSTITUTIONS = [f"{r}>{a}" for r in BASES for a in BASES if r != a]


def parse_args():
    """Parse command line arguments."""
    parser = ArgumentParser(description="Duplex error rates from the duplex-errors scanner output.")
    parser.add_argument("scan_prefix", help="Prefix of the scanner's files (<prefix>.counts.tsv.gz, ...).")
    parser.add_argument("out_prefix", help="Prefix of the output files.")
    parser.add_argument("--sample", required=True, help="Sample name.")
    parser.add_argument("--bootstrap", type=int, default=1000, help="Block bootstrap resamples (default: 1000).")
    parser.add_argument("--seed", type=int, default=1, help="Seed of the bootstrap (default: 1).")
    parser.add_argument("--confidence", type=float, default=0.95, help="Interval coverage (default: 0.95).")
    parser.add_argument(
        "--min_bootstrap_blocks",
        type=int,
        default=30,
        help="Blocks with bases needed for the block bootstrap; fewer use the Poisson interval (default: 30).",
    )
    parser.add_argument(
        "--min_events_for_profile",
        type=int,
        default=500,
        help="Events needed for the trinucleotide profile (default: 500).",
    )
    args = parser.parse_args()
    if not 0 < args.confidence < 1:
        parser.error("--confidence must be between 0 and 1")
    return args


def read_table(path):
    """A scanner TSV as (header lines {name: [values]}, rows as dicts)."""
    opener = gzip.open if path.endswith(".gz") else open
    header = {}
    with opener(path, "rt") as fh:
        lines = []
        for line in fh:
            if line.startswith("#"):
                key, _, value = line[1:].rstrip("\n").partition("\t")
                header[key] = value.split(",") if value else []
            else:
                lines.append(line)
    return header, list(csv.DictReader(lines, delimiter="\t"))


def poisson_interval(k, n, confidence):
    """Exact (Garwood) Poisson interval of the rate k/n."""
    if n == 0:
        return None, None
    alpha = 1 - confidence
    lo = 0.0 if k == 0 else chi2.ppf(alpha / 2, 2 * k) / 2 / n
    hi = chi2.ppf(1 - alpha / 2, 2 * k + 2) / 2 / n
    return float(lo), float(hi)


def rate_entry(bases, mismatches, confidence):
    lo, hi = poisson_interval(mismatches, bases, confidence)
    return {
        "bases": bases,
        "mismatches": mismatches,
        "rate": mismatches / bases if bases else None,
        "lo": lo,
        "hi": hi,
    }


def block_bootstrap(blocks, n_resamples, seed, confidence, min_blocks):
    """Percentile interval of the rate from resampling the blocks that have bases (None with fewer than min_blocks)."""
    kept = [(int(b["bases"]), int(b["mismatches"])) for b in blocks if int(b["bases"]) > 0]
    if len(kept) < max(min_blocks, 1) or n_resamples <= 0:
        return None, None
    bases, mism = np.array(kept, dtype=np.float64).T
    rng = np.random.default_rng(seed)
    rates = np.empty(n_resamples)
    for i in range(n_resamples):
        idx = rng.integers(0, len(bases), len(bases))
        rates[i] = mism[idx].sum() / bases[idx].sum()
    alpha = 1 - confidence
    lo, hi = np.percentile(rates, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return float(lo), float(hi)


def pyrimidine_channel(context, ref, alt):
    """The 96-channel label, e.g. A[C>T]G, on the strand where the reference base is a pyrimidine."""
    if ref in "AG":
        context = context.translate(COMPLEMENT)[::-1]
        ref, alt = ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
    return f"{context[0]}[{ref}>{alt}]{context[2]}"


def summarise(scan_prefix, sample, n_resamples, seed, confidence, min_bootstrap_blocks, min_events_for_profile):
    header, counts = read_table(f"{scan_prefix}.counts.tsv.gz")
    _, events = read_table(f"{scan_prefix}.events.tsv.gz")
    _, blocks = read_table(f"{scan_prefix}.blocks.tsv.gz")
    _, qc_rows = read_table(f"{scan_prefix}.qc.tsv")
    qc = {r["key"]: r["value"] for r in qc_rows}

    for r in counts:
        r["bases"] = int(r["bases"])
        r["mismatches"] = sum(int(r[f"alt_{b}"]) for b in BASES)
    total_bases = sum(r["bases"] for r in counts)
    total_mm = sum(r["mismatches"] for r in counts)
    site_alleles = len({(e["contig"], e["pos"], e["alt"]) for e in events})

    overall = rate_entry(total_bases, total_mm, confidence)
    boot_lo, boot_hi = block_bootstrap(blocks, n_resamples, seed, confidence, min_bootstrap_blocks)
    site = rate_entry(total_bases, site_alleles, confidence)
    # the headline interval: the bootstrap widened to at least the Poisson interval, or the Poisson interval alone
    if boot_lo is None:
        interval, headline_lo, headline_hi = "poisson", overall["lo"], overall["hi"]
    else:
        interval, headline_lo, headline_hi = "bootstrap", min(boot_lo, overall["lo"]), max(boot_hi, overall["hi"])

    def as_int(key):
        value = qc.get(key, "NA")
        return None if value == "NA" else int(value)

    summary = {
        "sample": sample,
        "negative_space_bp": as_int("negative_space_bp"),
        "negative_space_bp_outside_target": as_int("negative_space_bp_outside_target"),
        "covered_bp": as_int("covered_bp"),
        "duplex_bases": total_bases,
        "mismatches": total_mm,
        "error_rate": overall["rate"],
        "error_rate_lo": headline_lo,
        "error_rate_hi": headline_hi,
        "error_rate_interval": interval,
        "bootstrap_blocks": sum(1 for b in blocks if int(b["bases"]) > 0),
        "error_rate_poisson_lo": overall["lo"],
        "error_rate_poisson_hi": overall["hi"],
        "site_alleles": site_alleles,
        "error_rate_site_allele": site["rate"],
        "error_rate_site_allele_lo": site["lo"],
        "error_rate_site_allele_hi": site["hi"],
        "germline_positions": as_int("germline_positions"),
        "germline_excluded_bases": as_int("germline_excluded_bases"),
        "excludelist_bases": as_int("excludelist_bases"),
        "insertions": as_int("insertions"),
        "deletions": as_int("deletions"),
        "overlap_bases": as_int("overlap_bases"),
        "low_quality_bases": as_int("low_quality_bases"),
        "n_bases": as_int("n_bases"),
        "reads_checked": as_int("reads_checked"),
        "spot_check_positions": as_int("spot_check_positions"),
        "spot_check_disagreements": as_int("spot_check_disagreements"),
    }

    breakdowns = {}
    for column, bins_key in BREAKDOWNS:
        bins = header[bins_key] if bins_key else list(BASES)
        acc = defaultdict(lambda: [0, 0])
        for r in counts:
            acc[r[column]][0] += r["bases"]
            acc[r[column]][1] += r["mismatches"]
        breakdowns[column] = [dict(bin=b, **rate_entry(*acc[b], confidence)) for b in bins]

    two_way = {}
    for a, b in TWO_WAY:
        acc = defaultdict(lambda: [0, 0])
        for r in counts:
            acc[(r[a], r[b])][0] += r["bases"]
            acc[(r[a], r[b])][1] += r["mismatches"]
        bins_a = next(header[k] for c, k in BREAKDOWNS if c == a)
        bins_b = next(header[k] for c, k in BREAKDOWNS if c == b)
        two_way[f"{a}_by_{b}"] = [
            dict(bin=x, bin2=y, **rate_entry(*acc[(x, y)], confidence))
            for x in bins_a
            for y in bins_b
            if acc[(x, y)][0] > 0
        ]

    ref_bases = defaultdict(int)
    sub_mm = defaultdict(int)
    for r in counts:
        ref_bases[r["ref"]] += r["bases"]
        for alt in BASES:
            if alt != r["ref"]:
                sub_mm[f"{r['ref']}>{alt}"] += int(r[f"alt_{alt}"])
    substitutions = [dict(bin=s, **rate_entry(ref_bases[s[0]], sub_mm[s], confidence)) for s in SUBSTITUTIONS]

    # events with an N in their context have no channel and do not count towards --min_events_for_profile
    channels = defaultdict(int)
    for e in events:
        if all(c in BASES for c in e["context"]):
            channels[pyrimidine_channel(e["context"], e["ref"], e["alt"])] += 1
    profile = None
    if sum(channels.values()) >= min_events_for_profile:
        profile = [
            {"bin": f"{x}[{r}>{a}]{y}", "mismatches": channels[f"{x}[{r}>{a}]{y}"]}
            for r in "CT"
            for a in BASES
            if a != r
            for x in BASES
            for y in BASES
        ]

    return {
        "sample": sample,
        "confidence": confidence,
        "bins": {k: v for k, v in header.items() if k.endswith("_bins") or k == "repeat_classes"},
        "summary": summary,
        "breakdowns": breakdowns,
        "two_way": two_way,
        "substitutions": substitutions,
        "trinucleotide_profile": profile,
    }


def format_value(value):
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value)


def without_nan(value):
    """The value with every NaN float, however deeply nested, replaced by None (NA in the TSVs, null in the JSON)."""
    if isinstance(value, float) and math.isnan(value):
        return None
    if isinstance(value, dict):
        return {k: without_nan(v) for k, v in value.items()}
    if isinstance(value, list):
        return [without_nan(v) for v in value]
    return value


def write_outputs(result, out_prefix):
    result = without_nan(result)
    summary = result["summary"]
    with open(f"{out_prefix}.summary.tsv", "w") as fh:
        fh.write("\t".join(summary) + "\n")
        fh.write("\t".join(format_value(v) for v in summary.values()) + "\n")

    columns = ["sample", "breakdown", "bin", "bin2", "bases", "mismatches", "rate", "lo", "hi"]
    with open(f"{out_prefix}.breakdowns.tsv", "w") as fh:
        fh.write("\t".join(columns) + "\n")
        groups = list(result["breakdowns"].items()) + list(result["two_way"].items())
        groups.append(("substitution", result["substitutions"]))
        if result["trinucleotide_profile"]:
            groups.append(("trinucleotide", result["trinucleotide_profile"]))
        for name, rows in groups:
            for row in rows:
                values = dict(row, sample=result["sample"], breakdown=name)
                fh.write("\t".join(format_value(values.get(c)) for c in columns) + "\n")

    with open(f"{out_prefix}.json", "w") as fh:
        json.dump(result, fh, indent=1, allow_nan=False)


def main():
    args = parse_args()
    result = summarise(
        args.scan_prefix,
        args.sample,
        args.bootstrap,
        args.seed,
        args.confidence,
        args.min_bootstrap_blocks,
        args.min_events_for_profile,
    )
    write_outputs(result, args.out_prefix)


if __name__ == "__main__":
    main()
