#!/usr/bin/env python3
"""
How strongly duplex errors repeat at the same positions, within each sample and across the samples of a
run, from the outputs of the duplex-errors scanner (DUPLEX_ERRORS), and an excludelist of the positions whose
recurrence beats chance.

A site-allele is a counted position and one wrong base at it; its support k in a sample is the number of
duplex molecules (events, mates with the same read-name hash counted once) carrying that base, and its
recurrence m is the number of samples with k of 1 or more.

Per sample (always):

    * observed against expected site-alleles with k or more molecules (k = 1, 2, 3, 4+), the expectation
        assuming independent errors: sum over positions and alts of P(Bin(depth, rate) >= k), from the
        scanner's depth histogram, with one rate per reference base and alt (12 classes) or per
        pyrimidine-centred trinucleotide and alt (96 classes; positions with an N in their context use the
        reference-base rate). The ratio has an exact Poisson interval on the observed count, conditional on
        the expectation;
    * the share of the sample's alt molecules at site-alleles with k of 2 or more.

Across samples (two or more samples, each with the scanner's per-position depth file):

    * every site-allele with support in any sample, with its recurrence and its recurrence p-value
        P(M >= m) under independence: M is Poisson-binomial over the samples, with p_s = 1 - (1 - r)^d from
        each sample's by-context rate r and depth d at the position. The rate leaves out the site-allele's
        own molecules and its position's bases (leave-one-out), so that a strong artefact or variant does not
        raise the rate it is tested against. A second p-value counts only the excludelist source samples;
    * the number of site-alleles expected in exactly m (and m or more) samples by chance, summed over every
        counted position and its three alts;
    * the excludelist: site-alleles with support in at least --min_samples source samples, a source p-value
        below --alpha divided by the number of site-alleles tested (every counted position x 3), an alt
        fraction of at most --max_vaf in every carrier sample and no germline flag in any sample. Recurrent
        site-alleles failing only the last condition are listed as possible real variants instead. The BED
        holds the positions (all three alts), as the scanner excludes positions;
    * each sample's rates recomputed without the excludelisted positions, and the expectations again with
        those rates (a sensitivity estimate: the same data chose the positions).

The rates include the recurrent errors themselves, so every expectation is conservative.

Usage: duplex_recurrence.py --manifest manifest.tsv [--out_dir .] [options]
The manifest has the columns sample, excludelist_source (true/false) and prefix: the scanner's files of the
sample are <prefix>.counts.tsv.gz, .events.tsv.gz, .sites.tsv.gz, .depth_hist.tsv.gz, .depth.tsv.gz (optional)
and .summary.tsv (bin/duplex_errors_summary.py).
"""

import gzip
import json
import math
import os
import sys
from argparse import ArgumentParser
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.special import bdtrc
from scipy.stats import chi2

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
K_LABELS = ["1", "2", "3", "4+"]
# the 32 pyrimidine-centred trinucleotides; a context class is a context and one of its centre's three alts
CONTEXTS = [x + c + y for c in "CT" for x in BASES for y in BASES]
CONTEXT_INDEX = {c: i for i, c in enumerate(CONTEXTS)}
# rates are kept in one vector per sample: 96 context classes, then 12 reference-base classes
N_CONTEXT_CLASSES = 96
N_CLASSES = N_CONTEXT_CLASSES + 12
BASE_CODE = {b: i for i, b in enumerate(BASES)}
POS_BITS = 40  # a position key is (contig index << POS_BITS) + position
STATUS_EXCLUDED = "excluded"
STATUS_REAL = "possible_real_variant"
STATUS_NONE = "none"


def fail(msg):
    sys.exit(f"duplex_recurrence.py: error: {msg}")


def warn(msg):
    print(f"duplex_recurrence.py: warning: {msg}", file=sys.stderr)


def alts_of(ref):
    """The three alts of a reference base, in ACGT order (the order of the alt slots 0, 1, 2)."""
    return [b for b in BASES if b != ref]


def ref_class(ref, alt):
    return N_CONTEXT_CLASSES + BASES.index(ref) * 3 + alts_of(ref).index(alt)


def context_class(context, alt):
    """Class index of a reference-strand context and alt, folded to the pyrimidine strand; None with an N."""
    if len(context) != 3 or any(b not in BASES for b in context):
        return None
    if context[1] in "AG":
        context = context.translate(COMPLEMENT)[::-1]
        alt = alt.translate(COMPLEMENT)
    return CONTEXT_INDEX[context] * 3 + alts_of(context[1]).index(alt)


class ContextTable:
    """Integer codes of the raw (reference-strand) contexts seen, with the class of each of their three alts."""

    def __init__(self):
        self.codes = {}
        self.by_context = []  # per code: [class of slot 0, 1, 2], the reference-base class where the context has an N
        self.by_ref = []  # per code: [reference-base class of slot 0, 1, 2]
        self.folded = []  # per code: index into CONTEXTS, -1 with an N

    def code(self, context):
        if context not in self.codes:
            ref = context[1]
            if ref not in BASES:
                fail(f"context {context} has no A, C, G or T reference base")
            alts = alts_of(ref)
            self.codes[context] = len(self.by_context)
            by_ref = [ref_class(ref, a) for a in alts]
            by_context = [context_class(context, a) for a in alts]
            self.by_ref.append(by_ref)
            self.by_context.append([c if c is not None else r for c, r in zip(by_context, by_ref)])
            folded = context.translate(COMPLEMENT)[::-1] if ref in "AG" else context
            self.folded.append(CONTEXT_INDEX.get(folded, -1))
        return self.codes[context]

    def encode(self, contexts):
        """Codes of an array or Series of contexts (evaluated once per distinct context)."""
        if isinstance(contexts, pd.Series) and isinstance(contexts.dtype, pd.CategoricalDtype):
            by_category = np.array([self.code(c) for c in contexts.cat.categories], dtype=np.int64)
            return by_category[contexts.cat.codes.to_numpy()] if len(contexts) else np.zeros(0, np.int64)
        uniq, inverse = np.unique(np.asarray(contexts, dtype=str), return_inverse=True)
        return np.array([self.code(c) for c in uniq], dtype=np.int64)[inverse] if len(uniq) else np.zeros(0, np.int64)

    def arrays(self):
        return (
            np.array(self.by_context, dtype=np.int64).reshape(-1, 3),
            np.array(self.by_ref, dtype=np.int64).reshape(-1, 3),
            np.array(self.folded, dtype=np.int64),
        )


@dataclass
class Sample:
    """The scanner outputs of one sample that the analysis needs."""

    name: str
    source: bool
    header: list  # the '#' lines of the scanner files: tool version and bins
    duplex_bases: int
    mismatches: int
    ref_bases: np.ndarray  # bases per reference base (A, C, G, T), from the count table
    ref_mismatches: np.ndarray  # mismatches per reference-base class (12), from the count table
    events: pd.DataFrame  # contig, pos, ref, alt, context, read_hash, family, ad, bd
    germline: pd.DataFrame  # contig, pos of the germline-flagged positions
    hist: pd.DataFrame  # context, depth, positions
    depth: pd.DataFrame | None  # contig, pos, ref, context, depth; None when the scanner did not write it


def read_scanner_tsv(path, usecols=None, dtype=None):
    """A scanner TSV: its '#' header lines and the table."""
    opener = gzip.open if path.endswith(".gz") else open
    header = []
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            header.append(line.rstrip("\n"))
    df = pd.read_csv(
        path, sep="\t", skiprows=len(header), usecols=usecols, dtype=dtype, keep_default_na=False, na_values=[]
    )
    return header, df


def load_sample(name, source, prefix):
    """Read and check the scanner files of one sample."""
    for suffix in ("counts.tsv.gz", "events.tsv.gz", "sites.tsv.gz", "summary.tsv"):
        if not os.path.exists(f"{prefix}.{suffix}"):
            fail(f"sample {name}: {prefix}.{suffix} is missing")
    if not os.path.exists(f"{prefix}.depth_hist.tsv.gz"):
        fail(f"sample {name}: {prefix}.depth_hist.tsv.gz is missing (it needs duplex-errors 0.2.0 or later)")

    headers = {}
    headers["counts"], counts = read_scanner_tsv(f"{prefix}.counts.tsv.gz")
    headers["events"], events = read_scanner_tsv(
        f"{prefix}.events.tsv.gz",
        usecols=["contig", "pos", "ref", "alt", "context", "read_hash", "family", "ad", "bd"],
        dtype={"contig": str, "pos": np.int64, "ref": str, "alt": str, "context": str, "read_hash": str},
    )
    headers["sites"], sites = read_scanner_tsv(
        f"{prefix}.sites.tsv.gz", usecols=["contig", "pos", "germline"], dtype={"contig": str, "pos": np.int64}
    )
    headers["depth_hist"], hist = read_scanner_tsv(
        f"{prefix}.depth_hist.tsv.gz", dtype={"context": str, "depth": np.int64, "positions": np.int64}
    )
    depth = None
    if os.path.exists(f"{prefix}.depth.tsv.gz"):
        headers["depth"], depth = read_scanner_tsv(
            f"{prefix}.depth.tsv.gz",
            # categories: the file has one row per counted position, up to the scanner's --depth-positions-max
            dtype={"contig": "category", "pos": np.int64, "ref": "category", "context": "category", "depth": np.int32},
        )

    first = headers["counts"]
    if not first or not first[0].startswith("#duplex-errors "):
        fail(f"sample {name}: {prefix}.counts.tsv.gz has no '#duplex-errors <version>' header line")
    for kind, h in headers.items():
        if h != first:
            fail(f"sample {name}: the header of its {kind} file differs from its counts file (files of different scans?)")

    summary = pd.read_csv(f"{prefix}.summary.tsv", sep="\t", keep_default_na=False)
    if len(summary) != 1 or not {"duplex_bases", "mismatches"} <= set(summary.columns):
        fail(f"sample {name}: {prefix}.summary.tsv is not a duplex_errors_summary.py summary")
    duplex_bases = int(summary["duplex_bases"].iloc[0])
    mismatches = int(summary["mismatches"].iloc[0])

    ref_bases = np.zeros(4, dtype=np.int64)
    ref_mismatches = np.zeros(12, dtype=np.int64)
    for ri, ref in enumerate(BASES):
        rows = counts[counts["ref"] == ref]
        ref_bases[ri] = rows["bases"].sum()
        for slot, alt in enumerate(alts_of(ref)):
            ref_mismatches[ri * 3 + slot] = rows[f"alt_{alt}"].sum()

    sample = Sample(
        name=name,
        source=source,
        header=first,
        duplex_bases=duplex_bases,
        mismatches=mismatches,
        ref_bases=ref_bases,
        ref_mismatches=ref_mismatches,
        events=events,
        germline=sites.loc[sites["germline"] == 1, ["contig", "pos"]].reset_index(drop=True),
        hist=hist,
        depth=depth,
    )
    check_sample(sample)
    return sample


def check_sample(s):
    """The depth histogram (and per-position depth) must cover the bases of the count table and the summary."""
    hist_bases = int((s.hist["depth"] * s.hist["positions"]).sum())
    if hist_bases != s.duplex_bases:
        fail(f"sample {s.name}: the depth histogram has {hist_bases} bases but the summary {s.duplex_bases}")
    if int(s.ref_bases.sum()) != s.duplex_bases:
        fail(f"sample {s.name}: the count table has {int(s.ref_bases.sum())} bases but the summary {s.duplex_bases}")
    ref = s.hist["context"].str[1]
    for ri, b in enumerate(BASES):
        per_ref = int((s.hist["depth"] * s.hist["positions"])[ref == b].sum())
        if per_ref != s.ref_bases[ri]:
            fail(f"sample {s.name}: reference base {b} has {per_ref} bases in the depth histogram but {s.ref_bases[ri]} in the count table")
    if s.depth is not None:
        depth_bases = int(s.depth["depth"].to_numpy().sum(dtype=np.int64))
        if depth_bases != s.duplex_bases:
            fail(f"sample {s.name}: the per-position depth has {depth_bases} bases but the summary {s.duplex_bases}")


def check_samples(samples):
    names = [s.name for s in samples]
    if len(set(names)) != len(names):
        fail("sample names are not unique")
    first = samples[0]
    for s in samples[1:]:
        if s.header != first.header:
            fail(
                f"samples {first.name} and {s.name} were scanned with a different duplex-errors version or bins "
                f"({first.header[0][1:]} vs {s.header[0][1:]})"
            )


def molecules(s):
    """The sample's events with mates of one molecule (same position and read-name hash) counted once."""
    ev = s.events
    dedup = ev.drop_duplicates(["contig", "pos", "read_hash"])
    if len(dedup) < len(ev):
        warn(f"sample {s.name}: {len(ev) - len(dedup)} events at a position already counted for the same read name (overlapping mates?) are counted once")
    return dedup


# ---- rates and expectations ----


def rate(mismatches, bases):
    """mismatches / bases, 0 without bases."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(bases > 0, mismatches / np.where(bases > 0, bases, 1), 0.0)


def event_classes(events, contexts):
    """Context class (-1 for a context with an N) and reference-base class of each event."""
    if events.empty:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    codes = contexts.encode(events["context"].to_numpy())
    _, table_ref, folded = contexts.arrays()
    rc = events["ref"].map(BASE_CODE).to_numpy(np.int64)
    ac = events["alt"].map(BASE_CODE).to_numpy(np.int64)
    slot = ac - (ac > rc)
    by_ref = table_ref[codes, slot]
    # the context class: the folded context and the folded alt's slot among its centre's alts
    complement = np.array([3, 2, 1, 0])  # T, G, C, A
    fold = (rc == 0) | (rc == 2)  # A and G centres fold to the pyrimidine strand
    fa = np.where(fold, complement[ac], ac)
    fr = np.where(fold, complement[rc], rc)
    fslot = fa - (fa > fr)
    fc = folded[codes]
    by_ctx = np.where(fc >= 0, fc * 3 + fslot, -1)
    return by_ctx, by_ref


def class_counts(s, contexts, excluded_events=None, excluded_depth=None):
    """
    Mismatches and bases of every class (N_CLASSES: 96 context classes, then 12 reference-base classes) in the
    sample; without the bases and events at excluded positions when they are given.
    """
    codes = contexts.encode(s.hist["context"].to_numpy())
    has_excluded = excluded_depth is not None and len(excluded_depth)
    xcodes = contexts.encode(excluded_depth["context"].to_numpy()) if has_excluded else None
    _, _, folded = contexts.arrays()
    bases = (s.hist["depth"] * s.hist["positions"]).to_numpy()
    bases_ctx = np.bincount(folded[codes][folded[codes] >= 0], weights=bases[folded[codes] >= 0], minlength=32)
    ev_ctx, _ = event_classes(s.events, contexts)
    mm_ctx = np.bincount(ev_ctx[ev_ctx >= 0], minlength=N_CONTEXT_CLASSES).astype(float)
    bases_ref = s.ref_bases.astype(float)
    mm_ref = s.ref_mismatches.astype(float)
    if has_excluded:
        xf = folded[xcodes]
        xd = excluded_depth["depth"].to_numpy()
        bases_ctx = bases_ctx - np.bincount(xf[xf >= 0], weights=xd[xf >= 0], minlength=32)
        xref = np.array([BASES.index(c[1]) for c in excluded_depth["context"]], dtype=np.int64)
        bases_ref = bases_ref - np.bincount(xref, weights=xd, minlength=4)
    if excluded_events is not None and len(excluded_events):
        xc, xr = event_classes(excluded_events, contexts)
        mm_ctx = mm_ctx - np.bincount(xc[xc >= 0], minlength=N_CONTEXT_CLASSES)
        mm_ref = mm_ref - np.bincount(xr - N_CONTEXT_CLASSES, minlength=12)
    return np.concatenate([mm_ctx, mm_ref]), np.concatenate([np.repeat(bases_ctx, 3), np.repeat(bases_ref, 3)])


def rates_of(s, contexts, excluded_events=None, excluded_depth=None):
    """The sample's rate of every class."""
    return rate(*class_counts(s, contexts, excluded_events, excluded_depth))


def expected_by_k(hist, contexts, rates, by_context):
    """
    Expected site-alleles with k or more molecules (k = 1..4) under independence, from the depth histogram:
    sum of positions x P(Bin(depth, rate) >= k), evaluated once per distinct (depth, class).
    """
    if hist.empty:
        return np.zeros(len(K_LABELS))
    codes = contexts.encode(hist["context"].to_numpy())
    table_ctx, table_ref, _ = contexts.arrays()
    cls = (table_ctx if by_context else table_ref)[codes].ravel()
    d = np.repeat(hist["depth"].to_numpy(np.int64), 3)
    n = np.repeat(hist["positions"].to_numpy(np.int64), 3)
    pairs, inverse = np.unique(d * N_CLASSES + cls, return_inverse=True)
    weight = np.bincount(inverse.ravel(), weights=n)
    k = np.arange(len(K_LABELS))[:, None]  # P(X >= k) = P(X > k - 1)
    depth = pairs // N_CLASSES
    # bdtrc is NaN where k - 1 >= depth: no position of that depth can reach k
    with np.errstate(invalid="ignore"):
        tail = np.where(k < depth, bdtrc(k, depth, rates[pairs % N_CLASSES]), 0.0)
    return (tail * weight).sum(axis=1)


def support(dedup):
    """Molecules per site-allele (contig, pos, ref, alt, context, k)."""
    if dedup.empty:
        return pd.DataFrame(columns=["contig", "pos", "ref", "alt", "context", "k"])
    return dedup.groupby(["contig", "pos", "ref", "alt", "context"], sort=False).size().rename("k").reset_index()


def poisson_interval(n, confidence):
    a = 1 - confidence
    lo = 0.0 if n == 0 else chi2.ppf(a / 2, 2 * n) / 2
    hi = chi2.ppf(1 - a / 2, 2 * n + 2) / 2
    return lo, hi


def ratio(obs, exp):
    return obs / exp if exp > 0 else math.nan


def per_sample(s, dedup, contexts, confidence):
    """Observed against expected by k, the share of molecules at recurrent site-alleles and the class counts."""
    counts = class_counts(s, contexts)
    rates = rate(*counts)
    sup = support(dedup)
    k = sup["k"].to_numpy()
    observed = np.array([(k >= kk).sum() for kk in range(1, len(K_LABELS) + 1)])
    exp = {
        "ref": expected_by_k(s.hist, contexts, rates, by_context=False),
        "context": expected_by_k(s.hist, contexts, rates, by_context=True),
    }
    rows = []
    for i, label in enumerate(K_LABELS):
        lo, hi = poisson_interval(int(observed[i]), confidence)
        row = {"k": label, "observed": int(observed[i])}
        for kind in ("ref", "context"):
            e = exp[kind][i]
            row[f"expected_{kind}"] = e
            row[f"ratio_{kind}"] = ratio(observed[i], e)
            row[f"ratio_{kind}_lo"] = ratio(lo, e)
            row[f"ratio_{kind}_hi"] = ratio(hi, e)
            row[f"expected_{kind}_after"] = math.nan
            row[f"ratio_{kind}_after"] = math.nan
        rows.append(row)
    total = int(k.sum())
    summary = {
        "excludelist_source": s.source,
        "duplex_bases": s.duplex_bases,
        "mismatches": s.mismatches,
        "error_rate": s.mismatches / s.duplex_bases if s.duplex_bases else math.nan,
        "alt_molecules": total,
        "site_alleles": int(len(k)),
        "share_recurrent": float(k[k >= 2].sum() / total) if total else math.nan,
        "observed_over_expected_k2": rows[1]["ratio_context"],
    }
    return rows, summary, counts


def add_after(rows, s, contexts, rates_after):
    """The expectations again with the rates after exclusion (same observed counts, same depth histogram)."""
    for kind, by_context in (("ref", False), ("context", True)):
        exp = expected_by_k(s.hist, contexts, rates_after, by_context)
        for row, e in zip(rows, exp):
            row[f"expected_{kind}_after"] = e
            row[f"ratio_{kind}_after"] = ratio(row["observed"], e)


# ---- across samples ----


def poisson_binomial(p):
    """Distribution of the number of successes for rows of independent Bernoulli probabilities: (n, S) -> (n, S + 1)."""
    n, n_samples = p.shape
    dist = np.zeros((n, n_samples + 1))
    dist[:, 0] = 1.0
    for s in range(n_samples):
        ps = p[:, s : s + 1]
        dist[:, 1 : s + 2] = dist[:, 1 : s + 2] * (1 - ps) + dist[:, : s + 1] * ps
        dist[:, 0] *= 1 - p[:, s]
    return dist


def presence_probability(depth, rate):
    """P(at least one molecule) = 1 - (1 - r)^d."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return -np.expm1(depth * np.log1p(-np.minimum(rate, 1.0)))


def upper_tails(dist):
    """tails[:, m] = P(M >= m)."""
    return np.cumsum(dist[:, ::-1], axis=1)[:, ::-1]


def position_keys(df, contig_index):
    contig = df["contig"].astype(str) if isinstance(df["contig"].dtype, pd.CategoricalDtype) else df["contig"]
    return contig.map(contig_index).to_numpy(np.int64) * (1 << POS_BITS) + df["pos"].to_numpy(np.int64)


def run_level(samples, dedups, counts, contexts, params):
    """Site-allele table, chance recurrence, excludelist and the excluded positions."""
    n_samples = len(samples)
    contig_order = []
    for s in samples:
        for c in pd.unique(s.depth["contig"]):
            if c not in contig_order:
                contig_order.append(c)
    contig_index = {c: i for i, c in enumerate(contig_order)}

    # the union of the counted positions, their depth in every sample and the code of their context
    # (memory: positions x samples x 4 bytes for the depth, plus one sample's keys at a time)
    union = np.zeros(0, np.int64)
    for s in samples:
        union = np.union1d(union, position_keys(s.depth, contig_index))
    n_pos = len(union)
    depth = np.zeros((n_pos, n_samples), dtype=np.int32)
    codes = np.full(n_pos, -1, dtype=np.int64)
    for i, s in enumerate(samples):
        idx = np.searchsorted(union, position_keys(s.depth, contig_index))
        depth[idx, i] = s.depth["depth"].to_numpy()
        codes[idx] = contexts.encode(s.depth["context"])
    table_ctx, _, _ = contexts.arrays()
    mm_matrix = np.vstack([c[0] for c in counts])  # samples x classes
    bases_matrix = np.vstack([c[1] for c in counts])
    rate_matrix = rate(mm_matrix, bases_matrix)
    source = np.array([s.source for s in samples])

    # observed site-alleles: one row per carrier sample with its molecules (k), and one row per molecule for
    # the family sizes and single-read strands; a site-allele is identified by position index * 3 + alt slot
    def locate(df):
        keys = position_keys(df, contig_index)
        idx = np.searchsorted(union, keys)
        if np.any(idx >= n_pos) or np.any(union[np.minimum(idx, n_pos - 1)] != keys):
            fail("an event is at a position missing from its sample's per-position depth file")
        rc = df["ref"].map(BASE_CODE).to_numpy(np.int64)
        ac = df["alt"].map(BASE_CODE).to_numpy(np.int64)
        return idx * 3 + ac - (ac > rc)

    sups, mols = [], []
    for i, d in enumerate(dedups):
        if d.empty:
            continue
        sups.append(support(d).assign(sample=i))
        weak = np.minimum(d["ad"].to_numpy(), d["bd"].to_numpy())
        mols.append(d[["contig", "pos", "ref", "alt", "family"]].assign(single_strand=weak <= 1))
    site_columns = ["pos_idx", "slot", "contig", "pos", "ref", "alt", "context", "m", "m_sources", "samples"]
    if sups:
        obs = pd.concat(sups, ignore_index=True)
        obs["sid"] = locate(obs)
        obs["depth"] = depth[obs["sid"].to_numpy() // 3, obs["sample"].to_numpy(np.int64)]
        obs["af"] = obs["k"] / obs["depth"]
        obs["src"] = source[obs["sample"].to_numpy(np.int64)].astype(int)
        obs["name"] = np.array([s.name for s in samples], dtype=object)[obs["sample"].to_numpy(np.int64)]
        sa = (
            obs.groupby("sid", sort=True)
            .agg(
                contig=("contig", "first"),
                pos=("pos", "first"),
                ref=("ref", "first"),
                alt=("alt", "first"),
                context=("context", "first"),
                m=("sample", "size"),
                m_sources=("src", "sum"),
                samples=("name", ",".join),
                alt_molecules=("k", "sum"),
                max_alt_fraction=("af", "max"),
            )
            .reset_index()
        )
        mol = pd.concat(mols, ignore_index=True)
        mol["sid"] = locate(mol)
        per_molecule = mol.groupby("sid").agg(
            median_family=("family", "median"), single_read_strand_share=("single_strand", "mean")
        )
        sa = sa.join(per_molecule, on="sid")
        sid = sa["sid"].to_numpy(np.int64)
        sa["pos_idx"] = sid // 3
        sa["slot"] = sid % 3
        sa["depth_sum"] = depth[sid // 3].sum(axis=1)
        sa["pooled_alt_fraction"] = sa["alt_molecules"] / sa["depth_sum"]
        germline = pd.concat([s.germline for s in samples], ignore_index=True)
        germline = germline[germline["contig"].isin(contig_index)]
        sa["germline"] = np.isin(union[sid // 3], position_keys(germline, contig_index)).astype(int)
        sa = sa.drop(columns="sid")
    else:
        obs = pd.DataFrame(columns=["sid", "sample", "k"])
        sid = np.zeros(0, np.int64)
        sa = pd.DataFrame(columns=site_columns)
        for c in ("pos_idx", "slot", "m", "m_sources"):
            sa[c] = sa[c].astype(np.int64)

    # chance recurrence over every counted position and alt, in chunks of positions
    expected_m = np.zeros(n_samples + 1)
    chunk = params["chunk_positions"]
    for start in range(0, n_pos, chunk):
        end = min(start + chunk, n_pos)
        for slot in range(3):
            cls = table_ctx[codes[start:end], slot]
            expected_m += poisson_binomial(presence_probability(depth[start:end], rate_matrix[:, cls].T)).sum(axis=0)

    # recurrence p-values of the observed site-alleles, over all samples and over the source samples. Each
    # sample's class rate leaves out the site-allele's own molecules and its position's bases (leave-one-out),
    # so that a strong artefact or variant does not raise the rate it is tested against
    n_sa = len(sa)
    p_all = np.ones(n_sa)
    p_src = np.ones(n_sa)
    sa_pos = sa["pos_idx"].to_numpy(np.int64)
    sa_slot = sa["slot"].to_numpy(np.int64)
    sa_m = sa["m"].to_numpy(np.int64)
    sa_msrc = sa["m_sources"].to_numpy(np.int64)
    if n_sa:
        k_matrix = np.zeros((n_sa, n_samples))
        k_matrix[np.searchsorted(sid, obs["sid"].to_numpy(np.int64)), obs["sample"].to_numpy(np.int64)] = obs["k"]
    for start in range(0, n_sa, chunk):
        rows = slice(start, min(start + chunk, n_sa))
        d = depth[sa_pos[rows]]
        cls = table_ctx[codes[sa_pos[rows]], sa_slot[rows]]
        loo = rate(np.maximum(mm_matrix[:, cls].T - k_matrix[rows], 0), bases_matrix[:, cls].T - d)
        p = presence_probability(d, loo)
        idx = np.arange(rows.stop - rows.start)
        p_all[rows] = upper_tails(poisson_binomial(p))[idx, sa_m[rows]]
        if source.any():
            p_src[rows] = upper_tails(poisson_binomial(p[:, source]))[idx, sa_msrc[rows]]
    sa["p_value"] = p_all
    sa["p_value_sources"] = p_src

    # excludelist
    tested = 3 * n_pos
    cut = params["alpha"] / tested if tested else 0.0
    recurrent = (sa["m_sources"] >= params["min_samples"]) & (sa["p_value_sources"] < cut) if len(sa) else pd.Series([], dtype=bool)
    artefact = (sa["max_alt_fraction"] <= params["max_vaf"]) & (sa["germline"] == 0) if len(sa) else pd.Series([], dtype=bool)
    sa["status"] = np.where(recurrent & artefact, STATUS_EXCLUDED, np.where(recurrent, STATUS_REAL, STATUS_NONE))

    chance = []
    for m in range(1, n_samples + 1):
        chance.append(
            {
                "m": m,
                "observed": int((sa_m == m).sum()),
                "expected": float(expected_m[m]),
                "observed_ge": int((sa_m >= m).sum()),
                "expected_ge": float(expected_m[m:].sum()),
            }
        )
    excluded = sa[sa["status"] == STATUS_EXCLUDED]
    excluded_keys = np.unique(union[excluded["pos_idx"].to_numpy(np.int64)]) if len(excluded) else np.zeros(0, np.int64)
    return {
        "site_alleles": sa,
        "chance": chance,
        "tested": tested,
        "cut": cut,
        "excluded_keys": excluded_keys,
        "contig_index": contig_index,
        "contig_order": contig_order,
    }


def after_exclusion(s, contexts, excluded_keys, contig_index):
    """The sample's rates without the excluded positions, with their bases and mismatches."""
    dk = position_keys(s.depth, contig_index)
    in_depth = np.isin(dk, excluded_keys)
    ek = position_keys(s.events, contig_index) if len(s.events) else np.zeros(0, np.int64)
    in_events = np.isin(ek, excluded_keys)
    x_depth = s.depth[in_depth]
    x_events = s.events[in_events]
    rates = rates_of(s, contexts, excluded_events=x_events, excluded_depth=x_depth)
    x_bases = int(x_depth["depth"].to_numpy().sum(dtype=np.int64))
    bases = s.duplex_bases - x_bases
    mismatches = s.mismatches - int(len(x_events))
    return rates, {
        "sample": s.name,
        "excludelist_source": s.source,
        "bases": s.duplex_bases,
        "mismatches": s.mismatches,
        "rate": s.mismatches / s.duplex_bases if s.duplex_bases else math.nan,
        "excluded_positions_bases": x_bases,
        "excluded_positions_mismatches": int(len(x_events)),
        "bases_after": bases,
        "mismatches_after": mismatches,
        "rate_after": mismatches / bases if bases else math.nan,
    }


def analyse(samples, params):
    """Everything the outputs need, from loaded samples."""
    check_samples(samples)
    contexts = ContextTable()
    dedups = [molecules(s) for s in samples]
    results = {s.name: per_sample(s, d, contexts, params["confidence"]) for s, d in zip(samples, dedups)}

    run, run_skipped, after = None, None, {}
    missing = [s.name for s in samples if s.depth is None]
    if len(samples) < 2:
        run_skipped = "one sample: recurrence across samples needs two or more"
    elif missing:
        run_skipped = (
            "the per-position depth files are missing (the negative space is larger than the scanner's "
            f"--depth-positions-max), for {', '.join(missing)}"
        )
    if run_skipped:
        warn(f"recurrence across samples is skipped: {run_skipped}")
    else:
        if not any(s.source for s in samples):
            warn("no sample is an excludelist source: the excludelist is empty")
        counts = [results[s.name][2] for s in samples]
        run = run_level(samples, dedups, counts, contexts, params)
        for s in samples:
            rates_after, row = after_exclusion(s, contexts, run["excluded_keys"], run["contig_index"])
            after[s.name] = row
            if len(run["excluded_keys"]):
                add_after(results[s.name][0], s, contexts, rates_after)
            else:
                for r in results[s.name][0]:
                    for kind in ("ref", "context"):
                        r[f"expected_{kind}_after"] = r[f"expected_{kind}"]
                        r[f"ratio_{kind}_after"] = r[f"ratio_{kind}"]
            results[s.name][1]["error_rate_after_exclusion"] = row["rate_after"]
    for s in samples:
        results[s.name][1].setdefault("error_rate_after_exclusion", math.nan)
    return {
        "samples": [s.name for s in samples],
        "per_sample": {name: (r[0], r[1]) for name, r in results.items()},
        "run": run,
        "run_skipped": run_skipped,
        "after": after,
        "duplex_errors_version": samples[0].header[0].split(" ", 1)[1] if samples else None,
    }


# ---- outputs ----


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating)):
        return "NA" if not math.isfinite(v) else f"{v:.6g}"
    return str(v)


def clean(v):
    """A JSON value: NaN and infinities become null, numpy scalars Python ones."""
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    if isinstance(v, (np.bool_,)):
        return bool(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(v) if math.isfinite(v) else None
    return v


def header_lines(result, params, notes=()):
    p = " ".join(f"{k}={params[k]}" for k in ("min_samples", "alpha", "max_vaf"))
    lines = [
        f"#duplex_recurrence pipeline_version={params['pipeline_version']} "
        f"duplex_errors_version={result['duplex_errors_version']} {p}"
    ]
    return lines + [f"#{n}" for n in notes]


def write_tsv(path, columns, rows, header):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt") as fh:
        for h in header:
            fh.write(h + "\n")
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c)) for c in columns) + "\n")


SITE_COLUMNS = [
    "contig",
    "pos",
    "ref",
    "alt",
    "context",
    "m",
    "m_sources",
    "samples",
    "alt_molecules",
    "depth_sum",
    "pooled_alt_fraction",
    "max_alt_fraction",
    "germline",
    "median_family",
    "single_read_strand_share",
    "p_value",
    "p_value_sources",
    "status",
]
BY_K_COLUMNS = [
    "observed",
    "expected_ref",
    "ratio_ref",
    "ratio_ref_lo",
    "ratio_ref_hi",
    "expected_context",
    "ratio_context",
    "ratio_context_lo",
    "ratio_context_hi",
    "expected_ref_after",
    "ratio_ref_after",
    "expected_context_after",
    "ratio_context_after",
]
SUMMARY_COLUMNS = [
    "excludelist_source",
    "duplex_bases",
    "mismatches",
    "error_rate",
    "error_rate_after_exclusion",
    "alt_molecules",
    "site_alleles",
    "share_recurrent",
    "observed_over_expected_k2",
]
AFTER_COLUMNS = [
    "sample",
    "excludelist_source",
    "bases",
    "mismatches",
    "rate",
    "excluded_positions_bases",
    "excluded_positions_mismatches",
    "bases_after",
    "mismatches_after",
    "rate_after",
]
CONSERVATIVE = (
    "expectations assume independent errors at each sample's rates, which include the recurrent errors "
    "themselves: they are conservative"
)
SENSITIVITY = (
    "the rates after exclusion are a sensitivity estimate: the excluded positions were chosen with the same data, "
    "so they are biased low; use excludelist.bed with --error_excludelist_bed on later runs"
)


def site_allele_order(sa, run):
    order = run["contig_index"]
    return sa.assign(_c=sa["contig"].map(order)).sort_values(["_c", "pos", "alt"]).drop(columns="_c")


def write_outputs(result, params, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    out = lambda name: os.path.join(out_dir, name)  # noqa: E731
    run = result["run"]
    notes_by_k = [CONSERVATIVE] + ([SENSITIVITY] if run is not None else [])

    rows = []
    for name in result["samples"]:
        for r in result["per_sample"][name][0]:
            rows.append(dict(r, sample=name))
    write_tsv(
        out("recurrence_by_sample.tsv"),
        ["sample", "k"] + BY_K_COLUMNS,
        rows,
        header_lines(result, params, notes_by_k),
    )
    write_tsv(
        out("recurrence_summary.tsv"),
        ["sample"] + SUMMARY_COLUMNS,
        [dict(result["per_sample"][n][1], sample=n) for n in result["samples"]],
        header_lines(result, params, notes_by_k),
    )

    json_run = None
    if run is not None:
        sa = site_allele_order(run["site_alleles"], run)
        records = sa.to_dict("records")
        head = header_lines(result, params, [f"site-alleles tested: {run['tested']}; p-value cut: {run['cut']:.6g}"])
        write_tsv(out("site_alleles.tsv.gz"), SITE_COLUMNS, records, head)
        write_tsv(
            out("possible_real_variants.tsv"), SITE_COLUMNS, [r for r in records if r["status"] == STATUS_REAL], head
        )
        write_tsv(
            out("recurrence_chance.tsv"),
            ["m", "observed", "expected", "observed_ge", "expected_ge"],
            run["chance"],
            header_lines(result, params, [CONSERVATIVE]),
        )
        write_tsv(
            out("rates_after_exclusion.tsv"),
            AFTER_COLUMNS,
            [result["after"][n] for n in result["samples"]],
            header_lines(result, params, [SENSITIVITY]),
        )
        excluded = sa[sa["status"] == STATUS_EXCLUDED]
        with open(out("excludelist.bed"), "w") as fh:
            for h in header_lines(result, params, ["positions whose duplex errors recur across samples beyond chance"]):
                fh.write(h + "\n")
            for (contig, pos), g in excluded.groupby(["contig", "pos"], sort=False):
                alts = ",".join(f"{r}>{a}" for r, a in zip(g["ref"], g["alt"]))
                fh.write(f"{contig}\t{pos - 1}\t{pos}\t{alts}\n")

        top = sa.sort_values(["p_value", "m"], ascending=[True, False], kind="stable").head(params["top"])
        json_run = {
            "n_samples": len(result["samples"]),
            "n_sources": int(sum(result["per_sample"][n][1]["excludelist_source"] for n in result["samples"])),
            "tested": run["tested"],
            "p_value_cut": run["cut"],
            "site_alleles": int(len(sa)),
            "excluded_positions": int(excluded[["contig", "pos"]].drop_duplicates().shape[0]),
            "excluded_site_alleles": int(len(excluded)),
            "possible_real_variants": int((sa["status"] == STATUS_REAL).sum()),
            "chance": run["chance"],
            "top_site_alleles": [
                dict({c: r[c] for c in SITE_COLUMNS if c != "samples"}, site_allele=f"{r['contig']}:{r['pos']} {r['ref']}>{r['alt']}")
                for r in top.to_dict("records")
            ],
        }

    doc = {
        "tool": "duplex_recurrence",
        "pipeline_version": params["pipeline_version"],
        "duplex_errors_version": result["duplex_errors_version"],
        "params": {k: params[k] for k in ("min_samples", "alpha", "max_vaf")},
        "samples": {
            n: dict(result["per_sample"][n][1], by_k=result["per_sample"][n][0]) for n in result["samples"]
        },
        "run": json_run,
        "run_skipped": result["run_skipped"],
    }
    with open(out("duplex_recurrence.json"), "w") as fh:
        json.dump(clean(doc), fh, indent=1, allow_nan=False)


def read_manifest(path):
    m = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    missing = {"sample", "excludelist_source", "prefix"} - set(m.columns)
    if missing:
        fail(f"{path}: missing columns {', '.join(sorted(missing))}")
    rows = []
    for r in m.to_dict("records"):
        flag = r["excludelist_source"].strip().lower()
        if flag not in ("true", "false", ""):
            fail(f"{path}: excludelist_source of {r['sample']} must be true or false, not '{r['excludelist_source']}'")
        rows.append((r["sample"], flag != "false", r["prefix"]))
    if not rows:
        fail(f"{path} lists no samples")
    return rows


def parse_args(argv=None):
    p = ArgumentParser(description="Recurrence of duplex errors within and across samples, and an excludelist.")
    p.add_argument("--manifest", required=True, help="TSV: sample, excludelist_source, prefix of the scanner files.")
    p.add_argument("--out_dir", default=".", help="Output directory (default: .).")
    p.add_argument("--pipeline_version", default="NA", help="Pipeline version, for the header lines.")
    p.add_argument("--min_samples", type=int, default=2, help="Source samples with support to exclude a site-allele (default: 2).")
    p.add_argument("--alpha", type=float, default=0.01, help="Family-wise level of the Bonferroni cut (default: 0.01).")
    p.add_argument(
        "--max_vaf",
        type=float,
        default=0.05,
        help="Alt fraction in a carrier sample above which a recurrent site-allele is a possible real variant (default: 0.05).",
    )
    p.add_argument("--confidence", type=float, default=0.95, help="Coverage of the Poisson intervals (default: 0.95).")
    p.add_argument("--top", type=int, default=50, help="Site-alleles in the MultiQC table (default: 50).")
    p.add_argument("--chunk_positions", type=int, default=100_000, help="Positions per chunk of the chance recurrence.")
    return p.parse_args(argv)


def params_of(args):
    return {
        "pipeline_version": args.pipeline_version,
        "min_samples": args.min_samples,
        "alpha": args.alpha,
        "max_vaf": args.max_vaf,
        "confidence": args.confidence,
        "top": args.top,
        "chunk_positions": args.chunk_positions,
    }


def main(argv=None):
    args = parse_args(argv)
    params = params_of(args)
    samples = [load_sample(name, source, prefix) for name, source, prefix in read_manifest(args.manifest)]
    result = analyse(samples, params)
    write_outputs(result, params, args.out_dir)


if __name__ == "__main__":
    main()
