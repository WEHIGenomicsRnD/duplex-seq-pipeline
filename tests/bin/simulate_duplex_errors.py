"""
Simulated outputs of the duplex-errors scanner (DUPLEX_ERRORS) for the tests of bin/duplex_recurrence.py: a run of
samples over one negative space, with duplex errors drawn independently at known per-class rates, optionally
with planted recurrent artefacts (a high per-molecule rate at one site-allele in several samples) and real
variants (a fixed alt fraction). Positions whose top alt passes the scanner's germline rule (at least 2 alt
bases and more than germline_vaf of the bases) are flagged germline in that sample and left out of its counts,
events and depth files, as the scanner does.

simulate() returns the samples in memory (duplex_recurrence.Sample) with the truth; write_run() writes the
scanner's files and a manifest for the command line.
"""

import gzip
import os
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

import duplex_recurrence as dr

HEADER = [
    "#duplex-errors 0.2.0",
    "#cycle_bins\t0,1,2,3-4,5-9,10-19,20-49,50+",
    "#frag_end_bins\t0,1,2,3-4,5-9,10-19,20-49,50+,unknown",
    "#family_bins\t1-3,4,5,6-7,8-10,11-20,21-50,51+",
    "#strand_depth_bins\t0,1,2,3,4-5,6-10,11+",
    "#agreement_bins\tboth_agree,one_disagrees,both_disagree",
    "#repeat_classes\tnone",
]


@dataclass
class Planted:
    """A site-allele given a per-molecule alt rate (artefact) or an alt fraction (real variant) in some samples."""

    pos_idx: int
    slot: int
    samples: list
    rate: float | None = None  # per molecule; None: expected_k / depth
    expected_k: float = 8.0


@dataclass
class SimRun:
    samples: list
    contigs: list  # contig name of each position index
    positions: np.ndarray  # 1-based position of each position index
    refs: np.ndarray  # reference base of each position index
    artefacts: list = field(default_factory=list)  # (contig, pos, alt) of the planted artefacts
    variants: list = field(default_factory=list)  # (contig, pos, alt) of the planted real variants
    depth: np.ndarray | None = None  # samples x positions, before the germline flags
    alt: np.ndarray | None = None  # samples x positions x 3 alt molecules


def simulate(
    seed,
    n_samples=10,
    n_positions=50_000,
    n_contigs=2,
    depth_median=2000.0,
    depth_sigma=0.4,
    zero_depth_fraction=0.01,
    rate_median=1e-5,
    rate_sigma=0.8,
    sample_rate_sigma=0.2,
    artefacts=(),
    variants=(),
    sources=None,
    germline_vaf=0.2,
    contig_edge=False,
    header=None,
):
    """A simulated run. artefacts and variants are lists of Planted (variants use rate as the alt fraction)."""
    rng = np.random.default_rng(seed)
    per_contig = n_positions // n_contigs
    contigs, positions, contexts = [], [], []
    for c in range(n_contigs):
        name = f"chr{c + 1}"
        seq = "".join(rng.choice(list("ACGT"), size=per_contig + 2))
        # the negative space is positions 2..n+1 of the contig (all with a full context), or 1..n with contig_edge,
        # so that the first position's context starts with N
        first = 0 if contig_edge else 1
        padded = "N" + seq
        for i in range(first, first + per_contig):
            contigs.append(name)
            positions.append(i + 1)
            contexts.append(padded[i : i + 3])
    n = len(positions)
    contigs = np.array(contigs, dtype=object)
    positions = np.array(positions, dtype=np.int64)
    contexts = np.array(contexts, dtype=object)
    refs = np.array([c[1] for c in contexts], dtype=object)

    # true rates: one per context class and sample (reference-base classes where the context has an N)
    class_rate = rate_median * rng.lognormal(0.0, rate_sigma, size=dr.N_CLASSES)
    sample_rate = rng.lognormal(0.0, sample_rate_sigma, size=n_samples)
    table = dr.ContextTable()
    codes = table.encode(contexts)
    by_context, _, _ = table.arrays()
    cls = by_context[codes]  # positions x 3
    rates = sample_rate[:, None, None] * class_rate[cls][None, :, :]  # samples x positions x 3

    sample_depth = rng.lognormal(0.0, 0.2, size=n_samples)
    depth = np.rint(depth_median * sample_depth[:, None] * rng.lognormal(0.0, depth_sigma, size=(n_samples, n))).astype(np.int64)
    depth[rng.random((n_samples, n)) < zero_depth_fraction] = 0
    alt = rng.binomial(depth[:, :, None], np.minimum(rates, 1.0))

    run_artefacts, run_variants = [], []
    # a planted site at a position without depth in a sample gets the median depth there
    for p in list(artefacts) + list(variants):
        for s in p.samples:
            if depth[s, p.pos_idx] == 0:
                depth[s, p.pos_idx] = int(depth_median)
    for p in artefacts:
        for s in p.samples:
            d = int(depth[s, p.pos_idx])
            rate = p.rate if p.rate is not None else min(p.expected_k / d, 1.0)
            alt[s, p.pos_idx, p.slot] = rng.binomial(d, rate)
        run_artefacts.append((contigs[p.pos_idx], int(positions[p.pos_idx]), dr.alts_of(refs[p.pos_idx])[p.slot]))
    for p in variants:
        for s in p.samples:
            d = int(depth[s, p.pos_idx])
            alt[s, p.pos_idx, p.slot] = rng.binomial(d, p.rate)
        run_variants.append((contigs[p.pos_idx], int(positions[p.pos_idx]), dr.alts_of(refs[p.pos_idx])[p.slot]))
    # alt bases never outnumber the bases
    depth = np.maximum(depth, alt.sum(axis=2))

    if sources is None:
        sources = [True] * n_samples
    samples = []
    for s in range(n_samples):
        samples.append(
            _sample(
                rng,
                f"S{s + 1}",
                sources[s],
                header or HEADER,
                contigs,
                positions,
                refs,
                contexts,
                depth[s],
                alt[s],
                germline_vaf,
            )
        )
    return SimRun(samples, list(contigs), positions, refs, run_artefacts, run_variants, depth, alt)


def _sample(rng, name, source, header, contigs, positions, refs, contexts, depth, alt, germline_vaf):
    top = alt.max(axis=1)
    germline = (top >= 2) & (top > germline_vaf * depth)
    keep = ~germline

    hist = (
        pd.DataFrame({"context": contexts[keep], "depth": depth[keep]})
        .groupby(["context", "depth"])
        .size()
        .rename("positions")
        .reset_index()
    )
    covered = keep & (depth > 0)
    depth_df = pd.DataFrame(
        {
            "contig": contigs[covered],
            "pos": positions[covered],
            "ref": refs[covered],
            "context": contexts[covered],
            "depth": depth[covered],
        }
    )

    # one event per alt molecule
    pos_idx, slot = np.nonzero(alt * keep[:, None])
    counts = alt[pos_idx, slot]
    pos_idx = np.repeat(pos_idx, counts)
    slot = np.repeat(slot, counts)
    n_ev = len(pos_idx)
    alts = np.array([dr.alts_of(r)[k] for r, k in zip(refs[pos_idx], slot)], dtype=object)
    weak = rng.integers(1, 6, size=n_ev)
    strong = weak + rng.integers(0, 10, size=n_ev)
    events = pd.DataFrame(
        {
            "contig": contigs[pos_idx],
            "pos": positions[pos_idx],
            "ref": refs[pos_idx],
            "alt": alts,
            "context": contexts[pos_idx],
            "read_hash": [f"{h:016x}" for h in rng.integers(0, 2**63, size=n_ev)],
            "family": weak + strong + rng.integers(0, 5, size=n_ev),
            "ad": weak,
            "bd": strong,
        }
    )

    ref_bases = np.array([depth[keep & (refs == b)].sum() for b in dr.BASES], dtype=np.int64)
    ref_mismatches = np.zeros(12, dtype=np.int64)
    for ri, b in enumerate(dr.BASES):
        sel = keep & (refs == b)
        ref_mismatches[ri * 3 : ri * 3 + 3] = alt[sel].sum(axis=0)

    any_alt = top > 0
    sites = pd.DataFrame(
        {
            "contig": contigs[any_alt],
            "pos": positions[any_alt],
            "ref": refs[any_alt],
            "depth": depth[any_alt],
            "germline": germline[any_alt].astype(int),
            "alt": alt[any_alt].tolist(),
        }
    )
    sample = dr.Sample(
        name=name,
        source=source,
        header=list(header),
        duplex_bases=int(depth[keep].sum()),
        mismatches=int(alt[keep].sum()),
        ref_bases=ref_bases,
        ref_mismatches=ref_mismatches,
        events=events,
        germline=sites.loc[sites["germline"] == 1, ["contig", "pos"]].reset_index(drop=True),
        hist=hist,
        depth=depth_df,
    )
    sample.sites = sites  # for write_run
    return sample


def _write(path, header, df):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt") as fh:
        for h in header:
            fh.write(h + "\n")
        df.to_csv(fh, sep="\t", index=False)


def write_run(run, out_dir, depth_files=True):
    """Write every sample's scanner files (<out_dir>/<sample>.duplex_errors.*) and manifest.tsv; returns the manifest."""
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    for s in run.samples:
        prefix = os.path.join(out_dir, f"{s.name}.duplex_errors")
        counts = pd.DataFrame(
            [
                {
                    "ref": b,
                    "cycle": "50+",
                    "frag_end": "50+",
                    "family": "11-20",
                    "weak_depth": "2",
                    "strong_depth": "6-10",
                    "agreement": "both_agree",
                    "repeat_class": "none",
                    "bases": int(s.ref_bases[ri]),
                    **{f"alt_{a}": 0 for a in dr.BASES},
                    **{f"alt_{a}": int(s.ref_mismatches[ri * 3 + k]) for k, a in enumerate(dr.alts_of(b))},
                }
                for ri, b in enumerate(dr.BASES)
            ]
        )
        _write(f"{prefix}.counts.tsv.gz", s.header, counts)
        ev = s.events.assign(
            strand="+", read="R1", cycle=30, frag_end_dist=40, ac=s.events["alt"], bc=s.events["alt"], repeat_class="none", mapq=60
        )
        cols = [
            "contig",
            "pos",
            "ref",
            "alt",
            "context",
            "read_hash",
            "strand",
            "read",
            "cycle",
            "frag_end_dist",
            "family",
            "ad",
            "bd",
            "ac",
            "bc",
            "repeat_class",
            "mapq",
        ]
        _write(f"{prefix}.events.tsv.gz", s.header, ev[cols])
        sites = s.sites
        base_counts = {b: [] for b in dr.BASES}
        fractions = []
        for r, d, a in zip(sites["ref"], sites["depth"], sites["alt"]):
            alts = dict(zip(dr.alts_of(r), a))
            for b in dr.BASES:
                base_counts[b].append(d - sum(a) if b == r else alts[b])
            fractions.append(f"{max(a) / d:.6f}" if d else "0.000000")
        sites_df = pd.DataFrame(
            {
                "contig": sites["contig"],
                "pos": sites["pos"],
                "ref": sites["ref"],
                "depth": sites["depth"],
                **base_counts,
                "alt_fraction": fractions,
                "germline": sites["germline"],
            }
        )
        _write(f"{prefix}.sites.tsv.gz", s.header, sites_df)
        _write(f"{prefix}.depth_hist.tsv.gz", s.header, s.hist)
        if depth_files:
            _write(f"{prefix}.depth.tsv.gz", s.header, s.depth)
        pd.DataFrame(
            [{"sample": s.name, "duplex_bases": s.duplex_bases, "mismatches": s.mismatches, "error_rate": s.mismatches / s.duplex_bases}]
        ).to_csv(f"{prefix}.summary.tsv", sep="\t", index=False)
        rows.append({"sample": s.name, "excludelist_source": "true" if s.source else "false", "prefix": prefix})
    manifest = os.path.join(out_dir, "manifest.tsv")
    pd.DataFrame(rows).to_csv(manifest, sep="\t", index=False)
    return manifest
