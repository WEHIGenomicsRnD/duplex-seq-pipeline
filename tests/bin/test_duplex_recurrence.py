"""
Tests of bin/duplex_recurrence.py on simulated duplex-errors outputs (simulate_duplex_errors.py).

The 100-seed tests are marked slow; run everything with `pytest tests/bin`, or the quick ones with
`pytest tests/bin -m "not slow"`.
"""

import gzip
import itertools
import json
import os

import numpy as np
import pandas as pd
import pytest
from scipy.stats import poisson

import duplex_recurrence as dr
import simulate_duplex_errors as sim

PARAMS = {
    "pipeline_version": "test",
    "min_samples": 2,
    "alpha": 0.01,
    "max_vaf": 0.05,
    "confidence": 0.95,
    "top": 50,
    "chunk_positions": 100_000,
}
# a realistic error regime (about 1e-6 per alt, depth about 1,500) in which planted artefacts must be found
REALISTIC = {"rate_median": 1e-6, "rate_sigma": 0.5, "depth_median": 1500.0}


def statuses(result):
    sa = result["run"]["site_alleles"]
    return {(c, int(p), a): s for c, p, a, s in zip(sa["contig"], sa["pos"], sa["alt"], sa["status"])}


def excluded(result):
    return {k for k, s in statuses(result).items() if s == dr.STATUS_EXCLUDED}


def planted_sites(rng, n_positions, n, sample_counts, n_samples):
    """n distinct site-alleles, each in a random number of samples from sample_counts."""
    pos = rng.choice(n_positions, size=n, replace=False)
    return [
        sim.Planted(
            pos_idx=int(p),
            slot=int(rng.integers(3)),
            samples=sorted(rng.choice(n_samples, size=int(rng.choice(sample_counts)), replace=False).tolist()),
        )
        for p in pos
    ]


# ---- the building blocks ----


def test_poisson_binomial_matches_enumeration():
    rng = np.random.default_rng(1)
    p = rng.uniform(0, 0.6, size=(6, 8))
    p[0] = 0.0
    p[1, :4] = 1.0
    dist = dr.poisson_binomial(p)
    for row, probs in zip(dist, p):
        brute = np.zeros(9)
        for outcome in itertools.product([0, 1], repeat=8):
            brute[sum(outcome)] += np.prod([q if o else 1 - q for q, o in zip(probs, outcome)])
        np.testing.assert_allclose(row, brute, rtol=0, atol=1e-12)
    tails = dr.upper_tails(dist)
    np.testing.assert_allclose(tails[:, 0], 1.0, atol=1e-12)
    np.testing.assert_allclose(tails[:, 3], dist[:, 3:].sum(axis=1), atol=1e-15)


def test_expected_counts_match_monte_carlo():
    """The binomial expectation of site-alleles with k or more molecules against direct simulation."""
    rng = np.random.default_rng(2)
    contexts = dr.ContextTable()
    hist = pd.DataFrame(
        {
            "context": ["ACA", "TCG", "GTA", "AGT", "NCA", "CTN"],
            "depth": [800, 1200, 500, 2000, 900, 300],
            "positions": [40, 25, 60, 10, 5, 8],
        }
    )
    rates = rng.uniform(2e-4, 1.5e-3, size=dr.N_CLASSES)
    for by_context in (True, False):
        expected = dr.expected_by_k(hist, contexts, rates, by_context)
        codes = contexts.encode(hist["context"].to_numpy())
        table_ctx, table_ref, _ = contexts.arrays()
        cls = (table_ctx if by_context else table_ref)[codes]
        d = np.repeat(hist["depth"].to_numpy(), hist["positions"].to_numpy())
        r = np.repeat(rates[cls], hist["positions"].to_numpy(), axis=0)
        reps = 4000
        k = rng.binomial(d[None, :, None], r[None, :, :], size=(reps, len(d), 3))
        counts = np.stack([(k >= kk).sum(axis=(1, 2)) for kk in range(1, 5)], axis=1)
        mean = counts.mean(axis=0)
        se = counts.std(axis=0, ddof=1) / np.sqrt(reps)
        assert np.all(np.abs(mean - expected) <= 4 * se + 1e-9), (by_context, mean, expected, se)


def test_context_classes_fold_to_the_pyrimidine_strand():
    # G>A in ACG... is C>T in its reverse complement
    assert dr.context_class("CGT", "A") == dr.context_class("ACG", "T")
    assert dr.context_class("NCA", "T") is None
    t = dr.ContextTable()
    code = t.code("NCA")
    by_context, by_ref, folded = t.arrays()
    assert folded[code] == -1
    # a context with an N uses the reference-base class for all three alts
    assert list(by_context[code]) == list(by_ref[code])


# ---- the spec's simulation tests ----


@pytest.mark.slow
def test_independent_errors_match_their_expectation():
    """Errors drawn independently: observed over expected (by context) covers 1, and recurrence matches chance."""
    covered = np.zeros(len(dr.K_LABELS))
    trials = 0
    chance_ok = 0
    seeds = 100
    for seed in range(seeds):
        run = sim.simulate(seed)
        res = dr.analyse(run.samples, PARAMS)
        for name in res["samples"]:
            rows = res["per_sample"][name][0]
            covered += [r["ratio_context_lo"] <= 1 <= r["ratio_context_hi"] for r in rows]
            trials += 1
        ok = all(
            poisson.ppf(0.005, c["expected"]) <= c["observed"] <= poisson.ppf(0.995, c["expected"])
            for c in res["run"]["chance"]
        )
        chance_ok += ok
        assert not excluded(res), f"seed {seed}: independent errors were excludelisted"
    coverage = covered / trials
    # 95% intervals over 1,000 (sample, seed) pairs: allow about two standard errors below 0.95
    assert np.all(coverage >= 0.93), coverage
    assert chance_ok >= 95, chance_ok


@pytest.mark.slow
def test_planted_artefacts_are_excludelisted():
    """20 site-alleles with a high per-molecule rate in 5 or more of 10 samples: all excluded, nothing else."""
    found_all = 0
    nothing_else = 0
    seeds = 100
    for seed in range(seeds):
        rng = np.random.default_rng(10_000 + seed)
        planted = planted_sites(rng, 50_000, 20, [5, 6, 7], 10)
        run = sim.simulate(seed, artefacts=planted, **REALISTIC)
        res = dr.analyse(run.samples, PARAMS)
        ex = excluded(res)
        truth = set(run.artefacts)
        found_all += truth <= ex
        nothing_else += not (ex - truth)
    assert found_all >= 95, found_all
    assert nothing_else >= 95, nothing_else


def test_real_variant_in_every_sample_is_a_possible_real_variant():
    v = sim.Planted(pos_idx=123, slot=1, samples=list(range(10)), rate=0.1)
    run = sim.simulate(3, n_positions=20_000, variants=[v], **REALISTIC)
    res = dr.analyse(run.samples, PARAMS)
    st = statuses(res)
    assert st[run.variants[0]] == dr.STATUS_REAL
    assert not excluded(res)


def test_real_variant_in_some_samples_uses_the_carrier_fraction():
    """At 0.1 in 6 of 20 samples the pooled fraction is about 0.03 (below max_vaf), but the carriers' is 0.1."""
    v = sim.Planted(pos_idx=77, slot=0, samples=[1, 4, 7, 10, 13, 16], rate=0.1)
    run = sim.simulate(4, n_samples=20, n_positions=20_000, variants=[v], **REALISTIC)
    res = dr.analyse(run.samples, PARAMS)
    sa = res["run"]["site_alleles"]
    row = sa[(sa["contig"] == run.variants[0][0]) & (sa["pos"] == run.variants[0][1]) & (sa["alt"] == run.variants[0][2])]
    assert len(row) == 1
    assert row["pooled_alt_fraction"].iloc[0] <= PARAMS["max_vaf"] < row["max_alt_fraction"].iloc[0]
    assert row["status"].iloc[0] == dr.STATUS_REAL


def test_germline_variant_is_left_to_the_scanner():
    """At 0.3 the scanner flags the position germline in every sample: no events, so no site-allele."""
    v = sim.Planted(pos_idx=55, slot=2, samples=list(range(5)), rate=0.3)
    run = sim.simulate(5, n_samples=5, n_positions=10_000, variants=[v], **REALISTIC)
    res = dr.analyse(run.samples, PARAMS)
    assert run.variants[0] not in statuses(res)


def test_only_source_samples_define_the_excludelist():
    sources = [True, True, True] + [False] * 7
    in_non_sources = sim.Planted(pos_idx=100, slot=0, samples=[3, 4, 5, 6, 7, 8])
    in_sources = sim.Planted(pos_idx=200, slot=1, samples=[0, 1, 2, 5, 6])
    run = sim.simulate(6, n_positions=20_000, artefacts=[in_non_sources, in_sources], sources=sources, **REALISTIC)
    res = dr.analyse(run.samples, PARAMS)
    st = statuses(res)
    non_src, src = run.artefacts
    assert st[non_src] == dr.STATUS_NONE
    assert st[src] == dr.STATUS_EXCLUDED
    sa = res["run"]["site_alleles"]
    row = sa[(sa["contig"] == non_src[0]) & (sa["pos"] == non_src[1]) & (sa["alt"] == non_src[2])].iloc[0]
    # recurrent over all samples, but no source sample carries it
    assert row["m_sources"] == 0 and row["p_value_sources"] == 1.0 and row["p_value"] < 1e-10


def test_no_source_samples_give_an_empty_excludelist(capsys):
    a = sim.Planted(pos_idx=100, slot=0, samples=[0, 1, 2, 3, 4, 5])
    run = sim.simulate(7, n_positions=10_000, artefacts=[a], sources=[False] * 10, **REALISTIC)
    res = dr.analyse(run.samples, PARAMS)
    assert not excluded(res)
    assert "no sample is an excludelist source" in capsys.readouterr().err


def test_after_exclusion_rates_drop_the_excluded_positions():
    a = sim.Planted(pos_idx=100, slot=0, samples=[0, 1, 2, 3, 4, 5], rate=0.01)
    run = sim.simulate(8, n_positions=10_000, artefacts=[a], **REALISTIC)
    res = dr.analyse(run.samples, PARAMS)
    assert excluded(res) == set(run.artefacts)
    s0 = res["after"]["S1"]
    assert s0["excluded_positions_mismatches"] > 0
    assert s0["bases_after"] == s0["bases"] - s0["excluded_positions_bases"]
    assert s0["mismatches_after"] == s0["mismatches"] - s0["excluded_positions_mismatches"]
    assert s0["rate_after"] < s0["rate"]
    # the expectations with the lower rates are lower
    rows = res["per_sample"]["S1"][0]
    assert rows[0]["expected_context_after"] < rows[0]["expected_context"]
    # a sample that does not carry the artefact has no mismatches there
    assert res["after"]["S10"]["excluded_positions_mismatches"] == 0


def test_duplicate_molecules_are_counted_once(capsys):
    run = sim.simulate(9, n_samples=2, n_positions=5_000, rate_median=1e-4)
    s = run.samples[0]
    s.events = pd.concat([s.events, s.events.iloc[[0]]], ignore_index=True)
    res = dr.analyse(run.samples, PARAMS)
    assert "counted once" in capsys.readouterr().err
    assert res["per_sample"]["S1"][1]["alt_molecules"] == len(s.events) - 1


def test_one_sample_gives_the_per_sample_part_only(capsys):
    run = sim.simulate(10, n_samples=1, n_positions=5_000, rate_median=1e-4)
    res = dr.analyse(run.samples, PARAMS)
    assert res["run"] is None and "one sample" in res["run_skipped"]
    assert len(res["per_sample"]["S1"][0]) == 4
    assert "skipped" in capsys.readouterr().err


def test_without_depth_files_the_run_part_is_skipped():
    run = sim.simulate(11, n_samples=3, n_positions=5_000, rate_median=1e-4)
    for s in run.samples:
        s.depth = None
    res = dr.analyse(run.samples, PARAMS)
    assert res["run"] is None and "--depth-positions-max" in res["run_skipped"]
    assert all(np.isnan(r["expected_context_after"]) for r in res["per_sample"]["S1"][0])


# ---- files and the command line ----


def run_cli(manifest, out_dir, *extra):
    dr.main(["--manifest", manifest, "--out_dir", out_dir, "--pipeline_version", "9.9.9", *extra])


def read_out(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        lines = fh.read().splitlines()
    header = [line for line in lines if line.startswith("#")]
    return header, pd.read_csv(path, sep="\t", comment="#", keep_default_na=False)


def test_command_line_writes_every_output(tmp_path):
    a = sim.Planted(pos_idx=1_000, slot=1, samples=[0, 1, 2, 3, 4], rate=0.01)
    v = sim.Planted(pos_idx=2_000, slot=0, samples=[0, 1, 2, 3, 4, 5], rate=0.1)
    run = sim.simulate(12, n_samples=6, n_positions=10_000, artefacts=[a], variants=[v], contig_edge=True, **REALISTIC)
    manifest = sim.write_run(run, str(tmp_path / "in"))
    out = str(tmp_path / "out")
    run_cli(manifest, out)

    for name in [
        "recurrence_by_sample.tsv",
        "recurrence_summary.tsv",
        "site_alleles.tsv.gz",
        "recurrence_chance.tsv",
        "excludelist.bed",
        "possible_real_variants.tsv",
        "rates_after_exclusion.tsv",
        "duplex_recurrence.json",
    ]:
        assert os.path.exists(os.path.join(out, name)), name

    header, by_k = read_out(os.path.join(out, "recurrence_by_sample.tsv"))
    assert header[0].startswith("#duplex_recurrence pipeline_version=9.9.9 duplex_errors_version=0.2.0 ")
    assert "min_samples=2 alpha=0.01 max_vaf=0.05" in header[0]
    assert len(by_k) == 6 * 4 and list(by_k["k"].astype(str)[:4]) == dr.K_LABELS

    _, sa = read_out(os.path.join(out, "site_alleles.tsv.gz"))
    assert list(sa.columns) == dr.SITE_COLUMNS
    artefact, variant = run.artefacts[0], run.variants[0]
    status = {(c, p, x): s for c, p, x, s in zip(sa["contig"], sa["pos"], sa["alt"], sa["status"])}
    assert status[artefact] == dr.STATUS_EXCLUDED
    assert status[variant] == dr.STATUS_REAL

    bed = [line.split("\t") for line in open(os.path.join(out, "excludelist.bed")).read().splitlines() if not line.startswith("#")]
    ref = run.refs[1_000]
    assert bed == [[artefact[0], str(artefact[1] - 1), str(artefact[1]), f"{ref}>{artefact[2]}"]]

    _, real = read_out(os.path.join(out, "possible_real_variants.tsv"))
    assert len(real) == 1 and real["pos"].iloc[0] == variant[1]

    _, chance = read_out(os.path.join(out, "recurrence_chance.tsv"))
    assert list(chance["m"]) == list(range(1, 7))
    assert chance["observed_ge"].iloc[0] == len(sa)

    _, after = read_out(os.path.join(out, "rates_after_exclusion.tsv"))
    # the carriers lose the artefact's mismatches; the other sample only loses bases there
    assert len(after) == 6 and (after["rate_after"][:5] < after["rate"][:5]).all()

    doc = json.load(open(os.path.join(out, "duplex_recurrence.json")))
    assert doc["tool"] == "duplex_recurrence" and doc["run_skipped"] is None
    assert set(doc["samples"]) == {f"S{i}" for i in range(1, 7)}
    assert len(doc["samples"]["S1"]["by_k"]) == 4
    assert doc["run"]["excluded_positions"] == 1 and doc["run"]["possible_real_variants"] == 1
    assert doc["run"]["tested"] == 3 * len(pd.concat([s.depth for s in run.samples])[["contig", "pos"]].drop_duplicates())
    top = doc["run"]["top_site_alleles"]
    assert len(top) <= 50 and top[0]["p_value"] <= top[-1]["p_value"]
    assert {"site_allele", "m", "pooled_alt_fraction", "median_family", "status"} <= set(top[0])


def test_command_line_without_depth_files(tmp_path):
    run = sim.simulate(13, n_samples=3, n_positions=5_000, rate_median=1e-4)
    manifest = sim.write_run(run, str(tmp_path / "in"), depth_files=False)
    out = str(tmp_path / "out")
    run_cli(manifest, out)
    assert sorted(os.listdir(out)) == ["duplex_recurrence.json", "recurrence_by_sample.tsv", "recurrence_summary.tsv"]
    doc = json.load(open(os.path.join(out, "duplex_recurrence.json")))
    assert doc["run"] is None and doc["run_skipped"]
    assert doc["samples"]["S1"]["error_rate_after_exclusion"] is None


def test_mismatched_scanner_versions_are_an_error(tmp_path):
    run = sim.simulate(14, n_samples=2, n_positions=5_000, rate_median=1e-4)
    run.samples[1].header = ["#duplex-errors 0.3.0"] + sim.HEADER[1:]
    manifest = sim.write_run(run, str(tmp_path / "in"))
    with pytest.raises(SystemExit, match="different duplex-errors version"):
        run_cli(manifest, str(tmp_path / "out"))


def test_depth_histogram_not_matching_the_summary_is_an_error(tmp_path):
    run = sim.simulate(15, n_samples=2, n_positions=5_000, rate_median=1e-4)
    manifest = sim.write_run(run, str(tmp_path / "in"))
    summary = str(tmp_path / "in" / "S2.duplex_errors.summary.tsv")
    df = pd.read_csv(summary, sep="\t")
    df["duplex_bases"] += 1
    df.to_csv(summary, sep="\t", index=False)
    with pytest.raises(SystemExit, match="depth histogram has .* bases but the summary"):
        run_cli(manifest, str(tmp_path / "out"))


def test_missing_depth_histogram_needs_a_newer_scanner(tmp_path):
    run = sim.simulate(16, n_samples=2, n_positions=5_000, rate_median=1e-4)
    manifest = sim.write_run(run, str(tmp_path / "in"))
    os.remove(tmp_path / "in" / "S1.duplex_errors.depth_hist.tsv.gz")
    with pytest.raises(SystemExit, match="duplex-errors 0.2.0 or later"):
        run_cli(manifest, str(tmp_path / "out"))


def test_manifest_sources(tmp_path):
    path = tmp_path / "m.tsv"
    path.write_text("sample\texcludelist_source\tprefix\nA\ttrue\ta\nB\tFalse\tb\nC\t\tc\n")
    assert dr.read_manifest(str(path)) == [("A", True, "a"), ("B", False, "b"), ("C", True, "c")]
    path.write_text("sample\texcludelist_source\tprefix\nA\tyes\ta\n")
    with pytest.raises(SystemExit, match="must be true or false"):
        dr.read_manifest(str(path))
