"""The package has to agree with the result files, with an independent implementation and with the README."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats
from statsmodels.stats.meta_analysis import combine_effects

import af_atrial_replication as af

ROOT = Path(__file__).resolve().parent.parent
PAGE = (ROOT / "README.md").read_text(encoding="utf8")


def published(name):
    return json.loads((ROOT / "hasil" / f"{name}.json").read_text(encoding="utf8"))


def test_core_genes_match_the_frozen_list_and_the_meta_analysis():
    core, genes = af.core_genes(), af.load("genes")
    assert (len(core), (core > 0).sum(), (core < 0).sum()) == (134, 51, 83)
    assert set(core.index) == set(genes.index[genes.inti])
    assert (np.sign(genes.g[core.index]) == core).all()
    digest = hashlib.sha256((ROOT / "hasil/gen_skor.json").read_bytes()).hexdigest()
    assert digest in (ROOT / "hasil/hash_gen_beku.txt").read_text()


def test_external_cohorts():
    table, results = af.external_test(), published("eksternal")
    for cohort in af.EXTERNAL:
        row, expected = table.loc[cohort.split()[0]], results[cohort]
        assert (row.af, row.sr) == (expected["AF"], expected["SR"])
        assert [row.g, row.low, row.high, row.auc] == pytest.approx([expected[k] for k in ("g", "lo", "hi", "auc")], abs=1e-9)
    primary = results["UTAMA gabungan 4"]
    assert table.loc["pooled", ["g", "low", "high"]].tolist() == pytest.approx([primary[k] for k in ("g", "lo", "hi")], abs=1e-9)


def test_cohort_added_later():
    d, expected = af.load("later_scores"), published("eksternal_tambahan")["GSE282504 (kiri)"]
    assert af.hedges(d.skor[d.AF], d.skor[~d.AF])[0] == pytest.approx(expected["g"], abs=1e-9)
    assert af.auc(d.skor[d.AF], d.skor[~d.AF]) == pytest.approx(expected["auc"], abs=1e-9)


def test_pool_agrees_with_statsmodels():
    rng = np.random.default_rng(3)
    for _ in range(50):
        g, v = rng.normal(0, 2, 5), rng.uniform(0.05, 0.4, 5)
        reference = combine_effects(g, v, method_re="dl")
        if reference.tau2 > 0:
            ours = af.pool(g, v)
            assert ours["g"] == pytest.approx(reference.summary_frame().loc["random effect", "eff"])
            assert ours["tau2"] == pytest.approx(reference.tau2)


def test_auc_agrees_with_mann_whitney():
    rng = np.random.default_rng(5)
    a, b = rng.integers(0, 9, 30), rng.integers(0, 9, 40)
    assert af.auc(a, b) == pytest.approx(stats.mannwhitneyu(a, b).statistic / 1200)


def test_score():
    rng, core = np.random.default_rng(7), af.core_genes()
    disease = np.arange(20) < 10
    x = pd.DataFrame(rng.normal(8, 1, (134, 20)), index=core.index)
    shifted = x + 2 * np.outer(core, disease)
    result = af.score(shifted)
    z = (shifted.values - shifted.values.mean(1, keepdims=True)) / shifted.values.std(1, ddof=1, keepdims=True)
    assert result.values == pytest.approx((z * core.values[:, None]).mean(0))
    assert af.auc(result[disease], result[~disease]) == 1
    extra = pd.DataFrame(1.0, index=["NOT_A_CORE_GENE"], columns=shifted.columns)
    pd.testing.assert_series_equal(af.score(pd.concat([shifted, extra])), result)


def test_invalid_input_is_refused():
    x = pd.DataFrame(1.0, index=["A", "A"], columns=[0, 1])
    with pytest.raises(ValueError):
        af.score(x)
    with pytest.raises(ValueError):
        af.score(x.iloc[:1])
    with pytest.raises(ValueError):
        af.hedges([1], [1, 2])
    with pytest.raises(ValueError):
        af.batch_overlap([True, False], ["a", None])
    with pytest.raises(KeyError):
        af.gene("NOT_A_GENE")
    with pytest.raises(KeyError):
        af.load("nothing")


def test_scan_days_match_the_readme():
    for name, row in af.scan_days().iterrows():
        assert f"| {name} | {row.samples} | {row.batches} | {row.mixed_batches} | {row.samples_in_mixed} |" in PAGE


def test_replication_matches_the_study_and_the_readme():
    r, expected = af.replication(), published("replikasi_literatur")
    assert (r["claims"], r["tested"]) == (expected["pasangan"], expected["pasangan_uji"])
    assert r["share"] == pytest.approx(expected["replikasi"])
    assert f"{r['share']:.1%} of {r['tested']} claims replicated" in PAGE


def test_readme_quotes_the_gene_lookup():
    row = af.gene("CXCR2")
    assert f"CXCR2  pooled g {row.g:.2f}, FDR {row.fdr:.3f}, not a core gene, named in {row.articles} curated articles" in PAGE
    assert not row.core
