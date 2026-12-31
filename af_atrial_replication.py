"""Look up atrial fibrillation genes, score your own patients and check whether disease and batch are separable.

The tables of the study travel with the package. Every published number that rests on them can be recomputed
with the functions below, and each function also accepts data of your own.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

__version__ = "1.1.0"

DATASETS = ("GSE41177", "GSE79768", "GSE115574", "GSE14975")
EXTERNAL = ("GSE128188 (kiri)", "GSE138252 (inti kardiomiosit, kiri)", "GSE269882 (kanan)", "GSE2240 (kanan)")
TABLES = {
    "genes": "meta_gen.csv",
    "claims": "pasangan_artikel_gen.csv",
    "scans": "tanggal_pindai.csv",
    "external_scores": "eksternal_skor.csv",
    "later_scores": "eksternal_tambahan_skor.csv",
}
RESULTS = Path(__file__).resolve().parent / "hasil"


def load(name):
    """One of genes, claims, scans, external_scores or later_scores, as a data frame."""
    if name not in TABLES:
        raise KeyError(f"unknown table {name!r}, choose from {', '.join(TABLES)}")
    return pd.read_csv(RESULTS / TABLES[name], index_col=0 if name == "genes" else None)


def core_genes():
    """The 134 frozen core genes, +1 when higher and -1 when lower in atrial fibrillation."""
    frozen = json.loads((RESULTS / "gen_skor.json").read_text(encoding="utf8"))
    return pd.Series({**dict.fromkeys(frozen["naik"], 1), **dict.fromkeys(frozen["turun"], -1)}, name="direction")


def gene(symbol):
    """Pooled and separate effects of one gene, and the number of curated articles that name it."""
    genes = load("genes")
    if symbol not in genes.index:
        raise KeyError(f"{symbol} was not measured or was expressed too weakly")
    row = genes.loc[symbol]
    return pd.Series(
        {
            "g": row.g,
            "fdr": row.fdr,
            "core": bool(row.inti),
            "articles": int((load("claims").gen == symbol).sum()),
            **{name: row[f"g_{name}"] for name in DATASETS},
        },
        name=symbol,
    )


def score(expression):
    """Core gene score of every sample, from log expression with genes in rows and samples in columns.

    Each gene is standardized across the samples given, so scores compare samples within one dataset only.
    """
    if expression.index.has_duplicates:
        raise ValueError("gene symbols must be unique")
    direction = core_genes()
    direction = direction[direction.index.isin(expression.index)]
    if direction.empty:
        raise ValueError("none of the core genes is present, use gene symbols as the index")
    x = expression.loc[direction.index].astype(float)
    z = x.sub(x.mean(axis=1), axis=0).div(x.std(axis=1).replace(0, np.nan), axis=0)
    return z.mul(direction, axis=0).sum().div(z.notna().sum()).rename("score")


def hedges(cases, controls):
    """Hedges g of cases against controls, and its variance."""
    a, b = np.asarray(cases, float), np.asarray(controls, float)
    n, m = len(a), len(b)
    if min(n, m) < 2:
        raise ValueError("each group needs at least two values")
    spread = np.sqrt(((n - 1) * a.var(ddof=1) + (m - 1) * b.var(ddof=1)) / (n + m - 2))
    g = (a.mean() - b.mean()) / spread * (1 - 3 / (4 * (n + m - 2) - 1))
    return g, (n + m) / (n * m) + g**2 / (2 * (n + m))


def auc(cases, controls):
    """Chance that a case scores above a control, with ties counted as one half."""
    a, b = np.asarray(cases, float)[:, None], np.asarray(controls, float)
    return float(np.mean((a > b) + 0.5 * (a == b)))


def pool(effects, variances):
    """DerSimonian and Laird random effects estimate with its 95% confidence interval."""
    g, v = np.asarray(effects, float), np.asarray(variances, float)
    w = 1 / v
    q = np.sum(w * (g - np.sum(w * g) / w.sum()) ** 2)
    excess = q - (len(g) - 1)
    tau2 = max(0.0, excess / (w.sum() - np.sum(w**2) / w.sum())) if len(g) > 1 else 0.0
    w = 1 / (v + tau2)
    centre, half = np.sum(w * g) / w.sum(), 1.96 / np.sqrt(w.sum())
    return {"g": centre, "low": centre - half, "high": centre + half, "tau2": tau2, "i2": max(0.0, excess / q) if q > 0 else 0.0}


def external_test():
    """The primary test, recomputed from the score of every patient in the four external cohorts."""
    scores, rows = load("external_scores"), {}
    for cohort in EXTERNAL:
        d = scores[scores.kohort == cohort]
        cases, controls = d.skor[d.AF], d.skor[~d.AF]
        g, v = hedges(cases, controls)
        half = 1.96 * np.sqrt(v)
        rows[cohort.split()[0]] = {"af": len(cases), "sr": len(controls), "g": g, "low": g - half, "high": g + half, "auc": auc(cases, controls), "variance": v}
    table = pd.DataFrame(rows).T
    total = pool(table.g, table.variance)
    table.loc["pooled"] = {"af": table.af.sum(), "sr": table.sr.sum(), "g": total["g"], "low": total["low"], "high": total["high"]}
    return table.drop(columns="variance").astype({"af": int, "sr": int})


def batch_overlap(disease, batch):
    """How many batches hold both groups. With none, disease and batch cannot be separated."""
    d = pd.DataFrame({"disease": np.asarray(disease), "batch": np.asarray(batch)})
    if d.isna().any(axis=None):
        raise ValueError("disease and batch must not contain missing values")
    mixed = d.groupby("batch").disease.transform("nunique") > 1
    return {"samples": len(d), "batches": d.batch.nunique(), "mixed_batches": d.batch[mixed].nunique(), "samples_in_mixed": int(mixed.sum())}


def scan_days():
    """Overlap of atrial fibrillation and sinus rhythm across the scan days of the four datasets."""
    scans = load("scans")
    return pd.DataFrame({name: batch_overlap(d.AF, d.tgl) for name, d in scans.groupby("seri", sort=False)}).T


def replication():
    """Published gene claims tested in the datasets their authors had not used."""
    claims = load("claims")
    tested = claims[claims.bisa_uji]
    replicated = int((tested.replikasi.astype(str) == "True").sum())
    return {"claims": len(claims), "tested": len(tested), "replicated": replicated, "share": replicated / len(tested)}
