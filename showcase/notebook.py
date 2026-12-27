"""Writes af-atrial-replication.ipynb and runs it, so that every output is stored.

pip install nbformat nbclient ipykernel
"""
import sys
from pathlib import Path
import nbformat as nf
from nbclient import NotebookClient

ROOT = Path(__file__).resolve().parent.parent
REPO = "https://github.com/sharing-123/af-atrial-replication"
RAW, SITE = REPO.replace("github.com", "raw.githubusercontent.com") + "/main/", "https://sharing-123.github.io/af-atrial-replication/"
cells = []
md = lambda s: cells.append(nf.v4.new_markdown_cell(s.strip()))
code = lambda s: cells.append(nf.v4.new_code_cell(s.strip()))
clip = lambda n, alt: f'<p align="center"><a href="{SITE}"><img src="{RAW}assets/{n}.webp" width="100%" alt="{alt}"></a></p>'

md(f"""{clip('banner', 'A second look at atrial fibrillation')}

<p align="center"><a href="{SITE}">Open the live 3D page</a> &nbsp;·&nbsp; <a href="{REPO}">GitHub</a> &nbsp;·&nbsp; <a href="{REPO}/blob/main/PROTOKOL.md">Protocol</a></p>""")
md("## The live 3D page\n\nScroll inside the frame to walk through the six exhibits. Run the cell below if the frame is empty.")
code(f'from IPython.display import IFrame\n\nIFrame("{SITE}", width="100%", height=700)')
md("""# A second look at atrial fibrillation

Four small datasets of left atrial tissue supply much of what is written about gene expression in atrial fibrillation (AF). This notebook retraces the main steps of our reanalysis. It downloads only the result tables, needs no account and finishes in about a minute. Choose Runtime and then Run all.

You will see

1. how four patients came to be counted in two datasets
2. why disease and batch cannot be separated in those same datasets
3. what normalization does to a list of genes
4. how often published gene claims hold up in unused data
5. how our own gene score fared outside the data that produced it
6. what the literature says about any gene you care to type""")
md("## Load the result tables\n\nOnly result files are fetched here. The raw data stay with the Gene Expression Omnibus, and `skrip/unduh.py` retrieves them if you want to start from the beginning.")
code(f'''import json
import urllib.request

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

BASE = "{RAW}hasil/"

def table(name, **options):
    return pd.read_csv(BASE + name, **options)

def record(name):
    return json.load(urllib.request.urlopen(BASE + name))

INK, PEARL, MUTED = "#0b101b", "#f3eee6", "#9aa6b8"
GOLD, RED, BLUE = "#e6c48e", "#ff5a6c", "#6fb1f5"
plt.rcParams.update({{
    "figure.facecolor": INK, "axes.facecolor": INK, "savefig.facecolor": INK, "text.color": PEARL,
    "axes.labelcolor": PEARL, "axes.edgecolor": "#3a4558", "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False, "font.size": 11, "axes.titlesize": 14,
    "axes.titlelocation": "left", "axes.titlepad": 14, "figure.dpi": 110,
}})

genes = table("meta_gen.csv", index_col=0)
print(f"{{len(genes):,}} genes in the meta-analysis, {{int(genes.inti.sum())}} of them core genes")''')
md(f"""## 1. Four patients counted twice

{clip('twins', 'Columns of correlation between patients of two datasets, four of them far taller than the rest')}

GSE41177 and GSE79768 come from the same research group. We compared every patient of the first with every patient of the second across probe-level markers from the raw array files, chosen without looking at any pair between the two datasets.""")
code('''pairs = table("matriks_cel.csv", index_col=0)
ranked = pairs.stack().sort_values(ascending=False)
ranked.head(7).rename_axis(["GSE41177", "GSE79768"]).round(3).to_frame("correlation")''')
code('''fig, ax = plt.subplots(figsize=(9, 3.8))
ax.hist(ranked.iloc[4:], bins=45, color=BLUE, alpha=0.75)
for i, value in enumerate(ranked.iloc[:4]):
    top = 9 if i % 2 else 11
    ax.plot([value, value], [0, top], color=RED, lw=2)
    ax.text(value, top + 0.4, f"{value:.2f}", color=RED, ha="center")
ax.set(title="Four pairs stand apart from the other 243", xlabel="Correlation of probe-level fingerprints", ylabel="Pairs of patients")
plt.show()''')
md("Do the file names agree? The laboratory wrote its own patient numbers into the names of the raw files. Compare the original names of two of the four pairs.")
code('''names = pd.concat([table("cel_tajuk_GSE41177.csv"), table("cel_tajuk_GSE79768.csv")])
same = names[names.dat.str.contains(r"YYH_(?:76|19)-?[LPR]_")]
same[["seri", "gsm", "pindai", "dat"]].rename(columns={"seri": "dataset", "gsm": "sample", "pindai": "scanned", "dat": "original name"}).reset_index(drop=True)''')
md(f"""The numbers 76 and 19 occur in both series. The scans are more than a year apart, so the tissue was processed again. The names of the other two pairs carry no number in GSE41177, and for them the evidence is the fingerprint together with age and sex.

## 2. Disease and batch in the same place

{clip('calendar', 'An abacus of scan days in which two datasets never mix the two groups')}

Every array file records when it was scanned. If patients with AF and patients in sinus rhythm are never scanned on the same day, a difference between the groups is also a difference between days.""")
code('''scans = table("tanggal_pindai.csv")
scans["rhythm"] = np.where(scans.AF, "AF", "sinus rhythm")

def describe(d):
    mixed = d.groupby("tgl").rhythm.transform("nunique") == 2
    return pd.Series({"arrays": len(d), "scan days": d.tgl.nunique(), "days with both groups": d[mixed].tgl.nunique(), "arrays on those days": int(mixed.sum())})

pd.DataFrame({name: describe(d) for name, d in scans.groupby("seri", sort=False)}).T''')
code('''days = scans[scans.seri == "GSE41177"].groupby(["tgl", "rhythm"]).size().unstack(fill_value=0)
days.rename_axis(index="scan day", columns=None)''')
md(f"""All sinus rhythm arrays of GSE41177 were scanned in August 2012 and all AF arrays before June 2011. Batch correction needs both groups within a batch, so it has nothing to work with here.

## 3. What normalization does

{clip('genes', 'A cloud of genes with the core genes rising out of it')}

The matrix deposited for GSE41177 is shifted between the groups. The table gives the share of genes that look higher in AF, before and after quantile normalization.""")
code('''quality = record("mutu.json")
pd.DataFrame({name: {"as deposited": q["pct_naik_mentah"], "normalized": q["pct_naik_norm"]} for name, q in quality.items()}).T.style.format("{:.1%}")''')
code('''fig, ax = plt.subplots(figsize=(9, 4.8))
height = -np.log10(genes.p)
ax.scatter(genes.g, height, s=4, color="#44516a", lw=0)
for sign, colour in ((1, RED), (-1, BLUE)):
    chosen = genes.inti & (np.sign(genes.g) == sign)
    ax.scatter(genes.g[chosen], height[chosen], s=20, color=colour, lw=0)
for name in ("TRDN", "RCAN1", "JPH1", "TYROBP", "KCNK3", "CXCR4"):
    ax.annotate(name, (genes.g[name], height[name]), xytext=(-48, 4) if name == "CXCR4" else (6, 4), textcoords="offset points", color=GOLD, style="italic")
ax.set(title="The corrected meta-analysis", xlabel="Pooled effect (Hedges g, AF against sinus rhythm)", ylabel="$-\\\\log_{10}$ permutation P")
plt.show()''')
md(f"""*KCNK3* looked consistent in the uncorrected data and sits near the floor here.

## 4. Do published claims travel

{clip('claims', 'One bead for each published claim, with the replicated ones rising on stems')}

Each published claim was tested only in datasets that its article had not used. We recompute the rate from the table of claims.""")
code('''claims = table("pasangan_artikel_gen.csv")
tested = claims[claims.bisa_uji.astype(str) == "True"]
hits = tested.replikasi.astype(str).isin(["True", "1", "1.0"])
summary = record("replikasi_literatur.json")
low, high = summary["replikasi_ik"]
print(f"claims tested        {len(tested)}")
print(f"replicated           {hits.sum()}  ({hits.mean():.1%}, 95% CI {low:.1%} to {high:.1%})")
print(f"matched background   {summary['latar_padan_z']:.1%}")
print(f"all genes            {summary['latar_semua_gen']:.1%}")''')
code('''top = pd.DataFrame(summary["paling_sering"][:12])[["gen", "n", "g", "fdr", "inti"]]
top.columns = ["gene", "articles", "pooled g", "FDR", "core gene"]
top.round(3)''')
md(f"""The gene named most often is not among the core genes.

## 5. Our own score, tested outside

{clip('trial', 'Patients of five external cohorts arranged by score')}

We froze the list of core genes, turned it into one score and opened four external cohorts once. Success required the lower confidence limit of the pooled effect to lie above zero. The cell below rebuilds that estimate from the score of each patient.""")
code('''scores = table("eksternal_skor.csv")
cohorts = ["GSE128188 (kiri)", "GSE138252 (inti kardiomiosit, kiri)", "GSE269882 (kanan)", "GSE2240 (kanan)"]

def hedges(d):
    a, b = d[d.AF].skor, d[~d.AF].skor
    n, m = len(a), len(b)
    spread = np.sqrt(((n - 1) * a.var() + (m - 1) * b.var()) / (n + m - 2))
    g = (a.mean() - b.mean()) / spread * (1 - 3 / (4 * (n + m - 2) - 1))
    return g, (n + m) / (n * m) + g**2 / (2 * (n + m))

def pool(effects):
    g, v = np.array(effects).T
    w = 1 / v
    q = (w * (g - (w * g).sum() / w.sum()) ** 2).sum()
    tau2 = max(0, (q - len(g) + 1) / (w.sum() - (w**2).sum() / w.sum()))
    w = 1 / (v + tau2)
    return (w * g).sum() / w.sum(), w.sum() ** -0.5

effects = [hedges(scores[scores.kohort == c]) for c in cohorts]
late = hedges(table("eksternal_tambahan_skor.csv"))
centre, error = pool(effects)
for c, (g, v) in zip(cohorts, effects):
    print(f"{c.split()[0]:10} g {g:5.2f}   95% CI {g - 1.96 * v**0.5:5.2f} to {g + 1.96 * v**0.5:.2f}")
print(f"{'pooled':10} g {centre:5.2f}   95% CI {centre - 1.96 * error:5.2f} to {centre + 1.96 * error:.2f}")
print("criterion met" if centre - 1.96 * error > 0 else "criterion not met")''')
code('''rows = [(c.split()[0], g, 1.96 * v**0.5, PEARL) for c, (g, v) in zip(cohorts, effects)]
rows += [("Pooled, primary", centre, 1.96 * error, GOLD), ("GSE282504, added later", late[0], 1.96 * late[1] ** 0.5, BLUE)]
fig, ax = plt.subplots(figsize=(9, 3.8))
for y, (name, g, half, colour) in enumerate(rows[::-1]):
    ax.errorbar(g, y, xerr=half, fmt="D" if "Pooled" in name else "s", color=colour, ms=9 if "Pooled" in name else 6, capsize=3)
ax.axvline(0, color=RED, lw=1)
ax.set_yticks(range(len(rows)), [r[0] for r in rows[::-1]])
ax.set(title="The primary interval includes zero", xlabel="Hedges g with 95% confidence interval")
plt.show()''')
md("""The score failed, and the cohort added afterwards failed as well. We report the gene list so that others can examine it. It should not be used as a marker of AF.

## 6. Look up a gene

Type any symbol. The first line gives its effect in the corrected meta-analysis and the second shows each dataset separately. Remember that GSE41177 and GSE79768 carry the batch problem described above.""")
code('''def look_up(symbol):
    if symbol not in genes.index:
        return print(symbol, "was not measured or was expressed too weakly")
    row = genes.loc[symbol]
    named = claims[claims.gen == symbol]
    print(f"{symbol}  pooled g {row.g:.2f}, FDR {row.fdr:.3f}, {'core gene' if row.inti else 'not a core gene'}, named in {len(named)} curated articles")
    print("  " + "  ".join(f"{c[2:]} {row[c]:.2f}" for c in genes.columns if c.startswith("g_GSE")))

for symbol in ("CXCR2", "CXCR4", "KCNK3", "TRDN"):
    look_up(symbol)''')
md(f"""## What this notebook cannot tell you

The identity of the shared patients rests on expression, probe signal, age, sex and file names, not on genotypes. Gene claims were curated in a single pass and have not been checked by independent human readers. Two of the four source datasets behind the core genes carry the batch problem, and the two balanced ones alone yield only four genes at an FDR below 0.05.

To repeat the whole analysis from the raw data, follow the steps in the [repository]({REPO}#reproduce-it).

Heart model from the [HuBMAP Human Reference Atlas](https://humanatlas.io/3d-reference-library), CC BY 4.0, recoloured. The rhythm drawn around it is schematic.""")

book = nf.v4.new_notebook(cells=cells, metadata={"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"}, "language_info": {"name": "python"}, "colab": {"provenance": [], "toc_visible": True}})
sys.stdout.reconfigure(encoding="utf-8")
# the stored run reads the local copy of the same files, then the public address is put back
LOCAL, PUBLIC = (ROOT / "hasil").as_uri() + "/", RAW + "hasil/"
setup = next(c for c in book.cells if PUBLIC in c.source and c.cell_type == "code")
setup.source = setup.source.replace(PUBLIC, LOCAL)
NotebookClient(book, timeout=120, kernel_name="python3").execute()
setup.source = setup.source.replace(LOCAL, PUBLIC)
for c in book.cells:
    c.metadata.pop("execution", None)
    for o in c.get("outputs", []):
        if o.output_type == "stream":
            print(o.text)
nf.write(book, ROOT / "af-atrial-replication.ipynb")
