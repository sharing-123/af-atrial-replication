<p align="center"><a href="https://sharing-123.github.io/af-atrial-replication/"><img src="assets/banner.webp" width="100%" alt="A Second Look at Atrial Fibrillation, a glass heart with a solid red left atrium inside an irregular rhythm"></a></p>

<h1 align="center">A Second Look at Atrial Fibrillation</h1>

<p align="center"><em>Four datasets, 146 articles, and the genes that did not replicate</em></p>

<p align="center">
  <a href="https://orcid.org/0000-0002-0489-3665">Lies Dina Liastuti</a> &nbsp;·&nbsp; <a href="https://orcid.org/0009-0000-3771-4486">Muhammad Allam Rafi</a> &nbsp;·&nbsp; <a href="https://orcid.org/0000-0002-8514-7196">Averina Geffanie Suwana</a>
</p>

<p align="center">
  <a href="https://sharing-123.github.io/af-atrial-replication/"><img src="https://img.shields.io/badge/Live-3D_page-e6c48e?style=for-the-badge&labelColor=0b101b" alt="Live 3D page"></a>
  <a href="https://colab.research.google.com/github/sharing-123/af-atrial-replication/blob/main/af-atrial-replication.ipynb"><img src="https://img.shields.io/badge/Open_in-Colab-e6c48e?style=for-the-badge&labelColor=0b101b&logo=googlecolab&logoColor=e6c48e" alt="Open the notebook in Colab"></a>
  <a href="PROTOKOL.md"><img src="https://img.shields.io/badge/Protocol-hashed-6fb1f5?style=for-the-badge&labelColor=0b101b" alt="Hashed protocol"></a>
  <a href="https://osf.io/fg269"><img src="https://img.shields.io/badge/OSF-retrospective-6fb1f5?style=for-the-badge&labelColor=0b101b&logo=osf&logoColor=6fb1f5" alt="Retrospective OSF registration"></a>
  <a href="https://doi.org/10.5281/zenodo.25683566"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25683566-e6c48e?style=for-the-badge&labelColor=0b101b" alt="Zenodo DOI"></a>
  <a href="https://pypi.org/project/af-atrial-replication/"><img src="https://img.shields.io/pypi/v/af-atrial-replication?style=for-the-badge&label=PyPI&labelColor=0b101b&color=e6c48e" alt="Version on PyPI"></a>
  <a href="#our-own-score-failed-as-well"><img src="https://img.shields.io/badge/External_test-not_met-ff5a6c?style=for-the-badge&labelColor=0b101b" alt="External test not met"></a>
  <a href="requirements.txt"><img src="https://img.shields.io/badge/Python-3.12-6fb1f5?style=for-the-badge&labelColor=0b101b&logo=python&logoColor=6fb1f5" alt="Python 3.12"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-6fb1f5?style=for-the-badge&labelColor=0b101b" alt="MIT licence"></a>
</p>

<p align="center"><a href="#what-we-found">Findings</a> &nbsp;·&nbsp; <a href="#the-notebook">Notebook</a> &nbsp;·&nbsp; <a href="#the-package">Package</a> &nbsp;·&nbsp; <a href="#how-the-study-runs">Design</a> &nbsp;·&nbsp; <a href="#reproduce-it">Reproduce it</a> &nbsp;·&nbsp; <a href="#what-remains-uncertain">Limits</a> &nbsp;·&nbsp; <a href="#citation-and-licence">Cite</a></p>

<picture>
  <source media="(prefers-color-scheme: light)" srcset="assets/stats-light.svg">
  <img src="assets/stats-dark.svg" width="100%" alt="4 patients in two datasets, 0 scan days shared in two datasets, 22.9% of 567 claims replicated, 134 core genes from 15,636, pooled g 0.94 with an interval that includes 0">
</picture>

Much of what is written about gene expression in atrial fibrillation (AF) comes from the same few public datasets of left atrial tissue. We went back to the raw files of the most popular ones and asked three plain questions. Are the patients different people, are the measurements comparable, and do the published genes hold up in data their authors never touched?

<p align="center"><a href="https://sharing-123.github.io/af-atrial-replication/"><img src="assets/journey.webp" width="100%" alt="A walk past six exhibits, from a glass heart to the patients of five external cohorts"></a></p>
<p align="center"><sub>Every bead, column and rod is drawn from <a href="docs/evidence.json">evidence.json</a>, which is built from the result files. <a href="https://sharing-123.github.io/af-atrial-replication/">Walk it yourself</a>.</sub></p>

## What we found

### Four patients were counted twice

<img src="assets/twins.webp" width="100%" alt="Columns of correlation between the patients of two datasets, four of them far taller than the rest">

GSE41177 and GSE79768 share four patients. Across 670 probe-level markers those pairs correlate at 0.90, 0.84, 0.82 and 0.71, and no other pair exceeds 0.42. Two of them carry the same laboratory number in the names of the raw files. The arrays themselves differ, so the tissue was hybridized again.

### Disease and batch arrived together

<img src="assets/calendar.webp" width="100%" alt="An abacus of scan days on which two datasets never mix patients with and without atrial fibrillation">

| Dataset | Left atrial arrays | Scan days | Days with both groups | Arrays on those days |
|---|---:|---:|---:|---:|
| GSE41177 | 19 | 9 | 0 | 0 |
| GSE79768 | 13 | 4 | 0 | 0 |
| GSE115574 | 29 | 12 | 9 | 26 |
| GSE14975 | 10 | 2 | 2 | 10 |

In the first two datasets a difference between AF and sinus rhythm is also a difference between scan days, and batch correction cannot separate them. Of the 146 articles we curated, 134 used at least one of these two.

### A shifted matrix changed the gene list

<img src="assets/genes.webp" width="100%" alt="A cloud of 15,636 genes with 134 core genes rising out of it">

In the matrix deposited for GSE41177, 99.4% of genes look higher in AF. After normalization the share is 50.7%. Correcting the data left 134 core genes, and only 48 of the 102 genes found without correction were among them.

### Most published claims did not travel

<img src="assets/claims.webp" width="100%" alt="One bead for each of 567 claims, with the 130 that replicated rising on stems">

Tested only where their authors had not looked, 22.9% of 567 claims replicated (95% CI 17.9% to 28.2%), against 10.5% of matched background genes. *CXCR2*, the gene named most often, was strong in the two confounded datasets and weak or absent in the balanced ones.

### Our own score failed as well

<img src="assets/trial.webp" width="100%" alt="Patients of five external cohorts arranged by score">

| Cohort | Tissue | AF / SR | Hedges g (95% CI) | AUC |
|---|---|---:|---:|---:|
| GSE128188 | Left appendage | 5 / 5 | 1.66 (0.23 to 3.10) | 0.92 |
| GSE138252 | Left atrial cardiomyocyte nuclei | 5 / 5 | 0.28 (−0.97 to 1.53) | 0.64 |
| GSE269882 | Right appendage | 10 / 9 | 0.05 (−0.86 to 0.95) | 0.46 |
| GSE2240 | Right appendage | 10 / 20 | 1.83 (0.94 to 2.72) | 0.91 |
| Pooled, primary test | | 30 / 39 | 0.94 (−0.04 to 1.91) | |
| GSE282504, added later | Left atrium | 20 / 10 | 0.31 (−0.46 to 1.07) | 0.54 |

The protocol asked for a lower confidence limit above zero, and the score did not deliver it. Please do not use the 134 genes as a marker of AF. The two balanced datasets alone support only four genes at an FDR below 0.05.

## The notebook

The [Colab notebook](https://colab.research.google.com/github/sharing-123/af-atrial-replication/blob/main/af-atrial-replication.ipynb) retraces each finding with its output already stored. It rebuilds the pooled effect from the score of every patient, and its last cell lets you look up any gene.

```text
CXCR2  pooled g 1.09, FDR 0.452, not a core gene, named in 11 curated articles
  GSE41177 2.15  GSE79768 2.19  GSE115574 -0.23  GSE14975 0.77
```

## The package

The result tables and the functions that read them can be installed with Python 3.11 or later.

```bash
pip install af-atrial-replication
```

```python
import af_atrial_replication as af

af.gene("CXCR2")              # effect in each dataset, FDR and number of articles
af.external_test()            # the primary test, recomputed from the score of every patient
af.scan_days()                # the table of scan days shown above
af.score(expression)          # core gene score, genes in rows and samples in columns
af.batch_overlap(af_status, scan_day)  # do any of your batches hold both groups
```

`batch_overlap` may be the most useful of these for new data. When it reports no mixed batches, a difference between patients and controls cannot be told apart from a difference between batches. The score is supplied so that others can examine it. It failed its external test and has no diagnostic use.

## How the study runs

```mermaid
%%{init: {"theme": "base", "themeVariables": {"primaryColor": "#121a2a", "primaryTextColor": "#f3eee6", "primaryBorderColor": "#e6c48e", "lineColor": "#9aa6b8", "fontFamily": "Georgia, serif"}}}%%
flowchart LR
  A["Four left atrial datasets"] --> B["Shared patients removed<br>arrays checked and normalized"]
  B --> C["Meta-analysis<br>134 core genes"]
  C --> D["Genes frozen by hash"]
  D --> E["Four external cohorts<br>opened once"]
  F["203 articles in Europe PMC"] --> G["146 articles<br>667 gene claims"]
  G --> H["567 claims tested<br>in unused datasets"]
  B --> H
  A --> I["Raw CEL files<br>identity and scan dates"]
```

The protocol was hashed before the main analysis but not registered publicly at that stage. It was [registered retrospectively at OSF](https://osf.io/fg269) once all analyses were complete, so it is not a preregistration. [AMANDEMEN.md](AMANDEMEN.md) lists every later change and says whether it was made before or after a result was seen.

## Reproduce it

Run everything from the root of the repository with Python 3.12.

```bash
pip install -r requirements.txt
python skrip/unduh.py                 # public inputs, about 90 MB
python skrip/00_mutu.py               # array quality and normalization
python skrip/01b_pasien_ganda_uji.py  # shared patients, deposited matrices
python skrip/03_internal.py           # meta-analysis and core genes
python skrip/04_ketahanan.py          # sensitivity analyses
python skrip/09_dampak.py             # effect of the data problems
python skrip/19_dampak_batch.py       # confounded against balanced datasets
python skrip/13_audit.py              # recomputes the key numbers independently
```

`python -m pytest` compares the package with the published results, and the same comparison runs on GitHub after every change.

A clean download and rerun of these steps on 25 December 2026 reproduced every result file byte for byte.

<details>
<summary>Raw CEL files, 331 MB more</summary>

```bash
python skrip/unduh.py --cel
python skrip/16a_probe.py
python skrip/16_cel_baca.py GSE41177
python skrip/16_cel_baca.py GSE79768
python skrip/17_cel_sidikjari.py
python skrip/18_tanggal_pindai.py
```
</details>

<details>
<summary>External cohorts, 3D page and notebook</summary>

`07_eksternal.py` and `14_eksternal_tambahan.py` refuse to run while their result files exist, because each was meant to be opened once. Their inputs are prepared by `07a`, `14a` and `14b`.

`skrip/20_situs.py` writes the numbers for the 3D page, `showcase/record.py` films it, `showcase/figures.py` draws the cards and `showcase/notebook.py` writes and runs the notebook.
</details>

| Folder | Contents |
|---|---|
| `skrip` | Analysis code, with comments in Indonesian |
| `hasil` | Every result file, including the withdrawn first run in `v1_batal` |
| `docs` | The 3D page |
| `showcase` | Tools for the clips, cards and notebook |

## What remains uncertain

The identity of the shared patients is inferred from expression, probe signal, age, sex and file names. No genotypes were available, and the depositors have not been asked to confirm it.

Gene claims were curated from titles and abstracts in a single pass and have not been checked by independent human readers.

Scan date is an incomplete record of batch, and age, drugs, valve disease and duration of AF could not be adjusted for.

## On a phone

<p align="center"><img src="assets/phone.webp" width="300" alt="The same walk on a phone"></p>

## Citation and licence

GitHub offers a ready reference under *Cite this repository*, taken from [CITATION.cff](CITATION.cff). The code and results are archived at [doi.org/10.5281/zenodo.25683566](https://doi.org/10.5281/zenodo.25683566), without the illustrations or the later Python package. Code is released under the [MIT licence](LICENSE) and the result tables under CC BY 4.0. The source data belong to their depositors, so please cite the original GEO series as well.

The heart comes from the [HuBMAP Human Reference Atlas](https://humanatlas.io/3d-reference-library), CC BY 4.0, recoloured. The rhythm drawn around it is schematic.
