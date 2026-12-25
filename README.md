# Replicability of published atrial fibrillation genes

Code and results for a reanalysis of four widely reused left atrial expression datasets: GSE41177, GSE79768, GSE115574 and GSE14975. Everything here comes from public data.

## Main results

| Question | Result | File |
|---|---|---|
| Do the datasets share patients? | Four patients are in both GSE41177 and GSE79768. Raw probe fingerprints correlate at 0.71 to 0.90; the next pair is at 0.42. Two patients carry the same laboratory number in the CEL file names. | `hasil/cel_pasien_ganda.json` |
| Is rhythm separable from batch? | Not in GSE41177 or GSE79768: no scan date includes both AF and sinus rhythm. In GSE115574, 26 of 29 arrays, and in GSE14975 all 10, were scanned on mixed days. | `hasil/tanggal_pindai.csv` |
| Are the deposited matrices comparable? | In GSE41177, 99.4% of genes look higher in AF before normalization and 50.7% after. | `hasil/mutu.json` |
| Do published gene claims replicate? | 22.9% of 567 testable claims (95% CI 17.9 to 28.2), against 10.5% of matched background genes. | `hasil/replikasi_literatur.json` |
| Does our own gene score hold up? | **No.** The prespecified external test missed its criterion: Hedges g 0.94 (95% CI -0.04 to 1.91). A cohort added later was also negative: g 0.31 (-0.46 to 1.07). | `hasil/eksternal.json`, `hasil/eksternal_tambahan.json` |

Do not use the 134-gene list as an AF marker. Two of its four source datasets have the batch problem above, and the two balanced datasets alone give only 4 genes at FDR < 0.05.

## Reproduce

Python 3.12. Run everything from the repository root.

```bash
pip install -r requirements.txt
python skrip/unduh.py          # public inputs, about 90 MB
python skrip/00_mutu.py        # array quality and normalization
python skrip/01b_pasien_ganda_uji.py
python skrip/03_internal.py    # meta-analysis; rewrites hasil/gen_skor.json with identical content
python skrip/04_ketahanan.py
python skrip/09_dampak.py
python skrip/19_dampak_batch.py
python skrip/13_audit.py       # recomputes key numbers independently
```

Raw CEL checks (331 MB more):

```bash
python skrip/unduh.py --cel
python skrip/16a_probe.py
python skrip/16_cel_baca.py GSE41177
python skrip/16_cel_baca.py GSE79768
python skrip/17_cel_sidikjari.py
python skrip/18_tanggal_pindai.py
```

The external tests (`07_eksternal.py`, `14_eksternal_tambahan.py`) refuse to run while their result files exist, because each was meant to be opened once. `07a`, `14a` and `14b` prepare their inputs.

## Layout

File names and code comments are in Indonesian: `skrip` is code, `hasil` is results.

- `PROTOKOL.md`: protocol, hashed before the main analysis. It was **not** publicly registered.
- `AMANDEMEN.md`: every later change, and whether it was made before or after results were seen.
- `hasil/kurasi_literatur.csv`, `hasil/pasangan_artikel_gen.csv`: curated articles and gene claims.
- `hasil/v1_batal/`: the first discovery run, withdrawn after the GSE41177 problem was found.

Later notes were appended to `AMANDEMEN.md`, so its current hash differs from the ones recorded at earlier freezes.

## Limits

- Gene claims were curated with an AI model (Claude, Anthropic) and have not had a second human check.
- Analysis code was also written with AI assistance.
- Patient identity is inferred from expression, probe signal, age, sex and file names, not from genotypes.
- Scan date is only a partial record of batch.

## License

Code: MIT. Result tables: CC BY 4.0. The source data belong to their depositors; please cite the original GEO series.
