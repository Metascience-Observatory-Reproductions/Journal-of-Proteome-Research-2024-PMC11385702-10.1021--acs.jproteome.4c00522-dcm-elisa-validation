# Reproducing data in "Plasma Olink Proteomics Reveals Novel Biomarkers for Prediction and Diagnosis in Dilated Cardiomyopathy with Heart Failure" with a random number generator

## Summary

- Supporting Table S5, which the paper describes as "The raw data for ELISA validation", has 325
  values: five proteins (SPP1, IGFBP7, F11R, CHI3L1, Plaur) in 35 controls (CON) and 30 DCM-HF
  patients (DCM). **320 of the 325 are reproduced exactly by NumPy's legacy random generator.**
- SPP1 is `np.random.seed(42)` followed by `normal(50, 15, 35)` and `normal(100, 20, 30)`. The
  other four proteins are `np.random.seed(0)` followed by eight `uniform` calls in column order.
  305 cells are in drawing order. 15 cells hold a value drawn for a cell of the other group of
  the same protein.
- The paper presents these values as ELISA measurements of plasma from a validation cohort of 35
  controls and 30 patients. It does not say that any values were simulated.
- In each uniform recipe the control range ends where the patient range begins (for example CHI3L1
  6.14–750 and 750–1500), so the draws separate the groups completely. The 20 cells that are not
  in drawing order are all in IGFBP7, CHI3L1 and Plaur. Every published value on the other
  group's side of a boundary is one of them (18 of the 20 are). F11R is completely separated as
  published.

## Paper

Xu S., Zhang G., Tan X., Zeng Y., Jiang H., Jiang Y., Wang X., Song Y., Fan H., Zhou Y. "Plasma
Olink Proteomics Reveals Novel Biomarkers for Prediction and Diagnosis in Dilated Cardiomyopathy
with Heart Failure." *Journal of Proteome Research* 2024; 23(9): 4139–4150.
[doi:10.1021/acs.jproteome.4c00522](https://doi.org/10.1021/acs.jproteome.4c00522) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC11385702).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

`pr4c00522_si_005.xlsx` (Table S5), Sheet1. It has protein names in row 1, `CON` / `DCM` in row 2
and values in rows 3–37, transcribed in `table_s5_elisa.csv`.

What the paper says about it:

- Supporting Information list: "Table S5. The raw data for ELISA validation."
- Methods 2.7, ELISA Validation in Plasma: "Plasma samples from dilated cardiomyopathy combined
  with heart failure (DCM-HF) (n = 30) patients and healthy normal controls (n = 35) were further
  validated using enzyme-linked immunosorbent assay (ELISA)." and "Plasma levels of DEPs were
  quantified using solid-phase sandwich ELISA kits (Thermo Fisher Scientific, Ltd., USA)
  according to the manufacturer's instructions."
- Results 3.6: "The raw data for ELISA have been provided in Table S5. According to the ELISA
  results (Figure 4 A-E), the plasma levels of SPP1, IGFBP7, F11R, CHI3L1, and Plaur were
  significantly elevated in DCM-HF patients compared to Normal controls (P < 0.001)."
- Figure 4 caption: "Elisa validation of the top 5 DEPs" … "CON = 35,DCM = 30."
- Table 1 gives the clinical features of this "Validation Cohort", with sample sizes N = 35 and N = 30.

The article has no data availability statement. Its text never contains "simulat", "synthetic",
"seed", "hypothetical", "Python" or "numpy", and "random" occurs only in "Mendelian randomization".

## Finding

```python
import numpy as np

np.random.seed(42)
spp1_con   = np.random.normal(50, 15, 35)          # stored to 10 significant digits
spp1_dcm   = np.random.normal(100, 20, 30)

np.random.seed(0)                                   # stored to 3 decimals, CHI3L1 to 10 digits
igfbp7_con = np.random.uniform(0.065, 10, 35);  igfbp7_dcm = np.random.uniform(10, 50, 30)
f11r_con   = np.random.uniform(13, 5000, 35);   f11r_dcm   = np.random.uniform(5000, 10000, 30)
chi3l1_con = np.random.uniform(6.14, 750, 35);  chi3l1_dcm = np.random.uniform(750, 1500, 30)
plaur_con  = np.random.uniform(16.38, 2000, 35); plaur_dcm = np.random.uniform(2000, 4000, 30)
```

- **SPP1 and F11R: 65 of 65 each**, all in drawing order.
- **IGFBP7: 62 of 65.** Control row 16 and patient row 18 hold each other's draws (49.535 and
  0.931). Three cells are not reproduced.
- **CHI3L1: 65 of 65.** Five cells hold a value from the other group's column, so five values
  appear twice.
- **Plaur: 63 of 65.** Eight cells hold a draw made for the other group, two of them as a second
  copy. Two cells are not reproduced.
- **Stream positions.** The seed-0 draws run without a gap in the sheet's column order: IGFBP7
  0–64, F11R 65–129, CHI3L1 130–194, Plaur 195–259. 12 draws appear in no cell. SPP1 is positions
  0–64 of the seed-42 normal stream.
- No column is derived from another.

`python replay.py` writes `compare.csv` and prints:

```
  SPP1     65 in drawing order,  0 moved between groups,  0 not reproduced  (of 65)
  IGFBP7   60 in drawing order,  2 moved between groups,  3 not reproduced  (of 65)
  F11R     65 in drawing order,  0 moved between groups,  0 not reproduced  (of 65)
  CHI3L1   60 in drawing order,  5 moved between groups,  0 not reproduced  (of 65)
  Plaur    55 in drawing order,  8 moved between groups,  2 not reproduced  (of 65)
5 of 325 cells not reproduced (listed in the README).
320 of 320 reproducible cells reproduced (305 at their own stream position, 15 at another cell's).
```

It exits non-zero if any unlisted cell differs, or a listed one matches.

## Published vs generated values

The first and last row of each column (generated at the printed precision; all
rows are in `compare.csv`):

<table>
<tr><th rowspan="2">Protein</th><th colspan="3">CON (control)</th><th colspan="3">DCM (DCM-HF)</th></tr>
<tr><th>row</th><th>published</th><th>generated</th><th>row</th><th>published</th><th>generated</th></tr>
<tr><td rowspan="2">SPP1</td><td>1</td><td>57.4507123</td><td>57.4507123</td><td>1</td><td>75.583127</td><td>75.583127</td></tr>
<tr><td>35</td><td>62.33817368</td><td>62.33817368</td><td>30</td><td>116.2505164</td><td>116.2505164</td></tr>
<tr><td rowspan="2">IGFBP7</td><td>1</td><td>5.517</td><td>5.517</td><td>1</td><td>34.705</td><td>34.705</td></tr>
<tr><td>35</td><td>0.252</td><td>0.252</td><td>30</td><td>17.863</td><td>17.863</td></tr>
<tr><td rowspan="2">F11R</td><td>1</td><td>1851.832</td><td>1851.832</td><td>1</td><td>8389.083</td><td>8389.083</td></tr>
<tr><td>35</td><td>36.416</td><td>36.416</td><td>30</td><td>6450.388</td><td>6450.388</td></tr>
<tr><td rowspan="2">CHI3L1</td><td>1</td><td>465.856957</td><td>465.856957</td><td>1</td><td>1391.852507</td><td>1391.852507</td></tr>
<tr><td>35</td><td>731.7914267</td><td>731.7914267</td><td>30</td><td>1304.663096</td><td>1304.663096</td></tr>
<tr><td rowspan="2">Plaur</td><td>1</td><td>989.264</td><td>989.264</td><td>1</td><td>2507.883</td><td>2507.883</td></tr>
<tr><td>35</td><td>1466.12</td><td>1466.120</td><td>30</td><td>2584.295</td><td>2584.295</td></tr>
</table>

The 20 cells that are not in drawing order (rows are 1-based within each group):

| cell | protein, group, row | published | draw (as printed) | drawn for |
|---|---|---|---|---|
| D18 | IGFBP7 CON 16 | 49.535 | 49.535 | IGFBP7 DCM row 18 (position 52) |
| D29 | IGFBP7 CON 27 | 10.489 | 1.489 | **not reproduced**: own draw + 9 |
| E8 | IGFBP7 DCM 6 | 14.38 | 24.380 | **not reproduced**: own draw − 10 |
| E10 | IGFBP7 DCM 8 | 17.905 | 37.905 | **not reproduced**: own draw − 20 |
| E20 | IGFBP7 DCM 18 | 0.931 | 0.931 | IGFBP7 CON row 16 (position 15) |
| J19 | CHI3L1 CON 17 | 873.5206174 | 873.5206174 | CHI3L1 DCM row 16 (position 180) |
| J29 | CHI3L1 CON 27 | 1192.432482 | 1192.432482 | CHI3L1 DCM row 23 (position 187) |
| J34 | CHI3L1 CON 32 | 1304.663096 | 1304.663096 | CHI3L1 DCM row 30 (position 194) |
| K10 | CHI3L1 DCM 8 | 98.24473244 | 98.24473244 | CHI3L1 CON row 25 (position 154) |
| K21 | CHI3L1 DCM 19 | 749.1423343 | 749.1423343 | CHI3L1 CON row 20 (position 149) |
| M16 | Plaur CON 14 | 2264.136 | 2264.136 | Plaur DCM row 14 (position 243) |
| M19 | Plaur CON 17 | 3130.843 | 3130.843 | Plaur DCM row 17 (position 246) |
| M24 | Plaur CON 22 | 2166.845 | 2166.845 | Plaur DCM row 26 (position 255) |
| M34 | Plaur CON 32 | 3727.711 | 3727.711 | Plaur DCM row 11 (position 240) |
| M35 | Plaur CON 33 | 2897.8 | 443.865 | **not reproduced**: no draw found |
| N10 | Plaur DCM 8 | 446.621 | 446.621 | Plaur CON row 17 (position 211) |
| N13 | Plaur DCM 11 | 230.2 | 3727.711 | **not reproduced**: no draw found |
| N16 | Plaur DCM 14 | 538.712 | 538.712 | Plaur CON row 19 (position 213) |
| N28 | Plaur DCM 26 | 443.865 | 443.865 | Plaur CON row 33 (position 227) |
| N30 | Plaur DCM 28 | 651.172 | 651.172 | Plaur CON row 22 (position 216) |

## Supporting observations (`python checks.py`)

1. **Precision.** IGFBP7, F11R and Plaur have at most 3 decimals. SPP1 and CHI3L1 have up to 10
   significant digits (e.g. 98.24473244).
2. **Repeated values.** Seven values occur in two cells, each time one control and one patient
   cell: five in CHI3L1, two in Plaur (3130.843, 538.712).
3. **Exhaustive search.** The 20 cells not in drawing order were compared with positions 0–1999
   of all ten column recipes. 15 are found at exactly one position, always in the other group of
   the same protein. 5 are found nowhere.
4. **Group separation.** In drawing order no control is at or above the boundary (10, 5000, 750,
   2000) and no patient below it. As published, controls at or above / patients below: IGFBP7 2
   / 1, CHI3L1 3 / 2, Plaur 5 / 5, F11R 0 / 0.
5. **Unused draws.** Positions 26, 40, 42, 146, 156, 161, 172, 183, 208, 226, 237 and 257.
6. **The reported test.** Methods 2.8 names "unpaired Student's t tests". The published values
   give t(63) = 12.18 (SPP1), 7.49 (IGFBP7), 16.52 (F11R), 7.92 (CHI3L1) and 5.16 (Plaur), all
   p ≤ 2.7e-06. That agrees with "P < 0.001" in the text and with the "****" in Figure 4. The draws
   in drawing order give larger t for IGFBP7, CHI3L1 and Plaur: 11.68, 12.42 and 13.72.

## Not explained

- **Three IGFBP7 cells** (D29 = 10.489, E8 = 14.38, E10 = 17.905). Each has the same decimals as
  its own draw and differs from it by a whole number: 1.489 → 10.489 (+9), 24.380 → 14.38 (−10),
  37.905 → 17.905 (−20). A typing change, or an edit of the leading digits, would fit. The sheet
  does not say which.
- **Two Plaur cells** (M35 = 2897.8 and N13 = 230.2). They match no position 0–1999 of any column
  recipe. Their own draws (443.865 and 3727.711) are in other cells (N28 and M34). Two values
  are too few to screen on their own.
- **Why 15 cells hold another cell's draw**, including seven values that appear twice.
- **Why two seeds** (42 with normal draws for SPP1, 0 with uniform ranges for the rest).

## Open checks

- Figure 4 plots individual points (CON = 35, DCM = 30). By eye they match the sheet, including an
  IGFBP7 control point near 50 and a Plaur control point near 3700. Digitising it would confirm
  that it is plotted from these values.
- Olink data (Table S1, Figure 2): Table S1 lists only the 92 assays, with no per-sample values,
  so the Olink measurements could not be checked. Tables S2–S4 are correlation matrices. The
  screen of S1–S4 (`screen/`) found no hits. S1 has no numeric sequences, S3 is clean, and the
  S2 and S4 runs stopped with an error in the index lookup, so S2 and S4 are effectively
  unscreened.
- No earlier version (preprint or thesis) of this work was found.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-10).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the
  values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper presents
as data or results exactly from a standard random-number generator with a well-known seed. The
scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the authors probably used
that language), so you do not need to trust any detection tool: run them and compare the output
with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and
this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
cell it reports as reproduced equals the published value, and any published cell that does not
reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's
output. It does not show how they got there. There can be innocent explanations, such as a
placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
anonymisation. The sections above state what the paper says about the values and what is still
unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | pr4c00522_si_005.xlsx [Sheet1], column 'F11R' | `np.random.seed(0)`, then `13 + 4987 * np.random.random_sample(100)` | — | 65–99 | 35 of 35 |
| F1B2 | pr4c00522_si_005.xlsx [Sheet1], column 'DCM' | `np.random.seed(0)`, then `5000 + 5000 * np.random.random_sample(130)` | — | 100–129 | 30 of 30 |
| F1B3 | pr4c00522_si_005.xlsx [Sheet1], column 'IGFBP7' | `np.random.seed(0)`, then `0.065 + 9.935 * np.random.random_sample(26)` | — | 0–25 | 25 of 25 |
| F1B4 | pr4c00522_si_005.xlsx [Sheet1], column 'DCM' | `np.random.seed(0)`, then `10 + 40 * np.random.random_sample(65)` | — | 43–64 | 21 of 21 |
| F1B5 | pr4c00522_si_005.xlsx [Sheet1], column 'DCM' | `np.random.seed(0)`, then `750 + 750 * np.random.random_sample(183)` | — | 165–182 | 17 of 17 |
| F1B6 | pr4c00522_si_005.xlsx [Sheet1], column 'CHI3L1' | `np.random.seed(0)`, then `6.14 + 743.86 * np.random.random_sample(146)` | — | 130–145 | 16 of 16 |
| F1B7 | pr4c00522_si_005.xlsx [Sheet1], column 'Plaur' | `np.random.seed(0)`, then `16.38 + 1983.62 * np.random.random_sample(208)` | — | 195–207 | 13 of 13 |
| F1B8 | pr4c00522_si_005.xlsx [Sheet1], column 'DCM' | `np.random.seed(0)`, then `750 + 750 * np.random.random_sample(195)` | — | 184–194 | 11 of 11 |
| F1B9 | pr4c00522_si_005.xlsx [Sheet1], column 'DCM' | `np.random.seed(0)`, then `2000 + 2000 * np.random.random_sample(255)` | — | 244–254 | 11 of 11 |
| F1B10 | pr4c00522_si_005.xlsx [Sheet1], column 'CHI3L1' | `np.random.seed(0)`, then `6.14 + 743.86 * np.random.random_sample(156)` | — | 147–155 | 9 of 9 |
| F1B11 | pr4c00522_si_005.xlsx [Sheet1], column 'Plaur' | `np.random.seed(0)`, then `16.38 + 1983.62 * np.random.random_sample(226)` | — | 217–225 | 9 of 9 |
| F2B1 | pr4c00522_si_005.xlsx [Sheet1], column 'SPP1' | `np.random.seed(42)`, then `np.random.normal(50, 15, 35)` | — | 0–34 | 35 of 35 |
| F2B2 | pr4c00522_si_005.xlsx [Sheet1], column 'DCM' | `np.random.seed(42)`, then `np.random.normal(100, 20, 65)` | — | 35–64 | 30 of 30 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `table_s5_elisa.csv` | Table S5 transcribed: sheet row, then `<protein>_<CON or DCM>` |
| `replay.py` | regenerates every cell with NumPy, lists the moved and unreproduced cells, writes `compare.csv`; exits non-zero on any other mismatch |
| `checks.py` | precision, repeated values, exhaustive search for the 20 cells, group separation, unused draws, t tests (needs scipy) |
| `compare.csv` | one row per cell: protein, group, row, sheet cell, stream, own position, which draw reproduces it, published, generated (exact), diff (published − generated) |
| `screen/` | `rngdetect screen` output for Tables S1–S4 |
| `requirements.txt` | numpy, scipy |
| `sources/` | supplementary files and PMC metadata from the PMC Open Access bucket; not committed |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Acknowledgments). "This work was supported by grants from National Natural Science Foundation of China (81873486), the Science and Technology Development Program of Jiangsu Province-Clinical Frontier Technology (BE2022754), Clinical Medicine Expert Team (Class A) of Jinji Lake Health Talents Program of Suzhou Industrial Park(SZYQTD202102), Suzhou Key Discipline for Medicine(SZXK202129), Demonstration of Scientific and Technological Innovation Project (SKY2021002), Suzhou Dedicated Project on Diagnosis and Treatment Technology of Major Diseases(LCZX202132), Research on Collaborative Innovation of medical engineering combination(SZM2021014), Research on Collaborative Innovation of medical engineering combination(SZM2022003), Suzhou Key Laboratory of Diagnosis and Treatment of Panvascular Diseases(SZS2023021)."
