# Serum miRNA network modules in Alzheimer's disease (GSE120584)

Final project for UMSL CS 4370/5370 (Bio Data Science), Fall 2026. 
The project builds co-expression networks from serum miRNA data, splits the networks into modules, 
and tests whether any module is associated with Alzheimer's disease (AD) in a Discovery set and then in a held-out Validation set.

**Results** one two-miRNA module (hsa-miR-6885-5p and hsa-miR-128-2-5p, both in the LOW state) separated AD from controls that include DLB (OR 2.18 in Discovery, Bonferroni-corrected p = 0.0015) and held in Validation (OR 2.03, p = 0.0127). No module separated AD from normal controls (NC) alone, and no module separated AD from DLB alone in Validation. This is an association in one cohort with a modest effect, not a confirmed biomarker.

## Dataset

- **GEO accession:** [GSE120584](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120584), serum miRNA, array platform GPL21263, *Homo sapiens*.
- **Samples:** 1,601 individuals (AD 1,021, NC 288, DLB 169, VaD 91, MCI 32) and 2,562 miRNAs. VaD and MCI were not used.
- **Source paper:** Shigemizu D, et al. Risk prediction models for dementia constructed by supervised principal component analysis using miRNA expression data. *Commun Biol* 2019;2:77. PMID 30820472.
- **Data Access** Download the Series Matrix file from the GEO page above (or in orig_data) and run the steps below.

## Comparisons

| Name | Cases | Controls | Discovery (cases + controls) | Validation (cases + controls) |
|---|---|---|---|---|
| A1 | AD (first 288 rows) | NC (all 288) | 192 + 192 | 96 + 96 |
| A2 | AD (first 457 rows) | NC + DLB (288 + 169) | 305 + 305 | 152 + 152 |
| A3 | AD (first 169 rows) | DLB (all 169) | 113 + 113 | 56 + 56 |

In every comparison the "first N" AD rows are taken from the original transposed, unsorted sample order, so cases and controls are equal in size. Groups are equal in size but not matched on sex, age or apoe4 (see Limitations).

## Project history (P1 to P6)

| Step | What was done |
|---|---|
| **P1** | Chose the dataset (GSE120584) and described it: 2,637 rows in the Series Matrix file, 1,601 individuals, 2,562 analytes, case and control labels (AD, DLB, VaD, MCI, NC). Planned the comparisons: AD vs NC as the baseline, and AD vs DLB since both are proteinopathies with overlapping pathology. |
| **P2** | Cleaned the Series Matrix file. Kept 6 header rows (title, GEO accession, diagnosis, age, sex, apoe4), removed the table end line, replaced empty cells, and replaced spaces with underscores in multi-ID rows. Output `GSE120584_cleaned` has 2,569 rows (7 header rows including ID_REF, 2,562 analytes) and 1,602 columns. |
| **P3** | Installed `extractRows`, `transpose` and `dataRetainer`. Made ID lists for AD, DLB and NC from the header rows, extracted and transposed the data, and checked for missing data. There were no missing values, so nothing was removed. |
| **P4** | Normalized the cleaned data with `normalize` (each row independently, outliers winsorized by IQR with factor 2, values scaled to 0 to 1; 0 missing values). Made a first Discovery/Validation split by sorting by sex, apoe4 and age. |
| **P5** | Restarted with balanced, equal-size groups (A1 and A2) and ran the full network and association pipeline (below): `duo` → `keepHi` → `bfs` → `d2d` → `validate`. The restart was needed because the first attempt built the network from all 1,601 individuals instead of Discovery data only. |
| **P6** | Added A3 (AD vs DLB) and re-ran the P5 pipeline on it. Also produced the Gephi network images and the project poster. |

## Methods

### Building Discovery and Validation lists

1. Take the first N AD rows from the original unsorted sample sheet, plus all controls for the comparison.
2. Sort each group in Excel by sex, then apoe4, then age (all ascending). Ties keep their original sheet order.
3. Label the sorted rows 1, 1, 2, repeating down the sheet. Label 1 is Discovery (two thirds) and label 2 is Validation (one third).
4. Save the GEO accession IDs (column 3) for each group as a `.list` file with one ID per line, LF line endings and a final newline.
5. Make a network list by joining the Discovery cases list and the Discovery controls list. The network is built from Discovery individuals only.

### Pipeline

Run from the project folder. `data` is the normalized, transposed data file (1 header row, 1,601 data rows, 2,569 columns). A1 is shown; A2 and A3 use the same commands with their own lists and counts (see the table above).

```bash
# 1. Extract each list from the normalized data, then transpose so analytes are rows
extractRows lists/A1_disc_cases.list 192 data 1 1601 2569 A1_disc_cases_t
transpose A1_disc_cases_t 193 2569 discovery/A1_disc_cases
# repeat for A1_disc_controls (192), A1_val_cases (96), A1_val_controls (96), and A1_disc_network (384)

# 2. Build the network from Discovery individuals (SLURM: sbatch slurm_duo.sh)
#    duo <input> <output.gml> <individuals> <analytes> <header cols> <header rows> <threshold>
duo network/A1_disc_network network/A1_disc_network_0.7.gml 384 2562 1 7 0.7

# 3. Keep the 1,000 highest-weight edges (extra edges can be kept because of ties)
keepHi network/A1_disc_network_0.7.gml 5124 <edges from duo log> 1000 A1_0.7_1k.gml

# 4. Find connected components (modules) with breadth-first search
bfs A1_0.7_1k.gml A1_0.7_1k.bfs

# 5. Test every module in Discovery (10,000 permutations, Youden J p-values)
d2d discovery/A1_disc_cases discovery/A1_disc_controls 192 192 2562 7 1 A1_d2d.txt A1_0.7_1k.bfs

# 6. Test modules with Discovery p < 0.05 in Validation, using the thresholds in the .sig file
validate validation/A1_val_cases validation/A1_val_controls 96 96 2562 7 1 A1_d2d.txt.sig A1_validate.txt A1_0.7_1k.bfs
```

Notes:
- The network has 5,124 nodes: each miRNA has a HIGH node and a LOW node. In the GML file, the LOW node ID is the analyte index (1 to 2562) and the HIGH node ID is the index plus 2562.
- In `d2d.h` and `validate.h`, `IND_ID_ROW` is set to 3 so individuals are identified by GEO accession. `NUMRANDTRIALS` in `duo.h` stays at 100 because there are fewer than 5,000 analytes.
- `d2d` and `validate` use random permutations, so p-values change slightly between runs. Odds ratios and Youden J values do not.
- Bonferroni correction multiplies the best Discovery p-value by the number of modules tested (A1: 3, A2: 3, A3: 9).

## Results

| Test | Modules tested | Best Discovery p-value (Bonferroni) | Validation |
|---|---|---|---|
| A1: AD vs NC | 3 | 0.098 (0.29) | none passed d2d |
| A2: AD vs NC + DLB | 3 | 0.0005 (0.0015) | 1 module replicated |
| A3: AD vs DLB | 9 | 0.0103 (0.093) | 0 of 6 replicated |

**A2, Pattern 1 (the validated module):** miR-6885-5p (MIMAT0027670) and miR-128-2-5p (MIMAT0031095), both LOW.

| AD with pattern | Controls with pattern | OR (95% CI) | Youden J | p |
|---|---|---|---|---|
| Discovery | 157 (51.5%) | 100 (32.8%) | 2.175 (1.567 to 3.019) | 0.187 | 0.0005 |
| Validation | 78 (51.3%) | 52 (34.2%) | 2.027 (1.277 to 3.217) | 0.171 | 0.0127 |

The Validation p-value is not Bonferroni-corrected because only one module was taken to Validation.

**A3:** six modules had Discovery p < 0.05 before correction, but none survived Bonferroni correction (best corrected p = 0.093). None replicated in Validation (smallest p = 0.22). With 56 vs 56 in Validation, power is limited, so this does not show that AD and DLB have no serum miRNA difference.

**Networks:**

| Network | Edges | Modules of 2 or more nodes |
|---|---|---|
| A1 | 1,008 | 3 (78, 2, 2) |
| A2 | 1,000 | 3 (80, 2, 2) |
| A3 | 1,108 | 9 (94, 62, 5, 5, and five of 2) |

Network images were drawn in Gephi (default layout, isolated nodes hidden), so node positions carry no meaning.

## Limitations

- One cohort (GSE120584); Discovery and Validation were split from the same data, with no external validation.
- A1 and A2 cases are older and more female than controls, and results are not adjusted for sex, age or apoe4. Groups are equal in size but not matched.
- A2 uses DLB as part of the control group. A1 and A2 are not independent because A2 cases include the A1 cases.
- The A3 Validation set is small (56 vs 56), which limits its power.
- The direction of miRNA levels in AD is not claimed here; the module is reported as pattern-positive in the LOW state.


## Software

- Course-provided C++ tools from the Climer Lab: `normalize` v1.1, `transpose`, `extractRows`, `dataRetainer` v1.0, `duo` v2.1, `keepHi`, `bfs` v1.2, `d2d` v2.0 and `validate` v1.1. These are not included here; obtain them from the course.
- Ran on the UMSL Hellbender cluster with SLURM (`sbatch`), plus Excel for list building.
- Gephi (Bastian M, Heymann S, Jacomy M. Gephi: an open source software for exploring and manipulating networks. ICWSM 2009) for network images.

## Acknowledgments

AI assistance (Claude, Anthropic) was used to check the A1-A3 list-building steps, draft the poster layout and figures, and review wording. A1-A3 pipelines were run by Gabriel J and all reported numbers come from the author's own notebook and output files.