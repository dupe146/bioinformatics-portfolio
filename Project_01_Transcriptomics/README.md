# Paired Tumour vs Normal Gene-Expression Analysis in Lung Adenocarcinoma (GSE10072)

## Overview

Lung adenocarcinoma is a common form of lung cancer. This project explores how gene activity differs between tumour tissue and nearby non-involved lung tissue, using a public microarray dataset. The analysis treats samples from the same patient as **paired**, because they share genetics, age and smoking history and are therefore not independent.

## Research question

Which genes show a difference in expression between lung adenocarcinoma tissue and non-involved normal lung tissue from the same patient?

## Dataset

- **Accession:** GSE10072 (NCBI Gene Expression Omnibus)
- **Organism:** *Homo sapiens*
- **Platform:** GPL96, Affymetrix Human Genome U133A Array (microarray, **not** RNA-seq)
- **Values:** RMA-normalised log2 intensities (22,283 probes x 107 samples, no missing values)
- **Samples:** 107 (58 tumour, 49 normal) from 74 patients
- **Pairing:** 33 patients have both a tumour and a normal sample; 41 patients have only one (25 tumour only, 16 normal only)
- **Source study:** Landi MT, et al. Gene expression signature of cigarette smoking and its role in lung adenocarcinoma development and survival. *PLoS ONE* 2008;3(2):e1651. https://doi.org/10.1371/journal.pone.0001651
- **Data:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10072

## Tools and technologies

Python, Jupyter, GEOparse, pandas, NumPy, SciPy, statsmodels, matplotlib, seaborn

## Methodology

1. **Retrieved** the dataset with GEOparse and confirmed 107 samples.
2. **Labelled** samples as tumour or normal from the GEO source field, then **verified** the labels against the sample titles (they agreed for every sample).
3. **Identified pairing** from the patient ID in each title (74 patients, 33 pairs).
4. **Built the expression matrix** (probes x samples), checked for missing values (none), and checked that columns matched the metadata.
5. **Quality check:** per-sample distributions were aligned (median about 7.4 in both groups), with no outlier samples.
6. **PCA:** PC1 (26.2% of variation) separated tumour from normal; a few normal and tumour samples sat near the middle.
7. **Paired statistics:** a paired t-test per probe on the 33 matched patients, with Benjamini-Hochberg correction for 22,283 tests. Log2 fold change was the mean paired difference (tumour minus normal).
8. **Selection:** adjusted p < 0.05 and |log2FC| >= 1.
9. **Annotation:** probes mapped to gene symbols with the GPL96 annotation table.
10. **Robustness check:** repeated the analysis without every pair containing a borderline sample.

## Results

- 11,601 probes had a raw p < 0.05, and 10,309 had an adjusted p < 0.05.
- **817 probes** passed adjusted p < 0.05 **and** |log2FC| >= 1: **538 lower** and **279 higher** in tumour.
- Among the strongest probes, **lower in tumour:** FAM107A, TNS1, PECAM1, HIGD1B, LDB2, AGER (two probes), FABP4, VWF, CDH5. **Higher in tumour:** SPP1 (log2FC about +4.4) and COL11A1 (about +3.3).
- **Robustness:** with 27 of 33 pairs, 797 of the 817 probes were selected again (log2FC correlation 0.994 between runs).

![Volcano plot](results/figures/volcano_paired_tumour_vs_normal.png)

Full table: `results/tables/paired_DE_all_probes.csv`

## Biological interpretation

More probes decrease than increase in tumour tissue (538 vs 279), and the strongest differences are large: the two AGER probes are about 8-fold and 20-fold lower in tumour (log2FC about -3.0 and -4.4). Several of the top genes agree with published reports, which supports the analysis, though agreement with the literature is not proof.

- **AGER (lower in tumour).** Wu et al. (2018) reported lower RAGE (AGER) expression in lung tumours than in adjacent non-tumour tissue, using TCGA data validated in GEO, and proposed a tumour-suppressor role. Both AGER probes here point the same way.
- **SPP1 (higher in tumour, log2FC about +4.4).** Giopanou et al. (2020) reported SPP1 (osteopontin) overexpression in human lung adenocarcinoma, associated with poorer survival.
- **COL11A1 (higher in tumour, log2FC about +3.3).** Tu et al. (2021) reported high COL11A1 expression in lung cancer in a GEO analysis and in cell lines. Iwai et al. (2021) found COL11A1 among genes enriched in cancer-associated fibroblasts from non-small-cell lung cancer, so part of this signal may come from stromal cells and not only the cancer cells.
- **PECAM1, VWF and CDH5 (lower in tumour)** are markers of blood-vessel (endothelial) cells, and AGER is a marker of alveolar cells. Their lower values may partly reflect a **different cell-type mix** between tumour and normal lung tissue, not only changes inside the cancer cells. This analysis uses bulk tissue and cannot separate these explanations.

**Consistency with the source study.** Landi et al. (2008) reported that mitotic cell-cycle genes including NEK2, TTK and PRC1 distinguished early-stage tumour tissue from non-tumour tissue. In this analysis (all stages, paired, without modelling smoking status) these genes were also higher in tumour, with adjusted p < 0.00002: NEK2 (log2FC +1.34 and +0.37 for its two probes), PRC1 (+1.24) and TTK (+1.00). The two NEK2 probes agree in direction but differ in size, which is one reason probes were not collapsed to genes here. This is a consistency check on the tumour-vs-normal finding, not a replication of the study's smoking analysis.

## Limitations

- **Bulk tissue:** the data mix many cell types, so differences can reflect tissue composition.
- **Microarray, single dataset, no external validation.** Findings are exploratory and are not confirmed biomarkers.
- **Probe-level results:** 1,058 probes have no gene symbol and 1,405 match more than one gene; probes were not collapsed to one value per gene.
- **Unpaired patients unused:** 41 patients with a single sample were left out of the paired test.
- **Not modelled:** smoking status, age, sex and stage were not included as covariates. Smoking status is unevenly distributed (31 of 107 samples are never-smokers).
- **Assumptions:** the paired t-test assumes the paired differences are approximately normally distributed; this was not tested formally.
- **The |log2FC| >= 1 cutoff is a convention**, not a biological threshold.
- **Sample count differs from the paper:** the publication describes 135 tissue samples, while the GEO series contains 107.

## Reproducibility

1. Create a Python environment and install the packages: `python -m pip install -r requirements.txt`
2. Open `transcriptomics_analysis.ipynb` in Jupyter and run all cells in order.
3. The notebook downloads GSE10072 automatically into `data/raw/` (not stored in this repository).

## Future improvements

- Collapse probes to one value per gene using a documented rule.
- Add a covariate-adjusted model (for example mixed-effects with patient as a random effect) to use all 107 samples.
- Gene-set (pathway) enrichment analysis.
- Validate top genes in an independent lung adenocarcinoma dataset.

## References

1. Landi MT, Dracheva T, Rotunno M, et al. Gene expression signature of cigarette smoking and its role in lung adenocarcinoma development and survival. *PLoS ONE* 2008;3(2):e1651. https://doi.org/10.1371/journal.pone.0001651
2. Wu S, Mao L, Li Y, et al. RAGE may act as a tumour suppressor to regulate lung cancer development. *Gene* 2018;651:86-93. https://doi.org/10.1016/j.gene.2018.02.009
3. Giopanou I, Kanellakis NI, Giannou AD, et al. Osteopontin drives KRAS-mutant lung adenocarcinoma. *Carcinogenesis* 2020;41(8):1134-1144. https://doi.org/10.1093/carcin/bgz190
4. Tu H, Li J, Lin L, Wang L. COL11A1 was involved in cell proliferation, apoptosis and migration in non-small cell lung cancer cells. *J Invest Surg* 2021;34(6):664-669. https://doi.org/10.1080/08941939.2019.1672839
5. Iwai M, Tulafu M, Togo S, et al. Cancer-associated fibroblast migration in non-small cell lung cancers is modulated by increased integrin alpha11 expression. *Mol Oncol* 2021;15(5):1507-1527. https://doi.org/10.1002/1878-0261.12937
6. Dataset: GSE10072, NCBI Gene Expression Omnibus.
7. Software: GEOparse, pandas, NumPy, SciPy, statsmodels, matplotlib, seaborn.
