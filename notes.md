# Reproduction Log  ARDS Mito-Biomarker Pipeline

## Project Information

- **Original paper:** Hongyuan H, Mengchi C, Yingying L, et al. *Identification of mitochondria-related biomarkers for acute respiratory distress syndrome.* Scientific Reports, 2025. DOI: 10.1038/s41598-025-13448-8
- **Reproduction start date:** 2026-11-08
- **Reproduction status:** In progress
- **Datasets used:** GSE32707, GSE66890, GSE151263, GSE69063, GSE76293
- **R version:** [to fill]
- **Package versions:** see `renv.lock`

---

## Step 1: Data Acquisition

**What the paper says:**
- GSE32707 (training): 58 sepsis-non-ARDS + 31 sepsis-ARDS, whole blood
- GSE66890 (validation): 28 sepsis-non-ARDS + 29 sepsis-ARDS, whole blood
- GSE151263 (single-cell): 4 sepsis-non-ARDS + 3 sepsis-ARDS, PBMC

**What I did:**
- [ ] Downloaded GSE32707 -> `data/raw/GSE32707/`
- [ ] Downloaded GSE66890 -> `data/raw/GSE66890/`
- [ ] Downloaded GSE151263 -> `data/raw/GSE151263/`
- [ ] Downloaded GSE69063 + GSE76293 -> `data/raw/validation_combined/`

**Issues / notes:**

**Any deviation from the paper?**

**GitHub commit:**

---

## Step 2: Differential Expression Analysis (DEG)

**What the paper says:**
- Package: `limma` (v3.52.4)
- Threshold: `adj p < 0.05` (BH correction), `|log2FC| > 0.5`
- Expected result: 343 DEGs (41 up, 302 down)

**What I did:**

**Result obtained:**
- Total DEGs: [___]
- Upregulated: [___]
- Downregulated: [___]
- Matches paper? [ ] Yes / [ ] No

**If not matching, why?**

**Key lesson learned:**

**GitHub commit:**

---

## Step 3: Intersection with MitoCarta3.0

**What the paper says:**
- 2,030 MRGs from MitoCarta3.0
- Intersection with 343 DEGs -> 20 MRG-DEGs

**What I did:**

**Result obtained:**
- Intersection gene count: [___]
- Matches paper? [ ] Yes / [ ] No

**If not matching, why?**

**Key lesson learned:**

**GitHub commit:**

---

## Step 4: GO and KEGG Enrichment

**What the paper says:**
- Package: `clusterProfiler` (v3.18.1)
- BH correction, `p < 0.05`
- Expected: mitochondrial membrane/matrix, HIF-1 pathway, PI3K-Akt pathway

**What I did:**

**Result obtained:**
- Top GO-BP term: [___]
- Top KEGG pathway: [___]
- HIF-1 pathway found? [ ] Yes / [ ] No
- Matches paper? [ ] Yes / [ ] No

**If not matching, why?**

**Key lesson learned:**

**GitHub commit:**

---

## Step 5: Single-Cell RNA-seq Analysis

**What the paper says:**
- Package: `Seurat` (v5.0.1)
- QC: `nFeature_RNA` 200-3000, `percent.mt < 10`
- 6 cell types: Mono, T, B, NK, NKT, Mk
- `AddModuleScore` with the 20 MRG-DEGs

**What I did:**

**Result obtained:**
- Cells before QC: [___], after QC: [___]
- Cell types identified: [___]
- Matches paper? [ ] Yes / [ ] No

**If not matching, why?**

**Key lesson learned:**

**GitHub commit:**

---

## Step 6: LASSO Feature Selection

**What the paper says:**
- Package: `glmnet` (v4.0-2)
- 5-fold CV, `lambda.min`
- Expected: 9 genes (ALAS2, SGK1, GZMB, MAOA, HSP90AA1, COX7C, SLC2A1, NRGN, IFI27)

**What I did:**

**Result obtained:**
- Number of selected genes: [___]
- Matches paper? [ ] Yes / [ ] No

**If not matching, why?**

**Key lesson learned:**

**GitHub commit:**

---

## Step 7: ANN Model and ROC

**What the paper says:**
- Package: `neuralnet` (v1.44.2)
- One hidden layer, 10 neurons, logistic activation
- AUC: training ~0.7386, validation ~0.7020

**What I did:**

**Result obtained:**
- Training AUC: [___]
- Validation AUC: [___]
- Matches paper? [ ] Yes / [ ] No

**If not matching, why?**

**Key lesson learned:**

**GitHub commit:**

---

## Step 8: Immune Infiltration (CIBERSORT)

**What the paper says:**
- CIBERSORT, 22 immune cell types
- Wilcoxon test + Bonferroni (alpha = 0.05/22 = 0.0023)
- Expected: naive B up, naive CD4 T up, resting NK down

**What I did:**

**Result obtained:**
- Cell types with significant difference: [___]
- Matches paper? [ ] Yes / [ ] No

**If not matching, why?**

**Key lesson learned:**

**GitHub commit:**

---

## Overall Assessment and Conclusion

**Reproduction complete?** [ ] Yes / [ ] No

**Key results matching the paper:**

**Mismatches and possible reasons:**

**Top 3 lessons from this reproduction:**

**Next step (extension idea):**

---

## General Notes

**Random seeds used:**

**Package versions (`renv.lock` summary):**

**Useful resources:**

**How to re-run:**
    renv::restore()
    targets::tar_make()
