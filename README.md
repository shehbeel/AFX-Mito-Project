# AFX-Mito-Project

**Mitochondrial repression and divergent E2F1–PPAR regulation in UV-associated atypical fibroxanthoma**

Computational analysis of publicly available genomic and transcriptomic data to investigate mitochondrial dysregulation, UV-associated mutagenesis, and transcriptional regulatory programs in atypical fibroxanthoma (AFX).

## Overview

This repository accompanies the manuscript examining the mitochondrial and regulatory landscape of AFX. The study integrates whole-exome sequencing results, copy-number alterations, paired RNA sequencing (RNA-seq), pathway enrichment, transcription factor (TF) activity inference, and tissue composition estimates.

The primary transcriptomic cohort comprises **eight AFX tumors and eight patient-matched peritumoral skin specimens** (GSE85671). Published genomic profiling data from an independent AFX and pleomorphic dermal sarcoma (PDS) cohort provide additional genomic context; they are not an independent transcriptomic validation cohort.

### Principal findings

- UV-associated C>T and complementary G>A substitutions account for 79.3% of reported single-nucleotide variants.
- Five of eight tumors exhibit overlapping copy-number losses involving *RB1*, *MRPS31*, and *MTRF1*.
- All 13 mitochondrial protein-coding transcripts are significantly downregulated, and 76 of 81 evaluated nuclear-encoded respiratory subunits have negative expression estimates.
- Oxidative metabolic pathways are negatively enriched without significant glycolytic enrichment.
- Increased inferred E2F1 activity and reduced inferred PPARα/PPARγ activity occur in all eight matched pairs. The divergent signatures remain supported following exploratory pathway-specific gene exclusion.

These observations describe a respiratory-low, proliferative and matrix-remodeling transcriptional state. They do not establish a causal pathway from UV exposure to mitochondrial dysfunction, directly measure metabolic flux or TF activity, or establish prognostic biomarkers.

## Repository structure

Organize the scripts in the following layout. Each analysis directory contains its own `code/`, `results/`, and `plots/` subdirectories where applicable. Script names below omit duplicate-download suffixes such as `(1)` or `(3)`.

```text
AFX-Mito-Project/
├── analyses/
│   ├── 01-data-preprocessing/
│   │   └── code/
│   │       ├── RNASeqpipeline.sh
│   │       └── 01-merging-salmon-data.R
│   ├── 02-de-analysis/
│   │   └── code/
│   │       └── 01-DE-Analysis-GSE85671.R
│   ├── 03-fgsea/
│   │   └── code/
│   │       ├── 01-fgsea-All-Pathways.R
│   │       └── 02-merge-fgsea-results.R
│   ├── 04-cell-deconvolution/
│   │   └── code/
│   │       ├── 01-cell_deconvolution_xCell.R
│   │       └── 02-cell-deconvolution-immunedeconv.R
│   ├── 05-tf-analysis/
│   │   └── code/
│   │       ├── 01-de-tfs.R
│   │       ├── 02-tf_enrichment.R
│   │       ├── 03-tfea-analysis.R
│   │       └── 04-tf_activity-decoupleR.R
│   └── manuscript-figures/
│       ├── Figure_1/       # Genomic alterations and mitochondrial translation
│       ├── Figure_2/       # Metabolic pathways and respiratory gene expression
│       ├── Figure_3/       # TF activity, sensitivity analyses and comparators
│       └── Figure_S1/      # Additional genomic and tissue composition analyses
├── data/
│   ├── GSE85671/
│   ├── GSE85671_supplementary_data/
│   ├── Ak_et_al_2021_supplementary_data/
│   └── genesets/
├── utils/
│   ├── data.R
│   ├── figures.R
│   ├── graphics.R
│   ├── tf-helpers.R
│   ├── xCell_function.R
│   └── xCell.data.rda
├── run_all.R
└── README.md
```

Within each manuscript figure directory:

- `code/` contains the individual panel scripts and the corresponding `Figure_*.R` assembly script.
- `results/` contains the numerical source tables for each panel.
- `plots/` contains standalone and assembled vector PDFs.

## Data availability

| Resource | Source | Application |
| --- | --- | --- |
| GSE85671 | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE85671) | Paired bulk RNA-seq |
| SRR4034904–SRR4034919 | [NCBI Sequence Read Archive](https://www.ncbi.nlm.nih.gov/sra) | Sixteen raw paired-end sequencing runs |
| Lai et al. (2017), Supplementary Tables S1–S3 | [PLOS ONE](https://doi.org/10.1371/journal.pone.0188272) | Somatic variants, copy ratios and published fibroblast/keratinocyte expression contrasts |
| Ak et al. (2021), Supplementary Tables S3 and S6 | [Genes](https://doi.org/10.3390/genes12070974) | Patient-level alteration frequencies and tumor mutation burden |
| CollecTRI v2.0 | [Zenodo](https://doi.org/10.5281/zenodo.8192729) | Signed TF–target interactions |
| Human TF census v1.01 | [Human Transcription Factors](https://humantfs.ccbr.utoronto.ca/) | Human TF identifiers |
| ENCODE/ChEA consensus ChIP-X sets | [Enrichr](https://maayanlab.cloud/Enrichr/) | Unsigned TF target enrichment |
| Human reference annotation | [GENCODE](https://www.gencodegenes.org/human/) / [Ensembl](https://www.ensembl.org/) | Transcript and gene identifiers |

### Required inputs

The following files are required for statistical analyses starting from processed expression matrices:

| Location | Input |
| --- | --- |
| `data/GSE85671/` | `AFX_meta.csv` |
| `data/GSE85671/` | `AFX_counts_with_gene_symbols.csv` |
| `data/GSE85671/` | `AFX_TPM_with_gene_symbols.csv` |
| `data/genesets/` | `24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt` |
| `data/genesets/` | `PD2_Hm.gmt` |
| `data/genesets/` | `DatabaseExtract_v_1.01.csv` |
| `data/genesets/` | `ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X.txt` |
| `data/genesets/` | `CollecTRI_regulons.csv` (downloaded by the TF activity script if absent) |
| `data/genesets/` | `nuclear_OXPHOS_subunits.csv` (for Figure 2C) |

The sample metadata file must contain `SRA_ID`, `sample_id`, `patient_id`, and `condition`. There must be exactly eight patient identifiers, each with one `Normal` and one `AFX` sample. Count columns must correspond to the SRA identifiers; the gene-symbol column may be named `Gene` or `external_gene_name`. Use the deposited sample annotations rather than inferring pairing from accession order.

Retain the original Lai S1–S3 Excel workbooks in `data/GSE85671_supplementary_data/`. Retain the following Ak workbooks in `data/Ak_et_al_2021_supplementary_data/`:

- `Supplemental_Table_S3_Analysis_known_and_likely_genes.xlsx`
- `Supplemental_Table_S6_F1CDx_TMB_MSI.xlsx`

The original Excel files are read directly using `readxl`. Legacy Ak CSV extracts in `data/Ak/` are also supported for figure reproduction. Ak S3 is patient-level; S6 is specimen-level. Do not count serial PDS specimens as independent patients.

Preserve the exact curated GMT files, gene-symbol mapping snapshot, signed regulatory network and data preprocessing outputs used for the manuscript. Updated pathway libraries or online annotation services can change results.

## Software environment

The principal analysis environment reported for the study is **R 4.5.2 / Bioconductor 3.22**. The following are the key software versions.

| Component | Version |
| --- | --- |
| SRA Toolkit | 3.0.10 |
| Salmon | 1.10.1 |
| biomaRt | 2.66.1 |
| DESeq2 | 1.50.2 |
| fgsea | 1.36.2 |
| BiocParallel | 1.44.0 |
| decoupleR | 2.16.0 |
| limma | 3.66.0 |
| AnnotationDbi | 1.72.0 |
| org.Hs.eg.db | 3.22.0 |
| xCell | 1.1.0 |
| immunedeconv | 2.1.4 |
| quantiseqr | 1.18.0 |
| MCPcounter | 1.2.0 |
| EPIC (attempted ancillary method) | 1.1.7 |
| tidyverse | 2.0.0 |
| dplyr | 1.2.0 |
| readr | 2.1.6 |
| readxl | 1.4.5 |
| ggplot2 | 4.0.1 |
| patchwork | 1.3.2 |
| EnhancedVolcano | 1.28.2 |
| pheatmap | 1.0.13 |
| ggrepel | 0.9.6 |
| rprojroot | 2.1.1 |
| TFEA.ChIP | Exact version not recorded in the available version list |

The TFEA.ChIP reference index and its associated outputs should be retained with the supplementary results. Rerunning this ancillary analysis requires a compatible TFEA.ChIP installation.

### Setup

Once the repository has been deposited, clone it and run R or RStudio from the repository root:

```bash
git clone https://github.com/shehbeel/AFX-Mito-Project.git
cd AFX-Mito-Project
```

For figure reproduction alone, install the three required packages:

```r
install.packages(c("ggplot2", "patchwork", "readxl"))
```

For the statistical workflow, install the additional packages using CRAN, Bioconductor 3.22 and the original package repositories as appropriate. The commands below install the necessary core dependencies into a compatible R installation; they are not a substitute for an exact version lockfile.

```r
install.packages(c(
  "BiocManager", "remotes", "tidyverse", "rprojroot",
  "pheatmap", "ggrepel"
))

# Use this with R 4.5.x for the study's Bioconductor release.
BiocManager::install(version = "3.22")
BiocManager::install(c(
  "biomaRt", "DESeq2", "fgsea", "BiocParallel",
  "decoupleR", "limma", "AnnotationDbi", "org.Hs.eg.db",
  "EnhancedVolcano"
))
```

For the cell-composition analyses, install compatible releases of [xCell](https://github.com/dviraran/xCell) and [immunedeconv](https://github.com/omnideconv/immunedeconv) and their selected method dependencies. For the auxiliary ChIP-based analysis, install [TFEA.ChIP](https://bioconductor.org/packages/TFEA.ChIP/). Use the recorded study versions rather than assuming the latest releases will reproduce numerical results exactly.

## Analysis workflow

Run commands from the repository root. The paths below assume the layout shown above; if scripts are stored elsewhere in the repository, use their actual paths. The supplied scripts use fixed input and output filenames.

### 1. RNA-seq quantification and preprocessing

The original `RNASeqpipeline3.sh` documents Salmon paired-end quantification against a GRCh38 decoy-aware transcriptome index with automatic library-type detection and mapping validation. The index recipe in the script specifies GENCODE v44. The actual index reference release and transcript annotation snapshot should be preserved with the deposited mapping file. The script uses a local absolute directory and a single sample as an example; these must be adapted for all 16 runs.

For example, with the prepared reference and paired FASTQ files:

```bash
# Example for one sample; repeat for each SRA accession.
s=SRR4034904
salmon quant -i GRCh38_salmon_index -l A \
  -1 "fastq/${s}/${s}_1.fastq" \
  -2 "fastq/${s}/${s}_2.fastq" \
  --validateMappings -p 12 -o "salmon_out/${s}-out"
```

The merging script uses the Git repository root, contains local path references and derives sample names from fixed path positions. Update those location-dependent statements for the local clone before running it on raw Salmon output. It retains one representative transcript per gene, chosen by highest mean abundance across samples, independently for estimated counts and TPM. This is the original study method, not transcript summation or tximport-based gene-level aggregation.

Copy or place the generated `AFX_counts_with_gene_symbols.csv` and `AFX_TPM_with_gene_symbols.csv` outputs from `analyses/data-preprocessing/results/` into `data/GSE85671/`. The archived processed matrices are the recommended entry point for reproducing the statistical results.

### 2. Paired differential expression

```bash
Rscript analyses/02-de-analysis/code/02-DE-Analysis-GSE85671.R
```

DESeq2 models the AFX-versus-Normal contrast using `~ patient_id + condition`. Estimated counts are rounded before filtering genes with fewer than ten total counts. The script exports full differential expression results, ranked Wald statistics, normalized counts, and variance-stabilized expression for downstream analyses.

Primary outputs in `analyses/02-de-analysis/results/`:

- `GSE85671_AFX_vs_Normal_DE_genes.csv`
- `GSE85671_VST_expression.csv`
- `GSE85671_fgsea_ranked_genes.csv`

### 3. Pathway enrichment

```bash
Rscript analyses/03-fgsea/code/01-fgsea-All-Pathways.R
Rscript analyses/03-fgsea/code/02-merge-fgsea-results.R
```

Preranked multilevel fgsea uses signed Wald statistics, matched gene-set sizes of 5–500, a fixed seed of 42 and `eps = 0`. Manuscript significance uses Benjamini–Hochberg correction across all 124 evaluated pathways (`padj_global < 0.05`), rather than the module-specific or exploratory 0.25 FDR fields. Leading-edge genes and normalized enrichment scores are retained in `ALL_fgsea_merged_results.csv`.

### 4. Cell-type enrichment and deconvolution

```bash
Rscript analyses/04-cell-deconvolution/code/01-cell_deconvolution_xCell.R
Rscript analyses/04-cell-deconvolution/code/02-cell-deconvolution-immunedeconv.R
```

Unlogged TPM values are checked, and retained expression totals are recorded. Cell-type scores are compared by exact paired signed-rank tests across the eight matched pairs. xCell enrichment scores and immunedeconv scores/fractions are not directly interchangeable. The available analysis exports include quanTIseq, MCP-counter, ABIS and ESTIMATE; EPIC was attempted but did not complete in the recorded run. Review `AFX_immunedeconv_method_status.csv` rather than assuming every configured method succeeded. xCell correction and pooled immunedeconv correction are retained separately.

### 5. Transcription factor analysis

```bash
Rscript analyses/05-tf-analysis/code/01-de-tfs.R
Rscript analyses/05-tf-analysis/code/02-tf_enrichment.R
Rscript analyses/05-tf-analysis/code/03-tfea-analysis.R
Rscript analyses/05-tf-analysis/code/04-tf_activity-decoupleR.R
```

The analysis distinguishes TF expression, unsigned ChIP-target enrichment and signed regulatory activity. The primary activity analysis applies CollecTRI v2.0 and decoupleR univariate linear models to both DESeq2 Wald statistics and gene-centered variance-stabilized expression. Sample-level scores are compared with a patient-adjusted limma model. At least ten measured targets are required per regulator. The original CollecTRI network download is checked against MD5 `cee4a3943c059e6dd8796ced6dec44f6`.

The manuscript sensitivity analysis removes the extracellular matrix leading edge alone (116 genes), or the union of ECM, OXPHOS and selected HIF leading edges (285 genes), from both targets and the background before refitting. It is implemented in `utils/data.R` and used by Fig3B.

## Reproducing the manuscript figures

### Rebuild all figures from archived analysis results

The figure scripts do not require raw FASTQ files, Salmon, DESeq2 or a fresh enrichment analysis. With the matching supplementary Excel workbooks and source CSVs available, run:

```r
source("run_all.R")
```

Or from a terminal:

```bash
Rscript run_all.R
```

This generates **15 individual panels and four assembled figures** (Figures 1–3 and Supplementary Figure 1), along with their panel-level source CSV tables and a `sessionInfo.txt` file. The output format is vector PDF using `grDevices::pdf`; no PNG export is required. Capital panel letters are added only to assembled figures.

The following analysis exports are needed for the figure-reproduction entry point:

| File | Original analysis output directory |
| --- | --- |
| `GSE85671_AFX_vs_Normal_DE_genes.csv` | `analyses/02-de-analysis/results/` |
| `ALL_fgsea_merged_results.csv` | `analyses/03-fgsea/results/` |
| `CollecTRI_sample_activity_long.csv` | `analyses/05-tf-analysis/results/` |
| `CollecTRI_Wald_ULM_ALL.csv` | `analyses/05-tf-analysis/results/` |
| `CollecTRI_network_used.csv` | `analyses/05-tf-analysis/results/` |
| `AFX_xCell_paired_results.csv` | `analyses/04-cell-deconvolution/results/` |
| `AFX_TPM_sample_QC.csv` | `analyses/04-cell-deconvolution/results/` |

Alternatively, place these files in `data/GSE85671/`. The analysis results take priority under the default resolver. The figure scripts also require the original Lai and Ak workbooks (or supported Ak legacy extracts) and `data/genesets/nuclear_OXPHOS_subunits.csv`.

### Rebuild an individual figure or panel

```r
# Individual panel
source("analyses/manuscript-figures/Figure_2/code/Fig2C.R")

# Complete Figure 2 (rebuilds all of its panels)
source("analyses/manuscript-figures/Figure_2/code/Figure_2.R")
```

Use `utils/graphics.R` for typography, gene-symbol italics, palette and common plotting functions; `utils/figures.R` for paths, PDF saving and panel lettering; and `utils/data.R` for input resolution, data extraction and sensitivity models.

| Figure | Content |
| --- | --- |
| Figure 1 (A–D) | UV-associated substitutions, recurrent copy-number losses, expression at affected loci and mitoribosomal gene ranking |
| Figure 2 (A–D) | Metabolic/stress pathway enrichment, mitochondrial transcripts, nuclear respiratory subunits and selected metabolic genes |
| Figure 3 (A–C) | Paired TF activity, leading-edge exclusion sensitivity and alternative tissue comparators |
| Supplementary Figure 1 (A–D) | Independent genomic profiling, tumor mutation burden, xCell scores and retained TPM totals |

### Optional path configuration

Most downstream scripts accept `AFX_ROOT`; some original upstream scripts instead require the working directory to be the repository root. The manuscript data resolver additionally supports:

- `AFX_FIGURE_DATA`: alternate input data directory with the same subfolder structure.
- `AFX_LAI_SUPP_DIR`: alternate Lai supplementary workbook directory.
- `AFX_AK_SUPP_DIR`: alternate Ak supplementary workbook directory.

```r
Sys.setenv(AFX_ROOT = normalizePath(getwd()))
source("run_all.R")
```

## Reproducibility and interpretation

The final figure-generation workflow was independently exercised from the archived input tables and supplementary workbooks using R 4.5.0, ggplot2 3.5.1, patchwork 1.3.0 and readxl 1.4.5. All 15 panel-level source tables matched the supplied manuscript results numerically, and all 19 PDFs rendered successfully. This validation covers the figure and source-data workflow, not a full raw-read-to-result rerun.

To support reproducibility, preserve the original sample map, processed count/TPM matrices, gene-set definitions, annotation mapping, reference network checksum, full statistical tables and session/package information with the release. Raw FASTQ files and reference indices need not be committed to GitHub; use the public accession and reference links. The upstream shell and merging scripts require local path portability adjustments before automated raw-read reproduction.

The sample size is small, and the analyses reuse the same tumor cohort across several analytical methods. Cell-type composition, transcript selection and lack of direct functional assays limit mechanistic interpretation. TF activity is inferred from transcriptional footprints; it does not establish direct binding, and neither the primary nor the independent genomic cohort supports a validated prognostic signature.

## Citation and data attribution

Please cite the accompanying manuscript when using these analyses, and identify the exact Git commit or archived release used. Manuscript citation details can be added once the article is published.

Original datasets:

1. Lai K, Harwood CA, Purdie KJ, et al. Genomic analysis of atypical fibroxanthoma. *PLoS One*. 2017;12(11):e0188272. [doi:10.1371/journal.pone.0188272](https://doi.org/10.1371/journal.pone.0188272)
2. Ak M, Kahraman A, Arnold FM, et al. Clinicopathological and genomic profiles of atypical fibroxanthoma and pleomorphic dermal sarcoma identify overlapping signatures with a high mutational burden. *Genes (Basel)*. 2021;12(7):974. [doi:10.3390/genes12070974](https://doi.org/10.3390/genes12070974)

Key regulatory resources:

- Lambert SA, Jolma A, Campitelli LF, et al. The human transcription factors. *Cell*. 2018;172(4):650–665. [doi:10.1016/j.cell.2018.01.029](https://doi.org/10.1016/j.cell.2018.01.029)
- Müller-Dott S, Tsirvouli E, Vazquez M, et al. Expanding the coverage of regulons from high-confidence prior knowledge for accurate estimation of transcription factor activities. *Nucleic Acids Res*. 2023;51(20):10934–10949. [doi:10.1093/nar/gkad841](https://doi.org/10.1093/nar/gkad841)
- Badia-i-Mompel P, Vélez Santiago J, Braunger J, et al. decoupleR: ensemble of computational methods to infer biological activities from omics data. *Bioinform Adv*. 2022;2(1):vbac016. [doi:10.1093/bioadv/vbac016](https://doi.org/10.1093/bioadv/vbac016)

## License and contact

Code reuse is subject to the license provided in the repository, where applicable. Third-party datasets, gene sets and software retain their original licenses and attribution requirements.

For reproducibility questions or technical issues, please open an issue in the [AFX-Mito-Project repository](https://github.com/shehbeel/AFX-Mito-Project/issues).
