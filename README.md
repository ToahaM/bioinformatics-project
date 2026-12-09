# Multi-Omics Investigation of *PKP2* & Intercalated Disc Remodeling in ARVC

An automated, reproducible **Nextflow DSL2**, **Python**, and **R** bioinformatics pipeline evaluating transcriptomic (`GSE107475` / `GSE107156`) and proteomic (`PRIDE PXD025523`) alterations in human Arrhythmogenic Right Ventricular Cardiomyopathy (ARVC) right-ventricular myocardium versus non-failing controls.

## Biological Question & Key Findings
While pathogenic variants in *PKP2* (Plakophilin-2) are the most common genetic driver of ARVC, integrating right-ventricular RNA-seq with mass-spectrometry proteomics across **5,675 matched genes** reveals that disease progression reflects broader intercalated-disc and pathway-level remodeling rather than isolated *PKP2* mRNA silencing:

* **Bulk *PKP2* Stability vs. *DSP* Depletion:** Bulk *PKP2* mRNA (`DESeq2` log2FC = -0.49, FDR = 0.33) and protein (`PXD025523` log2FC = -0.23, q = 0.66) show modest, concordant reductions, whereas Desmoplakin (*DSP*, log2FC = -1.00, FDR = 3.25e-06) is significantly downregulated and cardiac wall-stress marker *NPPA* (log2FC = +6.09, FDR = 1.17e-11) is strongly induced.
* **Pathway-Level Remodeling (`fgsea`):** Preranked gene set enrichment across 23,095 expressed genes confirms coordinated activation of **Fibrofatty Adipogenesis & ECM** (NES = +2.24, FDR = 1.23e-06) alongside suppression of **Mitochondrial Oxidative Phosphorylation** (NES = -2.29, FDR = 1.23e-06), **Cardiac Ion Channels & Conduction** (NES = -2.20, FDR = 3.97e-04), and **Desmosome & Intercalated Disc** components (NES = -2.03, FDR = 6.02e-04).

### Key Summary Metrics
| Gene / Pathway | Modality | Metric (ARVC vs. Control) | Adjusted P-value (FDR / q) | Biological Interpretation |
| :--- | :--- | :--- | :--- | :--- |
| **PKP2** (Plakophilin-2) | mRNA / Protein | log2FC = -0.49 / -0.23 | FDR = 0.33 / q = 0.66 | Modest, concordant bulk reduction |
| **DSP** (Desmoplakin) | mRNA (`DESeq2`) | log2FC = -1.00 | FDR = 3.25e-06 | Significant desmosomal plaque depletion |
| **NPPA** (ANP) | mRNA (`DESeq2`) | log2FC = +6.09 | FDR = 1.17e-11 | Severe right-ventricular hemodynamic stress |
| **Fibrofatty Adipogenesis & ECM** | Pathway (`fgsea`) | NES = +2.24 | FDR = 1.23e-06 | Hallmark fibrofatty myocardial replacement |
| **Mitochondrial OxPhos** | Pathway (`fgsea`) | NES = -2.29 | FDR = 1.23e-06 | Bioenergetic & metabolic dysfunction |
| **Cardiac Ion Channels** | Pathway (`fgsea`) | NES = -2.20 | FDR = 3.97e-04 | Arrhythmogenic electrical conduction remodeling |

## Pipeline Architecture
1. **`BUILD_SALMON_INDEX` (`Nextflow` / `Salmon`):** Indexes GENCODE v46 human transcripts (`GRCh38`).
2. **`FETCH_SRA_SUBSAMPLE` (`SRA-Tools`):** Streams 500,000 paired-end reads per accession across 10 right-ventricle samples (`SRR6308641`–`SRR6308645` Controls; `SRR6329009`–`SRR6329012`, `SRR6329014` ARVC).
3. **`SALMON_QUANT` (`Salmon v2.12.0`):** Performs GC- and sequence-bias-corrected transcript isoform quantification (`quant.sf`).
4. **`AGGREGATE_AND_INTEGRATE` (`Python` / `pandas`):** Maps 254,070 GENCODE isoforms to 23,095 HGNC gene symbols and merges RNA-seq expression with `PRIDE PXD025523` proteomics.
5. **`DESEQ2_AND_FGSEA` (`R` / `DESeq2` / `fgsea`):** Runs negative-binomial differential expression and preranked pathway enrichment.
6. **`PLOT_FIGURES` (`Python` / `matplotlib`):** Generates 300 DPI Volcano, `fgsea` NES, and RNA-vs-Protein multi-omics figures in `results/figures/`.

## Visual Results
![Differential Expression and Pathway Enrichment](results/figures/arvc_volcano_and_fgsea.png)
![Multi-Omics RNA vs Protein Comparison](results/figures/arvc_multiomics_discordance.png)

## Repository Structure
```text
├── config/samplesheet.csv                  # 10-sample SRA & condition manifest
├── envs/environment.yml                    # Conda environment specification (arvc_nf)
├── main.nf                                 # End-to-end Nextflow DSL2 workflow
├── nextflow.config                         # Resource & parameter configuration
├── scripts/
│   ├── aggregate_and_integrate.py          # Transcript-to-gene aggregation & PXD025523 merge
│   ├── deseq2_and_fgsea.R                  # Differential expression & pathway enrichment
│   └── plot_results.py                     # Publication-grade multi-omics visualizations
├── data/processed/                         # Gene count/TPM matrices & PKP2 isoform breakdown
└── results/                                # DESeq2, fgsea, discordance tables & figures
```

## Quickstart
```bash
conda env create -f envs/environment.yml
conda activate arvc_nf
nextflow run main.nf -resume
```
