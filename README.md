# ARVC Transcriptomic & Multi-Omics Nextflow Pipeline

## Biological Question
In Arrhythmogenic Right Ventricular Cardiomyopathy (ARVC), bulk desmosomal mRNA (e.g., *PKP2*) often appears stable despite severe protein depletion and lethal ventricular arrhythmias. Using human right-ventricle RNA-seq cohorts (`GSE107475` ARVC vs. `GSE107156` non-failing controls), this pipeline investigates:
1. **Transcript-level & pathway remodeling:** Do early electrical/ion-channel pathways and Hippo/Wnt fibrofatty signatures separate ARVC from controls even when total *PKP2* gene counts remain flat?
2. **Post-transcriptional discordance:** Integrating RNA-seq differential expression with human ARVC proteomics (`PXD025523`) to pinpoint desmosomal proteins lost post-transcriptionally.

## Pipeline Architecture
- **Workflow Orchestrator:** Nextflow (DSL2)
- **Quantification:** SRA read subsampling + Salmon isoform-level quasi-mapping (`GRCh38` transcriptome)
- **Data Engineering & Multi-Omics (Python):** Transcript-to-gene aggregation (`pandas`) and RNA/protein discordance analysis
- **Statistical Genomics & Enrichment (R):** Differential expression (`DESeq2`) and pathway enrichment (`fgsea` / `clusterProfiler`)
