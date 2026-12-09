import os
import glob
import gzip
import numpy as np
import pandas as pd

SALMON_DIR = "results/salmon"
SAMPLESHEET = "config/samplesheet.csv"
PROCESSED_DIR = "data/processed"
RESULTS_DIR = "results"
PROTEOMICS_XLSX = "data/raw/ARVC-data-proteomics.xlsx"

os.makedirs(PROCESSED_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

# 1. Build transcript_id -> gene_symbol dictionary from the cached GENCODE FASTA
tx2gene = {}
fasta_candidates = glob.glob("work/**/transcripts.fa.gz", recursive=True) + glob.glob("data/raw/**/*.fa.gz", recursive=True)

if fasta_candidates:
    print(f"Building transcript-to-gene map from {fasta_candidates[0]}...")
    with gzip.open(fasta_candidates[0], "rt") as f:
        for line in f:
            if line.startswith(">"):
                fields = line[1:].strip().split("|")
                if len(fields) >= 6:
                    tx2gene[fields[0]] = fields[5]

print(f"Mapped {len(tx2gene):,} human transcript isoforms to gene symbols.")

# 2. Load sample metadata & aggregate Salmon quant.sf files
meta = pd.read_csv(SAMPLESHEET)
count_series = {}
tpm_series = {}
pkp2_isoforms = []

for _, row in meta.iterrows():
    sid = row["sample_id"]
    cond = row["condition"]
    qpath = os.path.join(SALMON_DIR, sid, "quant.sf")
    df = pd.read_csv(qpath, sep="\t")

    df["transcript_id"] = df["Name"].str.split("|").str[0]
    df["gene_symbol"] = df["transcript_id"].map(tx2gene)
    df = df.dropna(subset=["gene_symbol"])

    pkp2_sub = df[df["gene_symbol"] == "PKP2"][["transcript_id", "Length", "TPM", "NumReads"]].copy()
    pkp2_sub["sample_id"] = sid
    pkp2_sub["condition"] = cond
    pkp2_isoforms.append(pkp2_sub)

    gene_grouped = df.groupby("gene_symbol", as_index=True).agg(
        NumReads=("NumReads", "sum"),
        TPM=("TPM", "sum")
    )
    count_series[sid] = gene_grouped["NumReads"].round().astype(int)
    tpm_series[sid] = gene_grouped["TPM"]

# 3. Build gene x sample matrices
counts_df = pd.DataFrame(count_series).fillna(0).astype(int)
tpm_df = pd.DataFrame(tpm_series).fillna(0.0)

keep_genes = counts_df.sum(axis=1) > 0
counts_df = counts_df.loc[keep_genes]
tpm_df = tpm_df.loc[keep_genes]

counts_df.to_csv(os.path.join(PROCESSED_DIR, "gene_counts_matrix.csv"))
tpm_df.to_csv(os.path.join(PROCESSED_DIR, "gene_tpm_matrix.csv"))

pkp2_df = pd.concat(pkp2_isoforms, ignore_index=True)
pkp2_df.to_csv(os.path.join(PROCESSED_DIR, "pkp2_isoform_breakdown.csv"), index=False)

# 4. Compute RNA log2FC (ARVC vs Control) from TPM + pseudocount
ctrl_cols = meta[meta["condition"] == "Control"]["sample_id"].tolist()
arvc_cols = meta[meta["condition"] == "ARVC"]["sample_id"].tolist()

rna_summary = pd.DataFrame({
    "gene_symbol": tpm_df.index,
    "mean_TPM_Control": tpm_df[ctrl_cols].mean(axis=1).values,
    "mean_TPM_ARVC": tpm_df[arvc_cols].mean(axis=1).values,
})
rna_summary["rna_log2FC"] = np.log2((rna_summary["mean_TPM_ARVC"] + 0.1) / (rna_summary["mean_TPM_Control"] + 0.1))

# 5. Load PRIDE PXD025523 'Ttest(ARVC vs Ctrl)' sheet
prot_raw = pd.read_excel(PROTEOMICS_XLSX, sheet_name="Ttest(ARVC vs Ctrl)")
prot_df = pd.DataFrame({
    "gene_symbol": prot_raw["Gene names"].astype(str).str.split(";").str[0].str.strip(),
    "uniprot_id": prot_raw["Leading protein"].astype(str).str.strip(),
    "protein_log2FC": pd.to_numeric(prot_raw["log2FC(ARVC vs Ctrl)"], errors="coerce"),
    "protein_pval": pd.to_numeric(prot_raw["p.mod"], errors="coerce"),
    "protein_qval": pd.to_numeric(prot_raw["q.mod"], errors="coerce"),
}).dropna(subset=["gene_symbol", "protein_log2FC"]).drop_duplicates("gene_symbol")

multiomics = pd.merge(rna_summary, prot_df, on="gene_symbol", how="inner")
multiomics["discordance_score"] = multiomics["rna_log2FC"] - multiomics["protein_log2FC"]
multiomics = multiomics.sort_values("discordance_score", ascending=False)
multiomics.to_csv(os.path.join(RESULTS_DIR, "rna_protein_discordance.csv"), index=False)

print(f"\nMerged {len(multiomics):,} genes across RNA-seq (GSE107475/GSE107156) and Proteomics (PXD025523)!")

panel = ["PKP2", "DSP", "DSG2", "DSC2", "JUP", "GJA1", "SCN5A", "CTNNA3", "CDH2", "PLN"]
print("\n--- Desmosomal & Intercalated Disc Panel (Real Multi-Omics Merge) ---")
print(multiomics[multiomics["gene_symbol"].isin(panel)][
    ["gene_symbol", "uniprot_id", "mean_TPM_Control", "mean_TPM_ARVC", "rna_log2FC", "protein_log2FC", "protein_qval", "discordance_score"]
].to_string(index=False))

print("\n--- Top 10 Genome-Wide RNA vs. Protein Discordant Genes ---")
print(multiomics[["gene_symbol", "uniprot_id", "rna_log2FC", "protein_log2FC", "protein_qval", "discordance_score"]].head(10).to_string(index=False))
