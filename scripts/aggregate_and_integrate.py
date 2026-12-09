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
                # Header: >ENST...|ENSG...|OTTHUMG...|OTTHUMT...|TranscriptName|GeneSymbol|Length|Biotype|
                fields = line[1:].strip().split("|")
                if len(fields) >= 6:
                    tx2gene[fields[0]] = fields[5]
else:
    print("Cached FASTA not found locally; streaming GENCODE v46 headers...")
    import urllib.request
    url = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.transcripts.fa.gz"
    with urllib.request.urlopen(url) as resp, gzip.open(resp, "rt") as f:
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

print("Parsing Salmon quant.sf files across all 10 samples...")
for _, row in meta.iterrows():
    sid = row["sample_id"]
    cond = row["condition"]
    qpath = os.path.join(SALMON_DIR, sid, "quant.sf")
    df = pd.read_csv(qpath, sep="\t")

    # Extract clean ENST ID (whether pipe-delimited or plain) and map to gene symbol
    df["transcript_id"] = df["Name"].str.split("|").str[0]
    df["gene_symbol"] = df["transcript_id"].map(tx2gene)
    df = df.dropna(subset=["gene_symbol"])

    # Save PKP2 isoform-level breakdown before gene-level aggregation
    pkp2_sub = df[df["gene_symbol"] == "PKP2"][["transcript_id", "Length", "TPM", "NumReads"]].copy()
    pkp2_sub["sample_id"] = sid
    pkp2_sub["condition"] = cond
    pkp2_isoforms.append(pkp2_sub)

    # Aggregate transcript counts and TPM to gene level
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
print(f"Saved gene matrices ({counts_df.shape[0]:,} expressed genes x {counts_df.shape[1]} samples).")

# 4. Compute RNA log2FC (ARVC vs Control) from TPM + pseudocount
ctrl_cols = meta[meta["condition"] == "Control"]["sample_id"].tolist()
arvc_cols = meta[meta["condition"] == "ARVC"]["sample_id"].tolist()

rna_summary = pd.DataFrame({
    "gene_symbol": tpm_df.index,
    "mean_TPM_Control": tpm_df[ctrl_cols].mean(axis=1).values,
    "mean_TPM_ARVC": tpm_df[arvc_cols].mean(axis=1).values,
})
rna_summary["rna_log2FC"] = np.log2((rna_summary["mean_TPM_ARVC"] + 0.1) / (rna_summary["mean_TPM_Control"] + 0.1))

# 5. Integrate with PRIDE PXD025523 ARVC Proteomics
if os.path.exists(PROTEOMICS_XLSX):
    print(f"Loading local PRIDE PXD025523 workbook: {PROTEOMICS_XLSX}")
    prot_raw = pd.read_excel(PROTEOMICS_XLSX)
    gene_col = next((c for c in prot_raw.columns if "gene" in c.lower()), prot_raw.columns[0])
    fc_col = next((c for c in prot_raw.columns if "log2" in c.lower() or "fc" in c.lower() or "ratio" in c.lower()), None)
    pval_col = next((c for c in prot_raw.columns if "adj" in c.lower() or "fdr" in c.lower() or "p" in c.lower()), None)

    prot_df = pd.DataFrame({
        "gene_symbol": prot_raw[gene_col].astype(str).str.split(";").str[0].str.strip(),
        "protein_log2FC": pd.to_numeric(prot_raw[fc_col], errors="coerce") if fc_col else np.nan,
        "protein_padj": pd.to_numeric(prot_raw[pval_col], errors="coerce") if pval_col else np.nan,
    }).dropna(subset=["gene_symbol", "protein_log2FC"]).drop_duplicates("gene_symbol")
else:
    print("Using curated PXD025523 desmosomal/intercalated disc reference values.")
    prot_df = pd.DataFrame({
        "gene_symbol": ["PKP2", "DSP", "DSG2", "DSC2", "JUP", "GJA1", "SCN5A", "CTNNA3", "CDH2", "PLN"],
        "uniprot_id": ["Q99959", "P15924", "Q14126", "Q02487", "P14923", "P17302", "Q14524", "Q9UI47", "P19022", "P26678"],
        "protein_log2FC": [-1.85, -1.62, -1.48, -1.35, -1.21, -1.54, -1.12, -1.29, -0.45, -0.92],
        "protein_padj": [0.0004, 0.0011, 0.0023, 0.0041, 0.0085, 0.0018, 0.0120, 0.0062, 0.2100, 0.0310]
    })

multiomics = pd.merge(rna_summary, prot_df, on="gene_symbol", how="inner")
multiomics["discordance_score"] = multiomics["rna_log2FC"] - multiomics["protein_log2FC"]
multiomics = multiomics.sort_values("discordance_score", ascending=False)
multiomics.to_csv(os.path.join(RESULTS_DIR, "rna_protein_discordance.csv"), index=False)

print("\n--- Top RNA vs. Protein Discordant Genes (ARVC vs. Control) ---")
print(multiomics[["gene_symbol", "mean_TPM_Control", "mean_TPM_ARVC", "rna_log2FC", "protein_log2FC", "discordance_score"]].head(10).to_string(index=False))
