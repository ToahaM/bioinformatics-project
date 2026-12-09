import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

os.makedirs("results/figures", exist_ok=True)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

# --- Figure 1: DESeq2 Volcano Plot + fgsea Pathway NES ---
de = pd.read_csv("results/deseq2_full_results.csv").dropna(subset=["padj", "log2FoldChange"])
de["neg_log10_padj"] = -np.log10(de["padj"].clip(lower=1e-300))
fg = pd.read_csv("results/fgsea_arvc_pathways.csv").sort_values("NES")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4), gridspec_kw={"width_ratios": [1.15, 1]})

# Panel A: Volcano
sig_up = (de["padj"] < 0.05) & (de["log2FoldChange"] > 1)
sig_dn = (de["padj"] < 0.05) & (de["log2FoldChange"] < -1)
ns = ~(sig_up | sig_dn)

ax1.scatter(de.loc[ns, "log2FoldChange"], de.loc[ns, "neg_log10_padj"], c="#B0B8C1", s=10, alpha=0.45, label="NS")
ax1.scatter(de.loc[sig_up, "log2FoldChange"], de.loc[sig_up, "neg_log10_padj"], c="#D95F02", s=14, alpha=0.75, label="Up in ARVC (padj<0.05)")
ax1.scatter(de.loc[sig_dn, "log2FoldChange"], de.loc[sig_dn, "neg_log10_padj"], c="#1B9E77", s=14, alpha=0.75, label="Down in ARVC (padj<0.05)")
ax1.axhline(-np.log10(0.05), color="#444444", linestyle="--", linewidth=0.9)
ax1.axvline(1, color="#444444", linestyle=":", linewidth=0.9)
ax1.axvline(-1, color="#444444", linestyle=":", linewidth=0.9)

volcano_offsets = {
    "NPPA": (-36, -12),
    "DSP": (6, 4),
    "JUP": (-26, 5),
    "SCN5A": (-38, 4),
    "PKP2": (-32, -8),
    "GJA1": (6, 4)
}
for _, r in de[de["gene_symbol"].isin(volcano_offsets.keys())].iterrows():
    g = r["gene_symbol"]
    ax1.scatter(r["log2FoldChange"], r["neg_log10_padj"], c="#111111", s=38, zorder=5)
    ax1.annotate(g, (r["log2FoldChange"], r["neg_log10_padj"]),
                 xytext=volcano_offsets[g], textcoords="offset points", fontweight="bold", fontsize=9)

ax1.set_title("A. Right-Ventricle Differential Expression (ARVC vs. Control)", fontweight="bold")
ax1.set_xlabel("RNA log2 Fold Change (DESeq2)")
ax1.set_ylabel("-log10 Adjusted P-value (FDR)")
ax1.legend(frameon=False, loc="upper left", fontsize=8.5)

# Panel B: fgsea NES with widened x-limits so FDR labels never touch y-axis
colors = ["#D95F02" if x > 0 else "#1B9E77" for x in fg["NES"]]
labels = [p.replace("_", " ") for p in fg["pathway"]]
bars = ax2.barh(labels, fg["NES"], color=colors, height=0.56)
ax2.axvline(0, color="#222222", linewidth=0.9)
for bar, padj in zip(bars, fg["padj"]):
    w = bar.get_width()
    offset = 0.10 if w >= 0 else -0.10
    ha = "left" if w >= 0 else "right"
    ax2.text(w + offset, bar.get_y() + bar.get_height()/2, f"FDR={padj:.1e}", va="center", ha=ha, fontsize=8.5)

ax2.set_xlim(-3.7, 3.7)
ax2.set_title("B. ARVC Hallmark Pathway Enrichment (fgsea)", fontweight="bold")
ax2.set_xlabel("Normalized Enrichment Score (NES)")

plt.tight_layout()
plt.savefig("results/figures/arvc_volcano_and_fgsea.png", dpi=300)
plt.close()

# --- Figure 2: Multi-Omics RNA vs. Protein Discordance ---
mo = pd.read_csv("results/rna_protein_discordance.csv")
scatter_offsets = {
    "NPPA": (-36, -12),
    "PLN": (7, 4),
    "CTNNA3": (7, 4),
    "GJA1": (8, -6),
    "PKP2": (7, -11),
    "DSG2": (-10, 8),
    "SCN5A": (-42, 4),
    "DSP": (-34, -2),
    "DSC2": (-36, -11),
    "JUP": (-26, -13)
}

fig, ax = plt.subplots(figsize=(8.0, 6.4))
ax.scatter(mo["rna_log2FC"], mo["protein_log2FC"], c="#9AA5B1", s=12, alpha=0.35, label="All merged genes (n = 5,675)")
ax.axhline(0, color="#555555", linestyle="--", linewidth=0.8)
ax.axvline(0, color="#555555", linestyle="--", linewidth=0.8)

sub = mo[mo["gene_symbol"].isin(scatter_offsets.keys())]
ax.scatter(sub["rna_log2FC"], sub["protein_log2FC"], c="#D95F02", edgecolor="black", s=55, zorder=5, label="Intercalated Disc / Stress Panel")
for _, r in sub.iterrows():
    g = r["gene_symbol"]
    ax.annotate(g, (r["rna_log2FC"], r["protein_log2FC"]),
                xytext=scatter_offsets[g], textcoords="offset points", fontweight="bold", fontsize=8.5,
                arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))

ax.set_title("Multi-Omics Comparison: RNA-seq vs. PRIDE PXD025523 Proteomics", fontweight="bold")
ax.set_xlabel("mRNA log2 Fold Change (ARVC vs. Control)")
ax.set_ylabel("Protein log2 Fold Change (ARVC vs. Control)")
ax.legend(frameon=False, loc="upper left")

plt.tight_layout()
plt.savefig("results/figures/arvc_multiomics_discordance.png", dpi=300)
plt.close()
print("Regenerated clean non-overlapping figures!")
