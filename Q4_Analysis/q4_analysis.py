import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial.distance import pdist, squareform

here = os.path.dirname(os.path.abspath(__file__))
src = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(here, "..", "Q3_SPINGO")
out = os.path.join(here, "Q4_results"); os.makedirs(out, exist_ok=True)

NEEDED = ["genus_raw_counts.csv", "species_raw_counts.csv",
          "genus_relative_abundance_TSS.csv", "species_relative_abundance_TSS.csv"]

def find(fname):
    direct = os.path.join(src, fname)
    if os.path.isfile(direct):
        return direct
    for root, _, files in os.walk(src):
        if fname in files:
            return os.path.join(root, fname)
    sys.exit(f"ERROR: could not find '{fname}' under:\n  {src}\n"
             "Check that Q3_SPINGO sits in the same Q4_Analysis folder, "
             "or pass its path: python3 q4_analysis.py <path_to_Q3_SPINGO>")

if not os.path.isdir(src):
    sys.exit(f"ERROR: Q3 folder not found: {src}")
print("Reading Q3 tables from:", src)
print("Writing results to    :", out)

# load (drop the Mean/SD columns that Q3 appended) 
def load(f):
    d = pd.read_csv(find(f), index_col=0)
    return d.drop(columns=[c for c in ("Mean", "SD") if c in d.columns])
gc, sc = load(NEEDED[0]), load(NEEDED[1])
gr, sr = load(NEEDED[2]), load(NEEDED[3])
samples = list(gr.columns)
short = [s.replace("SRR149192", "S") for s in samples]   # S35 ... S46

def top_plus_other(rel, n=10):
    top = rel.mean(axis=1).nlargest(n).index
    t = rel.loc[top].copy(); t.loc["Other"] = rel.drop(top).sum()
    return t

# stacked bars per sample: genus vs species side by side
fig, ax = plt.subplots(1, 2, figsize=(16, 6))
for a, rel, lvl in zip(ax, (gr, sr), ("Genus", "Species")):
    t = top_plus_other(rel, 10)
    colors = list(sns.color_palette("tab10", 10)) + [(0.8, 0.8, 0.8)]
    t.T.set_axis(short, axis=0).plot(kind="bar", stacked=True, ax=a, color=colors, width=0.85)
    a.set_title(f"{lvl}-level composition (top 10 + Other)"); a.set_ylabel("Relative abundance (%)")
    a.set_xlabel(""); a.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=7)
    a.tick_params(axis="x", rotation=0)
plt.tight_layout(); plt.savefig(f"{out}/fig1_stacked_genus_vs_species.png", dpi=200); plt.close()

# heatmaps of top 15 taxa (log10 scale so rare taxa stay visible) 
fig, ax = plt.subplots(1, 2, figsize=(16, 6))
for a, rel, lvl in zip(ax, (gr, sr), ("Genus", "Species")):
    top = rel.mean(axis=1).nlargest(15).index
    h = np.log10(rel.loc[top] + 0.01); h.columns = short
    sns.heatmap(h, ax=a, cmap="viridis", cbar_kws={"label": "log10(% + 0.01)"})
    a.set_title(f"Top 15 taxa across samples ({lvl} level)")
plt.tight_layout(); plt.savefig(f"{out}/fig2_heatmaps_top15.png", dpi=200); plt.close()

# Bray-Curtis dissimilarity + clustering + alpha diversity 
def alpha(counts):
    rel = counts / counts.sum()
    return pd.DataFrame({
        "richness": (counts > 0).sum(),
        "shannon": -(rel.replace(0, np.nan) * np.log(rel.replace(0, np.nan))).sum(),
        "total_reads": counts.sum()})
ad = alpha(gc).add_prefix("genus_").join(alpha(sc).add_prefix("species_"))
ad.to_csv(f"{out}/table_alpha_diversity.csv")

fig, ax = plt.subplots(1, 2, figsize=(14, 5))
for a, rel, lvl in zip(ax, (gr, sr), ("Genus", "Species")):
    bc = pd.DataFrame(squareform(pdist(rel.T.values, "braycurtis")), index=short, columns=short)
    bc.to_csv(f"{out}/table_braycurtis_{lvl.lower()}.csv")
    sns.heatmap(bc, ax=a, cmap="magma_r", annot=True, fmt=".2f", annot_kws={"size": 6},
                cbar_kws={"label": "Bray-Curtis"})
    a.set_title(f"Sample dissimilarity ({lvl})")
plt.tight_layout(); plt.savefig(f"{out}/fig3_braycurtis.png", dpi=200); plt.close()

# prevalence / core / unique taxa 
def prevalence(rel, counts, thr=0.1):
    p = pd.DataFrame({"n_samples_detected": (rel > 0).sum(axis=1),
                      "n_samples_above_%.1f%%" % thr: (rel > thr).sum(axis=1),
                      "mean_%": rel.mean(axis=1), "max_%": rel.max(axis=1),
                      "sample_of_max": rel.idxmax(axis=1)})
    return p.sort_values("mean_%", ascending=False)
pg, ps = prevalence(gr, gc), prevalence(sr, sc)
pg.to_csv(f"{out}/table_genus_prevalence.csv"); ps.to_csv(f"{out}/table_species_prevalence.csv")
core_g = pg[pg["n_samples_detected"] == 12]; core_s = ps[ps["n_samples_detected"] == 12]
core_g.to_csv(f"{out}/table_core_genera.csv"); core_s.to_csv(f"{out}/table_core_species.csv")

# taxa detected in exactly ONE sample (use a >0.1% floor to avoid single-read noise)
def unique(rel, floor=0.1):
    m = rel > 0
    only1 = m.sum(axis=1) == 1
    u = rel[only1].copy()
    u["sample"] = u.idxmax(axis=1); u["abundance_%"] = u.drop(columns="sample").max(axis=1)
    return u[["sample", "abundance_%"]].query("`abundance_%` >= @floor").sort_values("abundance_%", ascending=False)
ug, us = unique(gr), unique(sr)
ug.to_csv(f"{out}/table_unique_genera.csv"); us.to_csv(f"{out}/table_unique_species.csv")

# dominant taxon per sample 
dom = pd.DataFrame({"dominant_genus": gr.idxmax(), "genus_%": gr.max().round(1),
                    "dominant_species": sr.idxmax(), "species_%": sr.max().round(1)})
dom.to_csv(f"{out}/table_dominant_per_sample.csv")

# how much does species-level resolution add? 
# share of each genus's abundance explained by its top species; unresolved calls
sr2 = sr.copy(); sr2["genus"] = [i.split("_")[0] for i in sr2.index]
gsum = sr2.groupby("genus")[samples].sum()
cmp = pd.DataFrame({"n_genera": [(gr.sum(axis=1) > 0).sum()],
                    "n_species": [(sr.sum(axis=1) > 0).sum()],
                    "top20_share_genus_%": [gr.mean(axis=1).nlargest(20).sum()],
                    "top20_share_species_%": [sr.mean(axis=1).nlargest(20).sum()]})
cmp.to_csv(f"{out}/table_genus_vs_species_summary.csv", index=False)

# CV of top genera: stable vs variable 
cv = (gr.std(axis=1) / gr.mean(axis=1)).loc[gr.mean(axis=1).nlargest(10).index].round(2)
cv.to_csv(f"{out}/table_top10_genus_CV.csv", header=["CV"])

# console summary
pd.set_option("display.width", 200, "display.max_columns", 30)
print("\n== Alpha diversity ==\n", ad.round(2))
print("\n== Dominant taxa per sample ==\n", dom)
print("\n== Summary ==\n", cmp.round(2))
print("\n== Core genera (all 12 samples): %d ==\n" % len(core_g), core_g.head(15).round(2))
print("\n== Core species (all 12 samples): %d ==\n" % len(core_s), core_s.head(15).round(2))
print("\n== Unique genera (single sample, >=0.1%%) ==\n", ug.round(2).head(10))
print("\n== Unique species (single sample, >=0.1%%) ==\n", us.round(2).head(10))
print("\n== CV top 10 genera ==\n", cv)