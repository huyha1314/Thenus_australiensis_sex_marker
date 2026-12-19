#!/usr/bin/env python3
"""Build publication-grade, MDPI-compliant Figure 2 (Panels A-E) AND 6-panel Figure S6 (F1-F3, M1-M3) for Paper 1 (IJMS v10):
  A, B: Individual diploid GenomeScope v2.0 (k=33, p=2) spectra for representative Female (F1) and Male (M1)
        overlaying the EXACT GenomeScope 2.0 negative-binomial parametric curves (full model, unique sequence, errors),
        standardized X (0-110) and Y (0-11.5 x 10^8) axes, unobstructed 1x-4x peak labels above frame, and Fit %.
  C:    Exact 4-database Venn diagram (KEGG, NR, Swiss-Prot, InterPro) on 10.polished (23,738 isoforms).
  D, E: COG functional category barplot (24 categories; 16,814 assignments across 15,210 unique isoforms) + 3-col legend.
"""
import os
import re
import textwrap
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as patches

GS_ROOT = "/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/genomescope_indiv"
ANN_TSV = "/mnt/12T/lobster_project/ncbi_decontam/out/release_v10/figshare_upload/Thenus_australiensis_v10_functional_annotation.tsv.gz"
COG_TAB = "/mnt/12T/lobster_project/ncbi_decontam/out/cog-24.fun.tab"
OUT_PREFIX = "/mnt/12T/lobster_project/paper1_ijms_draft/figures/Figure_2"
OUT_S6 = "/mnt/12T/lobster_project/Thenus_australiensis_sex_marker/Figures/FigS6/FigS6"


def parse_gs2_summary(gs_dir, sample_id):
    sum_p = os.path.join(gs_dir, f"{sample_id}_k33_summary.txt")
    mod_p = os.path.join(gs_dir, f"{sample_id}_k33_model.txt")
    txt = open(sum_p).read()
    mtxt = open(mod_p).read()
    def get_pair(label):
        m = re.search(rf"{re.escape(label)}\s+([0-9.,]+)\s*(?:bp|%)?\s+([0-9.,]+)\s*(?:bp|%)?", txt)
        if not m:
            return np.nan, np.nan
        a, b = float(m.group(1).replace(",", "")), float(m.group(2).replace(",", ""))
        return 0.5 * (a + b), b
    hap, _ = get_pair("Genome Haploid Length")
    uniq, _ = get_pair("Genome Unique Length")
    err, _ = get_pair("Read Error Rate")
    _, fit_max = get_pair("Model Fit")
    het = float(re.search(r"^r1\s+([0-9.eE+-]+)", mtxt, re.M).group(1)) * 100.0
    kcov = float(re.search(r"^kmercov\s+([0-9.eE+-]+)", mtxt, re.M).group(1))
    return {
        "hap_gbp": hap / 1e9,
        "uniq_mbp": uniq / 1e6,
        "uniq_pct": 100.0 * uniq / hap,
        "het_pct": het,
        "err_pct": err,
        "fit_max": fit_max,
        "kcov": kcov,
    }


def plot_kmer_panel(ax, curve_tsv, stats, sex_label, indiv_id, sex_mean_str, tag, color_bar,
                    max_x=110, max_y=11.5, show_legend=True):
    df = pd.read_csv(curve_tsv, sep="\t")
    sub = df[(df["cov"] >= 1) & (df["cov"] <= max_x)].copy()
    sub["obs_8"] = sub["obs"] / 1e8
    sub["full_8"] = sub["full_model"] / 1e8
    sub["uniq_8"] = sub["unique_seq"] / 1e8
    sub["err_8"] = sub["errors"] / 1e8

    kcov = stats["kcov"]

    # 1. Observed k-mer histogram bars
    ax.bar(sub["cov"], sub["obs_8"], width=0.80, color=color_bar, alpha=0.55, edgecolor="none",
           label="Observed k-mers", zorder=2)

    # 2. Vertical dashed k-mer peaks (1x-4x) with unobstructed labels cleanly ABOVE top axis
    for mult, lbl in [(1, "1×"), (2, "2×"), (3, "3×"), (4, "4×")]:
        xp = mult * kcov
        if xp < max_x - 3:
            ax.axvline(xp, color="#666666", ls="--", lw=0.85, alpha=0.75, zorder=1)
            ax.text(xp, max_y * 1.012, lbl, ha="center", va="bottom", fontsize=7.8,
                    color="#333333", fontweight="bold", clip_on=False)

    # 3. Exact GenomeScope 2.0 negative-binomial parametric curves
    ax.plot(sub["cov"], sub["full_8"], color="#111111", lw=2.0, label="Full model", zorder=4)
    ax.plot(sub["cov"], sub["uniq_8"], color="#009E73", lw=1.7, ls="--", label="Unique sequence", zorder=5)
    err_sub = sub.dropna(subset=["err_8"])
    if len(err_sub):
        ax.plot(err_sub["cov"], err_sub["err_8"], color="#C0392B", lw=1.8, label="Errors", zorder=6)

    ax.set_xlim(0, max_x)
    ax.set_ylim(0, max_y)
    ax.set_xlabel("k-mer Coverage (×)", fontsize=9.8, fontweight="bold")
    ax.set_ylabel("Coverage × Frequency (× 10⁸)", fontsize=9.8, fontweight="bold")
    ax.set_title(f"{sex_label} ({indiv_id}; k = 33, p = 2)", fontsize=11.0, fontweight="bold", pad=17)
    ax.grid(axis="y", color="#E8E8E8", lw=0.7, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    lines = [
        f"{indiv_id}: {stats['hap_gbp']:.2f} Gbp | Het: {stats['het_pct']:.2f}%",
        f"Uniq: {stats['uniq_pct']:.1f}% | Err: {stats['err_pct']:.3f}% | Fit: {stats['fit_max']:.1f}%",
    ]
    if sex_mean_str:
        lines.append(sex_mean_str)
    box_txt = "\n".join(lines)
    ax.text(0.985, 0.96, box_txt, transform=ax.transAxes, ha="right", va="top", fontsize=7.5,
            color="#111111", linespacing=1.30,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#94A3B8", lw=0.85), zorder=7)
    if show_legend:
        y_leg = 0.65 if sex_mean_str else 0.72
        ax.legend(loc="upper right", bbox_to_anchor=(0.985, y_leg), frameon=True,
                  facecolor="white", edgecolor="#CCCCCC", fontsize=7.8, framealpha=0.95)
    if tag:
        ax.text(-0.12, 1.09, tag, transform=ax.transAxes, fontsize=17, fontweight="bold", va="bottom", ha="left")


def draw_venn4(ax, counts):
    ax.set_xlim(-2.35, 2.35)
    ax.set_ylim(-1.62, 1.75)
    ax.set_aspect("equal")
    ax.axis("off")

    ellipses = [
        ((-0.55, -0.10), 2.55, 1.25, -40, "#56B4E9", "KEGG\n(10,863)", (-1.85, 0.95)),
        ((-0.20,  0.25), 2.55, 1.25, -40, "#009E73", "Swiss-Prot\n(11,873)", (-0.95, 1.48)),
        (( 0.20,  0.25), 2.55, 1.25,  40, "#CC79A7", "InterPro\n(15,356)", ( 0.95, 1.48)),
        (( 0.55, -0.10), 2.55, 1.25,  40, "#E69F00", "NCBI NR\n(18,657)", ( 1.85, 0.95)),
    ]
    for (cx, cy), w, h, ang, col, lbl, (lx, ly) in ellipses:
        e = patches.Ellipse((cx, cy), w, h, angle=ang, facecolor=col, alpha=0.22, edgecolor="#222222", lw=1.4)
        ax.add_patch(e)
        ax.text(lx, ly, lbl, ha="center", va="center", fontsize=10.2, fontweight="bold", color="#111111")

    pos_map = {
        "KEGG":           (-1.38,  0.15),
        "SP":             (-0.68,  0.86),
        "IP":             ( 0.68,  0.86),
        "NR":             ( 1.38,  0.15),
        "KEGG+SP":        (-0.92,  0.48),
        "SP+IP":          ( 0.00,  0.72),
        "IP+NR":          ( 0.92,  0.48),
        "KEGG+NR":        ( 0.00, -0.92),
        "KEGG+IP":        (-0.84, -0.58),
        "SP+NR":          ( 0.84, -0.58),
        "KEGG+SP+IP":     (-0.42,  0.22),
        "SP+IP+NR":       ( 0.42,  0.22),
        "KEGG+IP+NR":     (-0.42, -0.46),
        "KEGG+SP+NR":     ( 0.42, -0.46),
        "KEGG+SP+IP+NR":  ( 0.00, -0.15),
    }
    for k, (x, y) in pos_map.items():
        val = counts.get(k, 0)
        fs = 11.2 if k == "KEGG+SP+IP+NR" else 9.2
        ax.text(x, y, f"{val:,}", ha="center", va="center", fontsize=fs, fontweight="bold",
                color="#000000" if val > 0 else "#666666")

    ax.text(0.50, 1.04, "Functional Annotation Overlap Across Four Databases (23,738 Isoforms)",
            transform=ax.transAxes, fontsize=11.0, fontweight="bold", va="bottom", ha="center")
    ax.text(0.50, -0.05,
            "4-DB Venn union = 18,759 (79.0%)  |  4-DB core = 9,171 (38.6%)  |  +9 COG/GO/Pfam-only = 18,768 total annotated (79.1%)",
            transform=ax.transAxes, ha="center", va="top", fontsize=8.6, fontweight="bold", color="#1E3A5F",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F1F5F9", edgecolor="#94A3B8", lw=0.8))


def main():
    indiv = {s: parse_gs2_summary(os.path.join(GS_ROOT, s, "gs2_k33"), s) for s in ["F1", "F2", "F3", "M1", "M2", "M3"]}

    f_len = [indiv[s]["hap_gbp"] for s in ["F1", "F2", "F3"]]
    f_het = [indiv[s]["het_pct"] for s in ["F1", "F2", "F3"]]
    m_len = [indiv[s]["hap_gbp"] for s in ["M1", "M2", "M3"]]
    m_het = [indiv[s]["het_pct"] for s in ["M1", "M2", "M3"]]

    f_str = f"Females (n=3): {np.mean(f_len):.2f} ± {np.std(f_len, ddof=1):.2f} Gbp | Het {np.mean(f_het):.2f} ± {np.std(f_het, ddof=1):.2f}%"
    m_str = f"Males (n=3): {np.mean(m_len):.2f} ± {np.std(m_len, ddof=1):.2f} Gbp | Het {np.mean(m_het):.2f} ± {np.std(m_het, ddof=1):.2f}%"

    # 1. Load 23,738-row functional annotation table
    df = pd.read_csv(ANN_TSV, sep="\t", dtype=str).fillna("-")
    def sset(col):
        return set(df.loc[(df[col] != "-") & (df[col] != ""), "Gene_ID"])
    kg, sp_s, ip, nr = sset("KEGG_ko"), sset("SwissProt_Hit_ID"), sset("InterPro_Acc"), sset("NR_Hit_ID")
    sets = [("KEGG", kg), ("SP", sp_s), ("IP", ip), ("NR", nr)]
    venn_counts = {}
    for mask in range(1, 16):
        inc = [st for bit, (_, st) in enumerate(sets) if (mask >> bit) & 1]
        exc = [st for bit, (_, st) in enumerate(sets) if not ((mask >> bit) & 1)]
        res = set.intersection(*inc)
        for e in exc:
            res = res - e
        venn_counts["+".join([n for bit, (n, _) in enumerate(sets) if (mask >> bit) & 1])] = len(res)

    cog_raw = df.loc[(df["COG_category"] != "-") & (df["COG_category"] != ""), "COG_category"]
    cog_c = Counter()
    for s in cog_raw:
        for ch in s.strip():
            if ch.isalpha():
                cog_c[ch] += 1
    total_cog_assign = sum(cog_c.values())
    print(f"COG unique isoforms = {len(cog_raw):,} | total COG category assignments = {total_cog_assign:,}")

    cog_key = pd.read_csv(COG_TAB, sep="\t", comment="#", header=None,
                          names=["Category", "FunctionalGroup", "ColorHex", "Description"])
    cog_df = pd.DataFrame([{"Category": k, "Count": v} for k, v in cog_c.items()]).merge(cog_key, on="Category", how="inner")

    def macro_group(cat):
        if cat in ("D", "Y", "V", "T", "M", "N", "Z", "W", "U", "O"):
            return "Cellular processes and signaling"
        if cat in ("J", "A", "K", "L", "B"):
            return "Information storage and processing"
        if cat in ("C", "G", "E", "F", "H", "I", "P", "Q"):
            return "Metabolism"
        return "Poorly characterized"

    group_order = [
        "Cellular processes and signaling",
        "Information storage and processing",
        "Metabolism",
        "Poorly characterized",
    ]
    group_colors = {
        "Cellular processes and signaling": "#66C2A5",
        "Information storage and processing": "#FC8D62",
        "Metabolism": "#8DA0CB",
        "Poorly characterized": "#E78AC3",
    }
    cog_df["Group"] = cog_df["Category"].map(macro_group)
    cog_df["GroupRank"] = cog_df["Group"].map({g: i for i, g in enumerate(group_order)})
    cog_df = cog_df.sort_values(["GroupRank", "Count"], ascending=[True, True]).reset_index(drop=True)

    # 2. Compose Main Figure 2 (exact GenomeScope2 parametric curves in A & B)
    fig = plt.figure(figsize=(13.2, 16.8), facecolor="white")
    gs = gridspec.GridSpec(4, 2, height_ratios=[1.18, 1.34, 1.15, 0.90],
                           hspace=0.40, wspace=0.22, left=0.07, right=0.97, top=0.955, bottom=0.025)

    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    plot_kmer_panel(axA, os.path.join(GS_ROOT, "F1", "gs2_k33", "F1_k33_curves.tsv"),
                    indiv["F1"], "Female", "F1", f_str, "A", "#E69F00", max_x=110, max_y=11.5)
    plot_kmer_panel(axB, os.path.join(GS_ROOT, "M1", "gs2_k33", "M1_k33_curves.tsv"),
                    indiv["M1"], "Male", "M1", m_str, "B", "#56B4E9", max_x=110, max_y=11.5)

    axC = fig.add_subplot(gs[1, :])
    draw_venn4(axC, venn_counts)
    fig.text(0.020, 0.700, "C", fontsize=17, fontweight="bold", va="bottom", ha="left")

    axD = fig.add_subplot(gs[2, :])
    xs = np.arange(len(cog_df))
    colors = [group_colors[g] for g in cog_df["Group"]]
    axD.bar(xs, cog_df["Count"], color=colors, edgecolor="#222222", lw=0.7, zorder=3)
    for i, cnt in enumerate(cog_df["Count"]):
        axD.text(i, cnt + 65, f"{cnt:,}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    axD.set_xticks(xs)
    axD.set_xticklabels(cog_df["Category"], fontsize=9.6, fontweight="bold")
    axD.set_xlim(-0.7, len(cog_df) - 0.3)
    axD.set_ylim(0, cog_df["Count"].max() * 1.18)
    axD.set_xlabel("COG Functional Category", fontsize=10.2, fontweight="bold")
    axD.set_ylabel("Annotated Isoforms (n)", fontsize=10.2, fontweight="bold")
    axD.grid(axis="y", color="#E8E8E8", lw=0.7, zorder=0)
    axD.spines["top"].set_visible(False)
    axD.spines["right"].set_visible(False)
    handles = [patches.Patch(facecolor=group_colors[g], edgecolor="#222222", lw=0.7, label=g) for g in group_order]
    axD.legend(handles=handles, loc="upper left", ncol=2, frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.8)
    axD.text(-0.055, 1.05, "D", transform=axD.transAxes, fontsize=17, fontweight="bold", va="bottom", ha="left")
    axD.text(0.0, 1.05, f"COG Functional Category Distribution ({total_cog_assign:,} Assignments Across {len(cog_raw):,} Unique Isoforms)",
             transform=axD.transAxes, fontsize=10.7, fontweight="bold", va="bottom", ha="left")

    axE = fig.add_subplot(gs[3, :])
    axE.axis("off")
    axE.set_xlim(0, 1)
    axE.set_ylim(0, 1)
    axE.text(-0.055, 0.98, "E", transform=axE.transAxes, fontsize=17, fontweight="bold", va="top", ha="left")
    cog_leg = cog_df.sort_values(["GroupRank", "Category"]).reset_index(drop=True)
    n_rows = int(np.ceil(len(cog_leg) / 3.0))
    col_x = [0.00, 0.34, 0.68]
    for idx, row in cog_leg.iterrows():
        col = idx // n_rows
        r = idx % n_rows
        y = 0.92 - r * (0.90 / max(n_rows - 1, 1))
        wrapped = textwrap.fill(f"[{row['Category']}] {row['Description']}", width=42)
        axE.text(col_x[col], y, wrapped, ha="left", va="center", fontsize=7.6, color="#222222", linespacing=1.05)

    fig.savefig(f"{OUT_PREFIX}.png", dpi=350, bbox_inches="tight", pad_inches=0.18, facecolor="white")
    fig.savefig(f"{OUT_PREFIX}.pdf", bbox_inches="tight", pad_inches=0.18, facecolor="white")
    plt.close()
    print("Saved parametric Figure_2.png & Figure_2.pdf!")

    # 3. Build NEW 6-panel Supplementary Figure S6 (F1-F3 top, M1-M3 bottom)
    os.makedirs(os.path.dirname(OUT_S6), exist_ok=True)
    fig6, axes = plt.subplots(2, 3, figsize=(16.0, 8.8), facecolor="white")
    plt.subplots_adjust(hspace=0.38, wspace=0.22, left=0.05, right=0.98, top=0.92, bottom=0.07)
    tags = [["A", "B", "C"], ["D", "E", "F"]]
    layout = [("Female", ["F1", "F2", "F3"], "#E69F00"), ("Male", ["M1", "M2", "M3"], "#56B4E9")]
    for r_i, (sex_lbl, slist, cbar) in enumerate(layout):
        for c_i, s in enumerate(slist):
            ax = axes[r_i, c_i]
            plot_kmer_panel(ax, os.path.join(GS_ROOT, s, "gs2_k33", f"{s}_k33_curves.tsv"),
                            indiv[s], sex_lbl, s, None, tags[r_i][c_i], cbar,
                            max_x=110, max_y=11.5, show_legend=(c_i == 2))
            if c_i > 0:
                ax.set_ylabel("")
    fig6.savefig(f"{OUT_S6}.png", dpi=350, bbox_inches="tight", pad_inches=0.18, facecolor="white")
    fig6.savefig(f"{OUT_S6}.pdf", bbox_inches="tight", pad_inches=0.18, facecolor="white")
    plt.close()
    print("Saved 6-panel Figure_S6.png & Figure_S6.pdf!")


if __name__ == "__main__":
    main()
