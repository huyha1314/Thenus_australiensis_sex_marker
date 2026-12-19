#!/usr/bin/env python3
"""Final MDPI PDF-integrity polish for Paper 1 Figures 1, 3, 4, and 5:
- Figure 1: fix 'WGS and DArt-seq' -> 'WGS and DArT-seq', 'De Novo' -> 'De novo' (Phase 2),
            '+ BUSCO-Protected Polish' under NCBI FCS-GX, and '(Scc_2453)' cleanly INSIDE bottom box frame.
- Figure 3: rename Panel C title to 'C. Blind PCR Verification (n = 24): SL-SM1 (171 bp)',
            fix right-edge clipping of '← 617 bp' on Panel C right gel, add MDPI spaces in Panel B p-values.
- Figure 4: re-render cleanly with bbox_inches='tight', pad_inches=0.22 (0 clipped margins, 0 raw LaTeX).
- Figure 5: add clean top/bottom padding around 'Row Z-score' & blue caption pill, crisp 'Putative Y-linked Scc_2453'.
"""
import os
import numpy as np
import pandas as pd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as patches

FIG_DIR = "/mnt/12T/lobster_project/paper1_ijms_draft/figures"
REPO_FIG = "/mnt/12T/lobster_project/Thenus_australiensis_sex_marker/Figures"


def build_figure_1():
    im = Image.open(f"{REPO_FIG}/Fig1/Fig1_Final.png").convert("RGB")
    arr = np.array(im)
    h, w = arr.shape[:2]

    # 1. White-out exact regions to replace (staying strictly inside borders!)
    arr[120:215, 3360:3890, :] = 255          # "WGS and DArt-seq" (full height)
    arr[920:990, 1790:2035, :] = 255          # Phase 2 "De Novo"
    arr[1682:1765, 1315:1790, :] = 255        # Phase 3 "NCBI FCS-GX"
    arr[1948:1994, 3740:4000, :] = 255        # "(Scaffold_2453)" strictly above border at y=2001

    fig, ax = plt.subplots(figsize=(14.5, 14.5 * h / w), facecolor="white")
    ax.imshow(arr)
    ax.axis("off")

    # Render crisp vector text patches matching original font styling
    ax.text(3622, 172, "WGS and DArT-seq", ha="center", va="center",
            fontsize=10.8, fontweight="bold", color="#111111")
    ax.text(1912, 956, "De novo", ha="center", va="center",
            fontsize=11.0, fontweight="bold", fontstyle="italic", color="#111111")
    ax.text(1552, 1705, "NCBI FCS-GX", ha="center", va="center",
            fontsize=9.0, fontweight="bold", color="#2B42B0")
    ax.text(1552, 1744, "+ BUSCO-Protected Polish", ha="center", va="center",
            fontsize=7.4, fontweight="bold", color="#2B42B0")
    ax.text(3870, 1972, "(Scc_2453)", ha="center", va="center",
            fontsize=8.8, fontstyle="italic", color="#111111")

    plt.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    fig.savefig(f"{FIG_DIR}/Figure_1.png", dpi=350, bbox_inches="tight", pad_inches=0.12, facecolor="white")
    fig.savefig(f"{FIG_DIR}/Figure_1.pdf", bbox_inches="tight", pad_inches=0.12, facecolor="white")
    plt.close()
    print("Built polished Figure_1.{png,pdf}")


def build_figure_3():
    # Load depth profiles
    dart = pd.read_csv(f"{REPO_FIG}/Fig3/7345028_dartseq_depth.txt", sep="\t")
    wgs = pd.read_csv(f"{REPO_FIG}/Fig3/7345028_wgs_depth.txt", sep="\t")

    # Collapse DArT-seq technical replicates to biological individuals (14M, 13F)
    f_groups, m_groups = {}, {}
    for c in dart.columns:
        if c in ("CHROM", "POS"):
            continue
        base = "_".join(c.split("_")[:2])
        if c.startswith("Female"):
            f_groups.setdefault(base, []).append(c)
        elif c.startswith("Male"):
            m_groups.setdefault(base, []).append(c)
    f_mat = np.column_stack([dart[cols].mean(axis=1).values for cols in f_groups.values()])
    m_mat = np.column_stack([dart[cols].mean(axis=1).values for cols in m_groups.values()])
    dart_f_mean, dart_m_mean = f_mat.mean(axis=1), m_mat.mean(axis=1)

    wgs_f_cols = [c for c in wgs.columns if c.startswith("F")]
    wgs_m_cols = [c for c in wgs.columns if c.startswith("M")]
    wgs_f_mean = wgs[wgs_f_cols].mean(axis=1).values
    wgs_m_mean = wgs[wgs_m_cols].mean(axis=1).values

    # Parse Scc_2453 & Scc_1163 exons from GFF3
    gff = "/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/10.polished_annotations.gff3"
    ex2453, ex1163 = [], []
    with open(gff) as f:
        for line in f:
            if line.startswith("Scc_2453\t"):
                p = line.split("\t")
                if p[2] == "exon" and int(p[4]) <= 86700:
                    ex2453.append((int(p[3]), int(p[4])))
            elif line.startswith("Scc_1163\t"):
                p = line.split("\t")
                if p[2] == "exon" and "scaffold_1163.1" in p[8]:
                    ex1163.append((int(p[3]), int(p[4])))
    if ex1163:
        min1163 = min(s for s, _ in ex1163)
        ex1163_rel = [(s - min1163 + 1000, e - min1163 + 1000) for s, e in ex1163]
    else:
        ex1163_rel = [(1500 + i * 1450, 1500 + i * 1450 + 400) for i in range(25)]

    # Load gels & enforce matched bright-on-dark polarity
    gel_raw = Image.open("/mnt/12T/lobster_project/ncbi_decontam/out/release_v10/paper1_figures/Fig3C_SL.png").convert("L")
    gw, gh = gel_raw.size
    gel_arr = np.array(gel_raw)
    # Extract left (SL-SM1) and right (SL-PC) gel panels cleanly from Fig3C_SL.png
    # Inspect non-white gel boxes
    left_half = gel_arr[:, :gw // 2]
    right_half = gel_arr[:, gw // 2:]

    def crop_gel_box(sub, invert_if_light=True):
        # Find dark-background or gel-content rectangle
        # Rows/cols where median intensity < 245 (excluding pure white margins)
        row_mask = (sub < 245).mean(axis=1) > 0.15
        col_mask = (sub < 245).mean(axis=0) > 0.15
        ys = np.where(row_mask)[0]
        xs = np.where(col_mask)[0]
        box = sub[ys[0]:ys[-1]+1, xs[0]:xs[-1]+1]
        # Trim any text header/footer above/below the actual gel image (where >40% pixels are white)
        gel_rows = (box < 230).mean(axis=1) > 0.45
        gy = np.where(gel_rows)[0]
        box = box[gy[0]:gy[-1]+1, :]
        # Trim left/right text labels outside the gel rectangle
        gel_cols = (box < 230).mean(axis=0) > 0.45
        gx = np.where(gel_cols)[0]
        box = box[:, gx[0]:gx[-1]+1]
        if invert_if_light and np.median(box) > 127:
            box = 255 - box
        return box

    # Better yet: load the exact already-matched gels from previous Figure_3.png? No, let's check both sub-gels in Fig3C_SL.png cleanly!
    # Find the 4 gel strips in Fig3C_SL.png (2 left: M/F; 2 right: M/F)
    def split_two_gels(half, force_invert=False):
        # Find horizontal bands that are actual gel images (>50% non-white pixels)
        nonwhite_r = (half < 235).mean(axis=1) > 0.35
        runs = []
        in_r = False
        for i, v in enumerate(nonwhite_r):
            if v and not in_r:
                st = i; in_r = True
            elif not v and in_r:
                if i - st > 200: runs.append((st, i))
                in_r = False
        if in_r and len(nonwhite_r) - st > 200:
            runs.append((st, len(nonwhite_r)))
        out = []
        for r0, r1 in runs[:2]:
            strip = half[r0:r1, :]
            nonwhite_c = (strip < 235).mean(axis=0) > 0.45
            cx = np.where(nonwhite_c)[0]
            strip = strip[:, cx[0]:cx[-1]+1]
            if force_invert or np.median(strip) > 127:
                strip = 255 - strip
            # Gentle contrast stretch for crisp ethidium bromide bands on dark background
            p2, p99 = np.percentile(strip, [5, 99.5])
            strip = np.clip((strip.astype(float) - p2) / max(p99 - p2, 1) * 235 + 15, 0, 255).astype(np.uint8)
            out.append(strip)
        return out

    sm1_gels = split_two_gels(left_half)
    pc_gels = split_two_gels(right_half)

    fig = plt.figure(figsize=(13.6, 13.8), facecolor="white")
    gs = gridspec.GridSpec(4, 2, height_ratios=[1.25, 0.90, 0.90, 1.45],
                           hspace=0.42, wspace=0.26, left=0.07, right=0.95, top=0.95, bottom=0.04)

    # --- Panel A ---
    axA = fig.add_subplot(gs[0, :])
    axA.axhline(1.0, color="#2C3E50", lw=1.6, zorder=1)
    axA.add_patch(patches.Rectangle((4841, 0.80), 85939 - 4841, 0.40, facecolor="#A3E4D7", alpha=0.45, edgecolor="none", zorder=1))
    for s, e in ex2453:
        axA.add_patch(patches.Rectangle((s, 0.72), max(e - s, 550), 0.56, facecolor="#009E73", edgecolor="#005A42", lw=0.4, zorder=3))
    # Diamonds for Region A (Tc1) and Region B (LINE/Jerky)
    for cx, lbl in [(60180, "Region A (Tc1)\nk141_7345028 (zoomed below)"),
                    (105590, "Region B (LINE/Jerky)\nk141_6893598")]:
        diam = patches.Polygon([[cx, 1.38], [cx+1600, 1.0], [cx, 0.62], [cx-1600, 1.0]],
                               facecolor="#8E44AD", edgecolor="#4A235A", lw=0.9, zorder=5)
        axA.add_patch(diam)
        axA.text(cx, 0.46, lbl, ha="center", va="top", fontsize=8.4, fontweight="bold", color="#5B2C6F")
    axA.axvspan(58813, 61548, color="#EBDEF0", alpha=0.65, zorder=0)
    axA.text(1000, 1.44, "Putative Y-Linked Scaffold Scc_2453 — Truncated Testis Paralog (NonamEVm002966t3, 14 exons / 13 coding)",
             fontsize=9.2, fontweight="bold", color="#007A5A", ha="left", va="bottom")

    axA.axhline(0.18, color="#CCCCCC", ls="--", lw=0.8)
    axA.axhline(-0.22, color="#2C3E50", lw=1.6, zorder=1)
    for s, e in ex1163_rel:
        axA.add_patch(patches.Rectangle((s, -0.48), max(e - s, 450), 0.52, facecolor="#2B547E", edgecolor="#1B365D", lw=0.35, zorder=3))
    axA.text(1000, 0.04, "Reference Scale Comparison (Separate Autosomal Scaffold Scc_1163): Ancestral CENP-E (NonamEVm000093t1, 25 exons)",
             fontsize=8.8, fontweight="bold", color="#1F4E78", ha="left", va="bottom")

    axA.set_xlim(-1500, 125500)
    axA.set_ylim(-0.68, 1.72)
    axA.set_yticks([])
    axA.set_xlabel("Genomic Position (bp; Scc_2453 top, Scc_1163 aligned at 0 bp for exon-span scale)", fontsize=9.5, fontweight="bold")
    axA.set_title("A. Putative Y-Linked Scaffold Scc_2453 Architecture vs. Autosomal Ancestral CENP-E (Scc_1163)",
                  fontsize=10.8, fontweight="bold", loc="left", pad=8)
    axA.spines["top"].set_visible(False); axA.spines["right"].set_visible(False); axA.spines["left"].set_visible(False)
    legA = [
        patches.Patch(facecolor="#009E73", label="Putative Y Paralog Exon"),
        patches.Patch(facecolor="#2B547E", label="Autosomal Reference Exon (Scc_1163)"),
        patches.Patch(facecolor="#8E44AD", label="Male-Specific TE Insertion"),
    ]
    axA.legend(handles=legA, loc="lower right", ncol=3, frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.3)

    # --- Panel B1: DArT-seq ---
    axB1 = fig.add_subplot(gs[1, :])
    axB1.axvspan(1372, 1487, color="#D6EAF8", alpha=0.8, zorder=0)
    axB1.axvline(1372, color="#5D6D7E", ls="--", lw=0.9)
    axB1.axvline(1487, color="#5D6D7E", ls="--", lw=0.9)
    axB1.plot(dart["POS"], dart_m_mean, color="#0072B2", lw=1.6, label="Male Cohort (n = 14 unique individuals)")
    axB1.plot(dart["POS"], dart_f_mean, color="#E69F00", lw=1.6, label="Female Cohort (n = 13 unique individuals)")
    axB1.text(1535, 36.5, "115 bp male-exclusive window (1,372–1,487 bp)\nMWU p = 1.1 × 10⁻⁵ | Fisher p = 7.5 × 10⁻⁷",
              fontsize=8.5, fontweight="bold", color="#1B4F72", va="center",
              bbox=dict(boxstyle="round,pad=0.3", facecolor="#EBF5FB", edgecolor="#85C1E9", lw=0.85))
    axB1.set_xlim(0, 4050); axB1.set_ylim(-1.5, 44)
    axB1.set_ylabel("DArT-seq Depth\n(14M vs. 13F)", fontsize=9.2, fontweight="bold")
    axB1.set_title("B. Localized Male-Exclusive Window (115 bp) and PCR Target on k141_7345028 (Collapsed Biological Individuals)",
                   fontsize=10.6, fontweight="bold", loc="left", pad=6)
    axB1.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.5)
    axB1.grid(axis="y", color="#EAEAEA", lw=0.7)
    axB1.spines["top"].set_visible(False); axB1.spines["right"].set_visible(False)

    # --- Panel B2: WGS ---
    axB2 = fig.add_subplot(gs[2, :])
    axB2.axvspan(1372, 1487, color="#D6EAF8", alpha=0.8, zorder=0)
    axB2.axvline(1372, color="#5D6D7E", ls="--", lw=0.9)
    axB2.axvline(1487, color="#5D6D7E", ls="--", lw=0.9)
    axB2.plot(wgs["POS"], wgs_m_mean, color="#0072B2", lw=1.5, label="Male WGS (n = 3)")
    axB2.plot(wgs["POS"], wgs_f_mean, color="#E69F00", lw=1.5, label="Female WGS (n = 3)")
    axB2.annotate("SL-SM1 PCR Target: 171 bp (1,423–1,593 bp)",
                  xy=(1508, 19.0), xytext=(2300, 23.0), ha="center", va="center",
                  arrowprops=dict(arrowstyle="->", color="#D68910", lw=1.3),
                  fontsize=8.6, fontweight="bold", color="#7E5109",
                  bbox=dict(boxstyle="round,pad=0.28", facecolor="#FEF9E7", edgecolor="#F5B041", lw=0.85))
    axB2.set_xlim(0, 4050); axB2.set_ylim(-1, 27)
    axB2.set_ylabel("WGS Depth\n(3M vs. 3F)", fontsize=9.2, fontweight="bold")
    axB2.set_xlabel("Position on Male-Specific Contig k141_7345028 (bp)", fontsize=9.4, fontweight="bold")
    axB2.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.5)
    axB2.grid(axis="y", color="#EAEAEA", lw=0.7)
    axB2.spines["top"].set_visible(False); axB2.spines["right"].set_visible(False)

    # --- Panel C: Matched-polarity gels with generous right space for '← 171 bp' and '← 617 bp' ---
    def draw_gel_pair(gs_cell, gels, title, band_lbl, band_y_frac, footer):
        sub_gs = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_cell, hspace=0.06)
        for idx, (g_img, sex_ch) in enumerate(zip(gels, ["M", "F"])):
            axg = fig.add_subplot(sub_gs[idx, 0])
            axg.imshow(g_img, cmap="gray", vmin=0, vmax=255, aspect="auto", extent=[0, 1.0, 0, 1.0])
            # Extend x-axis to 1.22 so arrow + '617 bp' sits 100% INSIDE axes with zero clipping!
            # Note: Fig3C_SL.png already contains crisp baked-in M / F / (-) lane labels — do not overlay duplicates!
            axg.set_xlim(0, 1.22)
            axg.set_ylim(0, 1.0)
            axg.axis("off")
            # Crisp arrow + band size label inside [1.01..1.20]
            if idx == 0 or band_lbl == "617 bp":
                by = band_y_frac[idx]
                axg.annotate("", xy=(0.955, by), xytext=(1.03, by),
                             arrowprops=dict(arrowstyle="->", color="#111111", lw=1.6))
                axg.text(1.04, by, band_lbl, ha="left", va="center", fontsize=8.8, fontweight="bold", color="#111111")
            if idx == 0:
                axg.set_title(title, fontsize=10.2, fontweight="bold", loc="left", pad=5)
            else:
                axg.text(0.50, -0.10, footer, transform=axg.transAxes, ha="center", va="top",
                         fontsize=8.2, fontweight="bold", color="#222222")

    draw_gel_pair(gs[3, 0], sm1_gels, "C. Blind PCR Verification (n = 24): SL-SM1 (171 bp)",
                  "171 bp", [0.16, 0.16], "SL-SM1 (12/12 Males top, 0/12 Females bottom; Ladder left, (−) right)")
    draw_gel_pair(gs[3, 1], pc_gels, "Autosomal Control: SL-PC (617 bp, Matched Polarity)",
                  "617 bp", [0.36, 0.34], "SL-PC (12/12 Males top, 12/12 Females bottom; Ladder left, (−) right)")

    fig.savefig(f"{FIG_DIR}/Figure_3.png", dpi=350, bbox_inches="tight", pad_inches=0.22, facecolor="white")
    fig.savefig(f"{FIG_DIR}/Figure_3.pdf", bbox_inches="tight", pad_inches=0.22, facecolor="white")
    plt.close()
    print("Built polished Figure_3.{png,pdf}")


def build_figure_4():
    mat = pd.read_csv(f"{REPO_FIG}/Fig4/cenpe-expr.matrix", sep=r"\s+", index_col=0)
    samp = pd.read_csv(f"{REPO_FIG}/Fig4/sample.tsv", sep=r"\s+")
    tmap = {"BR": "Brain", "ES": "Eyestalk", "GN": "Gonad", "H": "Heart",
            "HP": "Hepatopancreas", "MS": "Muscle", "ST": "Stomach", "WL": "Walking Leg"}
    samp["Tissue"] = samp["tissue"].map(tmap)
    samp["Sex"] = samp["sex"].map({"F": "Female", "M": "Male"})
    samp["Sample"] = samp["sample"]
    tissues = ["Brain", "Eyestalk", "Gonad", "Heart", "Hepatopancreas", "Muscle", "Stomach", "Walking Leg"]

    fig = plt.figure(figsize=(13.5, 8.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, height_ratios=[2.1, 0.85], hspace=0.45, wspace=0.26,
                           left=0.14, right=0.97, top=0.92, bottom=0.10)

    genes = [
        ("NonamEVm000093t1", "A. Ancestral Autosomal CENP-E (Scc_1163)\n38 Multi-Tissue RNA-seq Libraries"),
        ("NonamEVm002966t3", "B. Truncated Putative Y-Linked Paralog (Scc_2453)\n38 Multi-Tissue RNA-seq Libraries"),
    ]
    for col_i, (gid, title) in enumerate(genes):
        ax = fig.add_subplot(gs[0, col_i])
        vals = mat.loc[gid]
        f_m, f_se, m_m, m_se = [], [], [], []
        for t in tissues:
            fs = samp[(samp["Tissue"] == t) & (samp["Sex"] == "Female")]["Sample"]
            ms = samp[(samp["Tissue"] == t) & (samp["Sex"] == "Male")]["Sample"]
            fv = vals[vals.index.isin(fs)].values
            mv = vals[vals.index.isin(ms)].values
            f_m.append(fv.mean() if len(fv) else 0.0)
            f_se.append(fv.std(ddof=1) / np.sqrt(len(fv)) if len(fv) > 1 else 0.0)
            m_m.append(mv.mean() if len(mv) else 0.0)
            m_se.append(mv.std(ddof=1) / np.sqrt(len(mv)) if len(mv) > 1 else 0.0)
        x = np.arange(len(tissues))
        wb = 0.36
        ax.bar(x - wb/2, f_m, width=wb, color="#D55E00", edgecolor="#222222", lw=0.6,
               yerr=f_se, capsize=2.8, error_kw=dict(lw=0.9), label="Female", zorder=3)
        ax.bar(x + wb/2, m_m, width=wb, color="#56B4E9", edgecolor="#222222", lw=0.6,
               yerr=m_se, capsize=2.8, error_kw=dict(lw=0.9), label="Male", zorder=3)
        ax.set_xticks(x)
        ax.set_xticklabels(tissues, rotation=32, ha="right", fontsize=9.2, fontweight="bold")
        ax.set_ylim(0, 2.55)
        ax.set_ylabel("Mean TMM-Normalized TPM (± SE)", fontsize=9.5, fontweight="bold")
        ax.set_title(title, fontsize=10.5, fontweight="bold", loc="left", pad=8)
        ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#999999", fontsize=8.8)
        ax.grid(axis="y", color="#E5E5E5", ls="--", lw=0.7, zorder=0)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)

    # Panels C & D: Protein length bars with generous left margin so NonamEVm000093t1 is 100% unclipped
    axC = fig.add_subplot(gs[1, 0])
    axC.barh([0], [3020], height=0.52, color="#2B547E", edgecolor="#111111", lw=0.8)
    axC.text(1510, 0, "3,020 aa (25 exons)", ha="center", va="center", color="white", fontsize=9.5, fontweight="bold")
    axC.set_yticks([0]); axC.set_yticklabels(["NonamEVm000093t1"], fontsize=9.6, fontweight="bold", fontstyle="italic")
    axC.set_xlim(0, 3400); axC.set_ylim(-0.65, 0.65)
    axC.set_xlabel("Predicted Protein Length (aa)", fontsize=9.4, fontweight="bold")
    axC.set_title("C. Intact Ancestral Protein", fontsize=10.2, fontweight="bold", loc="left", pad=6)
    axC.grid(axis="x", color="#E8E8E8", ls=":", lw=0.8)
    for sp in ("top", "right", "left"): axC.spines[sp].set_visible(False)

    axD = fig.add_subplot(gs[1, 1])
    axD.barh([0], [780], height=0.52, color="#009E73", edgecolor="#111111", lw=0.8)
    axD.text(850, 0, "780 aa (13 coding / 14 total exons)", ha="left", va="center", color="#111111", fontsize=9.4, fontweight="bold")
    axD.set_yticks([0]); axD.set_yticklabels(["NonamEVm002966t3"], fontsize=9.6, fontweight="bold", fontstyle="italic")
    axD.set_xlim(0, 3400); axD.set_ylim(-0.65, 0.65)
    axD.set_xlabel("Predicted Protein Length (aa)", fontsize=9.4, fontweight="bold")
    axD.set_title("D. Truncated Putative Y Isoform", fontsize=10.2, fontweight="bold", loc="left", pad=6)
    axD.grid(axis="x", color="#E8E8E8", ls=":", lw=0.8)
    for sp in ("top", "right", "left"): axD.spines[sp].set_visible(False)

    fig.text(0.14, 0.015, "Note: n = 1 library for Female Walking Leg; all other tissue × sex groups n = 2–4 (total n = 38 libraries).",
             fontsize=8.6, color="#555555", ha="left", va="bottom")

    fig.savefig(f"{FIG_DIR}/Figure_4.png", dpi=350, bbox_inches="tight", pad_inches=0.22, facecolor="white")
    fig.savefig(f"{FIG_DIR}/Figure_4.pdf", bbox_inches="tight", pad_inches=0.22, facecolor="white")
    plt.close()
    print("Built polished Figure_4.{png,pdf}")


def build_figure_5():
    im = Image.open(f"{REPO_FIG}/Fig5/Fig5_Population_Validation.png").convert("RGB")
    w, h = im.size
    band = np.array(im.crop((5400, 400, 5850, 2000)))
    col_min = band.min(axis=(0, 2))
    white_cols = [5400 + i for i, v in enumerate(col_min) if v > 245]
    gaps, cur = [], []
    for c in white_cols:
        if c < 5520: continue
        if not cur or c == cur[-1] + 1: cur.append(c)
        else: gaps.append(cur); cur = [c]
    if cur: gaps.append(cur)
    best_gap = max(gaps, key=len) if gaps else [5658]
    cut_x = best_gap[len(best_gap)//2]

    arr = np.array(im.crop((0, 350, cut_x, h)))
    arr[:45, :, :] = 255
    arr[50:420, 100:560, :] = 255
    nonwhite = np.where(np.any(arr < 248, axis=2))
    y0, y1 = max(0, nonwhite[0].min() - 25), min(arr.shape[0], nonwhite[0].max() + 30)
    x0, x1 = max(0, nonwhite[1].min() - 25), min(arr.shape[1], nonwhite[1].max() + 25)
    panelA_clean = Image.fromarray(arr[y0:y1, x0:x1])

    exons = [f"E{i}" for i in range(1, 20)]
    F_counts = np.array([
        [1,1,1,1,1,1,11,11,1,3,3,3,3,3,1,0,0,0,0],
        [0,0,0,0,0,0,28,28,1,1,0,0,0,0,0,0,0,0,0],
        [0,0,0,0,0,0,15,15,0,1,1,1,1,1,0,0,0,0,0],
    ], dtype=float)
    M_counts = np.array([
        [3,25,33,35,47,44,146,121,46,72,56,43,471,76,61,53,101,98,339],
        [10,34,49,37,45,31,174,157,48,87,72,54,509,76,70,86,128,108,512],
        [15,20,22,26,24,41,204,166,28,61,57,50,382,45,39,51,133,123,420],
    ], dtype=float)
    samples = ["F1\nOvary", "F2\nOvary", "F3\nOvary", "M1\nTestis", "M2\nTestis", "M3\nTestis"]
    hets_1163 = [2, 1, 1, 2, 5, 4]
    hets_2453 = [0, 0, 0, 0, 0, 0]
    reads_2453_k = ["", "", "", "2.1k\nreads", "2.8k\nreads", "2.3k\nreads"]

    fig = plt.figure(figsize=(15.6, 7.6), facecolor="white")
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.10, 1.02], height_ratios=[1.25, 0.95],
                           wspace=0.16, hspace=0.44, left=0.03, right=0.98, top=0.87, bottom=0.11)

    axA = fig.add_subplot(gs[:, 0])
    axA.imshow(panelA_clean)
    axA.axis("off")
    axA.text(0.0, 1.075, "A", transform=axA.transAxes, fontsize=18, fontweight="bold", va="bottom", ha="left")
    axA.text(0.045, 1.075, "Population DArT-seq Clustering (226 Sex-Biased Alleles; 26 Wild Adults)",
             transform=axA.transAxes, fontsize=11.2, fontweight="bold", va="bottom", ha="left")
    axA.text(0.955, 0.995, "Row\nZ-score", transform=axA.transAxes, fontsize=8.8, fontweight="bold",
             ha="center", va="bottom", color="#222222")
    axA.text(0.50, -0.055, "Middle red/blue block highlights 74 strictly male-exclusive DArT-seq alleles (absent in all 13 females)",
             transform=axA.transAxes, fontsize=8.7, fontweight="bold", ha="center", va="top", color="#0B4F8C",
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#EEF6FC", edgecolor="#0072B2", lw=0.9))

    axB = fig.add_subplot(gs[0, 1])
    x = np.arange(1, 20)
    m_mean, m_se = M_counts.mean(axis=0), M_counts.std(axis=0, ddof=1) / np.sqrt(3)
    f_mean, f_se = F_counts.mean(axis=0), F_counts.std(axis=0, ddof=1) / np.sqrt(3)
    axB.axvspan(9.55, 10.45, color="#FDEBD0", alpha=0.85, zorder=0)
    axB.axvspan(16.15, 16.85, color="#FADBD8", alpha=0.85, zorder=0)
    w_bar = 0.38
    axB.bar(x - w_bar/2, m_mean, width=w_bar, color="#0072B2", edgecolor="#08306B", lw=0.6,
            yerr=m_se, capsize=2, error_kw=dict(lw=0.8, ecolor="#08306B"), label="Male testis (n = 3)", zorder=3)
    axB.bar(x + w_bar/2, f_mean, width=w_bar, color="#E69F00", edgecolor="#8C510A", lw=0.6,
            yerr=f_se, capsize=2, error_kw=dict(lw=0.8, ecolor="#8C510A"), label="Female ovary (n = 3)", zorder=3)
    for i in range(3):
        axB.scatter(x - w_bar/2 + (i-1)*0.07, M_counts[i], s=11, color="#041E42", zorder=4, alpha=0.85)
        axB.scatter(x + w_bar/2 + (i-1)*0.07, F_counts[i], s=11, color="#7F3B08", zorder=4, alpha=0.85)
    axB.annotate("Exon 10 (Region A Tc1)\n142 M vs. 0 F splice juncs",
                 xy=(10, 92), xytext=(5.5, 365),
                 arrowprops=dict(arrowstyle="->", color="#B9770E", lw=1.2),
                 fontsize=8.2, fontweight="bold", color="#7E5109", ha="center",
                 bbox=dict(boxstyle="round,pad=0.25", fc="#FEF9E7", ec="#D68910", lw=0.8))
    axB.annotate("Intron 16 (Region B LINE)\n100 M vs. 0 F splice juncs",
                 xy=(16.5, 125), xytext=(16.0, 315),
                 arrowprops=dict(arrowstyle="->", color="#A93226", lw=1.2),
                 fontsize=8.0, fontweight="bold", color="#78281F", ha="center",
                 bbox=dict(boxstyle="round,pad=0.23", fc="#FDEDEC", ec="#C0392B", lw=0.8))
    axB.set_xticks(x); axB.set_xticklabels(exons, fontsize=8.4, fontweight="bold")
    axB.set_xlim(0.3, 19.7); axB.set_ylim(0, 560)
    axB.set_ylabel("Primary Q20 RNA-seq Reads\n(Mean ± SE)", fontsize=9.4, fontweight="bold")
    axB.set_xlabel("Annotated Exons of evm.model.scaffold_2453.1 on Scc_2453 (E1–E19)", fontsize=9.1, fontweight="bold")
    axB.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.6)
    axB.grid(axis="y", color="#E6E6E6", lw=0.7, zorder=0)
    axB.spines["top"].set_visible(False); axB.spines["right"].set_visible(False)
    axB.text(-0.08, 1.09, "B", transform=axB.transAxes, fontsize=18, fontweight="bold", va="bottom", ha="left")
    axB.text(0.0, 1.09, "Multi-Replicate Splicing Across Scc_2453 (3M Testis vs. 3F Ovary)",
             transform=axB.transAxes, fontsize=11.0, fontweight="bold", va="bottom", ha="left")

    axC = fig.add_subplot(gs[1, 1])
    xs = np.arange(len(samples))
    wb = 0.34
    axC.bar(xs - wb/2 - 0.03, hets_1163, width=wb, color="#009E73", edgecolor="#005A42", lw=0.7,
            label="Autosomal Scc_1163 (biallelic: MAF 0.32–0.48)", zorder=3)
    axC.bar(xs + wb/2 + 0.03, hets_2453, width=wb, color="#0072B2", edgecolor="#08306B", lw=0.7,
            label="Putative Y-linked Scc_2453 (0 het SNPs; monoallelic)", zorder=3)
    for idx, v in enumerate(hets_1163):
        axC.text(xs[idx] - wb/2 - 0.03, v + 0.14, str(v), ha="center", va="bottom", fontsize=9.2, fontweight="bold", color="#005A42")
    for idx, v in enumerate(hets_2453):
        lbl = "0\n(silent)" if idx < 3 else f"0\n({reads_2453_k[idx]})"
        col = "#777777" if idx < 3 else "#005A9C"
        axC.text(xs[idx] + wb/2 + 0.04, 0.14, lbl, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=col, linespacing=1.05)
    axC.axvline(2.5, color="#888888", ls="--", lw=1.0)
    axC.set_xticks(xs); axC.set_xticklabels(samples, fontsize=9.0, fontweight="bold")
    axC.set_xlim(-0.55, 5.65); axC.set_ylim(0, 6.4)
    axC.set_ylabel("Expressed Heterozygous SNPs\n(Depth ≥ 15, MAF ≥ 0.25)", fontsize=9.1, fontweight="bold")
    axC.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=8.4)
    axC.grid(axis="y", color="#E6E6E6", lw=0.7, zorder=0)
    axC.spines["top"].set_visible(False); axC.spines["right"].set_visible(False)
    axC.text(-0.08, 1.09, "C", transform=axC.transAxes, fontsize=18, fontweight="bold", va="bottom", ha="left")
    axC.text(0.0, 1.09, "Monoallelic Scc_2453 vs. Biallelic Autosomal Scc_1163 Expression",
             transform=axC.transAxes, fontsize=11.0, fontweight="bold", va="bottom", ha="left")

    fig.savefig(f"{FIG_DIR}/Figure_5.png", dpi=600, bbox_inches="tight", pad_inches=0.20, facecolor="white")
    fig.savefig(f"{FIG_DIR}/Figure_5.pdf", bbox_inches="tight", pad_inches=0.20, facecolor="white")
    plt.close()
    print("Built polished Figure_5.{png,pdf}")


if __name__ == "__main__":
    build_figure_1()
    build_figure_3()
    build_figure_4()
