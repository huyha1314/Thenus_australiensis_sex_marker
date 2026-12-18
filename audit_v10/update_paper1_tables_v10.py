#!/usr/bin/env python3
"""Update Main_Tables_IJMS_v10.xlsx and Supplementary_Tables_IJMS_v10.xlsx cleanly with openpyxl:
- Main Table 1: add individual GenomeScope v2.0 (k=33, p=2) mean +/- SD rows + gene-bearing (25,444 bp) & BUSCO-bearing (40,668 bp) N50 + 4-DB Venn union (18,759) reconciliation
- Table S1: fix DArT-seq capitalization/sample counts (27 passing QC: 14M, 13F; 37 assays; ~100-120 bp) and RNA-seq sample/tissue wording (38 libraries from 6M, 6F incl. brains)
- Table S2: add Individual Diploid GenomeScope v2.0 (k=33, p=2) rows for F1-F3, M1-M3, and Female/Male mean +/- SD
- Table S4: add explicit 4-Database Venn Union row (18,759; 79.02%) reconciling the +9 COG/GO/Pfam-only isoforms = 18,768 (79.06%)
- Table S15: fix '4-round ntEdit' typo -> '3-round ntEdit (k = 31, 41, 25)' and clarify Stage 4 gene note
"""
import openpyxl
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
import pandas as pd

MAIN_XLSX = "/mnt/12T/lobster_project/paper1_ijms_draft/Main_Tables_IJMS_v10.xlsx"
SUPP_XLSX = "/mnt/12T/lobster_project/paper1_ijms_draft/Supplementary_Tables_IJMS_v10.xlsx"
GS_TSV = "/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/genomescope_indiv/individual_genomescope2_k33_summary.tsv"

df_gs = pd.read_csv(GS_TSV, sep="\t")
f_df = df_gs[df_gs["Sex"] == "Female"]
m_df = df_gs[df_gs["Sex"] == "Male"]

f_len = f"{f_df['Haploid_Gbp'].mean():.2f} ± {f_df['Haploid_Gbp'].std(ddof=1):.2f}"
m_len = f"{m_df['Haploid_Gbp'].mean():.2f} ± {m_df['Haploid_Gbp'].std(ddof=1):.2f}"
f_het = f"{f_df['Het_Pct'].mean():.2f} ± {f_df['Het_Pct'].std(ddof=1):.2f}"
m_het = f"{m_df['Het_Pct'].mean():.2f} ± {m_df['Het_Pct'].std(ddof=1):.2f}"
f_unq = f"{f_df['Unique_Pct'].mean():.1f} ± {f_df['Unique_Pct'].std(ddof=1):.1f}"
m_unq = f"{m_df['Unique_Pct'].mean():.1f} ± {m_df['Unique_Pct'].std(ddof=1):.1f}"

# Styling helpers
hdr_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
hdr_fill = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")
title_font = Font(name="Calibri", size=11, bold=True)
bold_font = Font(name="Calibri", size=10, bold=True)
reg_font = Font(name="Calibri", size=10)
thin = Side(border_style="thin", color="CCCCCC")
cell_border = Border(left=thin, right=thin, top=thin, bottom=thin)

# 1. Update Main_Tables_IJMS_v10.xlsx (Table 1)
wb_m = openpyxl.load_workbook(MAIN_XLSX)
ws1 = wb_m["Table 1"]
ws1.delete_rows(1, ws1.max_row + 5)

t1_rows = [
    ["Table 1. Assembly, structural annotation, and BUSCO completeness metrics for the decontaminated male Thenus australiensis draft nuclear genome (10.polished)."],
    ["Metric Category", "Feature", "Value"],
    ["Genome Survey (k = 33, p = 2)", "Individual haploid genome size (male / female; mean ± SD, n = 3 each)", f"{m_len} Gbp / {f_len} Gbp"],
    ["", "Individual heterozygosity (male / female; mean ± SD)", f"{m_het}% / {f_het}%"],
    ["", "Individual unique sequence content (male / female; mean ± SD)", f"{m_unq}% / {f_unq}%"],
    ["", "Sex-pooled haploid genome size (male / female)", "1.26 Gbp / 1.12 Gbp"],
    ["Assembly (10.polished)", "Total scaffolds (≥726 bp; 171,374 ≥1,000 bp)", "171,376"],
    ["", "Total assembly length", "661,147,598 bp (661.15 Mbp)"],
    ["", "Global scaffold N50 / longest scaffold", "5,290 bp / 232,493 bp"],
    ["", "Gene-bearing scaffold N50 (16,340 scaffolds; 240.06 Mbp)", "25,444 bp"],
    ["", "BUSCO-bearing scaffold N50 (1,398 scaffolds; 40.49 Mbp)", "40,668 bp"],
    ["", "GC content (total / ungapped)", "39.54% / 40.46%"],
    ["", "Internal gap (N) bases", "15,102,295 bp (2.28%)"],
    ["Annotation (10.polished)", "Predicted protein-coding genes / mRNA isoforms", "21,605 / 23,738"],
    ["", "Mean gene span / mean CDS length", "7,358 bp / 1,257 bp"],
    ["", "Mean exons per transcript / mean exon length", "6.11 / 302 bp"],
    ["", "Functionally annotated isoforms (any DB / 4-DB Venn union / 4-DB core)", "18,768 (79.1%) / 18,759 (79.0%) / 9,171 (38.6%)"],
    ["", "Residual bacterial NR top hits", "133 / 23,738 (0.56%)"],
    ["", "Simple sequence repeat (SSR) motifs / non-overlapping loci", "793,028 / 618,941 (3.71% of genome)"],
    ["", "Conserved non-coding RNAs (ncRNAs)", "2,063"],
    ["BUSCO Completeness (arthropoda_odb12, n = 1,667)", "Genome assembly (euk_genome_min, miniprot)", "C: 92.8% [S: 92.6%, D: 0.2%], F: 5.5%, M: 1.7%"],
    ["", "Predicted proteins (proteins mode)", "C: 86.4% [S: 77.7%, D: 8.8%], F: 8.9%, M: 4.6%"],
]
for r_idx, row in enumerate(t1_rows, 1):
    for c_idx, val in enumerate(row, 1):
        cell = ws1.cell(r_idx, c_idx, val)
        if r_idx == 1:
            cell.font = title_font
        elif r_idx == 2:
            cell.font = hdr_font; cell.fill = hdr_fill; cell.border = cell_border
        else:
            cell.font = bold_font if c_idx == 1 and val else reg_font
            cell.border = cell_border
ws1.column_dimensions["A"].width = 34
ws1.column_dimensions["B"].width = 56
ws1.column_dimensions["C"].width = 48
wb_m.save(MAIN_XLSX)
print("Updated Main_Tables_IJMS_v10.xlsx cleanly!")

# 2. Update Supplementary_Tables_IJMS_v10.xlsx
wb_s = openpyxl.load_workbook(SUPP_XLSX)

# Table S1
ws_s1 = wb_s["Table S1"]
ws_s1.cell(1, 1, "Table S1. Independent sequencing and genotyping cohorts analyzed in Thenus australiensis.")
ws_s1.cell(4, 1, "DArT-seq")
ws_s1.cell(4, 3, "30 submitted; 27 passed QC (14 males, 13 females; 37 total assays)")
ws_s1.cell(4, 6, "100–120")
ws_s1.cell(5, 1, "RNA-seq (PRJNA772049)")
ws_s1.cell(5, 3, "38 libraries (6 males, 6 females; 19 male, 19 female libraries)")
ws_s1.cell(5, 4, "Eyestalks, brains, stomachs, walking legs, hepatopancreas, tail muscles, hearts, ovaries (females), testes (males)")

# Table S2: append individual diploid k=33 GenomeScope v2.0 section cleanly below pooled table
ws_s2 = wb_s["Table S2"]
# Avoid duplicating if rerun
existing_vals = [ws_s2.cell(r, 1).value for r in range(1, ws_s2.max_row + 1)]
if "Individual Diploid GenomeScope v2.0 (k = 33, p = 2)" not in existing_vals:
    start_r = ws_s2.max_row + 2
    ws_s2.cell(start_r, 1, "Individual Diploid GenomeScope v2.0 (k = 33, p = 2)").font = title_font
    hdr_s2 = ["Sample", "Sex", "Haploid_Length (Gbp)", "Unique_Length (Mbp)", "Unique_Pct (%)", "Repeat_Pct (%)", "Heterozygosity_MLE (%)", "kmercov (×)", "Error_Rate (%)", "Max_Model_Fit (%)"]
    for c_i, h in enumerate(hdr_s2, 1):
        c = ws_s2.cell(start_r + 1, c_i, h)
        c.font = hdr_font; c.fill = hdr_fill; c.border = cell_border
    cur_r = start_r + 2
    for _, r in df_gs.iterrows():
        vals = [r["Sample"], r["Sex"], round(r["Haploid_Gbp"], 3), round(r["Unique_Mbp"], 1),
                round(r["Unique_Pct"], 2), round(r["Repeat_Pct"], 2), round(r["Het_Pct"], 3),
                round(r["kcov"], 2), round(r["Err_Pct"], 3), round(r["Fit_Max_Pct"], 2)]
        for c_i, v in enumerate(vals, 1):
            c = ws_s2.cell(cur_r, c_i, v); c.font = reg_font; c.border = cell_border
        cur_r += 1
    for sex_lbl, sub in [("Female mean ± SD (n = 3)", f_df), ("Male mean ± SD (n = 3)", m_df)]:
        vals = [sex_lbl, sub["Sex"].iloc[0],
                f"{sub['Haploid_Gbp'].mean():.2f} ± {sub['Haploid_Gbp'].std(ddof=1):.2f}",
                f"{sub['Unique_Mbp'].mean():.1f} ± {sub['Unique_Mbp'].std(ddof=1):.1f}",
                f"{sub['Unique_Pct'].mean():.1f} ± {sub['Unique_Pct'].std(ddof=1):.1f}",
                f"{sub['Repeat_Pct'].mean():.1f} ± {sub['Repeat_Pct'].std(ddof=1):.1f}",
                f"{sub['Het_Pct'].mean():.2f} ± {sub['Het_Pct'].std(ddof=1):.2f}",
                f"{sub['kcov'].mean():.2f} ± {sub['kcov'].std(ddof=1):.2f}",
                f"{sub['Err_Pct'].mean():.3f} ± {sub['Err_Pct'].std(ddof=1):.3f}",
                f"{sub['Fit_Max_Pct'].mean():.2f} ± {sub['Fit_Max_Pct'].std(ddof=1):.2f}"]
        for c_i, v in enumerate(vals, 1):
            c = ws_s2.cell(cur_r, c_i, v); c.font = bold_font; c.border = cell_border
        cur_r += 1

# Table S4: insert explicit 4-DB Venn union row (18,759; 79.02%)
ws_s4 = wb_s["Table S4"]
s4_col1 = [ws_s4.cell(r, 1).value for r in range(1, ws_s4.max_row + 1)]
if "4-Database Venn Union (NR ∪ InterPro ∪ Swiss-Prot ∪ KEGG)" not in s4_col1:
    # Find row with Total Annotated Isoforms
    for r in range(1, ws_s4.max_row + 1):
        if ws_s4.cell(r, 1).value and "Total Annotated Isoforms" in str(ws_s4.cell(r, 1).value):
            ws_s4.insert_rows(r)
            ws_s4.cell(r, 1, "4-Database Venn Union (NR ∪ InterPro ∪ Swiss-Prot ∪ KEGG)").font = reg_font
            ws_s4.cell(r, 2, 18759).font = reg_font
            ws_s4.cell(r, 3, 79.02).font = reg_font
            ws_s4.cell(r + 1, 1, "Total Annotated Isoforms (at least one DB; includes +9 COG/GO/Pfam-only)")
            break

# Table S15: fix 4-round ntEdit -> 3-round ntEdit & clarify Stage 4 note
ws_s15 = wb_s["Table S15_Decontam_Audit"]
for r in range(1, ws_s15.max_row + 1):
    for c in range(1, ws_s15.max_column + 1):
        val = ws_s15.cell(r, c).value
        if isinstance(val, str):
            val = val.replace("4-round ntEdit", "3-round ntEdit (k = 31, 41, 25)")
            val = val.replace("0/105 genes affected on sex locus Scc_2453",
                              "0 genes affected on sex locus Scc_2453 (105 gene models on excluded/split contaminant scaffolds removed)")
            ws_s15.cell(r, c, val)

wb_s.save(SUPP_XLSX)
print("Updated Supplementary_Tables_IJMS_v10.xlsx cleanly!")
