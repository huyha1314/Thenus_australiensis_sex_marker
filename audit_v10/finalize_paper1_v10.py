#!/usr/bin/env python3
"""Plug exact 6-individual GenomeScope v2.0 (k=33, p=2) mean +/- SD values into:
  - FULL_MANUSCRIPT_IJMS_v10.md
  - Supplementary_Note_S1_Technical_Audits.md
"""
import os, re, numpy as np, pandas as pd

ROOT = "/mnt/12T/lobster_project/paper1_ijms_draft/audit_v10/genomescope_indiv"
MS_PATH = "/mnt/12T/lobster_project/paper1_ijms_draft/FULL_MANUSCRIPT_IJMS_v10.md"
NS_PATH = "/mnt/12T/lobster_project/paper1_ijms_draft/Supplementary_Note_S1_Technical_Audits.md"

rows = []
for s in ["F1", "F2", "F3", "M1", "M2", "M3"]:
    st = open(f"{ROOT}/{s}/gs2_k33/{s}_k33_summary.txt").read()
    mt = open(f"{ROOT}/{s}/gs2_k33/{s}_k33_model.txt").read()
    def gp(lbl):
        m = re.search(rf"{re.escape(lbl)}\s+([0-9.,]+)\s*(?:bp|%)?\s+([0-9.,]+)\s*(?:bp|%)?", st)
        return 0.5*(float(m.group(1).replace(",","")) + float(m.group(2).replace(",",""))), float(m.group(2).replace(",",""))
    hap, _ = gp("Genome Haploid Length")
    unq, _ = gp("Genome Unique Length")
    rep, _ = gp("Genome Repeat Length")
    _, fit_hi = gp("Model Fit")
    err, _ = gp("Read Error Rate")
    r1 = float(re.search(r"^r1\s+([0-9.eE+-]+)", mt, re.M).group(1)) * 100.0
    kcov = float(re.search(r"^kmercov\s+([0-9.eE+-]+)", mt, re.M).group(1))
    rows.append({
        "Sample": s, "Sex": "Female" if s.startswith("F") else "Male",
        "Haploid_Gbp": hap/1e9, "Unique_Mbp": unq/1e6, "Unique_Pct": 100*unq/hap,
        "Repeat_Pct": 100*rep/hap, "Het_Pct": r1, "kcov": kcov, "Err_Pct": err, "Fit_Max_Pct": fit_hi
    })

df = pd.DataFrame(rows)
df.to_csv(f"{ROOT}/individual_genomescope2_k33_summary.tsv", sep="\t", index=False)
print("=== ALL 6 INDIVIDUAL DIPLOID GENOMESCOPE2 (k=33, p=2) ===")
print(df.to_string(index=False))

f = df[df["Sex"] == "Female"]
m = df[df["Sex"] == "Male"]

repl = {
    "{{GS2_INDIV_F_LEN}}":  f"{f['Haploid_Gbp'].mean():.2f} ± {f['Haploid_Gbp'].std(ddof=1):.2f}",
    "{{GS2_INDIV_M_LEN}}":  f"{m['Haploid_Gbp'].mean():.2f} ± {m['Haploid_Gbp'].std(ddof=1):.2f}",
    "{{GS2_INDIV_F_HET}}":  f"{f['Het_Pct'].mean():.2f} ± {f['Het_Pct'].std(ddof=1):.2f}",
    "{{GS2_INDIV_M_HET}}":  f"{m['Het_Pct'].mean():.2f} ± {m['Het_Pct'].std(ddof=1):.2f}",
    "{{GS2_INDIV_F_UNIQ}}": f"{f['Unique_Pct'].mean():.1f} ± {f['Unique_Pct'].std(ddof=1):.1f}",
    "{{GS2_INDIV_M_UNIQ}}": f"{m['Unique_Pct'].mean():.1f} ± {m['Unique_Pct'].std(ddof=1):.1f}",
    "{{GS2_INDIV_F_ERR}}":  f"{f['Err_Pct'].mean():.3f} ± {f['Err_Pct'].std(ddof=1):.3f}",
    "{{GS2_INDIV_M_ERR}}":  f"{m['Err_Pct'].mean():.3f} ± {m['Err_Pct'].std(ddof=1):.3f}",
}
print("\n=== Substitution Map ===")
for k, v in repl.items():
    print(f"  {k} -> {v}")

# Build markdown table for Supplementary Note S1.1
md_lines = [
    "| Sample | Sex | Haploid Size (Gbp) | Unique Sequence (Mbp / %) | Repeat Content (%) | Heterozygosity MLE (%) | k-mer Coverage (×) | Read Error Rate (%) | Max Model Fit (%) |",
    "|---|---|---:|---:|---:|---:|---:|---:|---:|",
]
for _, r in df.iterrows():
    md_lines.append(
        f"| {r['Sample']} | {r['Sex']} | {r['Haploid_Gbp']:.2f} | {r['Unique_Mbp']:.1f} ({r['Unique_Pct']:.1f}%) | {r['Repeat_Pct']:.1f}% | {r['Het_Pct']:.3f}% | {r['kcov']:.2f} | {r['Err_Pct']:.3f}% | {r['Fit_Max_Pct']:.1f}% |"
    )
md_lines.append(
    f"| Female mean ± SD (*n* = 3) | Female | {repl['{{GS2_INDIV_F_LEN}}']} | {f['Unique_Mbp'].mean():.1f} ± {f['Unique_Mbp'].std(ddof=1):.1f} ({repl['{{GS2_INDIV_F_UNIQ}}']}%) | {f['Repeat_Pct'].mean():.1f} ± {f['Repeat_Pct'].std(ddof=1):.1f}% | {repl['{{GS2_INDIV_F_HET}}']}% | {f['kcov'].mean():.2f} ± {f['kcov'].std(ddof=1):.2f} | {repl['{{GS2_INDIV_F_ERR}}']}% | {f['Fit_Max_Pct'].mean():.1f} ± {f['Fit_Max_Pct'].std(ddof=1):.1f}% |"
)
md_lines.append(
    f"| Male mean ± SD (*n* = 3) | Male | {repl['{{GS2_INDIV_M_LEN}}']} | {m['Unique_Mbp'].mean():.1f} ± {m['Unique_Mbp'].std(ddof=1):.1f} ({repl['{{GS2_INDIV_M_UNIQ}}']}%) | {m['Repeat_Pct'].mean():.1f} ± {m['Repeat_Pct'].std(ddof=1):.1f}% | {repl['{{GS2_INDIV_M_HET}}']}% | {m['kcov'].mean():.2f} ± {m['kcov'].std(ddof=1):.2f} | {repl['{{GS2_INDIV_M_ERR}}']}% | {m['Fit_Max_Pct'].mean():.1f} ± {m['Fit_Max_Pct'].std(ddof=1):.1f}% |"
)
md_table = "\n".join(md_lines)

# Apply to Manuscript
ms = open(MS_PATH).read()
for k, v in repl.items():
    ms = ms.replace(k, v)
assert "{{" not in ms, f"Leftover placeholder in MS: {re.findall(r'\\{\\{.*?\\}\\}', ms)}"
open(MS_PATH, "w").write(ms)
print("Updated FULL_MANUSCRIPT_IJMS_v10.md (0 placeholders remaining!)")

# Apply to Supplementary Note S1
ns = open(NS_PATH).read()
ns = ns.replace("{{GS2_INDIV_TABLE}}", md_table)
for k, v in repl.items():
    ns = ns.replace(k, v)
assert "{{" not in ns, f"Leftover placeholder in Note S1: {re.findall(r'\\{\\{.*?\\}\\}', ns)}"
open(NS_PATH, "w").write(ns)
print("Updated Supplementary_Note_S1_Technical_Audits.md (0 placeholders remaining!)")
