# NCBI GenBank WGS Resubmission Checklist — *Thenus australiensis* (`10.polished`, `SUB15983347`)

## 1. File to Upload to `SUB15983347`
- **Resubmission Assembly FASTA (gzipped, NCBI-fixed):** `Thenus_australiensis_male_v10_ncbi_fixed.fsa.gz` (`199,769,682` bytes; SHA-256: `f15303bf8f779bcc3b551ebd500fffd57d3ddd489548a5e3c387fbc703f21839`)
- **Checksum file:** `SHA256SUMS.txt`
- **Upload type:** **FASTA-only WGS genome assembly** (replace previous FASTA inside `SUB15983347` before **Jan 11, 2027**; do **not** upload raw GFF3/`.sqn` to NCBI — deposit synced annotations on Figshare).
- **NCBI `SUB15983347` Contamination Fixes Applied (100% PASS):**
  - Applied all `42` NCBI exclusions (`254,598 bp`: `1` bacterial `Scc_3542049` + `38` fish + `3` mollusc), all `4` terminal trims (`Scc_222674`, `Scc_264412`, `Scc_1088039`, `Scc_3649274`), internal adaptor split + terminal `N`-trimming on `Scc_3501544` (`Scc_3501544_1` `760 bp`, `Scc_3501544_2` `726 bp`), and removal of all `3` duplicate scaffolds (`Scc_627647`, `Scc_534095`, `Scc_655731`).
  - Final assembly: **`171,376` scaffolds** (`>= 726 bp`), **`661,147,598 bp` (`661.15 Mb`)**, **`N50 = 5,290 bp`**, **`max = 232,493 bp`**, **`GC = 39.54%`** (`40.46%` ungapped ACGT), **`15,102,295` N bases (`2.28%`)**.
  - Verified **`0` exact/RC duplicate scaffolds**, **`0` terminal `N`s**, **`0` scaffolds `< 200 bp`**, **`0` non-`ACGTN` bases**, **`0` mtDNA contigs**, **`0.56%` residual bacterial NR hits (`133 / 23,738`)**, and **`Scc_2453` / `Scc_1163` / `Scc_684627` 100% intact**.

---

## 2. Option A BioSample Update (`SUB15983347` / `PRJNA1394323`)
1. Register 1 new pooled male BioSample (`Thenus_australiensis_male_pool_M1-M3`, package `Invertebrate.1.0`, metadata-only, no extra FASTQ upload) under **`PRJNA1394323`**.
2. Upload `Thenus_australiensis_male_v10_ncbi_fixed.fsa.gz` into **`SUB15983347`**.
3. Email `genomes@ncbi.nlm.nih.gov` referencing **`SUB15983347`** and **`PRJNA1394323`** requesting that the linked BioSample be updated from `SAMN54319277` (`M101`) to the new pooled male `M1–M3` BioSample accession.

---

## 3. Summary Metrics for Manuscript Table 1 & BioProject Abstract
| Metric | Value (`10.polished`, NCBI-synced) |
|---|---|
| Scaffolds | `171,376` (`171,374 >= 1,000 bp` + 2 split fragments of `Scc_3501544` >= 726 bp) |
| Total assembly length | `661,147,598 bp` (`661.15 Mb`) |
| Scaffold N50 | `5,290 bp` (`L50 = 25,119`) |
| Longest scaffold | `232,493 bp` |
| GC content | `39.54%` (`40.46%` of ungapped ACGT) |
| Internal gap (`N`) bases | `15,102,295 bp` (`2.28%`) |
| Genome BUSCO (`arthropoda_odb12`, $n=1,667$) | `C: 92.8% [S: 92.6%, D: 0.2%], F: 5.5%, M: 1.7%` |
| Protein BUSCO (`arthropoda_odb12`, $n=1,667$) | `C: 86.4% [S: 77.7%, D: 8.8%], F: 8.9%, M: 4.6%` |
| Predicted protein-coding genes / mRNAs | `21,605` / `23,738` |
| 4-DB annotated core (`NR ∩ InterPro ∩ Swiss-Prot ∩ KEGG`) | `9,171` mRNAs (`38.63%`) |
| Residual bacterial NR top hits | `133 / 23,738` (`0.56%`) |
| MISA SSRs (loci / individual motifs) | `618,941` / `793,028` (`3.71%` of genome) |
| Conserved ncRNAs | `2,063` |
| Male sex-marker scaffold (`Scc_2453`) | Preserved |
