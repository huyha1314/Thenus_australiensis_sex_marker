# *Thenus australiensis* Male Draft Genome Annotation Bundle (`v10.polished`, NCBI-Synced)

This Figshare dataset provides the structural and functional genome annotations, predicted proteome, and microsatellite (SSR) catalog accompanying the *Thenus australiensis* male nuclear draft genome assembly (`10.polished`, NCBI GenBank WGS submission `SUB15983347`, BioProject `PRJNA1394323`). All scaffold IDs and feature coordinates are **100% synchronized** to the final NCBI contamination-screened FASTA (`Thenus_australiensis_male_v10_ncbi_fixed.fsa.gz`).

## Why Annotations Are Deposited on Figshare
The nuclear assembly (`171,376` scaffolds, `661.15 Mb`) was scaffolded with transcriptome linkage (`Rascaf` / `L_RNA_scaffolder`), decontaminated with `NCBI FCS-GX v0.5.5` (`TaxID 762109`, `anml:crustaceans`) plus BUSCO-protected bacterial-scaffold polishing, and finalized against NCBI's production Foreign Contamination Screen (`SUB15983347`: 42 residual foreign scaffolds excluded, 4 terminal vector/adaptor ends trimmed, 1 internal adaptor split on `Scc_3501544`, and 3 exact duplicate scaffolds removed; `0.56%` residual bacterial NR top hits). Depositing the full GFF3 and predicted proteome on Figshare preserves multi-exon gene models spanning intronic `N`-gaps (`86.4%` complete Protein BUSCO, `arthropoda_odb12`), which NCBI's automated `table2asn` validator would otherwise strip or split.

## Assembly & Annotation Summary
| Metric | Value |
|---|---|
| Organism | *Thenus australiensis* (`NCBI TaxID: 762109`) |
| Assembly version | `10.polished` (NCBI-synced male draft nuclear genome, `SUB15983347`) |
| Scaffolds (`>= 726 bp`; `171,374 >= 1,000 bp` + 2 split fragments of `Scc_3501544`) | `171,376` |
| Total length | `661,147,598 bp` (`661.15 Mb`) |
| Scaffold N50 / Max length | `5,290 bp` / `232,493 bp` |
| GC content | `39.54%` (`40.46%` of ungapped ACGT) |
| Genome BUSCO v6.1.0 (`arthropoda_odb12`, $n=1,667$) | `C: 92.8% [S: 92.6%, D: 0.2%], F: 5.5%, M: 1.7%` |
| Protein BUSCO v6.1.0 (`arthropoda_odb12`, $n=1,667$) | `C: 86.4% [S: 77.7%, D: 8.8%], F: 8.9%, M: 4.6%` |
| Protein-coding genes / transcripts (mRNAs) | `21,605` / `23,738` |
| 4-database consensus core (NR ∩ InterPro ∩ Swiss-Prot ∩ KEGG) | `9,171` mRNAs (`38.63%`) |
| Top NR species match | *Panulirus ornatus* (`14,401` hits; top 10 species all decapod crustaceans) |
| MISA SSRs (non-overlapping loci / individual motifs) | `618,941` / `793,028` (`3.71%` of genome) |
| Conserved ncRNAs | `2,063` |
| Male sex-marker scaffold | `Scc_2453` (preserved) |

## File Manifest (Upload All 6 Files to One Figshare Item)
1. `Thenus_australiensis_v10_annotations.gff3.gz` — Clean structural gene models (GFF3; `21,605` genes, `23,738` mRNAs; `0` out-of-bounds coordinates) matching exact scaffold IDs and lengths of the NCBI GenBank WGS FASTA (`Thenus_australiensis_male_v10_ncbi_fixed.fsa.gz`).
2. `Thenus_australiensis_v10_proteins.faa.gz` — Predicted protein sequences (`23,738` isoforms from `21,605` genes).
3. `Thenus_australiensis_v10_functional_annotation.tsv.gz` — Integrated functional annotation table (NCBI NR, Swiss-Prot, EggNOG/COG, InterProScan, Pfam, GO, KEGG; `18,768` annotated isoforms, `79.06%`).
4. `Thenus_australiensis_v10_misa_ssrs.tsv.gz` — Genome-wide microsatellite (SSR) catalog generated with MISA (`618,941` non-overlapping loci / `793,028` individual motifs; coordinates verified against final NCBI scaffolds).
5. `SHA256SUMS.txt` — SHA-256 checksums for integrity verification (`sha256sum -c SHA256SUMS.txt`).
6. `README_FIGSHARE.md` — This dataset description file.

## Figshare Upload Form — Copy-Paste Metadata
- **Title:** Structural and functional genome annotations for the male draft nuclear genome of *Thenus australiensis* (`v10.polished`)
- **Item Type:** `Dataset`
- **Categories (select 2–3):** `Genomics`, `Bioinformatics`, `Marine biology` (or `Evolutionary biology` / `Aquaculture`)
- **Keywords:** `Thenus australiensis`, `Scyllaridae`, `slipper lobster`, `draft genome`, `genome annotation`, `GFF3`, `BUSCO`, `microsatellites`, `SSR`, `FCS-GX`
- **License:** `CC BY 4.0`
- **Description:** Paste the *Assembly & Annotation Summary* + *File Manifest* above.
- **Related Materials:** Add the NCBI BioProject / GenBank WGS accession URL once assigned (Relationship: `IsSupplementTo`).
- **Pre-publication tip:** Use Figshare's **"Reserve DOI"** + **"Generate Private Link"** so you can cite the exact DOI in Paper 1 and give reviewers access while keeping the dataset private until acceptance.
