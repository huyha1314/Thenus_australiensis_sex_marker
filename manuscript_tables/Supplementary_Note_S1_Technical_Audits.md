# Supplementary Note S1: Technical Verification Audits and Locus-Level Details

**Manuscript:** *Draft Male Nuclear Genome of the Slipper Lobster (Thenus australiensis) Identifies a Male-Specific Locus Consistent with Homomorphic XX/XY Sex Determination and a Diagnostic PCR Marker*

---

## S1.1. Exact Four-Stage Genome Decontamination Accounting (Table S15), Contiguity Stratification, and Individual Diploid *k*-mer Survey

Starting from the raw ABySS + Rascaf + L_RNA_scaffolder + three-round ntEdit (*k* = 31, 41, 25) male draft assembly (959,243 sequences, 1,036.55 Mbp), foreign-sequence curation proceeded across four audited stages with zero unaccounted scaffold or base-pair gaps (Table S15):

1. Stage 1 (NCBI FCS-GX v0.5.5 + <1,000 bp filter): Removed 781,912 sequences (343.94 Mbp)—comprising 150,589 EXCLUDE, 20,655 REVIEW, four TRIM intervals, and <1 kb fragments—leaving 177,331 scaffolds (692.61 Mbp);
2. Stage 2 (Organellar and gap-quality filter): Removed 3,696 scaffolds (26.16 Mbp)—comprising 166 free mitochondrial contigs (*E* ≤ 10⁻²⁰, ≥95% identity over ≥80% scaffold length), scaffolds exceeding 50% N content, and fragments falling <1,000 bp after terminal-N trimming—leaving 173,635 scaffolds (666.45 Mbp);
3. Stage 3 (BUSCO-protected protein-level bacterial polish): Removed 2,215 scaffolds (5.04 Mbp) whose predicted proteins matched exclusively bacterial taxa in NCBI NR/eggNOG while protecting every arthropoda_odb12 BUSCO scaffold and candidate sex-linked scaffold (Scc_2453, Scc_1163), leaving 171,420 scaffolds (661.41 Mbp);
4. Stage 4 (NCBI GenBank WGS production screen, SUB15983347): Excluded 42 residual foreign scaffolds (0.255 Mbp, including Deltaproteobacteria scaffold Scc_3542049), trimmed four terminal adaptor/vector spans (240 bp), split one internal adaptor on Scc_3501544 (+1 scaffold, with terminal-N trimming), and dropped three exact/reverse-complement duplicate scaffolds (0.008 Mbp), yielding the final curated nuclear assembly 10.polished: 171,376 scaffolds (171,374 ≥1,000 bp + two split fragments ≥726 bp), 661,147,598 bp (661.15 Mbp), global scaffold N50 = 5,290 bp, longest scaffold = 232,493 bp, GC = 39.54% (40.46% ungapped), and 2.28% internal N bases (15,102,295 bp).

**Gene-space contiguity stratification:** Although intergenic repeats fragmented the global short-read assembly (N50 = 5,290 bp across all 171,376 scaffolds), protein-coding loci resided on much longer scaffolds: the 16,340 gene-bearing scaffolds (240.06 Mbp) exhibited an N50 of 25,444 bp (4.8-fold higher than global N50), and the 1,398 BUSCO-bearing scaffolds (40.49 Mbp) exhibited an N50 of 40,668 bp (7.7-fold higher).

**RepeatMasker lower bound:** De novo repeat masking (RepeatModeler v2.0.1 + RepeatMasker v4.1.2 + Repbase) masked 29.38% (425.12 Mbp of 1,447.19 Mbp) of the initial unfiltered ABySS contig/scaffold draft prior to redundancy filtering and gene prediction, serving as a short-read lower-bound estimate.

**Functional annotation Venn reconciliation (Figure 2C, Table S4):** Of the 23,738 predicted isoforms in 10.polished, 18,759 isoforms were annotated in the four-database Venn union of NCBI NR (18,657), InterPro (15,356), Swiss-Prot (11,873), and KEGG (10,863), with 9,171 forming the four-database consensus core. Nine additional isoforms carried annotations exclusively in COG, GO, or Pfam outside the four-database Venn, yielding the 18,768 total functionally annotated isoforms (79.1%).

**Individual diploid GenomeScope v2.0 audit (*k* = 33, *p* = 2; Table S2):** To eliminate multi-individual haplotype distortion inherent in sex-pooled *k*-mer spectra, each of the six WGS lobsters (F1–F3 and M1–M3) was profiled individually using KMC v3.2.1 and GenomeScope v2.0 (*k* = 33, *p* = 2):

| Sample | Sex | Haploid Size (Gbp) | Unique Sequence (Mbp / %) | Repeat Content (%) | Heterozygosity MLE (%) | k-mer Coverage (×) | Read Error Rate (%) | Max Model Fit (%) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| F1 | Female | 1.15 | 726.0 (63.2%) | 36.8% | 0.762% | 13.99 | 0.415% | 96.9% |
| F2 | Female | 0.90 | 606.8 (67.2%) | 32.8% | 1.449% | 15.75 | 0.764% | 97.7% |
| F3 | Female | 1.49 | 686.7 (46.2%) | 53.8% | 0.553% | 7.63 | 0.332% | 96.5% |
| M1 | Male | 1.28 | 747.9 (58.4%) | 41.6% | 0.936% | 9.77 | 0.663% | 97.0% |
| M2 | Male | 1.31 | 725.7 (55.4%) | 44.6% | 0.774% | 9.80 | 0.402% | 97.7% |
| M3 | Male | 1.48 | 730.2 (49.5%) | 50.5% | 0.776% | 8.65 | 0.395% | 98.3% |
| Female mean ± SD (*n* = 3) | Female | 1.18 ± 0.29 | 673.2 ± 60.7 (58.9 ± 11.2%) | 41.1 ± 11.2% | 0.92 ± 0.47% | 12.46 ± 4.27 | 0.504 ± 0.229% | 97.0 ± 0.6% |
| Male mean ± SD (*n* = 3) | Male | 1.35 ± 0.11 | 734.6 ± 11.7 (54.4 ± 4.5%) | 45.6 ± 4.5% | 0.83 ± 0.09% | 9.40 ± 0.65 | 0.487 ± 0.153% | 97.7 ± 0.6% |

---

## S1.2. Mapping of All Six Male-Specific Contigs, *Panulirus ornatus* Synteny, Collapsed Biological-Individual Scc_2453 Statistics, and Multi-Replicate Gonadal Splicing Audits

1. **Complete genomic anchoring of the six validated male-specific contigs (BLASTn against 10.polished):**
   - k141_7345028 (4,044 bp) → Scc_2453 (122,615 bp) across two adjacent high-scoring pairs separated by a 311 bp local assembly repeat gap: 57,068–58,501 bp (1,434 bp, 99.79% identity) and Region A (*Tc1*-like transposon) 58,813–61,548 bp (2,737 bp, 99.53% identity);
   - k141_6893598 (1,748 bp) → Scc_2453 Region B (*LINE/Jerky*) 104,720–106,467 bp (100.0% identity);
   - k141_3798641 (980 bp) → intergenic Scc_550909 (1,038–2,017 bp, 100.0% identity);
   - k141_8531457 (5,676 bp) → intergenic Scc_846783 (1,160–6,122 bp, 99.56% identity over 4,964 bp);
   - k141_9793092 (898 bp) → Scc_969865 (1–613 bp, 99.18% identity; overlapping a *POMT2*-like locus evm.TU.scaffold_969865.1);
   - k141_2660746 (546 bp) → Scc_812142 (4,432–4,979 bp, 97.45% identity; overlapping an uncharacterized BTB/HTH *lola*-like locus evm.TU.scaffold_812142.1).
2. **Collapsed biological-individual DArT-seq and whole-scaffold Scc_2453 statistics (Figure 3B, Figure S4):** Collapsing the 37 DArT-seq assays to 27 unique biological individuals (14 males vs. 13 females) eliminated technical-replicate pseudoreplication:
   - Across the 115 bp male-exclusive window on k141_7345028 (1,372–1,487 bp), biological-individual DArT-seq depth averaged 37.45× across 14 males (present in 13 of 14 males; absent only in low-depth Male_06) vs. 0.00× across all 13 females (two-sided Mann–Whitney U *p* = 1.12 × 10⁻⁵; two-sided Fisher's exact *p* = 7.48 × 10⁻⁷);
   - Across the 116 non-insertion 1 kb backbone windows of Scc_2453, normalized WGS depth showed median log₂(M/F) = +0.131 (0 of 116 windows *p* < 0.05), and collapsed biological-individual DArT-seq showed median backbone log₂(M/F) = 0.000;
   - At Region A (58–60 kb), collapsed biological-individual DArT-seq showed extreme male exclusivity (58–59 kb: male 0.905 vs. female 0.000, log₂(M/F) = +19.79, Mann–Whitney U *p* = 1.1 × 10⁻⁵; 59–60 kb: male 1.073 vs. female 0.000, log₂(M/F) = +20.03, *p* = 1.7 × 10⁻⁵) alongside >11-fold MAPQ ≥ 30 WGS dropouts (0.099–0.122 vs. backbone 1.389). At Region B (104–105 kb), collapsed DArT-seq showed male 0.162 vs. female 0.000 (log₂(M/F) = +17.30, *p* = 1.1 × 10⁻⁵) paired with reduced MAPQ ≥ 30 WGS depth (0.454);
   - For the 74 strictly male-exclusive DArT-seq alleles (0 of 13 females), two-sided Fisher's exact significance ranges from *p* = 4.99 × 10⁻⁸ (14/14 males vs. 0/13 females) to *p* = 1.53 × 10⁻⁴ (10/14 males vs. 0/13 females), remaining significant under genome-wide BH-FDR across all 4,403 tested loci (rank-74 upper bound *q* ≤ 1.53 × 10⁻⁴ × 4,403 / 74 = 0.0091 < 0.05).
3. **Canonical crustacean sex-determination gene screen (10.polished, 23,738 isoforms):** Conserved orthologs of *Dmrt2* (Scc_845704), *DMTA2* (Scc_747194), *dsx-c73A* (Scc_1075341, Scc_393028), *Fem-1A/B/C* (Scc_418241, Scc_2145, Scc_450827), *Tra-2α/β* (Scc_366722, Scc_646329), *Sex-lethal* (Scc_83), and *Fruitless* (Scc_1963372) resided on non-male-exclusive scaffolds. Zero canonical sex genes—and no *iDMY* or *IAG* ortholog—mapped to Scc_2453 or any of the six male-specific contigs.
4. **Chromosome-level *Panulirus ornatus* synteny and paralog orthology (GCA_036320965.1 / GCF_036320965.1):** Direct spliced and genomic alignment (`minimap2`) plus `DIAMOND blastp` confirmed that ancestral *CENP-E* on Scc_1163 (NonamEVm000093t1 / evm.model.scaffold_1163.1, plus adjacent scaffold_1163.2) maps uniquely (MAPQ = 60, 53.3 kb) to *P. ornatus* Chromosome 34 (CM071286.1: 12,681,976–12,735,278 bp; orthologs XP_071538480.1 [57.2% amino-acid identity, 3,338 aa, *E* = 0.0] and XP_071538481.1 [89.2% identity, *E* = 0.0]). Conversely, Scc_2453 (NonamEVm002966t3 / evm.model.scaffold_2453.1) shows zero collinear synteny with Chromosome 34, aligns weakly (MAPQ = 3, 25.7 kb) to Chromosome 65 (CM071317.1: 8,870,757–8,896,424 bp), and matches distinct *P. ornatus* kinesin paralogs XP_071538761.1 (44.2% identity, *E* = 1.29 × 10⁻⁸⁹) and XP_071538849.1 (kinesin-2b-like, 44.3% identity, *E* = 7.05 × 10⁻⁵³), indicating an ancient pre-Achelata kinesin duplication rather than rapid recent coding degeneration.
5. **Multi-replicate gonadal RNA-seq splicing, monoallelic expression, and *CENP-E* coding divergence (Figures 4, 5B–C, and S5):**
   - Structural reconciliation: In 10.polished, the genomic consensus model evm.model.scaffold_2453.1 spans 19 exons across 4,826–122,615 bp (1,436 aa; Tables S11–S12), whereas the major assembled testis transcript isoform in the multi-tissue transcriptome atlas derived from PRJNA772049 (NonamEVm002966t3, 2,374 nt; D.-P. Tran et al., unpublished data) spans 14 exons (13 coding exons; 4,841–85,939 bp, 774 aa; Table S13), terminating ~18.8 kb upstream of Region B; the intact ancestral autosomal ortholog NonamEVm000093t1 on Scc_1163 encodes a 3,025 aa protein (matching genomic model evm.model.scaffold_1163.1; Table S13).
   - Replicate-level HISAT2 audit across all six PRJNA772049 gonadal libraries (three male testes M1–M3: SRR16379938, SRR16379939, SRR16379959; three female ovaries F1–F3: SRR16379944, SRR16379945, SRR16379948) confirmed reproducible male-only splicing across all 19 exons of Scc_2453: M1 = 2,109 primary Q20 reads (561 canonical introns, 72 Exon-10 reads, 52 Exon-10 splice junctions, 26 Intron-16 junctions spanning Region B), M2 = 2,750 reads (640 introns, 87 Exon-10 reads, 52 Exon-10 junctions, 48 Intron-16 junctions), and M3 = 2,313 reads (540 introns, 61 Exon-10 reads, 38 Exon-10 junctions, 26 Intron-16 junctions), versus F1 = 122, F2 = 124, and F3 = 153 reads (0, 0, and 0 Exon-10 junctions; 0, 0, and 0 Intron-16 junctions; 0 reads across Exons 16–19);
   - Expressed SNP pileup (depth ≥ 15, base quality ≥ 20, MAPQ ≥ 20, minor allele frequency ≥ 0.25) identified zero heterozygous SNPs on Scc_2453 across all three male testes (7,172 total Q20 reads; monoallelic/hemizygous transcription), contrasting with biallelic heterozygous SNPs on autosomal Scc_1163 across every individual (F1: 2 sites, F2: 1, F3: 1, M1: 2, M2: 5, M3: 4; MAF 0.32–0.48);
   - Descriptive coding divergence: Across 651 ungapped aligned codons (1,953 bp) between ancestral NonamEVm000093t1 (Scc_1163) and putative Y-linked NonamEVm002966t3 (60.26% nucleotide identity over 24.67% query coverage; 29.4% amino-acid identity across the first 350 motor-core codons), Nei–Gojobori analysis yielded pS = 0.698 (Jukes–Cantor dS = 1.997) and pN = 0.539 (dN = 0.952), giving pN/pS = 0.773 and descriptive JC Ka/Ks = 0.477 (first 350 motor-core codons: 0.470). Because pS = 0.698 approaches the Jukes–Cantor synonymous saturation limit (0.75), JC Ka/Ks is reported here strictly as a descriptive divergence benchmark rather than a formal selection test. Individual testis TMM-normalized TPMs for NonamEVm002966t3 in the transcriptome atlas were 2.53, 1.86, and 1.59 (mean 2.00 ± 0.28), with 0.00 across all 19 female libraries and all male somatic libraries except one trace brain replicate (0.014).

---

## S1.3. In Silico Genome-Wide Specificity of SL-SM1 Primers

BLASTn (`-task blastn-short`) against the complete 661.15 Mbp 10.polished assembly confirmed that forward primer SL-SM1 F (21 nt, anchored inside the 115 bp male-exclusive window) possesses exactly one perfect binding site genome-wide (21/21 bp, zero mismatches) at Scc_2453: 58,995–59,015 bp, pairing uniquely with reverse primer SL-SM1 R (Scc_2453: 59,165–59,146 bp, 20/20 bp, zero mismatches) to generate the single 171 bp amplicon. Eleven dispersed one-mismatch hits of SL-SM1 R elsewhere in the genome lack any paired forward primer site.
