# *Thenus australiensis* Male Draft Genome (`10.polished`) & XX/XY Sex-Marker Pipeline

This repository archives the bioinformatics pipelines, figure-generation scripts, verified tables, and phylogenomic workflows supporting our study:

> **Decontaminated Draft Male Genome of the Slipper Lobster (*Thenus australiensis*) Reveals a Homomorphic XX/XY Locus and Diagnostic Marker**  
> *(NCBI BioProject: `PRJNA1394323` | Multi-tissue RNA-seq: `PRJNA772049` | Companion Mitogenome Repo: [Mitogenome_Thenus_austrilianesis](https://github.com/huyha1314/Mitogenome_Thenus_austrilianesis))*

> **Reproducibility Note:** Scripts in `scripts/` and `Figures/` reflect the exact HPC/SLURM workflows executed in this study and are managed via `pixi`. Paths in `config.sh` should be adapted to your local environment before execution.

---

## 1. Curated Male Nuclear Genome Summary (`10.polished`, NCBI-Synced `SUB15983347`)

Following `ABySS` v2.3.10 assembly of 40×-normalized pooled male WGS reads (`M1–M3`), RNA-guided scaffolding (`Rascaf` + `L_RNA_scaffolder`), `ntEdit` polishing, **`NCBI FCS-GX` v0.5.5** decontamination (`TaxID 762109`, `anml:crustaceans`), BUSCO-protected bacterial-scaffold polishing, and final NCBI GenBank production curation (`SUB15983347`):

| Metric | Value (`10.polished`, NCBI-Synced) |
|---|---|
| **Total scaffolds** (`171,374 ≥ 1,000 bp` + 2 split fragments `≥ 726 bp`) | `171,376` |
| **Total assembly length** | `661,147,598 bp` (`661.15 Mbp`) |
| **Scaffold N50 / Max scaffold** | `5,290 bp` / `232,493 bp` |
| **GC content / Gap (`N`) bases** | `39.54%` (`40.46%` ungapped) / `2.28%` |
| **Genome BUSCO v6.1.0 (`arthropoda_odb12`, $n=1,667$)** | `C: 92.8% [S: 92.6%, D: 0.2%], F: 5.5%, M: 1.7%` |
| **Protein BUSCO v6.1.0 (`arthropoda_odb12`, $n=1,667$)** | `C: 86.4% [S: 77.7%, D: 8.8%], F: 8.9%, M: 4.6%` |
| **Protein-coding genes / mRNA isoforms** | `21,605` / `23,738` |
| **Functionally annotated isoforms (any DB / 4-DB core)** | `18,768` (`79.1%`) / `9,171` (`38.6%`) |
| **Residual bacterial NR top hits** | `133 / 23,738` (`0.56%`) |
| **MISA SSR loci / individual motifs** | `618,941` / `793,028` (`3.71%` of genome) |
| **Conserved ncRNAs** | `2,063` |
| **Phylogenomics (`Figures/FigS2/run_figS2_v10.sh`)** | `300` strict RBH single-copy `arthropoda_odb12` orthologs across `40` crustacean species (`138,876` aa sites, `6.74%` gaps; `IQ-TREE3` `Q.INSECT+R6`, `1,000` SH-aLRT / `1,000` UFBoot; Achelata `100%/100%`) |

---

## 2. Validated Male-Specific PCR Assay (`SL-SM1` & `SL-PC`)

Blind PCR validation across 24 wild-caught *T. australiensis* adults (`12` males, `12` females) achieved **100% phenotypic sex concordance**:

| Primer | Target Contig & Coordinates | Amplicon | Sequence (`5' -> 3'`) | Role |
|---|---|---:|---|---|
| **`SL-SM1` F** | `k141_7345028` (`1,423–1,593 bp`, *Tc1* junction on `Scc_2453`) | `171 bp` | `ACTTTGGGTTCTATTGCTGCT` | Male-specific marker |
| **`SL-SM1` R** | `k141_7345028` (`1,423–1,593 bp`) | `171 bp` | `AGTCAATGGAGCACTGGACA` | Male-specific marker |
| **`SL-PC` F** | `k141_1672385` (`1,744–2,360 bp`) | `617 bp` | `TCAGTTTGTGGTCTTCAAGGGT` | Autosomal internal positive control |
| **`SL-PC` R** | `k141_1672385` (`1,744–2,360 bp`) | `617 bp` | `TAACAGTTTGCCTCTGCCCT` | Autosomal internal positive control |

---

## 3. Pipeline Workflow

```mermaid
flowchart LR
    classDef file fill:#fff,stroke:#333,stroke-width:2px,color:#000,stroke-dasharray:5 5
    classDef process fill:#bbf,stroke:#333,stroke-width:2px,color:#000

    R1([Raw WGS + DArT-seq + RNA-seq]):::file --> QC[01. fastp QC]:::process
    QC --> Survey[02. KMC & GenomeScope v2]:::process
    QC --> Assemble[03. ABySS + Rascaf/L_RNA_scaffolder + ntEdit]:::process
    Assemble --> Decontam[04. NCBI FCS-GX v0.5.5 + Taxonomic Polish]:::process
    Decontam --> Annotate[05. EVM/PASA + DIAMOND/InterPro/eggNOG + MISA]:::process
    Annotate --> Phylo[06. 300-Ortholog RBH IQ-TREE3 Phylogenomics]:::process
    QC --> SMarker[07. Reciprocal k-mer Subtraction + Scc_2453 Mapping]:::process
    SMarker --> PCR([SL-SM1 171 bp / SL-PC 617 bp]):::file
```

---

## 4. Repository Structure

- `scripts/` — Modular bash workflows (`01`–`12`) for QC, *k*-mer survey, assembly, annotation, and sex-marker discovery (`ssp2` framework; please cite [fengtong-bio/ssp2](https://github.com/fengtong-bio/ssp2)).
- `Figures/` — Publication-ready figures (`Fig1`–`Fig5`, `FigS1`–`FigS5`) and plotting scripts, including synced `v10` panels (`Fig2_v10`, `Fig3_v10` with `SL-SM1`/`SL-PC`, `FigS1_v10_classes`, and the rebuilt 300-ortholog `FigS2_v10` + `run_figS2_v10.sh` + `crustacea_v10.treefile`).
- `v10_curation/` — Final NCBI-synced `Main_Tables_IJMS_v10.xlsx`, `Supplementary_Tables_IJMS_v10.xlsx`, `NCBI_UPLOAD_CHECKLIST.md`, and `README_FIGSHARE.md`.
- `pixi.toml` / `pixi.lock` / `config.sh` — Reproducible environment and configuration files.

---

## 5. Quick Start (Pixi)

```bash
curl -fsSL https://pixi.sh/install.sh | bash
pixi install
pixi run step_01_qc
pixi run step_07_sex_marker
```

## 6. Data Availability

- **Raw WGS & DArT-seq reads + Male Draft Genome (`10.polished`):** NCBI BioProject `PRJNA1394323` (`SUB15983347`).
- **Multi-tissue RNA-seq (38 libraries):** NCBI BioProject `PRJNA772049`.
- **Structural/Functional Annotations (GFF3, FAA, TSV) & MISA SSRs:** Synchronized Figshare dataset (see `v10_curation/README_FIGSHARE.md`).
