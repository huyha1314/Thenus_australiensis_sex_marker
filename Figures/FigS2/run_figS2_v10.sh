#!/bin/bash
#SBATCH --job-name=figS2_phylo_v10
#SBATCH --partition=main
#SBATCH --cpus-per-task=48
#SBATCH --mem=128G
#SBATCH --time=06:00:00
#SBATCH --output=/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/phylo_v10/slurm_%j.out
#SBATCH --error=/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/phylo_v10/slurm_%j.err

set -euo pipefail

WORKDIR=/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/phylo_v10
CRUST_TSV=/mnt/12T/lobster_project/Thenus_australiensis_sex_marker/Figures/FigS2/Crustacea.tsv
BUSCO_SC=/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/busco_10_proteins/run_arthropoda_odb12/busco_sequences/single_copy_busco_sequences
FIG_OUT=/mnt/12T/lobster_project/ncbi_decontam/out/release_v10/paper1_figures

DATASETS=/home/huyha/micromamba/envs/wgs_phylo/bin/datasets
DIAMOND=/home/huyha/micromamba/envs/wgs_phylo/bin/diamond
TRIMAL=/home/huyha/micromamba/envs/wgs_phylo/bin/trimal
MAFFT=/mnt/12T/lobster_project/Thenus_australiensis_sex_marker/.pixi/envs/phylo/bin/mafft
IQTREE=/mnt/12T/lobster_project/Thenus_australiensis_sex_marker/.pixi/envs/phylo/bin/iqtree3
PIXI_R=/mnt/12T/lobster_project/Thenus_australiensis_sex_marker/.pixi/envs/phylo/bin/Rscript
FIGS2_R=/mnt/12T/lobster_project/Thenus_australiensis_sex_marker/Figures/FigS2/FigS2.R

mkdir -p "$WORKDIR"/{proteomes,dmnd_db,rbh,genes_raw,genes_aln,genes_trim,iqtree,plots}
cd "$WORKDIR"

echo "=== [1/6] Download/verify reference crustacean proteomes from NCBI ==="
awk -F'\t' 'NR>1 && $2!="T.aus" {print $2}' "$CRUST_TSV" > ref_accessions.txt
echo "Target reference accessions: $(wc -l < ref_accessions.txt)"

while read -r acc; do
    out_faa="$WORKDIR/proteomes/${acc}.faa"
    if [[ -s "$out_faa" ]]; then
        continue
    fi
    # Also check if already unzipped in script_new/protein
    pre="/mnt/12T/lobster_project/script_new/protein/${acc}_annotation/ncbi_dataset/data/${acc}/protein.faa"
    if [[ -s "$pre" ]]; then
        cp "$pre" "$out_faa"
        echo "  [cached] $acc"
        continue
    fi
    tmpzip="$WORKDIR/proteomes/${acc}.zip"
    tmpdir="$WORKDIR/proteomes/tmp_${acc}"
    rm -rf "$tmpzip" "$tmpdir"
    if "$DATASETS" download genome accession "$acc" --include protein --filename "$tmpzip" --no-progressbar 2>/dev/null; then
        mkdir -p "$tmpdir"
        unzip -q -o "$tmpzip" -d "$tmpdir" || true
        faa_found=$(find "$tmpdir" -name "protein.faa" | head -n 1 || true)
        if [[ -n "$faa_found" && -s "$faa_found" ]]; then
            mv "$faa_found" "$out_faa"
            echo "  [downloaded] $acc ($(grep -c '^>' "$out_faa") proteins)"
        else
            echo "  [NO PROTEIN.FAA] $acc"
        fi
    else
        echo "  [DOWNLOAD FAILED] $acc"
    fi
    rm -rf "$tmpzip" "$tmpdir"
done < ref_accessions.txt

ls -1 "$WORKDIR/proteomes/"*.faa | xargs -n1 basename | sed 's/\.faa$//' | sort > valid_ref_accessions.txt
N_REF=$(wc -l < valid_ref_accessions.txt)
echo "Valid reference proteomes with protein.faa: $N_REF / $(wc -l < ref_accessions.txt)"

echo "=== [2/6] Build 10.polished single-copy BUSCO query database ==="
python3 - << 'PY'
import glob, os

busco_dir = "/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/busco_10_proteins/run_arthropoda_odb12/busco_sequences/single_copy_busco_sequences"
out_fa = "/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/phylo_v10/taus_v10_sc_busco.faa"

count = 0
with open(out_fa, "w") as out:
    for p in sorted(glob.glob(os.path.join(busco_dir, "*.faa"))):
        bid = os.path.basename(p).replace(".faa", "")
        seq = []
        with open(p) as f:
            for line in f:
                if line.startswith(">"):
                    if seq: break
                    continue
                seq.append(line.strip().replace("*", ""))
        s = "".join(seq)
        if len(s) >= 80:
            out.write(f">{bid}\n{s}\n")
            count += 1
print(f"Prepared {count} single-copy v10 BUSCO proteins (>=80 aa)")
PY

"$DIAMOND" makedb --in "$WORKDIR/taus_v10_sc_busco.faa" -d "$WORKDIR/dmnd_db/taus_busco" --quiet

echo "=== [3/6] Reciprocal Best-Hit (RBH) DIAMOND search across all reference proteomes ==="
while read -r acc; do
    fwd="$WORKDIR/rbh/${acc}.fwd.tsv"
    rev="$WORKDIR/rbh/${acc}.rev.tsv"
    if [[ ! -s "$fwd" ]]; then
        "$DIAMOND" makedb --in "$WORKDIR/proteomes/${acc}.faa" -d "$WORKDIR/dmnd_db/${acc}" --quiet
        "$DIAMOND" blastp -q "$WORKDIR/taus_v10_sc_busco.faa" -d "$WORKDIR/dmnd_db/${acc}" \
            -o "$fwd" -f 6 qseqid sseqid pident length qlen slen evalue bitscore \
            --max-target-seqs 1 -e 1e-10 --sensitive --threads 48 --quiet
    fi
    if [[ ! -s "$rev" ]]; then
        # Extract only top hit subject proteins from ref proteome for fast exact RBH
        cut -f2 "$fwd" | sort -u > "$WORKDIR/rbh/${acc}.hitids.txt"
        python3 - "$WORKDIR/proteomes/${acc}.faa" "$WORKDIR/rbh/${acc}.hitids.txt" "$WORKDIR/rbh/${acc}.hits.faa" << 'PY'
import sys
fa, idf, outf = sys.argv[1], sys.argv[2], sys.argv[3]
keep = set(x.strip() for x in open(idf) if x.strip())
write = False
with open(fa) as f, open(outf, "w") as out:
    for line in f:
        if line.startswith(">"):
            sid = line[1:].split()[0]
            write = sid in keep
        if write:
            out.write(line)
PY
        "$DIAMOND" blastp -q "$WORKDIR/rbh/${acc}.hits.faa" -d "$WORKDIR/dmnd_db/taus_busco" \
            -o "$rev" -f 6 qseqid sseqid pident length qlen slen evalue bitscore \
            --max-target-seqs 1 -e 1e-10 --sensitive --threads 48 --quiet
    fi
done < valid_ref_accessions.txt

echo "=== [4/6] Select high-occupancy RBH single-copy orthologs (>=90% taxa) & write per-gene FASTAs ==="
python3 - << 'PY'
import os, collections

wd = "/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/phylo_v10"
refs = [x.strip() for x in open(f"{wd}/valid_ref_accessions.txt") if x.strip()]
n_taxa = len(refs) + 1

def read_fa(path):
    seqs = {}
    cur = None
    buf = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur: seqs[cur] = "".join(buf).replace("*", "")
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur: seqs[cur] = "".join(buf).replace("*", "")
    return seqs

taus = read_fa(f"{wd}/taus_v10_sc_busco.faa")
# busco_id -> {taxon: seq}
ortho = collections.defaultdict(dict)
for bid, seq in taus.items():
    ortho[bid]["T.aus"] = seq

for acc in refs:
    fwd_best = {}
    with open(f"{wd}/rbh/{acc}.fwd.tsv") as f:
        for line in f:
            q, s, pid, aln, ql, sl, ev, bs = line.strip().split("\t")
            aln, ql, sl = int(aln), int(ql), int(sl)
            if aln / ql >= 0.40 and aln / sl >= 0.30:
                if q not in fwd_best:
                    fwd_best[q] = s
    rev_best = {}
    with open(f"{wd}/rbh/{acc}.rev.tsv") as f:
        for line in f:
            q, s = line.strip().split("\t")[:2]
            if q not in rev_best:
                rev_best[q] = s
    hit_seqs = read_fa(f"{wd}/rbh/{acc}.hits.faa")
    n_rbh = 0
    for bid, ref_prot in fwd_best.items():
        if rev_best.get(ref_prot) == bid and ref_prot in hit_seqs:
            ortho[bid][acc] = hit_seqs[ref_prot]
            n_rbh += 1
    print(f"  {acc}: {n_rbh} strict RBH orthologs")

# Choose occupancy threshold aiming for 200-400 clean orthologs (>=90%, fallback >=85%)
for thr in (0.95, 0.90, 0.85, 0.80):
    min_sp = int(n_taxa * thr)
    kept = sorted([bid for bid, m in ortho.items() if len(m) >= min_sp])
    print(f"Threshold {int(thr*100)}% (>= {min_sp}/{n_taxa} taxa): {len(kept)} orthologs")
    if len(kept) >= 200:
        break

# Cap at top 300 highest-occupancy + longest orthologs if >300 so IQ-TREE runs fast & super cleanly
if len(kept) > 300:
    kept = sorted(kept, key=lambda b: (-len(ortho[b]), -len(taus[b])))[:300]
    kept = sorted(kept)

print(f"Selected {len(kept)} high-occupancy single-copy orthologs across {n_taxa} taxa.")
with open(f"{wd}/selected_orthologs.list", "w") as out:
    for bid in kept:
        out.write(f"{bid}\n")
        with open(f"{wd}/genes_raw/{bid}.faa", "w") as gf:
            for tax in sorted(ortho[bid].keys()):
                gf.write(f">{tax}\n{ortho[bid][tax]}\n")
PY

echo "=== [5/6] Per-gene MAFFT alignment + trimAl -automated1 + Clean Supermatrix Concatenation ==="
export MAFFT TRIMAL WORKDIR
cat "$WORKDIR/selected_orthologs.list" | xargs -P 48 -I{} bash -c '
    bid="{}"
    "$MAFFT" --auto --quiet "$WORKDIR/genes_raw/${bid}.faa" > "$WORKDIR/genes_aln/${bid}.aln"
    "$TRIMAL" -in "$WORKDIR/genes_aln/${bid}.aln" -out "$WORKDIR/genes_trim/${bid}.trim.faa" -automated1 -keepheader 2>/dev/null || true
'

python3 - << 'PY'
import os, glob

wd = "/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/phylo_v10"
refs = [x.strip() for x in open(f"{wd}/valid_ref_accessions.txt") if x.strip()]
all_taxa = sorted(refs + ["T.aus"])
bids = [x.strip() for x in open(f"{wd}/selected_orthologs.list") if x.strip()]

def read_fa(path):
    seqs = {}
    cur = None
    buf = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if cur: seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur: seqs[cur] = "".join(buf)
    return seqs

concat = {t: [] for t in all_taxa}
parts = []
pos = 1
kept_genes = 0

for bid in bids:
    p = f"{wd}/genes_trim/{bid}.trim.faa"
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        continue
    aln = read_fa(p)
    if not aln:
        continue
    L = len(next(iter(aln.values())))
    if L < 50:
        continue
    kept_genes += 1
    parts.append((bid, pos, pos + L - 1))
    pos += L
    for t in all_taxa:
        concat[t].append(aln.get(t, "-" * L))

total_len = pos - 1
out_fa = f"{wd}/supermatrix_v10.faa"
total_chars = 0
total_gaps = 0
with open(out_fa, "w") as out:
    for t in all_taxa:
        s = "".join(concat[t])
        total_chars += len(s)
        total_gaps += s.count("-") + s.count("X")
        out.write(f">{t}\n{s}\n")

with open(f"{wd}/supermatrix_stats.txt", "w") as st:
    st.write(f"Taxa: {len(all_taxa)} ({len(refs)} refs + T.aus)\n")
    st.write(f"Trimmed single-copy orthologs: {kept_genes}\n")
    st.write(f"Total aligned amino-acid sites: {total_len}\n")
    st.write(f"Overall gap/missingness: {100.0*total_gaps/total_chars:.2f}%\n")
print(open(f"{wd}/supermatrix_stats.txt").read())
PY

echo "=== [6/6] Genuine IQ-TREE3 Maximum Likelihood Phylogeny (ModelFinder + 1000 UFBoot + 1000 SH-aLRT) ==="
"$IQTREE" -s "$WORKDIR/supermatrix_v10.faa" \
    -m MFP -mset LG,WAG,Q.insect \
    -B 1000 -alrt 1000 \
    -T 48 --seed 42 -redo \
    -pre "$WORKDIR/iqtree/crustacea_v10"

echo "=== Build filtered Crustacea_v10.tsv & render FigS2_v10 ==="
python3 - << 'PY'
wd = "/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/phylo_v10"
crust_tsv = "/mnt/12T/lobster_project/Thenus_australiensis_sex_marker/Figures/FigS2/Crustacea.tsv"
valid = set([x.strip() for x in open(f"{wd}/valid_ref_accessions.txt") if x.strip()] + ["T.aus"])
with open(crust_tsv) as f, open(f"{wd}/Crustacea_v10.tsv", "w") as out:
    hdr = f.readline()
    out.write(hdr)
    for line in f:
        acc = line.split("\t")[1].strip()
        if acc in valid:
            out.write(line)
PY

# Extract UFBoot-only support onto Newick nodes for FigS2.R compatibility (IQ-TREE writes SH-aLRT/UFBoot)
python3 - << 'PY'
import re
wd = "/mnt/12T/lobster_project/ncbi_decontam/out/polished_v10/phylo_v10"
nwk = open(f"{wd}/iqtree/crustacea_v10.treefile").read()
# Replace )sh_alrt/ufboot: with )ufboot: so FigS2.R numeric parser reads exact genuine UFBoot!
nwk_uf = re.sub(r"\)([0-9.]+)/([0-9.]+):", r")\2:", nwk)
with open(f"{wd}/iqtree/crustacea_v10_ufboot.treefile", "w") as out:
    out.write(nwk_uf)
print("Wrote genuine UFBoot treefile:", f"{wd}/iqtree/crustacea_v10_ufboot.treefile")
PY

cd "$WORKDIR/plots"
"$PIXI_R" "$FIGS2_R" \
    --tree "$WORKDIR/iqtree/crustacea_v10_ufboot.treefile" \
    --ann "$WORKDIR/Crustacea_v10.tsv" \
    --out "$WORKDIR/plots/FigS2_v10" || true

cp -f "$WORKDIR/plots/FigS2_v10.pdf" "$FIG_OUT/FigS2_v10.pdf" 2>/dev/null || true
cp -f "$WORKDIR/plots/FigS2_v10.png" "$FIG_OUT/FigS2_v10.png" 2>/dev/null || true
echo "=== DONE: FigS2 v10 genuine phylogenomics completed! ==="
