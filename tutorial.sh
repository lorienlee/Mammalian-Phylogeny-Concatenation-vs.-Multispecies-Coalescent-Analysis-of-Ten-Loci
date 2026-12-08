# Mammalian-Phylogeny-Concatenation-vs.-Multispecies-Coalescent-Analysis-of-Ten-Loci

The purpose of this research is to study the evolutionary relationships of 10 mammalian taxa using 10 orthologous loci from OrthoMAM. Genes were identified using BLAST, sequences aligned using MAFFT, and the maximum-likelihood gene and concatenation trees were gathered using IQ-TREE. This study examines how different methods of phylogenetic inference, concatenation and ASTRAL, can influence evolutionary relationships.

Concatenation was selected to combine sequence data from 10 loci to create a phylogenetic tree. With our partitioned alignments, the loci were able to be modeled as different partitions, so each locus could have its own model. ASTRAL was used because it can estimate a species tree from individual gene trees, taking into account gene-tree discordance connected with incomplete lineage sorting. Next, the ASTRAL species tree was compared with the Concatenation tree using the Robinson-Foulds distance to understand the differences in evolutionary relationships. Other methods such as SVDquartets and StarBEAST 2 could have been used to estimate a species tree but were not used.

**Research Question:** How do concatenation-based and multispecies coalescent-based methods compare in reconstructing the evolutionary relationships among ten mammalian species using ten orthologous genetic loci?

All the code is inline. Run each block in order from the top of the repository.

---

## 0. Set up the software

| Tool | Used for | Why this tool |
|---|---|---|
| BLAST+ (`blastn`) | Identifying loci | Standard tool for nucleotide similarity searches against NCBI |
| MAFFT | Multiple sequence alignment | Fast and accurate; `--auto` picks a suitable strategy for the data size |
| IQ-TREE 2 | Gene trees and concatenation tree | Built-in ModelFinder, ultrafast bootstrap, and partitioned analysis |
| ASTRAL (ASTER) | Species tree | Statistically consistent under the multispecies coalescent; fast |
| R (`ape`, `phangorn`) | Plotting, rooting, RF distance | Widely used, scriptable phylogenetics packages |

```bash
conda create -n phylo -c bioconda -c conda-forge mafft iqtree aster blast r-base r-ape r-phangorn -y
conda activate phylo
```

> The code in this tutorial was run in GitHub Codespaces. The BLAST searches were done on the NCBI BLAST website (see step 2).

---

## 1. Download the data

```bash
git clone https://github.com/lorienlee/Mammalian-Phylogeny-Concatenation-vs.-Multispecies-Coalescent-Analysis-of-Ten-Loci.git
cd Mammalian-Phylogeny-Concatenation-vs.-Multispecies-Coalescent-Analysis-of-Ten-Loci
ls data/
```

**Files:** There are ten unaligned FASTA files (`.fasta`), one per locus. Each holds one nucleotide sequence for each of the ten species. In FASTA format, each record is a header line starting with `>` followed by the species name, then the sequence on the following line(s).

```bash
# Check the number of sequences in each file (should be 10)
for f in data/*.fasta; do echo "$f: $(grep -c '>' $f) sequences"; done
```

---

## 2. Identify the loci with BLAST

BLAST one sequence from each locus (the first one) against the NCBI nucleotide database, using BLAST+ (Camacho et al., 2009).

```bash
# NOTE: When I first ran this loop, the remote BLAST searches were taking far
# too long to finish. Instead, I searched each FASTA file directly on the
# NCBI BLAST website (https://blast.ncbi.nlm.nih.gov/), which I was comfortable
# doing because we used this platform in my genetics lab. The loop below is
# kept so the step can be reproduced from the command line.
mkdir -p blast
for f in data/*.fasta; do
  locus=$(basename "$f" .fasta)
  awk '/^>/{n++} n==1' "$f" > blast/${locus}_query.fasta
  blastn -query blast/${locus}_query.fasta -db nt -remote \
         -max_target_seqs 5 -evalue 1e-20 \
         -outfmt "6 qseqid pident length evalue bitscore stitle" \
         > blast/${locus}_blast.tsv
  echo "== $locus"; head -n 3 blast/${locus}_blast.tsv
done
```

Use the top hits' titles (`stitle`) to name each gene, and look up its function (for example, on NCBI Gene or UniProt).

> **How the gene names and functions were recorded:** After identifying each locus on the BLAST website, I used AI to help create `locus_info.csv` manually, with one row per locus giving its gene name and function. That file is the input to the code in the **Locus table** section below, which builds the final table.

---

## 3. Align the sequences with MAFFT

Each locus is aligned with MAFFT v7 (Katoh & Standley, 2013).

```bash
mkdir -p alignments
for f in data/*.fasta; do
  locus=$(basename "$f" .fasta)
  mafft --auto --quiet "$f" > alignments/${locus}.fasta
done

# Alignment length (number of sites) for each locus
for f in alignments/*.fasta; do
  len=$(awk '/^>/{if(seq)exit; next}{seq=seq $0} END{print length(seq)}' "$f")
  echo -e "$(basename $f .fasta)\t$len"
done | tee alignment_lengths.tsv
```

---

## 4. Infer ML gene trees with IQ-TREE

Gene trees are inferred with IQ-TREE 2 (Minh et al., 2020). ModelFinder (`-m MFP`) selects the best-fitting substitution model, and `-B 1000` runs 1,000 ultrafast bootstrap replicates with UFBoot2 (Hoang et al., 2018).

```bash
mkdir -p genetrees
for f in alignments/*.fasta; do
  locus=$(basename "$f" .fasta)
  iqtree2 -s "$f" -m MFP -B 1000 -T AUTO --prefix genetrees/${locus} --quiet
done

# Best-fit model and log-likelihood for each locus
for f in genetrees/*.iqtree; do
  locus=$(basename "$f" .iqtree)
  model=$(grep "Best-fit model according to BIC" "$f" | awk '{print $NF}')
  lnl=$(grep "Log-likelihood of the tree" "$f" | awk '{print $5}')
  echo -e "$locus\t$model\t$lnl"
done | tee genetree_summary.tsv
```

### Locus table

This code reads `locus_info.csv` (the gene names and functions from step 2, created by hand with AI help) and adds the alignment lengths from step 3 and the best-fit models and log-likelihoods from step 4. It saves the result as `locus_table.csv` and `locus_table.md`.

```python
import csv
import glob
import os
import re

INFO_FILE = "locus_info.csv"  # gene names and functions from the BLAST website, created by hand with AI help
DATA_DIR = "loci_data"        # raw FASTA files
ALIGN_DIR = "alignments"      # MAFFT output (step 3)
TREE_DIR = "trees"            # IQ-TREE output (step 4)


def read_fasta(path):
    """Return a dict of {name: sequence} from a FASTA file."""
    seqs, name = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = ""
            elif name:
                seqs[name] += line
    return seqs


def find_file(folder, locus, endings):
    """Find a file in folder whose name starts with the locus name."""
    for ending in endings:
        matches = sorted(glob.glob(os.path.join(folder, f"{locus}*{ending}")))
        if matches:
            return matches[0]
    return None


rows = []
with open(INFO_FILE, newline="") as f:
    for info in csv.DictReader(f):
        locus = info["locus"].strip()
        row = {
            "Locus": locus,
            "Gene": info["gene"].strip(),
            "Function": info["function"].strip(),
            "Species": "",
            "Alignment length (sites)": "",
            "Best-fit model": "",
            "Log-likelihood": "",
        }

        # number of species in the raw data
        raw = find_file(DATA_DIR, locus, [".fasta", ".fa", ".fas"])
        if raw:
            row["Species"] = len(read_fasta(raw))

        # step 3: alignment length = number of columns in the aligned file
        aln = find_file(ALIGN_DIR, locus, [".fasta", ".fa", ".fas", ".aln"])
        if aln:
            lengths = {len(s) for s in read_fasta(aln).values()}
            if len(lengths) == 1:
                row["Alignment length (sites)"] = lengths.pop()
            else:
                print(f"Warning: {aln} has sequences of different lengths "
                      "- is it really aligned?")

        # step 4: best-fit model and log-likelihood from the IQ-TREE report
        report = find_file(TREE_DIR, locus, [".iqtree"])
        if report:
            text = open(report).read()
            model = re.search(r"Best-fit model according to \w+:\s*(\S+)", text)
            lnl = re.search(r"Log-likelihood of the tree:\s*(-?[\d.]+)", text)
            row["Best-fit model"] = model.group(1) if model else ""
            row["Log-likelihood"] = lnl.group(1) if lnl else ""

        rows.append(row)

# drop columns that are still empty for every locus
columns = [c for c in rows[0] if any(r[c] != "" for r in rows)]

with open("locus_table.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)

with open("locus_table.md", "w") as f:
    f.write("| " + " | ".join(columns) + " |\n")
    f.write("|" + "---|" * len(columns) + "\n")
    for r in rows:
        f.write("| " + " | ".join(str(r[c]) for c in columns) + " |\n")

print(open("locus_table.md").read())
print("Saved locus_table.csv and locus_table.md")
```

| Locus | Gene | Function | Alignment length (sites) | Best-fit model (BIC) | Log-likelihood |
|---|---|---|---|---|---|
| locus_11 | MRPL44 (mitochondrial ribosomal protein L44) | Component of the large (39S) subunit of the mitochondrial ribosome; needed to make the mitochondrial-DNA-encoded proteins of the energy-producing (oxidative phosphorylation) system | 999 | TVMe+G4 | -5020.1901 |
| locus_12 | TUBGCP4 (tubulin gamma complex component 4) | Part of the gamma-tubulin ring complex that nucleates microtubules at the centrosome; needed for mitotic spindle assembly during cell division | 2001 | TIM3e+I+G4 | -7800.0815 |
| locus_13 | RNF40 (ring finger protein 40) | E3 ubiquitin ligase that partners with RNF20 to add a single ubiquitin to histone H2B; regulates chromatin structure, gene transcription, and DNA damage repair | 3003 | GTR+F+G4 | -12583.5109 |
| locus_14 | SOS2 (SOS Ras/Rho guanine nucleotide exchange factor 2) | Activates Ras by swapping its GDP for GTP; relays signals from growth factor receptors into the Ras-MAPK pathway that controls cell growth and division | 3999 | HKY+F+G4 | -14378.5177 |
| locus_15 | TUT4 (terminal uridylyltransferase 4) | Adds uridines to the 3' ends of RNAs; with LIN28 it tags precursor let-7 microRNAs for degradation, and it also helps mark mRNAs for decay | 4965 | TIM3+F+G4 | -19144.7476 |
| locus_16 | ZNF638 (zinc finger protein 638) | Nuclear nucleic-acid-binding protein that regulates pre-mRNA splicing and acts as a transcriptional cofactor promoting fat cell (adipocyte) differentiation | 5985 | TPM3+F+G4 | -24113.6992 |
| locus_17 | PRPF8 (pre-mRNA processing factor 8) | Large core protein of the U5 snRNP that sits at the catalytic center of the spliceosome; essential for removing introns from pre-mRNA | 7005 | TIM+F+R3 | -24916.7681 |
| locus_18 | FLNA (filamin A) | Actin-binding protein that cross-links actin filaments into networks and anchors membrane proteins to the cytoskeleton; important for cell shape, signaling, and cell migration | 7941 | TIM2+F+R3 | -33180.2449 |
| locus_19 | TRIO (trio Rho guanine nucleotide exchange factor) | Large protein with two GEF domains that activate the small GTPases Rac1/RhoG and RhoA; remodels the actin cytoskeleton for cell migration, axon guidance, and neurite outgrowth | 9138 | GTR+F+R3 | -34299.5544 |
| locus_20 | VPS13A (vacuolar protein sorting 13 homolog A) | Large bridge-like lipid transport protein that moves lipids between organelles at membrane contact sites (e.g. ER-mitochondria); also called chorein | 9519 | TPM3+F+G4 | -43532.4062 |

---

## 5. Infer the concatenation ML tree

The concatenation tree is also inferred with IQ-TREE 2 (Minh et al., 2020), with UFBoot2 branch support (Hoang et al., 2018). Passing the alignment folder to `-p` runs a partitioned analysis with one partition per locus. ModelFinder selects a separate model for each partition.

```bash
mkdir -p concat
iqtree2 -p alignments/ -m MFP -B 1000 -T AUTO --prefix concat/concat --quiet

# Compare the concatenation log-likelihood with the sum of the gene-tree log-likelihoods
concat_lnl=$(grep "Log-likelihood of the tree" concat/concat.iqtree | awk '{print $5}')
sum_lnl=$(awk '{s+=$3} END{printf "%.4f", s}' genetree_summary.tsv)
echo "Concatenation tree lnL:     $concat_lnl"
echo "Sum of 10 gene-tree lnL:    $sum_lnl"
```

**Expected:** The two values should be similar, but the sum should be slightly higher (less negative). That's because the concatenation analysis forces all ten loci to share one topology, while each gene tree is free to fit its own locus.

---

## 6. Infer the species tree with ASTRAL

The species tree is estimated from the ten ML gene trees with ASTRAL (Zhang et al., 2018).

```bash
mkdir -p astral
cat genetrees/*.treefile > astral/genetrees.tre
astral -i astral/genetrees.tre -o astral/astral.tre
cat astral/astral.tre
```

ASTRAL support values are **local posterior probabilities** (0–1), not bootstrap percentages. Branch lengths are in coalescent units, and ASTRAL doesn't estimate terminal branch lengths.

---

## 7. Plot the rooted trees

Root both trees with the platypus (*Ornithorhynchus anatinus*) as the outgroup. Check that the outgroup name below matches the label in your files exactly.

```bash
cat > plot_trees.R << 'EOF'
library(ape)
outgroup <- "Ornithorhynchus_anatinus"

concat <- root(read.tree("concat/concat.treefile"), outgroup = outgroup, resolve.root = TRUE)
astral <- root(read.tree("astral/astral.tre"),      outgroup = outgroup, resolve.root = TRUE)

pdf("trees.pdf", width = 12, height = 6)
par(mfrow = c(1, 2))
plot(ladderize(concat), main = "Concatenation ML (UFBoot)", cex = 0.8)
nodelabels(concat$node.label, frame = "none", adj = c(1.2, -0.4), cex = 0.7)
plot(ladderize(astral), main = "ASTRAL species tree (local PP)", cex = 0.8, use.edge.length = FALSE)
nodelabels(astral$node.label, frame = "none", adj = c(1.2, -0.4), cex = 0.7)
dev.off()
EOF
Rscript plot_trees.R
```

The figure is saved as `trees.pdf`.

---

## 8. Compare the trees

The rooted trees are compared with the Robinson–Foulds distance (Robinson & Foulds, 1981).

```bash
cat > compare_trees.R << 'EOF'
library(ape); library(phangorn)
outgroup <- "Ornithorhynchus_anatinus"
concat <- root(read.tree("concat/concat.treefile"), outgroup = outgroup, resolve.root = TRUE)
astral <- root(read.tree("astral/astral.tre"),      outgroup = outgroup, resolve.root = TRUE)

cat("Robinson-Foulds distance:", RF.dist(concat, astral), "\n")
cat("Normalized RF distance:  ", RF.dist(concat, astral, normalize = TRUE), "\n")
cat("Same topology?           ", all.equal.phylo(concat, astral, use.edge.length = FALSE), "\n\n")
print(comparePhylo(concat, astral, plot = FALSE))   # lists clades unique to each tree
EOF
Rscript compare_trees.R
```

An RF distance of 0 means the topologies are identical. Each differing clade adds 2 to the RF distance.

---

## 9. Discussion

### Comparison of the Concatenation and ASTRAL Species Trees

The concatenation and ASTRAL species trees showed a high degree of agreement, with most evolutionary relationships remaining consistent between the two methods. Both trees placed the platypus (*Ornithorhynchus anatinus*) as the outgroup, followed by the opossum (*Monodelphis domestica*). Both methods also recovered similar relationships among the remaining mammals. For example, the bat (*Myotis brandtii*) and dolphin (*Tursiops truncatus*) were grouped together, while the mouse (*Mus musculus*) and tree shrew (*Tupaia belangeri*) formed another group, with the orangutan (*Pongo abelii*) branching alongside them.

The primary difference between the trees involved the branching order of the African elephant (*Loxodonta africana*) and the nine-banded armadillo (*Dasypus novemcinctus*). In the concatenation tree, the elephant branched before the armadillo, whereas in the ASTRAL tree, the armadillo branched before the elephant. The Robinson–Foulds distance between the rooted trees was 2, indicating one conflicting internal split. The normalized RF distance was 0.125, or 12.5%, demonstrating that the two trees were largely consistent.

Several factors could explain this disagreement. Incomplete lineage sorting may contribute to differences because individual genes can retain different evolutionary histories from the species tree. Gene-tree estimation error and limited phylogenetic signal may also affect the results, particularly when individual loci do not contain enough informative mutations to confidently resolve evolutionary relationships. Additionally, the two methods use different approaches: concatenation combines sequence data from all ten loci into one analysis, whereas ASTRAL estimates a species tree using the individual gene trees.

The support values also indicate uncertainty surrounding the conflicting relationship. The concatenation tree reports a support value of 49 for the relevant branch, while ASTRAL reports 0.92 for its corresponding grouping. Because these values are calculated differently, they should not be directly compared. However, they highlight the importance of interpreting the conflicting relationship cautiously.

Overall, the two methods produced largely consistent evolutionary relationships, with only one major topological disagreement. This suggests that the ten loci provide a relatively consistent phylogenetic signal, although the difference involving the elephant and armadillo demonstrates that some evolutionary relationships remain uncertain.

---

## Repository structure

```
data/           raw unaligned FASTA files (one per locus)
blast/          BLAST queries and results
alignments/     MAFFT alignments
genetrees/      IQ-TREE gene trees and logs
concat/         partitioned concatenation analysis
astral/         ASTRAL input gene trees and species tree
trees.pdf       rooted tree figure
```

---

## References

### Sequence Analysis

- **Camacho, C., et al. (2009).** BLAST+: Architecture and applications. *BMC Bioinformatics, 10*, 421. [doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)
- **Katoh, K., & Standley, D. M. (2013).** MAFFT multiple sequence alignment software version 7: Improvements in performance and usability. *Molecular Biology and Evolution, 30*(4), 772–780. [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)

### Phylogenetic Analysis

- **Minh, B. Q., et al. (2020).** IQ-TREE 2: New models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution, 37*(5), 1530–1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
- **Zhang, C., et al. (2018).** ASTRAL-III: Polynomial time species tree reconstruction from partially resolved gene trees. *BMC Bioinformatics, 19*, 153. [doi:10.1186/s12859-018-2129-y](https://doi.org/10.1186/s12859-018-2129-y)
- **Hoang, D. T., et al. (2018).** UFBoot2: Improving the ultrafast bootstrap approximation. *Molecular Biology and Evolution, 35*(2), 518–522. [doi:10.1093/molbev/msx281](https://doi.org/10.1093/molbev/msx281)

### Tree Comparison

- **Robinson, D. F., & Foulds, L. R. (1981).** Comparison of phylogenetic trees. *Mathematical Biosciences, 53*(1–2), 131–147. [doi:10.1016/0025-5564(81)90043-2](https://doi.org/10.1016/0025-5564(81)90043-2)

### Class Tutorials

- **Barba-Montoya, J. (2026a).** *Genome and transcriptome assembly with ABySS/Trans-ABySS* [Class 19 tutorial]. Bioinformatics, Fordham University. [GitHub: class_19/abyss_and_transabyss_tutorial.sh](https://raw.githubusercontent.com/josebarbamontoya/fordham_bioinformatics/main/class_19/abyss_and_transabyss_tutorial.sh)
- **Barba-Montoya, J. (2026b).** *Genome mapping and variant calling with BWA, SAMtools, Picard, and BCFtools* [Class 22 tutorial]. Bioinformatics, Fordham University. [GitHub: class_22/genome_mapping-variant_calling_tutorial.sh](https://raw.githubusercontent.com/josebarbamontoya/fordham_bioinformatics/main/class_22/genome_mapping-variant_calling_tutorial.sh)
- **Barba-Montoya, J. (2026c).** *Introduction to BLAST and BLAST+* [Class 18 tutorial]. Bioinformatics, Fordham University. [GitHub: class_18/blast_search_tutorial.sh](https://raw.githubusercontent.com/josebarbamontoya/fordham_bioinformatics/main/class_18/blast_search_tutorial.sh)
- **Barba-Montoya, J. (2026d).** *Multiple sequence alignment with MAFFT* [Class 17 tutorial]. Bioinformatics, Fordham University. [GitHub: class_17/mafft_msa_tutorial.sh](https://raw.githubusercontent.com/josebarbamontoya/fordham_bioinformatics/main/class_17/mafft_msa_tutorial.sh)
- **Barba-Montoya, J. (2026e).** *Phylogenomic analysis with IQ-TREE and ASTRAL* [Class 25 tutorial]. Bioinformatics, Fordham University. [GitHub: class_25/phylogenomic_analysis_tutorial.sh](https://raw.githubusercontent.com/josebarbamontoya/fordham_bioinformatics/main/class_25/phylogenomic_analysis_tutorial.sh)
