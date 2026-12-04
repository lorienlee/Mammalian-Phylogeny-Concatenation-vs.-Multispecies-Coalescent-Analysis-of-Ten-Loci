"""
Build the locus table for the project.

Step 2: reads the gene names and functions you found with BLAST
        from locus_info.csv (you fill that file in by hand).
Step 3: if alignments exist in alignments/, adds the alignment length.
Step 4: if IQ-TREE results exist in trees/, adds the best-fit model
        and the log-likelihood of each gene tree.

Run it again after each step and the table fills in automatically.

Run from the top of your repo:   python scripts/make_locus_table.py
Outputs:  locus_table.csv  and  locus_table.md (paste into your README)
No extra packages needed.
"""

import csv
import glob
import os
import re

INFO_FILE = "locus_info.csv"   # your BLAST results, filled in by hand
DATA_DIR = "loci_data"         # raw FASTA files
ALIGN_DIR = "alignments"       # MAFFT output (step 3)
TREE_DIR = "trees"             # IQ-TREE output (step 4)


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
