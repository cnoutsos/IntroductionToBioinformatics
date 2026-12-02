# Chapter 10: Unix, Git and Reproducible Workflows
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch10_Unix_Git_and_Reproducible_Workflows/ch10.py

# ---- Section 10.5 Processes, remote servers and software ----
import glob
for f in sorted(glob.glob("*.fasta")):
    n = sum(1 for line in open(f) if line.startswith(">"))
    print(f"{f}: {n} sequences")

# ---- Section 10.6 Plan first: pseudocode ----
def find_orfs(dna, min_len=30):
    stops = {"TAA", "TAG", "TGA"}
    orfs = []
    for frame in range(3):
        start = None
        for i in range(frame, len(dna) - 2, 3):
            codon = dna[i:i+3]
            if codon == "ATG" and start is None:
                start = i
            elif codon in stops and start is not None:
                if i + 3 - start >= min_len:
                    orfs.append((frame + 1, start + 1, i + 3, i + 3 - start))
                start = None
    return orfs

seq3 = "GGGCACAATGGCTAAAGGTGTTTTCCGTTAAGGGCCCATGAAATTTGGGCATTAG"
print(find_orfs(seq3, min_len=15))

# ---- Section 10.8 Hands-on: a small reproducible pipeline in Bash, Python and R ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# # Snakefile
# rule all:
#     input: "results/length_vs_hydrophobicity.png"
#
# rule stats:
#     input: "human_proteins.fasta"
#     output: "results/stats.tsv"
#     shell: "python3 fasta_stats.py {input} -o {output}"
#
# rule plot:
#     input: "results/stats.tsv"
#     output: "results/length_vs_hydrophobicity.png"
#     shell: "Rscript summarize_stats.R {input} {output}"
