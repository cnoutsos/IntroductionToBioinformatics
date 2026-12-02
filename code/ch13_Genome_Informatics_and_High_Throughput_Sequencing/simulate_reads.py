#!/usr/bin/env python3
# simulate_reads.py - simulate 100-bp reads from a heterozygous sickle-cell carrier
import random
from Bio import SeqIO

random.seed(1)
ref = str(SeqIO.read("hbb_region.fasta", "fasta").seq).upper()
pos = 2002 - 1                           # 0-based position of the sickle SNV
assert ref[pos] == "T"
hap_normal = ref
hap_sickle = ref[:pos] + "A" + ref[pos + 1:]
comp = str.maketrans("ACGT", "TGCA")

with open("reads.fastq", "w") as fq:
    for n in range(2000):                            # ~40x coverage
        hap = random.choice([hap_normal, hap_sickle])
        start = random.randint(0, len(hap) - 100)
        read = list(hap[start:start + 100])
        for i in range(len(read)):                   # ~0.5% of bases randomized (~0.4% errors)
            if random.random() < 0.005:
                read[i] = random.choice("ACGT")
        read = "".join(read)
        if random.random() < 0.5:                    # reads come from both strands
            read = read.translate(comp)[::-1]
        fq.write(f"@read{n}\n{read}\n+\n{'I' * 100}\n")
print("wrote 2000 reads")
