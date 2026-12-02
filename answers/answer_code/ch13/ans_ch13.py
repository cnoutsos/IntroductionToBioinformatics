# Chapter 13: parse CIGAR strings (Q6) and genotypes (Q8)
import re
def parse_cigar(cigar):
    ops = {"M": "aligned", "I": "insertion", "D": "deletion", "N": "skipped (intron)",
           "S": "soft-clipped", "H": "hard-clipped"}
    return [(int(n), ops[op]) for n, op in re.findall(r"(\d+)([MIDNSH])", cigar)]
print("Q6:", parse_cigar("30M1200N21M"))
gt = {"0/0": "homozygous reference", "0/1": "heterozygous", "1/1": "homozygous alternative"}
print("Q8: 1/1 =", gt["1/1"])
