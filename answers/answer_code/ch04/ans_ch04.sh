#!/bin/bash
# Chapter 4 answers (run inside datasets/)
set -euo pipefail
# Q4: E scales linearly with database size
python3 -c "print('Q4: E =', 1e-4 * (1e10 / 1e8))"
# Q9 (local version): human globins and controls, default E (10) vs a strict 0.05 threshold
makeblastdb -in human_proteins.fasta -dbtype prot -out human_prot > /dev/null
echo "Q9: E <= 0.05"
blastp -query hbb_protein.fasta -db human_prot -evalue 0.05 -outfmt "6 sseqid pident evalue stitle" | sort -u -k1,1 | sort -t$'\t' -k3,3g
echo "Q9: E <= 10 (extra hits only appear here)"
blastp -query hbb_protein.fasta -db human_prot -evalue 10 -outfmt "6 sseqid pident evalue stitle" | awk -F'\t' '$3 > 0.05'
# Q10: score of GATLFK, bit score, gap cost and 2-bit difference
python3 -c "
import math
S = 6 + 4 + 5 + 4 + 6 + 5
bits = (0.318 * S - math.log(0.134)) / math.log(2)
print('Q10: S =', S, ' bits =', round(bits, 1), ' E(m=109, n=2e8) =', '%.1e' % (109 * 2e8 * 2 ** -bits), ' gap cost =', 11 + 2 * 1, ' ratio 26 vs 24 bits =', 2 ** 2)"
# Q12: the unknown protein (Section 4.12)
makeblastdb -in homolog_db.fasta -dbtype prot -out homolog_db > /dev/null
echo "Q12: unknown_query vs homolog_db (E-values scaled to an nr-sized database)"
blastp -query unknown_query.fasta -db homolog_db -dbsize 300000000000 -outfmt "6 sseqid pident length evalue stitle"
