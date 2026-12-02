#!/bin/bash
# make_vertebrate_globins.sh
# Regenerates data/vertebrate_globins.fasta for Chapter 6 (Multiple Sequence
# Alignment and Molecular Phylogenetics) from NCBI RefSeq protein records,
# using the NCBI E-utilities efetch service. Run from the book's data directory:
#     bash make_vertebrate_globins.sh > vertebrate_globins.fasta
# Sequences were retrieved on 2026-10-04. Record versions (.1) are fixed, so
# rerunning should give identical sequences.
#
# 13 hemoglobin beta (HBB) orthologs from vertebrates + 6 hemoglobin alpha (HBA)
# orthologs. Alpha and beta globins are paralogs produced by a gene duplication
# that predates the split of the jawed vertebrates, so the alpha sequences form
# an outgroup clade for rooting the beta-globin tree (and vice versa).
# Notes on choices:
#   - Mouse: Hbb-bs (beta adult s chain); rat: Hbb (beta-1).
#   - Dog: NP_001257812.1 is annotated "beta-like" but is identical to the
#     reviewed UniProt entry HBB_CANLF (P60524) apart from the initiator Met.
#   - Chimpanzee and gorilla records are model (XP_) RefSeqs.
#   - Xenopus tropicalis: hbb1 (beta-1) and hba1; zebrafish: hbba1 and hbaa1
#     (adult beta-1 and alpha-1); mouse alpha: Hba-a1; chicken alpha: HBAA (alpha-A).

set -euo pipefail
EMAIL="your.name@university.edu"
EUTILS="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# label                  accession
LIST="
Homo_sapiens_HBB         NP_000509.1
Pan_troglodytes_HBB      XP_508242.1
Gorilla_gorilla_HBB      XP_018891709.1
Macaca_mulatta_HBB       NP_001157900.1
Mus_musculus_HBB         NP_001188320.1
Rattus_norvegicus_HBB    NP_150237.1
Bos_taurus_HBB           NP_776342.1
Sus_scrofa_HBB           NP_001138313.1
Equus_caballus_HBB       NP_001157490.1
Canis_familiaris_HBB     NP_001257812.1
Gallus_gallus_HBB        NP_990820.1
Xenopus_tropicalis_HBB   NP_988859.1
Danio_rerio_HBB          NP_571095.1
Homo_sapiens_HBA         NP_000549.1
Mus_musculus_HBA         NP_032244.1
Bos_taurus_HBA           NP_001070890.1
Gallus_gallus_HBA        NP_001004376.1
Xenopus_tropicalis_HBA   NP_988860.1
Danio_rerio_HBA          NP_571332.1
"

echo "$LIST" | while read -r label acc; do
  [ -z "$label" ] && continue
  curl -s "${EUTILS}?db=protein&id=${acc}&rettype=fasta&retmode=text&email=${EMAIL}" |
    awk -v h=">${label} ${acc}" 'NR == 1 {print h; next} NF {print}'
  sleep 0.4      # NCBI asks for no more than 3 requests per second without an API key
done
