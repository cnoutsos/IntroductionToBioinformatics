#!/bin/bash
# download_external_data.sh - larger or third-party data sets used in examples (not redistributed)
set -euo pipefail
mkdir -p external && cd external
# Chapter 8: gapminder and the antiviral-drug expression example
curl -s -O https://raw.githubusercontent.com/jennybc/gapminder/master/inst/extdata/gapminder.tsv
curl -s -O https://bioboot.github.io/bimm143_S20/class-material/up_down_expression.txt
curl -s -o cars.csv https://vincentarelbundock.github.io/Rdatasets/csv/datasets/cars.csv
# Chapter 5: Pfam Globin profile HMM (PF00042) from InterPro
curl -s -o PF00042.hmm.gz "https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/PF00042?annotation=hmm" && gunzip -f PF00042.hmm.gz
# Chapter 12: AlphaFold model of human beta-globin (URL taken from the API)
url=$(curl -s https://alphafold.ebi.ac.uk/api/prediction/P68871 | python3 -c "import json,sys; print(json.load(sys.stdin)[0]['cifUrl'])")
curl -s -o AF_P68871.cif "$url"
# Chapter 14: A549 dexamethasone RNA-seq, chromosome 10 subset (CRG Bioinformatics Core; ~ several hundred MB)
curl -s -O https://public-docs.crg.es/biocore/projects/training/RNAseq_2019/resources.tar
curl -s -O https://public-docs.crg.es/biocore/projects/training/RNAseq_2019/annotations.tar
echo "Downloaded to external/"
