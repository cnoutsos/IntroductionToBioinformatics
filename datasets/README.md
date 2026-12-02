# Data sets for *Introduction to Bioinformatics* (Appendix C)

| File | Format | Description | Chapters |
|---|---|---|---|
| hbb_cds.fasta | FASTA (DNA) | Human *HBB* coding sequence (NM_000518.5, 444 nt) | 4, 10 |
| hbb_protein.fasta | FASTA (protein) | Human hemoglobin subunit beta (NP_000509.1, 147 aa) | 2–5, 10, 12, 16 |
| hbb_variants.fasta | FASTA (DNA) | Normal (HbA) and sickle (HbS) *HBB* coding sequences; differ only at codon 7 of the CDS (GAG→GTG = Glu6Val in mature-protein numbering) | 1, 4, 10 |
| human_proteins.fasta | FASTA (protein) | 12 human globins + KRAS, insulin, lysozyme (RefSeq) for local BLAST / PSI-BLAST / HMMER | 4, 5, 6, 10 |
| globin_alignment.fa | Aligned FASTA | 15 human globin sequences | 11 |
| vertebrate_globins.fasta | FASTA (protein) | HBB from 13 vertebrates + HBA from 6 of them (outgroup clade), RefSeq | 6 |
| homolog_db.fasta | FASTA (protein) | 9 UniProt proteins: yeast CYC1 and CYC7, cytochrome c of horse, human, *Drosophila* and wheat; *Drosophila* ADH, *D. simulans* ADH and ADHR | 4 |
| unknown_query.fasta | FASTA (protein) | "Unknown" protein for the BLAST challenge in Section 4.12 (header withheld) | 4 |
| practice_sequences.fasta | FASTA (DNA) | 5 synthetic sequences: high GC, low GC, ORF, TATAAT motifs, reverse-complement practice | 5, 7, App. E |
| sample.fastq | FASTQ | 3 synthetic 51-base reads with contrasting quality | 2 |
| rnaseq_counts.csv | CSV | Synthetic counts: 20 genes × 3 control + 3 treated samples | 7, 8, 9, 14 |
| 2HBS.cif | mmCIF | Deoxy sickle hemoglobin crystal structure (2.05 Å) | 1, 2, 5, 11, 12 |
| 4MPM.cif | mmCIF | Human neuroglobin crystal structure (1.74 Å) | 2, 5, 11 |
| hbb_region.fasta | FASTA (DNA) | chr11:5,225,001–5,230,000 (GRCh38) around *HBB*; position 2002 = rs334 (sickle SNV) | 13 |
| reads.fastq | FASTQ | 2,000 simulated 100-bp reads (~40×) from a heterozygous HbA/HbS carrier | 10, 13 |
| simulate_reads.py | Python | Script that generates reads.fastq from hbb_region.fasta (seed = 1) | 13 |
| proteomics_lfq.csv | CSV | Simulated label-free intensities, 200 human proteins × 3 control + 3 heat-shocked cultures (0 = not quantified) | 16 |
| metabolite_features.csv | CSV | Simulated positive-mode LC-MS features (m/z, RT, peak areas) for 4 well-watered and 4 drought-stressed tea-leaf extracts | 16 |
| metabolite_reference.csv | CSV | 26 real metabolites with formulas and KEGG compound IDs | 16 |
| simulate_proteomics.py | Python | Generates the three Chapter 16 tables (fixed seed) | 16 |

Scripts:

- `make_datasets.sh` re-downloads the public files from NCBI and the PDB and regenerates the simulated files (reads, proteomics and metabolomics tables).
- `make_vertebrate_globins.sh` re-downloads the 19 vertebrate globins (accessions listed in the script).
- `download_external_data.sh` fetches larger or third-party data used in examples (gapminder, the antiviral expression table, the Pfam Globin HMM, the AlphaFold beta-globin model, and the A549 RNA-seq training data). These are not redistributed here.

The synthetic files are teaching examples and do not represent real measurements.
