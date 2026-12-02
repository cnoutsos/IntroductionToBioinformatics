# Chapter 13: Genome Informatics and High-Throughput Sequencing

**1.** Much of the variation in genome size comes from non-coding and repetitive DNA (transposable elements, satellite repeats) and from polyploidy, not from the number of genes. Some amphibians, lungfish and plants have genomes tens of times larger than the human genome without being more complex — the C-value paradox.

**2.** A correct diagram shows, 5′ to 3′: promoter → exon 1 (5′ UTR then the start codon ATG, then coding sequence) → intron 1 → exon 2 (coding) → intron 2 → exon 3 (coding sequence ending in the stop codon, followed by the 3′ UTR and the polyadenylation signal). The start codon lies in the first coding exon at the boundary between the 5′ UTR and the CDS; the stop codon lies in the last coding exon at the boundary between the CDS and the 3′ UTR. (UTRs may themselves span exons.)

**3.** Coordinates differ between assemblies (e.g., GRCh37/hg19 versus GRCh38/hg38) because sequences were added, corrected and rearranged; the same variant has different positions. Without the assembly version, coordinates are ambiguous, and annotations or variants from different sources cannot be combined correctly (use liftover tools to convert between assemblies).

**4.** An SNV is any single-nucleotide difference from the reference; a SNP is an SNV that is common in a population (conventionally ≥ 1% allele frequency). An indel is a small insertion or deletion (typically < 50 bp); a structural variant is a larger rearrangement (≥ ~50 bp): large deletions, duplications/copy-number changes, inversions, translocations.

**5.**

| | Illumina | Oxford Nanopore |
|---|---|---|
| Read length | 50–300 bp (often paired-end) | ~10 kb to > 1 Mb |
| Per-read accuracy | ~99.9% | Lower but improving (>99% with recent chemistry and basecallers) |
| Throughput / cost | Very high throughput, lowest cost per base | Flexible; portable devices to high-throughput instruments |
| Typical applications | Resequencing, exomes, RNA-seq, ChIP/ATAC-seq, single-cell, variant calling | De novo assembly, structural variants, repeats, full-length transcripts, direct RNA, methylation, rapid field sequencing |

**6.** RNA-seq reads come from spliced mRNA, so a read can span an exon–exon junction whose two halves are separated in the genome by an intron (often thousands of bases). A splice-aware aligner can split a read across the intron; a standard aligner would fail to map or would misalign such reads. `30M1200N21M` means 30 bases aligned, then 1,200 bases of reference skipped (an intron), then 21 aligned bases — a 51-base read spanning a splice junction.

**7.** MAPQ is the Phred-scaled probability that the read is mapped to the wrong location (MAPQ 60 ≈ 1 in 10⁶; MAPQ 0 = equally good elsewhere). In repeats, a read matches several genomic locations equally well, so the aligner cannot tell where it came from and assigns low MAPQ (often 0).

**8.** The sample is **homozygous for the alternative allele** (both copies carry the ALT allele). `0/0` = homozygous reference, `0/1` = heterozygous.

**9.** Contig N50 is the length L such that contigs of length ≥ L contain half of the total assembly length — a measure of contiguity (larger is better). Long reads span repeats longer than short reads, so the assembler can resolve where each repeat belongs and join sequences into longer contigs; they also span structural variants and low-complexity regions.

**10. Try It — FastQC.** FastQC (the same program Galaxy runs) was run on the book's files (`answers/answer_code/ch13/q10_fastqc.sh`). What to look for in Galaxy's report:

- **Per base sequence quality:** box plots of quality per position; good data stay mostly in the green zone (Q > 28), often with a gradual decline toward the 3′ end. A sharp drop into orange/red at the ends calls for trimming.
- **Adapter content:** the fraction of reads containing adapter sequence at each position; a curve rising toward the 3′ end means inserts shorter than the read length, and adapters must be trimmed (e.g., with Trimmomatic or cutadapt in Galaxy).

Two instructive observations from the book's files: (1) FastQC detected the encoding of `sample.fastq` as "Sanger / Illumina 1.9" and passed its quality modules, but flagged several content modules simply because the file contains only three reads. (2) For the simulated `reads.fastq`, in which every base has the quality character `I`, FastQC guessed the older "Illumina 1.5" encoding (it cannot tell the offset when all characters are identical) and consequently reported *failing* per-base quality — a reminder that tools can misinterpret unusual input and that warnings must be interpreted, not accepted blindly. Galaxy training FASTQ files, with realistic quality strings, are detected correctly.
