# Answer key

- `Answer_Key.docx` / `Answer_Key.pdf` – model answers to all 174 end-of-chapter Review Questions (18 chapters).
- `by_chapter/` – the same answers as one Markdown file per chapter.
- `answer_code/chNN/` – R, Python and shell scripts used to compute and check the answers to calculation, coding and Try It questions. Run them from inside `../datasets/`, e.g.

      cd ../datasets
      Rscript ../answers/answer_code/ch07/ans_ch07.R
      python3 ../answers/answer_code/ch17/ans_ch17.py

  Run `ch14/ans_ch14.R` before the Chapter 15 scripts (they read its results). Chapter 14 uses the Bioconductor `airway` data set; `ch14/ch14_a549_pipeline.sh` is the full A549 FASTQ-to-counts pipeline.
- `figures_and_results/` – figures and tables produced by the answer scripts.

Values that come from live databases (NCBI, UniProt, AlphaFold DB, g:Profiler) were obtained in September–October 2026 and will change over time.
