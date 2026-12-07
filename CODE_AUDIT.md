# Code Verification and Workflow Record

## Workflow overview and naming

- The main analysis uses three binary GWAS datasets; quantitative PSA is a separate sensitivity analysis. `*_MTAG.txt` was a legacy filename and the workflow uses the original GWAS aliases.
- All directories and scripts use English names. The main analysis is numbered continuously from `01_preprocess_gwas` to `36_table1_colocalization`, and the quantitative-PSA sensitivity analysis from `01_preprocess_gwas` to `16_hdl`.
- LAVA is placed before the downstream figure-generation steps, with the order `31_placo -> 32_prepare_placo_fuma -> 33_lava -> 34_placo_gene_figure -> 35_open4gene -> 36_table1_colocalization`.
- Shared main-analysis and quantitative-PSA code is stored in the main-analysis directories. Short sensitivity entry scripts set `GCST90476319_PSA` and call the corresponding main scripts.
- The three scoring workflows differ in inputs, thresholds, and output descriptions, and share `score_core.R` through three short entry scripts.
- BPH and PCa share the h5ad conversion, cell-type statistics, and top-1000 code. Step 02 remains separate because the cell sets and downstream settings differ.
- The shared subcluster merge-back script writes `cell_type_sub` by cell barcode, preserves the original UMAP, adds `umap_new`, and outputs `newBPH.rds` or `newPCa.rds`.
- Internal input and output names for scoring, HyPrColoc, Table 1, and logs are in English. Former pinyin names such as `PLACO_JIYIN` are named `placo_gene_figure`.
- Empty directory placeholders are not included in the archive, and documentation and manifest files use English.

## Analysis implementation

1. Main-analysis steps 01/02 use the three primary binary-GWAS inputs; unrelated disease examples are excluded. Quantitative-PSA inputs do not contain case/control fields.
2. Unrelated polyp inputs are excluded from the workflow, and the PCa single-trait filename is standardized as `ieu-b-4809_PC`.
3. The fastENLOC slope direction is implemented as the assignment `slope[i] <- -slope[i]`.
4. ECLIPSER numbering, the gsMap subdirectory structure, HDL/PLACO/Figure 5 input links, and the PCa `Normal -> Healthy` label are configured consistently.
5. The PLACO loop generates `PCA_PSA`, consistent with the directories read by steps 31, 32, and 34. Step 32 stops when files are missing rather than silently skipping them.
6. Quantitative-PSA `06_prepare_ecaviar` processes quantitative PSA only and excludes the three main-analysis traits.
7. Table 1 is built directly from eCAVIAR/fastENLOC results and does not use TwoSampleMR, MRPRESSO, the two MR RDS files, or MR supplementary tables.
8. Total gene counts in Table 1 use CLPP >= 0.01 or RCP >= 0.10. BPH/PCa supplementary tables dynamically select the other two traits and do not generate self-colocalization columns.
9. Coordinates are retained for fastENLOC-only records in Table 1, preventing their loss during coordinate-based filtering. Display ranking uses the maximum single-method value after threshold normalization without changing inclusion thresholds.
10. Threshold sensitivity used stricter thresholds, with CLPP tightened from ≥0.01 to ≥0.05 and RCP tightened from ≥0.10 to ≥0.50; both thresholds are shown in the output directory.
11. Cross-tissue evidence in the scoring output is labeled `Non_Prostate`; colocalization and scDRS inputs are linked directly to the corresponding outputs.
12. Quantitative-PSA LDSC/HDL output paths omit timestamps so that paths are reproducible.
13. R scripts do not depend on personal absolute paths or the active RStudio document and end with `sessionInfo()`.
14. The COJO fallback EAF input is standardized to `main_analysis/rawdata/sumstats_rehab/result/`; the gsMap spatial transcriptomics input is standardized to `main_analysis/27_prepare_gsmap/ST/`.

## Static and structural checks

- The 67 pre-existing R scripts passed syntax-tree parsing, and the added subcluster merge-back R script passed quotation-mark and delimiter checks.
- All 9 shell scripts passed `bash -n`, and all 5 deduplicated embedded Python blocks passed syntax parsing.
- No broken R `source()` paths were found.
- Scans found no personal paths, unrelated inputs, MR dependencies, legacy directory names, non-English filenames, Chinese text, or key directory breaks.
- Quantitative-PSA direction handling matches the confirmed MVP orientation.

## Analysis execution and output verification

1. **LAVA:** BPH–PSA and PCa–PSA local genetic-correlation analyses were completed using `BPH37.txt`, `PC37.txt`, and `PSA37.txt`.
2. **fastENLOC:** preprocessing and downstream analyses were completed, and the resulting outputs were used for Table 1, gene-level scoring, and the corresponding supplementary tables.
3. **Quantitative-PSA direction:** effect and other alleles were swapped according to the MVP source file, with `EAF = 1 - EAF` and `beta = -beta`; downstream quantitative-PSA analyses used this orientation.
4. **Candidate-gene scoring:** the main, quantitative-PSA, and stringent-threshold scoring analyses were calculated from their respective inputs. Candidate-gene sets and score distributions were used without manual addition or removal of genes.
5. **PLACO and Table 1:** PLACO and Table 1 outputs were generated after harmonizing directories, gene counts, and supplementary-table columns.
6. **Output verification:** generated numerical results, figures, and supplementary tables were checked against the workflow outputs. No generated result was manually edited after output.
