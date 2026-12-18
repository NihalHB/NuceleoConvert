# Baseline audit and implementation plan

Reviewed both tracked files at b5d4be42d89b29586c11cdcf7631478e94b4251a before changing the app.

| Finding | Correction and verification |
|---|---|
| Three missing helpers break codons, ORFs and poly-A. | Implement independently testable functions with hand-checked sequences, genetic code and strand tests. |
| Filtering before uppercase deletes lowercase. Cleaning also joins flanks across N and gaps by default. No IUPAC model. | Preserve input, opt in to each deletion and count removed characters. Keep sequence coordinates explicit. |
| GC divides by every character. Invalid symbols are deduplicated before counting. QC labels unusual compositions and runs as failures. | Use canonical denominators and all occurrences, expose undefined ratios, report descriptive flags. |
| Length plot reads live edits against stale submitted output. QC text and CSV differ. | Snapshot data and options on submission, bind downstream results and exports to a record key. |
| README promises a heatmap but shows a bar chart, omits dplyr and gives a placeholder clone URL. It declares MIT but lacks the text. | Replace documentation, record dependencies and attribution, provide MIT text per existing declaration. |
| Single raw string, fixed FASTA ID, repeated substring loops, per-position plotting, no checksums, tests or restore. | Add bounded ingestion, vectorized summaries, explicit expensive runs, capped previews, manifests and regression tests. |

## Planned sequence of work

1. Separate ingestion, normalization, validation and conversions from Shiny.
2. Implement descriptive QC, pattern, ORF, translation, codon and RNA feature functions.
3. Build assembly and multi-dataset comparisons with lazy, explicit scans.
4. Connect the modules to a shared session, design the interface and figures.
5. Add portable configuration, exports and scientific reports.
6. Test against synthetic inputs and Biostrings, profile scale, launch locally, inspect the UI and document measured limits.
