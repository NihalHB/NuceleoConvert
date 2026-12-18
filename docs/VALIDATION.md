# Validation record

## Test environment

The development build was exercised on 18 December 2026 in a Linux x86_64 workspace with Debian 13, R 4.5.0 and Biostrings 2.74.1. See [direct package versions](versions.csv) and [test output](tests.txt). Validation used synthetic sequences. No claims about biological accuracy or other operating systems follow from these runs.

## Automated checks

Run `Rscript tests/run.R` at the project root. The testthat suite recorded **209 passing expectations** with zero failures, errors, warnings or skips. This is an expectation count across multiple test blocks.

The cases include lowercase and wrapped FASTA, UTF-8 gzip, repeated identifiers, invalid symbols, IUPAC complements against Biostrings, template direction, canonical denominators, overlapping motifs, homopolymers, Shannon entropy, all codons, alternative codes, RSCU, terminal A tracts, ORF coordinates, upstream regions, N50/L50, filters, Jaccard overlap, checksum rejection, portable replay, exports and Shiny draft isolation. Some expected values were calculated manually for short strings. Tests use synthetic examples and do not substitute for biological validation.

## Application checks

Both the standard Shiny launcher and legacy entry point served the application. Local Chromium exercised synthetic imports, single-record tools, the two-panel comparison, assembly filters, image and FASTA downloads, JSON configuration, HTML and Cairo PDF reports, ZIP creation and session replay. The ZIP passed an integrity check. Desktop light and dark modes and a 390-pixel mobile layout were inspected. Tests of other browsers, native macOS and Windows, large browser imports and individual untested option combinations remain open.

## Version 2.1 checks

- Unit tests cover all five evidence formats, case sensitivity, ambiguous joins, top-score ties, absent versus zero TPM, audit availability, PCA, Nx and Lx boundaries, empty filters, nested structures, invalid workflow order, checksum failures and execution of a generated R script in a separate R process.
- On synthetic panel A, a Chromium session loaded demonstration terms and exported 28 of 96 transcripts from a brushed atlas rectangle. Clicking a point selected the matching record in the header. Selecting an evidence matrix row opened the corresponding passport.
- Dragging Composition above Sequence QC updated the workflow. The reordered workflow ran successfully. A saved JSON workflow was also applied through the file picker. The filter preview, comparison, annotation, checklist, structure and composition views were inspected. The passport fit a 390-pixel viewport without document-level horizontal overflow.
- Both imported notation and local RNAfold 2.7.2 prediction were exercised. The optional binary is not bundled. Nested pair parsing and sequence checksums were tested independently.
- A synthetic example with terms, QC, composition, ORFs, RNA features and a saved filter was replayed outside Shiny. All 26 result CSV files matched byte-for-byte across the project archive and outputs regenerated with the standalone and ZIP scripts in the same R environment. A separate figure-specific script generated a four-panel PDF. Rendering may vary across devices and package versions.

The checks use synthetic fixtures and a local Linux browser. Large user annotation files, native macOS and Windows behavior, and biological validity of individual results remain unverified.

## Synthetic benchmark from version 2.0

Run `Rscript tests/benchmark.R 100000 600 100000`. The script seeds R with 209. It creates 2,000 random 590-nt templates sampled uniformly from A, U, C, G and adds a deterministic 10-nt identifier for each of 100,000 records. All sequences are 600 nt. This deliberately controlled input does not model the length distribution, error modes or diversity of a real transcriptome.

| Operation | Elapsed time |
|---|---:|
| Parse the in-memory FASTA, normalize, detect duplicates and compute per-record statistics | 5.040 s |
| Aggregate assembly statistics | 0.074 s |
| Scan all 100,000 records for forward ORFs and AAUAAA | 28.753 s |

The scan used three forward frames, AUG, code 1, a 10-aa minimum and complete candidates. The prepared data frame occupied 159.8 MiB according to R object.size. This is not peak RAM. See the [raw benchmark output](benchmark.txt).

These are single-run elapsed times on this workspace. Data generation, disk input, Shiny/browser rendering, session serialization and export time are outside these timings. The scan included initial package loading. Timing is sensitive to hardware, load, length distribution and settings.
