# Validation record

## Test environment

The development build was exercised on 18 December 2026 in a Linux x86_64 workspace with Debian 13, R 4.5.0 and Biostrings 2.74.1. See [direct package versions](versions.csv) and [test output](tests.txt). Validation used synthetic sequences. No claims about biological accuracy or other operating systems follow from these runs.

## Automated checks

Run `Rscript tests/run.R` at the project root. The testthat suite recorded **133 passing expectations** with zero failures, errors, warnings or skips. This is an expectation count across multiple test blocks.

The cases include lowercase and wrapped FASTA, UTF-8 gzip, repeated identifiers, invalid symbols, IUPAC complements against Biostrings, template direction, canonical denominators, overlapping motifs, homopolymers, Shannon entropy, all codons, alternative codes, RSCU, terminal A tracts, ORF coordinates, upstream regions, N50/L50, filters, Jaccard overlap, checksum rejection, portable replay, exports and Shiny draft isolation. Some expected values were calculated manually for short strings. Tests use synthetic examples and do not substitute for biological validation.

## Application checks

Both the standard Shiny launcher and legacy entry point served the application. Local Chromium exercised synthetic imports, single-record tools, the two-panel comparison, assembly filters, image and FASTA downloads, JSON configuration, HTML and Cairo PDF reports, ZIP creation and session replay. The ZIP passed an integrity check. Desktop light and dark modes and a 390-pixel mobile layout were inspected. Tests of other browsers, native macOS and Windows, large browser imports and individual untested option combinations remain open.

## Synthetic benchmark

Run `Rscript tests/benchmark.R 100000 600 100000`. The script seeds R with 209. It creates 2,000 random 590-nt templates sampled uniformly from A, U, C, G and adds a deterministic 10-nt identifier for each of 100,000 records. All sequences are 600 nt. This deliberately controlled input does not model the length distribution, error modes or diversity of a real transcriptome.

| Operation | Elapsed time |
|---|---:|
| Parse the in-memory FASTA, normalize, detect duplicates and compute per-record statistics | 5.040 s |
| Aggregate assembly statistics | 0.074 s |
| Scan all 100,000 records for forward ORFs and AAUAAA | 28.753 s |

The scan used three forward frames, AUG, code 1, a 10-aa minimum and complete candidates. The prepared data frame occupied 159.8 MiB according to R object.size. This is not peak RAM. See the [raw benchmark output](benchmark.txt).

These are single-run elapsed times on this workspace. Data generation, disk input, Shiny/browser rendering, session serialization and export time are outside these timings. The scan included initial package loading. Timing is sensitive to hardware, load, length distribution and settings.
