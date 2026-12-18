<p align="center"><img src="www/mark.svg" width="75" alt="NucleoConvert RNA hairpin"></p>

# NucleoConvert 2.1 — RNA Sequence Intelligence

**Local R/Shiny workbench for RNA sequences, coding regions and de novo transcriptomes.**
Developed by **Nihal Habib** · UM6SS · Fulbright Scholar at George Washington University

[Quick start](#quick-start) · [User guide](docs/GUIDE.md) · [Methods](docs/METHODS.md) · [Validation](docs/VALIDATION.md) · [Troubleshooting](docs/TROUBLESHOOTING.md)

![Running Shiny overview with synthetic panel A](docs/screenshots/overview.png)

A transcript FASTA often arrives without read qualities, a reference genome or verified coding boundaries. NucleoConvert helps you examine the available sequence evidence, record how it was processed and export candidate regions for follow-up. It makes no species assumption. Analysis runs locally after package installation.

## Quick start

For an extracted project ZIP, open its folder in RStudio. Confirm that the working directory contains `app.R`. In the R console run

```r
source("install.R")    # once, with Internet access
shiny::runApp()
```

Use **Stop** to end the session. The original launcher is available through `source("mainapp.R")` or `Rscript mainapp.R` from the project root. In RStudio you can also open `app.R` and click **Run App**.

The Git remote retains the historical spelling **NuceleoConvert**. Clone the development branch with

```sh
git clone --branch dev/nucleoconvert-2.1 https://github.com/NihalHB/NuceleoConvert.git
cd NuceleoConvert
```

### Dependencies

Use R 4.2.1 or later with a compatible Bioconductor release. The development build was exercised on R 4.5.0 under Linux. Native macOS and Windows verification is pending.

| Purpose | Packages |
|---|---|
| User interface and tables | shiny, bslib, DT, htmltools |
| Sequence analysis | Biostrings from Bioconductor, stringi |
| Plots and reports | ggplot2, grid in R, optional ragg and svglite |
| Configuration, checksums and archives | jsonlite, digest, zip |
| Installation and tests | BiocManager, testthat, withr |

See [DESCRIPTION](DESCRIPTION) for requirements and [versions.csv](docs/versions.csv) for the tested direct dependencies. The application needs no API key or cloud service. It does not require Python, a separate web server or a reference database.

### Optional local folding

The structure viewer accepts dot-bracket notation directly. For local prediction, install [ViennaRNA](https://viennarna.readthedocs.io/en/latest/man/RNAfold.html) separately and verify that `Sys.which("RNAfold")` returns a path in R. Restart Shiny after installation. No sequences are submitted to external services.

## Explore a transcriptome

Start with **Load example panel** and open **Functional annotation → Load synthetic annotations**. Then try the atlas. Drag a rectangle to download a group, or click a point to inspect one transcript. The linked views use the same record number throughout the workspace.

![Atlas with synthetic records and linked annotations](docs/screenshots/atlas.png)

| Tool | What to try |
|---|---|
| Transcript passport | Inspect sequence context, selected ORF, annotations and provenance. Save a printable HTML record. |
| Transcriptome atlas | Explore GC, entropy, abundance, longest ORF or PCA. Export coordinates, PCA loadings and selected FASTA. |
| Evidence matrix | Browse one row per transcript across QC, coding, abundance, functional labels and saved filter membership. |
| Functional annotation | Link custom TSV, DIAMOND/BLAST, InterProScan, eggNOG-mapper and one Salmon sample per assembly. |
| Consistency checks | Review 15 checks including identifier collisions, missing TPM, mismatched lengths and tied targets. |
| Filtering lab | Preview retention, test minimum-length sensitivity and save a subset without modifying the input. |
| Assembly comparison | Inspect Nx curves, Lx tables, auN, redundancy, composition and length groups across named assemblies and the saved subset. |
| RNA structure | Inspect imported or locally predicted pairs in arc and circle diagrams. Save DBN, PDF and CSV. |
| Workflow designer | Start with four templates, reorder steps by dragging or with buttons, check dependencies, run and reuse JSON recipes. |
| Figure composer | Combine up to six lettered panels, choose headings and dimensions, and export PDF, PNG, optional SVG or the R script. |
| Reproducible R export | Regenerate analysis tables and plots in a fresh folder with `Rscript reproduce.R` after dependency installation. |

[Workflow designer](docs/screenshots/workflow.png) · [Figure composer](docs/screenshots/composer.png) · [Transcript passport](docs/screenshots/passport.png) · [Synthetic annotations](examples/terms.tsv)

## Sequence tools and exports

| Workspace | Inputs and results |
|---|---|
| Sequence Manager | Raw DNA or RNA, pasted FASTA, single or multi-record FASTA, CDS and assembly FASTA, gzip, per-record detection, duplicate flags and a preprocessing log |
| Conversion Toolkit | Coding or template orientation at import, T/U conversion, complement, reversal, reverse complement, extraction, trimming, confirmation for terminal A removal, frame translation and batch FASTA |
| Quality and composition | Canonical counts, GC, AU, skew, ambiguity, invalid symbols, gaps, homopolymers, entropy, windows, 1–6-mers and overlapping IUPAC motif coordinates |
| ORF and Translation | Nested candidates on three frames, optional reverse strands, configurable starts, codes 1/2/4/11, optional 3′ partials, coordinate track and peptide extraction |
| Codon Usage | All 64 triplets, RSCU, GC1–3, amino acids and stops for a selected candidate, supplied CDS or exploratory frame |
| RNA Features | Terminal A, internal A-rich windows, AU/GC-rich windows, signal motifs and candidate UTRs and uORFs |
| Transcriptome Analysis | N50, N90, L50, L90, quartiles, length bins, GC, redundancy, ambiguity, longest ORF distribution, multi-criteria filters and retained FASTA |
| Comparative Analysis | Named datasets, distribution plots, exact overlap, motif density, pooled words, optional supplied-CDS codons and average-linkage clustering |
| Reports and Export | CSV, TSV, FASTA, peptide FAA, PNG at 72–600 dpi, vector PDF and optional SVG, HTML, Cairo PDF, JSON, compressed sessions and ZIP |

### Try it

1. Load the synthetic example on Overview. Run **Sequence Composition** with AAUAAA and inspect the highlighted positions.
2. Open **ORF and Translation**, set a minimum of two amino acids and run the scan. Select a track. In **Codon Usage**, choose **Selected ORF** to retain its code and strand.
3. For an assembly, import a multi-FASTA, review duplicate IDs, then run **Transcriptome Analysis**. Apply the length and motif filters and export the retained records.
4. Add a second dataset to compare length and GC distributions. Keep CDS comparison off unless the records are coding regions. Save both the analysis ZIP and replayable session.

[Dark mode](docs/screenshots/dark.png) · [Mobile passport](docs/screenshots/mobile.png) · [Earlier ORF view](docs/screenshots/orfs.png) · [Earlier composition view](docs/screenshots/composition.png)

Screenshots show a running local application with synthetic data generated by [generate.R](examples/generate.R). The example panels have no biological interpretation.

## Interpretation and reproducibility

GC uses A + C + G + U as the denominator. Retained ambiguities count toward nucleotide length. Coordinates are 1-based and inclusive on the processed sequence. Removing symbols may change frames. Candidate ORFs include their stop in nucleotide span and exclude it from peptide length. The full [methods](docs/METHODS.md) cover filtering, partial candidates, missing values, clustering and plot sampling.

FASTA alone cannot establish read quality, expression, completeness, regulation or protein-coding status. [Scope and resource limits](docs/TROUBLESHOOTING.md) explain the optional ViennaRNA dependency and local memory requirements.

Each submission records the active sequence and settings. Reports summarize the current workspace. The export archive includes decompressed inputs, evidence, processed sequences, analysis tables, figures, parameters, logs, passport, reports and a companion R script. Run the companion script from the extracted folder. The separately downloaded scripts embed original inputs. **Treat these scripts as sensitive.** Use **Save session** separately to replay the submitted analyses. Files can contain sensitive sequences and metadata.

## Repository layout

| Path | Responsibility |
|---|---|
| `app.R`, `mainapp.R`, `install.R` | App entry, compatibility launcher and package installation |
| `R/core/` | Input validation, workspace, checksums, session replay and reports |
| `R/analysis/` | Sequence patterns, ORFs, codons, assembly and comparative statistics |
| `R/modules/`, `R/visualization/` | Shiny interface, reusable result modules, downloads and ggplot2 figures |
| `www/`, `examples/` | Local styles, navigation, logo and deterministic FASTA panels |
| `tests/`, `docs/` | Regression tests, benchmark, audit, guide, methods and screenshots |

## Testing and contributing

Run `Rscript tests/run.R` from the project root. The optional benchmark command is `Rscript tests/benchmark.R 100000 600 100000`. Review [validation](docs/VALIDATION.md), the [audit](docs/AUDIT.md) and [changes](NEWS.md).

For contributions, branch from the current development revision, provide a small reproducible synthetic input and expected output, add regression coverage and document any changed scientific assumptions. Run the tests and submit a pull request with package versions and screenshots for interface changes. Keep private sequence files out of commits.

## Attribution and citation

Nihal Habib. *NucleoConvert 2.1 — RNA Sequence Intelligence*. R/Shiny software, development version 2.1.0-dev. [Source repository](https://github.com/NihalHB/NuceleoConvert). Include the commit and access date used in your work. See [CITATION.cff](CITATION.cff).

[MIT license](LICENSE) · [nhabib@um6ss.ma](mailto:nhabib@um6ss.ma) · [LinkedIn](https://www.linkedin.com/in/nihal-habib-5546a4166/)
