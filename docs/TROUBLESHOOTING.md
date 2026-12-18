# Troubleshooting and scope

## Starting locally

Run getwd() in R. The working directory should contain app.R, R, www and docs. Launch with shiny::runApp() in that directory. Stop a running app before relaunching. The Shiny listener runs on your computer. Initial package installation needs access to CRAN and Bioconductor.

If a package is missing, restart R and run source("install.R"). On Linux, compiling graphics packages can require development headers for fonts, HarfBuzz, FriBidi, PNG, JPEG and TIFF. On macOS or Windows, use an R version with matching binaries where available. The core can run without ragg or svglite. PDF reports require Cairo support, checked by capabilities("cairo"). Plot PDF and HTML reports remain available without it.

For a version mismatch, compare the session manifest with versions.csv. Install a compatible R and Bioconductor pair in a separate R library. The version file records direct dependencies used in the validation environment. It is not a transitive package lock. For a private project-specific environment you may initialize renv in a working copy and snapshot after installation.

## Files and memory

Use UTF-8 plain text or gzip, with one header per FASTA record. Do not submit FASTQ, alignment archives or spreadsheet files. Compressed file checksums refer to uploaded bytes. The text checksum refers to decompressed input. The ZIP stores decompressed originals. The processing table preserves header fields, original length, removal counts and repeated identifiers. Never remove punctuation just to improve a statistic.

Expanded files are capped at 300 MiB each. A portable session has a 320 MiB expanded limit. Processing, string copies, comparison matrices, reports and browser controls can require several times the input size. Use the file picker for assemblies. Keep fewer datasets open on low-memory machines. Restart the local app to clear the workspace. If needed, analyze partitions separately. Never average partition N50 values to infer an overall N50.

Detailed record scans have a one-million-symbol limit, 250,000-window limit and 100,000 hits per motif and strand. Reduce window overlap or use a more specific motif. Very long individual records, extreme numbers of nested candidates and large comparisons can still exhaust memory. Assembly scans run synchronously. Wait for completion before submitting another job.

## Interpreting results

An empty table can be a valid result. Check the input strand, windows, start list, code, candidate length and ambiguity. A missing GC estimate means no canonical denominator. If the data contain gaps or invalid characters, ORF scans skip affected records and the excluded count is visible. Do not remove uncertain symbols unless the resulting coordinate change is scientifically justified.

If only one dataset is present, comparison requires a second uniquely named input. Clustering requires a variable, complete k-mer percentage column. Comparison summaries use the full processed datasets. For contiguity and length summaries, Assembly comparison can include the saved subset directly. For a full Comparative Analysis, export and reload the subset with a new name.

## Optional local folding and evidence

If only Import notation appears in RNA structure, check `Sys.which("RNAfold")` in RStudio. The ViennaRNA executable must be visible on the PATH used by R when the app starts. RStudio and a terminal may have different environments. See the [RNAfold manual](https://viennarna.readthedocs.io/en/latest/man/RNAfold.html). The importer accepts a single line of dots and parentheses. Omit FASTA headers, bases and energy values. Use the processed sequence length.

Evidence joins require unique FASTA IDs and the same reference. An assembly transcript ID and a derived protein ID may differ. Verify the mapping upstream. Repeated keys in Salmon, missing headers, comma-delimited files or inconsistent column counts cause an import to fail. A zero in a linked TPM row is an observation. No linked measurement displays as a dash or NA.

The atlas uses complete cases for PCA. Supply at least three complete records with two independent variable dimensions. If a saved subset is missing, check whether a new scan, evidence import or dataset switch cleared it. Reapply the filtering criteria after completing any new imports.
