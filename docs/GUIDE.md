Getting started

Load example panel A from Overview. It contains synthetic sequences only. For your own data, open Sequence Manager and paste text or choose a file. Enter a unique dataset name, choose the input orientation and inspect any removal options before adding the dataset. Select a record by typing its number or identifier into the header search.

Analysis scope

Single-record tools use the selected record. Conversion also supports the entire active dataset. Transcriptome Analysis uses all active records. Comparative Analysis uses every loaded dataset. Add example B from Sequence Manager to try it. Settings are shared between related pages. Press the relevant action to submit changes. Check the Last run line to identify which settings produced a result.

Changing record clears record analyses. A dataset switch also clears the previous assembly scan and filters. A new import invalidates comparisons. Rerunning ORFs clears dependent codon and feature results. Export before switching if you need the previous snapshot. A failed action leaves the last successful submission intact.

Example workflow

1. Run RNA Quality Control. Select the run, window or invalid-symbol table. Inspect counts before deciding whether to clean the input.
2. Enter AAUAAA in Sequence Composition. Run the analysis and move the start position to examine highlighted hits. Use the Figure menu to switch from base composition to window profiles or a motif map.
3. Find ORFs with a minimum of two amino acids on example A. Choose an ORF number or click its lane. Open Codon Usage and choose Selected ORF. Run RNA Features with a forward candidate selected.
4. Run the assembly scan. Expand the filter panel, set a minimum length, apply filters and export the retained FASTA. The assembly plots describe the full input. The filtered table identifies retained records.
5. For a comparison, load another panel. Enable CDS comparisons only if every record is a supplied coding region in the correct orientation. Expand the result selector to inspect overlap, composition, distributions and optional cluster merge tables.

Saving work

The plot menu and table menu are independent. Plot CSV exports the source rows, including rows used to compute summaries or omitted from dense displays. Table exports include all rows regardless of the table search. PNG output accepts 72–600 dpi. Vector PDF is available for plots. SVG requires svglite.

Reports and Export provides an HTML report, a PDF report when Cairo is available, configuration JSON, a ZIP of inputs and results, and a compressed session. Save the session separately to replay submitted analyses. Restore it in the same app version to recover the submitted data, active record, candidate, settings, logs and recomputed results. Controls are drafts for future runs. They may differ from the restored settings displayed with each result.

Treat exports as sensitive. A session embeds full sequences. The report contains provenance, identifiers and excerpts. Import CSV and TSV columns as text if headers or identifiers come from untrusted sources. Closing R ends the in-memory session.

A guided tour of the linked views

1. Load example panel A and open Functional annotation. Choose Load synthetic annotations. These sample labels only demonstrate linking. For real data, choose the source format, enter a database release or sample name, then link the file. One table per format is retained for each input dataset. Confirm replacement explicitly. Linking or replacing evidence clears a saved filter.
2. Open Consistency checks and inspect the rows marked Review. In Evidence matrix, select a column group or a record group. Click a record to open its passport. Use the sequence navigator to view a range of symbols. Download a printable HTML passport for that record.
3. In Transcriptome atlas, choose a projection and colour field. Hover for details or click a point to change the active record. Drag across the plot to select a group for FASTA export. Use PCA loadings to see the variables that contributed to each axis. Record changes clear record-level results. Save a session first if you need to revisit a previous analysis.
4. Try Workflow designer. Load Characterize assembly, set the cutoffs in Filtering lab, then return and run the workflow. Use the ORF and motif controls in Transcriptome Analysis to configure its scan. Select and drag steps or use Move up and Move down. The designer checks ordering and commits changes only after every step succeeds. Results appear on the individual pages. Compare assemblies requires at least two loaded datasets.
5. Save workflow exports an ordered JSON recipe with settings. Run saved settings applies the uploaded recipe directly to the active data. It does not replace the on-screen controls. The last completed run is a historical snapshot with its dataset and record number. Import evidence separately on each dataset.
6. Adjust cutoffs in Filtering lab. The preview and sensitivity table update before saving. Save the subset to use it in the matrix, atlas and Assembly comparison. Changes to preview controls do not replace saved results until you submit them. Both filtering pages share the same saved subset. Rerunning the scan clears it.
7. In RNA structure, paste a single dot-bracket line for the current processed sequence and name the source. If local prediction is available, you can select it instead. Inspect an individual position, switch between arc and circle diagrams, and export pairs, PDF or a DBN file. A session and its R script preserve the supplied or calculated notation.
8. In Figure composer, choose up to six panels in display order, then adjust the layout, text size, dimensions and output format. Additional panels become available as results are generated. Review the actual exported file for spacing, especially with long names or narrow panels. Reproduce figure in R saves a script with the current composition and caption.

Reproducing the analysis outside Shiny

Install the same R dependencies using install.R. In Reports and Export, download the R script. Run Rscript reproduce.R in a writable directory. For the figure-specific script use Rscript reproduce-figure.R. The complete ZIP contains an alternative reproduce.R that reads files from the extracted project. Run it with the extracted folder as your working directory. Preserve filenames and all text exactly for checksum verification.

Scripts rebuild the submitted analytical state, write analysis tables and plots into a fresh results directory, and record the R session information. A standalone script embeds the data, including private inputs. The ZIP version avoids embedding a second copy and is preferable for large assemblies. Neither script snapshots packages, reproduces unsaved previews or reruns external annotation tools. For exact UI restoration use the compressed session. Inspect downloaded code and use trusted sources.
