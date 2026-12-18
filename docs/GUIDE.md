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
