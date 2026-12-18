Sequence representation

Input is UTF-8. A FASTA header extends to the end of its line. The first whitespace-delimited token is the identifier. Record number distinguishes repeated IDs. The original text is retained. The per-record original joins sequence lines, preserving case and internal spacing. Blank lines and line endings are excluded from original_length. The parser treats an unheaded block as one record.

The working sequence is uppercase, with whitespace removed and T converted to U. Automatic detection uses T alone for DNA, U alone for RNA, neither for undetermined and both for mixed. Automatic mode rejects mixed records. Input alphabet does not establish strand, organism or molecule of origin. A coding strand is supplied 5′ to 3′. Template DNA supplied 3′ to 5′ is complemented. A template supplied 5′ to 3′ is reverse-complemented. All subsequent actions start with the processed sequence. T/U substitution is computational alphabet conversion.

Positions are 1-based, inclusive and refer to the processed sequence in the supplied or transcribed orientation. Coordinates count retained gaps and invalid symbols. Explicit deletions can join previously separated bases and shift frames. Complement maps IUPAC symbols and leaves unknown characters untouched. Complement and reversal alone reverse the displayed orientation to 3′ to 5′.

Quality control and composition

Width counts all processed symbols. Length in nucleotides counts canonical bases plus R, Y, S, W, K, M, B, D, H, V and N. Gaps are hyphen and dot. Remaining characters are invalid. Ambiguous, gap and invalid percentages use width. Invalid symbol tables count every occurrence before optional cleaning. Exact repeats compare whole processed strings in the same orientation. Extra copies count occurrences beyond the first.

For canonical count C0 = A + C + G + U, base percentages are 100 × count / C0. GC and AU are 100 × (G + C) / C0 and 100 × (A + U) / C0. Skews are (G − C) / (G + C) and (A − U) / (A + U). Zero denominators give NA. Overall GC pools counts before dividing. No fractional bases are assigned to ambiguity codes.

Entropy is −Σ p log2 p over nonzero canonical proportions, ranging from 0 to 2 bits. It measures base composition and cannot detect every repetitive pattern. Distinct counts occupied canonical categories. Full windows begin at 1 and advance by the specified step. Windows below the entropy cutoff are reported individually. Runs are maximal consecutive identical canonical symbols at or above the chosen minimum. No threshold implies sequence failure. FASTA contains no Phred scores, read error rates or RNA integrity measurements.

All 4^k canonical words are tabulated for k from 1 to 6 using Biostrings. Percentages divide by the number of overlapping, entirely canonical words, never joining records or bridging excluded positions. The positional view displays the first 500 symbols. Scatter, window and motif figures use at most 15,000 evenly spaced observations. The k-mer chart displays up to 20 leading words and the comparison chart up to 12 by mean frequency. The invalid-symbol chart shows up to 30 symbol categories.

Motifs and RNA features

Motif matches may overlap. T in patterns is interpreted as U. IUPAC mode expands pattern positions to canonical alternatives without guessing bases in the subject. Literal mode compares symbols exactly. Reverse hits map back to ascending input coordinates. The match column is in input orientation and oriented is read on the matching strand. Context includes up to six flanking symbols on each side. Palindromic searches on both strands can therefore report two strand-specific hits at one locus.

Terminal A means an uninterrupted A tract reaching the last symbol. Tail trimming requires explicit confirmation. No tract in an assembly does not rule out biological polyadenylation. AAUAAA and AUUAAA are candidate polyadenylation signals. AUUUA is an AU-rich motif. Fully canonical windows meeting the chosen GC, AU or A percentage are listed separately. Internal A windows exclude both ends. These simple screens do not establish regulation or cleavage sites.

Candidate ORFs and codons

Genetic code tables 1, 2, 4 and 11 come from Biostrings::getGeneticCode. The start list defaults to AUG independently of code. Confirm organism-specific alternatives yourself. The standard stops are UAA, UAG and UGA. Each allowed start pairs with the first downstream in-frame stop. Nested starts and overlapping frames are retained. Ambiguous triplets interrupt a candidate. Gapped and invalid records are excluded from ORF scans. Optional partial mode accepts a start extending to the last complete codon at the 3′ boundary without a stop. It does not infer a missing start.

Frame 1, 2 or 3 is relative to the scanned strand. Reverse coordinates [a,b] become [width − b + 1, width − a + 1]. Nucleotide span includes the terminal stop if present. Coverage is 100 × span / transcript length. Peptide length excludes the stop. All longest peptide ties are flagged. Display order prioritizes longer peptides, then complete candidates and earlier coordinates. The track shows at most 100 candidates. Predicted ORF translation uses initiator M and omits the terminal stop. General frame translation uses the ordinary triplet mapping, X for ambiguous triplets and * for stops, omitting incomplete terminal codons.

Only a forward selected ORF anchors candidate UTRs. The 5′ region precedes its start. The 3′ region follows a complete stop. Candidate uORFs are complete forward hits fully within the 5′ region under the same search settings. ORFs alone cannot establish protein-coding function, transcript boundaries or validated CDSs.

Codon tables count nonoverlapping complete canonical triplets in the specified region. Each CDS starts at frame 1. The selected ORF is read in its own frame 1 using its original scan code. Ambiguous codons are excluded without shifting frame. Counts include internal and terminal stops. Triplet percentages use all counted codons. GC1, GC2 and GC3 use these same codons, counting G or C at the given position. Amino acid percentages use sense codons and the ordinary genetic code, including for alternative start triplets. RSCU equals count × number of synonyms / total count for the amino acid. Stops and unobserved amino acid families have undefined RSCU. Exploratory frame results may include UTRs. CAI is not calculated.

Assemblies and comparisons

Lengths include ambiguous nucleotides. Quartiles use R quantile type 7. Sort lengths descending and accumulate until reaching at least 50% or 90% of total nucleotides. The last length included is N50 or N90 and the number included is L50 or L90. The proportion with ORFs uses eligible transcripts only. A scanned transcript with no hit contributes zero to the distribution of longest peptide lengths. An excluded record contributes NA. Length categories use 200, 500, 1,000 and 2,000 nt as inclusive lower boundaries.

Filters combine by intersection with inclusive thresholds. The ID filter is a case-sensitive literal substring. Undefined GC is retained when the entire 0–100 range is allowed. Active GC bounds exclude unknown GC. ORF length and coverage filters use independent record maxima. The scan motif is searched on the forward sequence even if both ORF strands are enabled.

Exact overlap compares sets of distinct processed strings. Jaccard is intersection size / union size. Motif density equals 1,000 × overlapping forward hits / total nucleotides. Group comparisons pool k-mer and optional CDS codon counts within datasets. Mean entropy is the unweighted mean among defined record entropies. Optional hierarchical clustering discards k-mer columns with missing values or zero sample variance, centers and scales remaining percentages across datasets by sample standard deviation, then applies Euclidean distance and average linkage. Negative nodes index the leaf key and positive nodes reference merge steps.

These summaries cannot estimate BUSCO completeness, assembly correctness, expression, differential expression, gene count or biological transcript integrity. Composition differences may reflect input selection, technology or preprocessing.

Linking evidence

Each evidence file is a rectangular UTF-8 TSV, optionally compressed with gzip. Record IDs are matched exactly and case-sensitively to the first FASTA token. Unmatched IDs and IDs shared by several FASTA records are withheld from joins. An import with no unambiguous matches fails. A source may have many hits per transcript. The matrix collapses distinct nonempty values in file order, separated by a vertical bar. Inspect source rows for original associations. Empty fields, a hyphen and a single period indicate missing annotations.

Custom TSV requires id and one or more of annotation, domain, GO and pathway. InterProScan uses signature accession and the InterPro description when available, otherwise the signature description, plus optional GO and pathway columns. eggNOG-mapper uses the #query header with Description and optional GOs, KEGG_Pathway and PFAMs. Provide a transcript ID mapping first if protein IDs differ. A linked description, domain, GO or pathway suffices for functional coverage. The denominator includes every record in the length group. Zero linked terms without a supplied functional source carries no inference about biological function.

BLAST and DIAMOND imports accept standard tabular fields in the order qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore, optionally followed by qlen and slen. The best score is the maximum individual bit score per transcript. All distinct subjects tied at that score are shown. Scores are never summed across alignments. A hit alone is insufficient to infer function. Salmon reads Name, Length and TPM from a single quant.sf per dataset. Zero is retained and absent TPM remains missing. Length comparisons assume nucleotide query lengths on the same reference.

The consistency checklist counts affected records, evidence rows, files or ORF candidates as indicated by scope. Up to four distinct examples are shown. Review flags include conflicting lengths, multiple labels and ties. They do not prove error. Clear means no violation was observed in that check. Unavailable means the necessary information was absent.

Atlas, filtering and assembly comparisons

Length axes use log10(nt). Abundance uses log10(1 + TPM). PCA uses complete rows for log length, GC, entropy, ambiguity percentage and both skews. Constant columns are removed, then each feature is centered and divided by its sample standard deviation. At least three records and two independent dimensions are required. Percentages show explained variance. Restricting to retained records refits the projection. PCA signs may reverse across systems. The display samples up to 25,000 evenly spaced rows plus the focused record when eligible. Rectangular selection and coordinate export use all eligible records.

The filtering lab intersects criteria on processed records. A positive TPM cutoff excludes missing measurements, while zero disables this criterion. Optional deduplication retains the first qualifying occurrence in input order. Sensitivity rows vary minimum length with other criteria fixed. For each integer x from 1 to 100, Lx is the first rank reaching x percent of nucleotide mass in descending length order and Nx is the corresponding length. auN is the sum of squared lengths divided by total nucleotides. Redundancy counts extra exact copies as a percentage of records. The canonical fraction divides canonical bases by total nucleotides. A nonempty saved subset can appear alongside whole assemblies. Comparing a subset with its parent describes filtering effects and does not constitute independent replication.

Secondary structure

Dot-bracket imports require balanced nested parentheses and dots on a gap-free IUPAC sequence up to 5,000 nt. Pseudoknots are unsupported. A pair links two 1-based positions. AU, UA, GC and CG are canonical, GU and UG are wobble, and other combinations are marked separately. Paired percentage is twice the number of pairs divided by length times 100. Arc height and angular placement are graphical coordinates.

Optional local prediction runs ViennaRNA RNAfold with --noPS and --temp on up to 1,500 canonical bases with the program's default model. Temperature is in degrees Celsius and minimum free energy in kcal/mol. Version, predicted notation, energy, temperature and processed sequence checksum are retained. Replays use the saved fold. Prediction concerns a computational model of an isolated sequence and provides no experimental confirmation.
