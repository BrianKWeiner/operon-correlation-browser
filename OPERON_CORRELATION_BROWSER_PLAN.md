# Operon Correlation Browser: rebuild work plan

This document is a brief for Claude Code. It describes a tool that existed around 2007 to 2010, what a modern open-source rebuild should do, what is already known, what is uncertain, and the order to build it in. Read the whole thing before writing any code.

The person you are working with is Brian Weiner, who wrote the original tool while at the Broad Institute. He is a computational biologist, comfortable with Python, and wants short, bottom-line-first updates rather than long narration.

---

## 1. What we are building and why

### 1.1 The original tool

The Operon Correlation Browser was a web page on the Tuberculosis Database (TBDB) site. For any gene in *Mycobacterium tuberculosis* H37Rv it showed, in one picture:

1. The gene and its neighbors along the chromosome, in order, as colored arrows.
2. Predicted operons as bars drawn alongside that row of genes.
3. A triangular heat map above the genes showing how strongly each pair of neighboring genes is co-expressed (Pearson correlation across many expression experiments).
4. Below, the equivalent neighborhood in a series of related genomes, with orthologous genes drawn in the same color, so conserved gene order (synteny) is visible at a glance.

The scientific point is that it combines two independent lines of evidence about which genes work together: co-expression (from expression data) and conserved gene order (from comparative genomics). A block of red in the heat map sitting over a run of genes that stays together across distant species is strong evidence of an operon or functional unit.

The original was built from Perl scripts, MATLAB-rendered heat map images, and pre-drawn image tiles for each gene, assembled into one static HTML page per gene (roughly 4,000 pages). The source code is lost. Nothing needs to be compatible with it. We are reproducing the idea and the look, not the implementation.

### 1.2 The goal now

Two goals, in this order:

1. **Reproduce the tuberculosis browser** with current public data, as a working demo that looks and behaves like the original.
2. **Make it a general, public, open-source Python package** so that anyone can build the same browser for any prokaryotic genome: they pick a reference genome, pick up to about 10 comparison genomes, supply a correlation matrix (or an expression matrix), and get a browser.

Goal 1 is the test case for goal 2. Build the general tool from the start, and treat tuberculosis as its first configuration, rather than hard-coding tuberculosis and generalizing later.

### 1.3 What "done" looks like

- A public-ready Git repository (kept local or private until Brian says to publish) containing an installable Python package with a command-line interface.
- One command builds a self-contained static browser (HTML plus data files) from a configuration file.
- A second command, or a documented script, downloads the tuberculosis inputs and builds the tuberculosis demo end to end.
- The demo opens by double-clicking the HTML file (no server needed) and can also be hosted on GitHub Pages.
- A README that lets a stranger build a browser for their own organism.
- Automated tests that run without network access, using small bundled fixture data.

---

## 2. What the original looked like (the visual specification)

Brian has a screenshot of the original. **Ask him to place it in the repository at `docs/original_screenshot.png` before you start the viewer work, and look at it.** The description below is taken from that screenshot and from his account. Where the two might differ, the screenshot wins.

### 2.1 Layout, top to bottom

**Header**
- Title "OPERON CORRELATION BROWSER" in grey capitals.
- One paragraph of explanatory text: each diamond represents the correlation in expression for the two genes located at the ends of its extended diagonals; dark red is the strongest positive correlation; mouse over a diamond to see the Pearson correlation coefficient for that gene pair.
- A horizontal color scale labelled "Pearson correlation coefficient", running from about -0.6 to 1, in a rainbow-style ramp: dark blue, blue, cyan, green, yellow, orange, red, dark red.
- A small legend thumbnail at top right: a miniature of the whole display with arrows showing how to read a diamond back to its two genes, and a note about the operon bars.

**Navigation row**
- The reference organism name, large and centered, in grey italic: "*Mycobacterium tuberculosis* H37Rv".
- Left of it: "Move backward by X genes" with three buttons: -10, -5, -1.
- Right of it: "Move forward by X genes" with three buttons: +1, +5, +10.
- Pressing a button moves the center gene by that many positions along the chromosome and redraws everything.

**Correlation triangle**
- A black rectangle containing a triangular heat map. It is a square correlation matrix for the genes in view, rotated 45 degrees so that the matrix diagonal lies along the row of genes and the upper triangle points upward.
- Each cell is a diamond. The diamond for genes *i* and *j* sits at the apex of the two diagonals rising from gene *i* and gene *j*. Diamonds near the bottom are adjacent gene pairs. The single diamond at the top is the first gene against the last gene in view.
- Color is the Pearson correlation on the scale above.

**Reference gene row**
- 15 genes in view (in the screenshot, Rv2237 through Rv2250A, centered on Rv2244).
- Each gene is a block arrow with a pointed end showing strand direction, labelled with its locus tag.
- Each of the 15 positions has its own distinct fill color. Colors are assigned by position within the current view, so they change as you navigate.
- Thin colored bars run alongside the gene row. These mark predicted operons: one bar spans all the genes in one predicted operon. Brian's example: a teal bar spanning Rv2244 to Rv2247 means those four genes are predicted to be one operon.
- The first version showed a single operon prediction. Later versions showed several at once: the legend thumbnail at top right of the screenshot shows four rows of grey bars labelled "grey bars = predicted operons", which Brian recalls as the four operon prediction sets available at the time. Different prediction sets disagree about where operons start and end, and seeing them stacked makes the disagreement visible. See section 6.4 for how the rebuild handles this.

**Comparative genome rows**
- Heading "Orthologous genes in other genomes", with the note "Orthologs are displayed in the same color; black indicates that no match exists."
- One row per comparison genome, ordered from most closely related to most distant. In the original:
  1. *Mycobacterium leprae* TN
  2. *Mycobacterium avium* 104
  3. *Mycobacterium smegmatis* str. MC2 155
  4. *Rhodococcus* sp. RHA1
  5. *Streptomyces avermitilis* MA-4680
- Each row shows 15 genes from that genome as block arrows labelled with that genome's locus tags, with the organism name in italics beneath.
- How each row is chosen: take the center gene of the reference view (the anchor, Rv2244 in the screenshot), find its ortholog in the comparison genome, and draw the 15-gene neighborhood centered on that ortholog.
- How each row is colored: every gene in the comparison row that is an ortholog of one of the 15 reference genes in view takes that reference gene's color. Genes with no ortholog among the 15 reference genes in view are black with white text.
- Reading down a column of matching colors shows conserved gene order. Colors that drift sideways or disappear show rearrangement or gene loss.

### 2.2 Behavior to keep

- Navigation by 1, 5 and 10 genes in each direction.
- Hovering a diamond shows the Pearson correlation for that pair.
- The whole display redraws around the new center gene.

### 2.3 Improvements that are in scope

These were not in the original but are cheap now and Brian has agreed they are welcome:

- Jump to any gene by typing a locus tag or gene name.
- The current gene in the URL (for example `#Rv2244`) so views can be bookmarked and shared.
- Hover on any gene shows locus tag, gene name, product, coordinates and strand.
- Hover on a diamond also names the two genes and highlights them.
- Click a gene in the reference row to re-center on it.
- Marks on the reference gene row showing experimentally mapped transcription start sites and transcript 3' ends, so that internal promoters and terminators inside predicted operons are visible (section 6.8).

Do not add features beyond this list without asking. The value of the tool is that it is one clear picture.

---

## 3. Known facts, and how sure we are of each

### 3.1 Verified during planning (November 2026)

- The H37Rv reference genome is in RefSeq as `NC_000962.3`, assembly `GCF_000195955.2`.
- NCBI's COG database had a 2024 release covering 2,296 species, downloadable from `https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data`. It keeps mostly one representative genome per genus, so it will not contain all the mycobacteria we need. It is not suitable as our ortholog source.
- NCBI's Protein Clusters resource (probably what the original used) does not separate orthologs from paralogs in its automatic clusters. It is not suitable either.
- Public *M. tuberculosis* expression compendia exist. Three were found:
  - Jiang et al. 2016, *Scientific Reports*, doi:10.1038/srep28422. 303 H37Rv-only microarrays from GEO covering 3,411 genes. A corrigendum (doi:10.1038/srep40563) added the expression matrix as supplementary data.
  - Peterson et al. 2014, *Nucleic Acids Research*, doi:10.1093/nar/gku777. A regulatory network model built on a compendium of 2,325 public transcriptome profiles.
  - Bustad et al. 2025, *Frontiers in Tuberculosis*, doi:10.3389/ftubr.2025.1500899. An RNA-seq compendium combined with a transcription-factor induction microarray set.

- A help page for the tool is still online at `https://tbdb.bu.edu/tbdb_sysbio/OperonBrowser.html` (footer: 2013 Galagan Lab, Boston University; 2010 Broad Institute and Stanford). It is documentation only. The interactive tool behind its "GO" button does not appear to work. It confirms several details of the last deployed version:
  - Correlations were Pearson coefficients computed from 1,260 dual-dye microarray chips.
  - Users entered a gene identifier and pressed GO, in addition to the 1, 5 and 10 gene jumps.
  - Colored bars marked operon predictions; black genes had no ortholog match.
  - Hovering a gene showed locus ID, gene symbol and description.
  - A screenshot is at `https://tbdb.bu.edu/tbdb_sysbio/assets/images/tbdb/OperonBrowser1.jpg`. Save a copy to `docs/` as a second visual reference.
- Published operon predictions for *M. tuberculosis* that could each become a track (check availability, format and licence of each):
  - Roback et al. 2007, *Nucleic Acids Research*, doi:10.1093/nar/gkm518. Logistic regression on intergenic distance and expression correlation from over 474 microarray experiments.
  - MycoperonDB, Ranjan et al. 2006, *BMC Bioinformatics*, doi:10.1186/1471-2105-7-S5-S9. Computational operons and transcription units for five mycobacterial genomes.
  - REMap, Pelly et al. 2016 (PMC4967370). An operon map from RNA-seq in exponential and stationary phase: 749 operons covering at least 58.4 percent of genes.
  - COSMO, 2022 bioRxiv preprint doi:10.1101/2022.06.14.496048. Condition-specific operon mapping from RNA-seq. Relevant to section 6.4.1. It was run on *M. tuberculosis*, but on nine Beijing-lineage clinical isolates (aligned to H37Rv), with and without sub-inhibitory rifampicin. It reports more and shorter operons under rifampicin than in controls. **The preprint gives no data accessions, no code repository, and an empty data availability section, so its operon calls are not currently obtainable.** Treat it as evidence for the idea, not as a data source, unless a published version with data has appeared since. Check once.
- Experimental maps of where transcripts start and end in *M. tuberculosis*, for the site marks described in section 6.8:
  - Transcription start sites: Cortes et al. 2013, *Cell Reports*, doi:10.1016/j.celrep.2013.10.031 (over 4,000 start sites, exponential growth and starvation, published under CC BY 3.0). Shell et al. 2015, *PLoS Genetics* (a complementary start-site map; find the DOI and supplementary tables). Ju et al. 2024, *Nature*, doi:10.1038/s41586-024-07105-9 (8,873 start sites by SEnd-seq, which recovers most earlier sites and adds new ones).
  - Transcript 3' ends: D'Halluin et al. 2023, *iScience* (Term-seq in *M. tuberculosis*; PMC10122055). Its findings matter for how this is displayed: most termination it detected was premature and fell inside coding regions, termination was dominated by the Rho factor, and few sites matched classic hairpin terminators.
  - A caution from Ju et al. 2024: most *M. tuberculosis* transcripts were found to be incomplete, with 3' ends 200 to 500 nucleotides downstream of the start, and these were attributed mainly to paused RNA polymerase rather than termination. So a mapped 3' end is not necessarily a terminator.

### 3.2 From memory, not verified. Check each before relying on it

- RefSeq accessions for the comparison genomes are believed to be: *M. leprae* TN `NC_002677`; *M. avium* 104 `NC_008595`; *M. smegmatis* MC2 155 `NC_008596`; *Rhodococcus jostii* RHA1 `NC_008268` (chromosome; this strain also has large plasmids); *Streptomyces avermitilis* MA-4680 `NC_003155` (linear chromosome). Confirm each accession and its current version, and record the assembly accession (`GCF_...`) for each.
- Organism names have changed since 2007. *Mycobacterium smegmatis* is now often listed as *Mycolicibacterium smegmatis*, and *Rhodococcus* sp. RHA1 as *Rhodococcus jostii* RHA1. Display names must come from the configuration file, not from the GenBank record, so the builder of a browser controls what is shown.
- **Locus tags are a likely trap.** RefSeq re-annotated most bacterial genomes with its own pipeline and issued new locus tags (of the form `PREFIX_RS12345`), keeping the familiar ones in an `old_locus_tag` qualifier. H37Rv is believed to have kept its `Rv` tags. The others probably have not. The screenshot shows the classic tags (`ML1654`, `MAV_2196`, `MSMEG_4326`, `ro01199`, `SAV5786`). Published expression data will use classic tags too. Inspect the actual files and decide per genome which record to use (RefSeq `GCF_` or the original GenBank/INSDC `GCA_` submission) and which qualifier to display. Section 6.1 covers this.

### 3.3 Known to be unrecoverable

- The original source code.
- The exact expression dataset, ortholog table and operon predictions used in 2007. The rebuilt tuberculosis browser will look similar to the screenshot, not identical. That is expected and acceptable.

### 3.4 Possibly recoverable, low priority

The original pages were served at `http://www.broadinstitute.org/annotation/tbdb/operon/` (static pages named by locus tag, for example `Rv2244.html`) and linked from `http://genome.tbdb.org/annotation/genome/tbdb/OperonBrowser.html`. The site later moved to `https://tbdb.bu.edu/tbdb_sysbio/`. If the Internet Archive holds copies of the per-gene pages from either location, they would be a useful visual reference and could supply the original operon calls. Also view the source of the surviving help page to see where its GO button pointed. Check once, briefly. Do not spend long on it, and do not try to repair the old site: it belongs to Boston University.

---

## 4. Architecture

### 4.1 The decision

**A Python package does all the data work and writes a static site. A single HTML page with plain JavaScript draws everything in the browser.**

Reasons:

- Python is what Brian and most likely users know, and it has the libraries for the data work (Biopython, pandas, NumPy).
- Drawing in the browser means one page for the whole genome instead of 4,000 pre-rendered pages, and navigation is instant.
- A static site needs no server, can be emailed as a folder, and can be hosted free on GitHub Pages.

### 4.2 Constraints on the viewer

- No build step and no framework. Plain HTML, CSS and JavaScript, drawing with SVG. A biologist should be able to open the file and read it.
- No runtime dependency on a content delivery network. Anything needed is vendored into the output folder so the browser works offline.
- **It must work when opened directly from disk (`file://`).** Browsers block `fetch` of local files, so data cannot be loaded as JSON over `fetch`. Write the data as a JavaScript file that assigns to a global (for example `window.OCB_DATA = {...}`) and load it with a `<script>` tag.
- It must work in current Chrome, Firefox and Safari.

### 4.3 Data flow

```
config.yaml
   |
   v
[1 ingest]     GenBank files  ->  per-genome gene tables
[2 orthology]  proteomes      ->  ortholog table (reference gene -> gene in each comparison genome)
[3 correlate]  expression or correlation matrix -> banded neighbor correlations for the reference
[4 operons]    operon file, or built-in prediction -> operon membership for the reference
[5 bundle]     everything above -> data.js + viewer files in an output folder
```

Each stage writes its result to an intermediate file in a work directory, so a stage can be re-run alone and its output inspected. Stages 2, 3 and 4 each accept a user-supplied file in place of computing one.

### 4.4 Suggested repository layout

```
operon-correlation-browser/
  README.md
  LICENSE
  pyproject.toml
  src/ocb/
    cli.py            command-line entry points
    config.py         configuration loading and validation
    ingest.py         GenBank parsing
    orthology.py      reciprocal best hits, or loading a supplied table
    correlation.py    expression -> correlation, banding, loading a supplied matrix
    operons.py        loading or predicting operons
    bundle.py         writing the output site
    viewer/           index.html, viewer.js, viewer.css (copied into every build)
  examples/
    tuberculosis/
      config.yaml
      fetch_data.py   downloads inputs, verifies checksums
      README.md       sources, versions, licences, how the demo was built
  tests/
    fixtures/         tiny synthetic genomes and matrices
  docs/
    original_screenshot.png
    data_formats.md
```

The package name `ocb` and the repository name are placeholders. Ask Brian (section 10).

---

## 5. Inputs and file formats

Write these up for users in `docs/data_formats.md`. Validate every input on load and fail with a message that names the file, the row and the problem.

### 5.1 Configuration file (YAML)

It must express at least:

- Reference genome: path to a GenBank file, display name, which qualifier to use as the gene identifier.
- Comparison genomes: an ordered list, each with a path, display name and identifier qualifier. The order in the file is the order of rows in the browser. The user is responsible for ordering by evolutionary distance. Enforce a maximum (default 10) with a clear error.
- Expression input: either an expression matrix or a ready-made correlation matrix.
- Optional operon prediction sets: an ordered list, each with a path, a short display name and a citation or source note. Enforce a maximum (default 6) with a clear error.
- Optional ortholog table.
- Optional transcript site sets (start sites and 3' ends): an ordered list, each with a path, a short display name, a citation or source note, and the genome accession and version its coordinates refer to.
- Display options: genes in view (default 15, must be odd), color scale minimum and maximum (defaults -0.6 and 1.0 to match the original), title text.
- Output directory.

### 5.2 Genome annotation

- GenBank flat files, plain or gzipped, one per genome. A file may contain several records (chromosome plus plasmids).
- Take protein-coding genes from `CDS` features. Also take `tRNA`, `rRNA` and other RNA genes so the gene order is complete, and mark their type. They will have no ortholog and usually no expression data.
- Per gene, record: identifier, gene name if any, product, replicon, start, end, strand, type, pseudogene flag, protein sequence if any.

### 5.3 Expression or correlation data

Accept either:

- **Expression matrix**: a delimited text file, rows are genes, first column is the gene identifier, remaining columns are samples, values are (log-scale) expression. The tool computes Pearson correlation.
- **Correlation matrix**: a square delimited file with gene identifiers as both header and first column, or a long-format file with columns `gene_a`, `gene_b`, `r`.

Identifiers must match the reference genome's gene identifiers. Report how many reference genes were matched, how many were not, and list the unmatched ones in a log file. A low match rate (say under 80 percent) is a warning, since it usually means an identifier mismatch rather than missing data.

### 5.4 Ortholog table (optional)

Delimited text, one row per reference gene, one column per comparison genome, each cell holding the orthologous gene identifier or empty. This is also the format the orthology stage writes, so users can inspect and hand-edit it.

### 5.5 Operon file (optional)

One file per prediction set. Delimited text with two required columns: gene identifier and operon identifier. Genes absent from the file are treated as not in any predicted operon in that set.

A gene may appear on more than one row with different operon identifiers. This is deliberate: it lets a set describe overlapping transcription units (for example a five-gene unit and a four-gene sub-unit within it), which section 6.4.1 explains. An optional third column, `condition`, labels the condition under which that unit was observed.

### 5.6 Transcript site file (optional)

One file per site set. Delimited text, one row per site:

| Column | Required | Meaning |
|---|---|---|
| `replicon` | yes | Accession of the replicon the coordinate is on |
| `position` | yes | 1-based coordinate of the site |
| `strand` | yes | `+` or `-` |
| `type` | yes | `start` (transcription start site) or `end` (transcript 3' end) |
| `class` | no | Free text from the source, for example primary, internal, antisense |
| `condition` | no | Condition in which the site was observed |
| `score` | no | Read count, confidence or similar, as given by the source |

Also accept the same information as GFF3 or BED, since published site lists often come that way.

---

## 6. The parts that need care

### 6.1 Gene identifiers

This is the most likely source of silent wrong results.

- The same gene can carry a classic locus tag, a RefSeq locus tag, a protein accession and a gene name. Expression data, the genome file and the user's expectations may each use a different one.
- Make the identifier qualifier configurable per genome (`locus_tag`, `old_locus_tag`, or a fallback order).
- When `old_locus_tag` holds several values, document and apply a consistent rule.
- For the tuberculosis demo, the displayed labels should match the classic tags in the screenshot wherever the data allows.
- Never drop a gene because its identifier is missing or duplicated. Generate a stable placeholder and report it.

### 6.2 Orthology

- Default method: reciprocal best hits between the reference proteome and each comparison proteome. Gene A in the reference and gene B in the comparison genome are orthologs if B is A's best hit and A is B's best hit, subject to thresholds.
- Use an established search tool (DIAMOND, BLAST+ or MMseqs2). Choose one as the default on the basis of ease of installation for users, and say which and why in the README. Detect whether it is installed and give an actionable error if not.
- Expose thresholds (E-value, minimum identity, minimum alignment coverage) in the configuration with sensible defaults, and record the values used in the output.
- Each reference gene maps to at most one gene per comparison genome. Paralogs and gene families are a known limitation of reciprocal best hits. State it in the documentation rather than trying to solve it.
- Comparisons are reference-versus-each, not all-versus-all. That is all the display needs.
- Pseudogenes have no protein sequence and so no ortholog. *M. leprae* has a great many pseudogenes, so expect many black genes in that row. That is correct, not a bug.

### 6.3 Correlation

- Pearson correlation across samples, computed for pairs of genes. Handle missing values pairwise, and require a minimum number of shared samples (configurable) before reporting a value. Otherwise the pair is "no data".
- Genes with zero variance have undefined correlation: "no data".
- **Only store what the viewer can show.** With *n* genes in view, the viewer needs correlations between genes at most *n* - 1 positions apart. Store a band: for each gene, its correlation with the next *k* genes along the replicon, where *k* is the maximum allowed genes-in-view minus one. For a 4,000-gene genome this is small. Do not ship the full matrix.
- Round stored values to 3 decimal places.
- "Position" means order along the replicon over all genes shown in the gene row, including RNA genes and pseudogenes that have no expression data. Those appear in the triangle as "no data" cells.

### 6.4 Operons

**Decided with Brian: the browser supports several operon prediction sets at once, and the viewer lets the user choose which to show.**

- Each prediction set is one track: a thin row of bars next to the reference gene row. Tracks stack, as in the legend thumbnail of the original.
- The viewer has a control listing every prediction set in the build by its display name, with a checkbox for each. Any combination can be shown, including none. The choice is kept in the URL alongside the current gene.
- Each visible track is labelled with its short name at the left edge. Hovering a bar shows the set name, the operon identifier, its member genes and the condition label if there is one.
- Within a track, color each bar distinctly from its neighbors so adjacent operons are distinguishable. Overlapping units within one set (see 6.4.1) are drawn on separate sub-rows of that track so neither hides the other.
- A single-gene operon gets no bar.
- Built-in predictions, available for any genome and labelled clearly as heuristics:
  1. Distance only: consecutive genes on the same strand with an intergenic gap below a configurable threshold are placed in the same operon.
  2. Distance plus correlation: as above, and adjacent genes must also exceed a configurable correlation threshold. Brian's 2007 work found these two features were the most informative.
- User-supplied prediction sets are shown in the order given in the configuration, followed by any built-in ones the configuration enables.
- Where the stacked tracks sit relative to the gene row (all above, all below, or split) is a layout choice to settle with Brian at the milestone 1 checkpoint, using synthetic data with three or four tracks.

#### 6.4.1 Why several tracks: operons are not fixed

Brian's working view, which the design should serve: operons behave somewhat like alternative splicing in eukaryotes. The same run of genes can be transcribed as different units under different conditions, for example five genes read through as one transcript in one environment and only four in another. This is consistent with what is known about bacterial transcription (internal promoters, internal terminators and attenuation produce sub-operons), and condition-specific operon mapping from RNA-seq is an active research area (see COSMO in section 3.1).

Consequences for the design:

- Do not treat any one prediction set as the truth, and do not merge sets into a consensus by default. Show them side by side.
- The operon file format allows overlapping units and a condition label (section 5.5) so that condition-specific maps can be loaded as they are.
- The heat map is the complementary evidence: a correlation block that covers only part of a predicted operon, or extends past it, is exactly the kind of case this view should make easy to spot.

**Possible later extension, not in scope now:** several named correlation matrices in one build (for example one per condition or per dataset) with a viewer control to switch between them, so the user can see an operon's correlation block change with condition. Do not build this yet, but do not design it out: key the correlation data in the bundle by a dataset name rather than assuming there is only one.

### 6.5 Choosing and orienting the comparison neighborhoods

- Anchor on the ortholog of the center reference gene.
- **If the center gene has no ortholog in a comparison genome.** The original showed nothing for that genome: a plain line representing DNA across the row with a "missing ortholog anchor" message. **Decided with Brian: the rebuild does better.** Use the nearest gene in the current reference view that does have an ortholog in that genome, and draw the comparison neighborhood positioned so that ortholog sits directly under its reference gene (so the row is shifted, not re-centered, and columns still line up). Rules:
  - "Nearest" means fewest gene positions from the center gene. On a tie, prefer the gene in the same predicted operon as the center gene if the first visible prediction set says so, otherwise the upstream one.
  - Mark the row so the substitution is obvious: a short note such as "anchored on Rv2245 (no ortholog of Rv2244)" and a visible marker on the substitute anchor gene.
  - The position under the center gene is then whatever gene lies there in the comparison genome, drawn black like any other gene without an ortholog in view.
  - If no gene in the current view has an ortholog in that genome, fall back to the original behavior: a plain line across the row with a "no ortholog anchor in this region" message.
- **Orientation.** If the anchor ortholog lies on the opposite strand from the reference gene, the comparison neighborhood reads backwards and synteny looks scrambled when it is in fact conserved. Flip such rows (reverse the order and the arrow directions) so that the anchor points the same way as the reference gene, and mark the row as flipped. Provide a toggle to turn automatic flipping off. The original's behavior here is not known.
- Comparison rows show the same number of genes as the reference row.

### 6.6 Genome topology and replicons

- Most bacterial chromosomes are circular, so the view should wrap around the origin rather than stopping at the first or last gene. Some are linear (*Streptomyces*). Read topology from the GenBank record and allow an override in the configuration.
- Genomes may have several replicons. Navigation runs along one replicon at a time. The reference replicon is shown next to the organism name when there is more than one.
- At the end of a linear replicon the view shows blank positions rather than wrapping.

### 6.7 Colors

- The correlation ramp should match the original: a rainbow-style ramp from dark blue through cyan, green, yellow and orange to dark red, over a configurable range defaulting to -0.6 to 1.0. Values below the minimum clamp to the lowest color. "No data" is a neutral dark grey, distinguishable from every color on the ramp.
- Rainbow ramps are hard for color-blind viewers. Offer one alternative color-blind-safe ramp as a viewer option. The default stays faithful to the original.
- The gene palette needs as many clearly distinct colors as genes in view, each readable with a dark text label. Take the 15 from the screenshot as the starting palette and extend it for larger views.
- Black with white text is reserved for "no ortholog in view".

### 6.8 Transcription start and end marks

**Requested by Brian.** The purpose is to show direct evidence for the idea in section 6.4.1: if a predicted operon has a mapped start site in the middle of it, or a mapped 3' end before its last gene, that is an internal promoter or terminator, and the operon can be transcribed as more than one unit.

**What is drawn**

- A transcription start site is a small bent arrow (the conventional promoter symbol: a short vertical stem with a horizontal arrowhead) pointing in the direction of transcription.
- A transcript 3' end is a small "T" shaped stop mark.
- Marks sit in a thin lane directly against the reference gene row. Forward-strand sites go in a lane above the genes and reverse-strand sites in a lane below, so the lane itself shows the strand and marks for opposite strands never collide. Operon tracks stack outside these lanes. Check this arrangement with Brian at the milestone 1 checkpoint.
- Only the reference genome gets marks. Comparison rows do not.

**Placing a mark on a schematic row**

The gene row is not to scale: every gene is the same width. So a genomic coordinate has to be mapped onto the schematic:

- A site inside a gene is placed at the same fractional distance along that gene's tile as it lies along the gene.
- A site between two genes is placed in the gap between their tiles, at the fractional distance across the intergenic region. Leave enough gap between tiles for a mark to be visible.
- Several sites that would land on top of each other are nudged apart or collapsed into one mark with a count. Hovering lists them all.

**Emphasis**

- Classify each site relative to each visible operon prediction: at the operon's first gene (expected), inside the operon (internal), or outside any operon. Compute this in the viewer so it follows the user's choice of operon tracks.
- Internal sites are the interesting ones. Draw them at full strength and the expected ones more faintly. An internal start site just upstream of a gene inside an operon, on the same strand, is the clearest internal promoter signal.
- Antisense sites (on the strand opposite the gene they fall in) are drawn but de-emphasized, with a viewer option to hide them.

**Controls and hover**

- The viewer control that lists operon tracks also lists site sets, each with a checkbox, and separate toggles for starts and ends.
- If sites carry condition labels, offer a filter by condition. This is where condition-dependent transcription becomes visible.
- Hover shows type, coordinate, strand, source set, class, condition and score.

**Wording and caveats, which matter here**

- Label what the data is, not what one hopes it means. Use "mapped 3' end" in the interface, not "terminator", unless the source set specifically calls its sites terminators. In *M. tuberculosis* many mapped 3' ends appear to reflect paused polymerase or premature termination inside genes rather than classic terminators (section 3.1).
- Do not add computationally predicted hairpin terminators as a default layer for tuberculosis. The Term-seq evidence is that termination there is mostly Rho-dependent and few sites match hairpin terminators. A user may still supply predicted sites as their own set.
- Expect a lot of marks. Thousands of start sites over about 4,000 genes means several per view. If the display is cluttered, default to showing primary and internal sense-strand sites only, and let the user turn on the rest.

**Coordinates**

- Published site lists are tied to a specific genome version. The H37Rv sequence has been revised, so coordinates from an older version may be shifted relative to `NC_000962.3`. Each site set declares its genome version in the configuration. If it differs from the reference genome in the build, stop with a clear error rather than plotting shifted sites. Converting between versions is the user's job, though the tuberculosis example should include the conversion if any of its sources need one.
- Sanity check after loading: a large share of start sites should fall within a few hundred bases upstream of a gene start, or exactly on it (about a quarter of *M. tuberculosis* genes with a primary start site are leaderless, with transcription starting at the start codon). If they do not, suspect a coordinate or strand problem and report it.

---

## 7. Command-line interface

Keep it small. Names are suggestions.

- `ocb build CONFIG` runs all stages and writes the site.
- `ocb build CONFIG --stage orthology` (and likewise for other stages) re-runs one stage.
- `ocb validate CONFIG` checks every input and reports identifier match rates without building.
- `ocb init DIR` writes a commented example configuration.

Every run prints a short summary: genes per genome, orthologs found per comparison genome, reference genes with expression data, operons, output location. The same summary is written into the output folder and shown on an "About this build" panel in the viewer, together with the tool version, the date, and the input file names. Someone looking at a browser months later should be able to tell what data it was built from.

---

## 8. The tuberculosis demo

### 8.1 Genomes

Reference: *M. tuberculosis* H37Rv. Comparison genomes, in this order: *M. leprae* TN, *M. avium* 104, *M. smegmatis* MC2 155, *Rhodococcus* sp. RHA1, *S. avermitilis* MA-4680. Display names as written here, to match the original.

`examples/tuberculosis/fetch_data.py` downloads the files from NCBI, records the accession and version of each, and verifies checksums on later runs. Downloaded data goes in a git-ignored directory.

### 8.2 Expression data

For reference, the last deployed original computed correlations from 1,260 dual-dye microarray chips held by TBDB. That exact set is not available as a single download as far as is known. A larger modern compendium is closer in spirit to the original than a small one.

Recommended starting point: the 303-array H37Rv matrix from Jiang et al. 2016 (via the corrigendum's supplementary data), because it is a single ready-made gene-by-sample table restricted to one strain. Before committing to it, check:

1. That the matrix is actually downloadable and in a usable format.
2. How many H37Rv genes it covers and whether identifiers match.
3. Its licence and whether the derived correlation values may be redistributed in a public repository.

If it fails on any of these, evaluate the other two compendia in section 3.1, or assemble a matrix from GEO series directly. Report the options and a recommendation to Brian rather than choosing silently. The choice of dataset shapes what the demo shows.

Whichever is chosen, document the source, citation, licence and any processing in `examples/tuberculosis/README.md`, and show the citation in the viewer's "About this build" panel.

### 8.3 Operon prediction sets for the demo

Aim for three or four tracks, echoing the four in the original:

- The two built-in heuristics.
- As many of the published sets in section 3.1 as can be obtained in usable form with a licence that allows redistribution of the derived track. An RNA-seq based map (REMap) alongside a model-based one (Roback et al.) is the most informative pairing, because they rest on different evidence.

Report to Brian which sets were obtainable and which were not, with reasons. Cite each set in the viewer's "About this build" panel.

### 8.4 Transcript site sets for the demo

- Start sites: begin with Cortes et al. 2013, because its licence is permissive and it covers two conditions (exponential growth and starvation), which gives the condition filter something to show. Add Shell et al. 2015 and Ju et al. 2024 if their site tables are obtainable and redistributable.
- 3' ends: D'Halluin et al. 2023 Term-seq sites, if the table is obtainable.
- For each source, confirm the genome version of its coordinates, the strand convention, and the licence. Report to Brian what was obtained.
- Useful check with Brian once it is on screen: pick a few operons he knows well and see whether the internal marks agree with what is known about them.

### 8.5 What to commit

- Commit code, configuration and the fetch script.
- Do not commit raw genome or expression files.
- The built demo site is small enough to commit or to publish through GitHub Pages, but only if the licences of the inputs allow redistribution of the derived data. Check before doing so, and tell Brian what you found.
- Decided 2026-11-28: the processed inputs and the public demo site are published as GitHub release assets (`ocb-tuberculosis-data.zip`, `ocb-tuberculosis-site.zip`, built by `examples/tuberculosis/package_release.py`), never in the git history. Only redistributable sets go in: the REMap operon maps (no reuse licence) are left out; GEO, NCBI and the CC BY / CC BY-NC sets are included with their licences stated.

### 8.6 Checking the demo against the original

Open the demo at Rv2244 and compare with the screenshot:

- The reference row should show the same 15 genes in the same order with the same strand directions (allowing for annotation changes since 2007).
- The comparison rows should be centered on the same or equivalent genes (ML1654, MAV_2193 region, MSMEG_4326 region, ro01199 region, SAV5786 region in the screenshot) and show a broadly similar pattern of conserved colors.
- The heat map in the screenshot has a strong red block over roughly Rv2243 to Rv2247 and a second warm block to the left of it. A similar block structure is expected, though not identical values.

Differences are expected. Large differences (a different neighborhood, no conserved colors, no structure in the heat map) indicate a bug, most likely in identifiers, gene ordering or orientation. Report the comparison to Brian with a screenshot of the new version beside the old.

---

## 9. Build order and checkpoints

Stop at each checkpoint, show Brian the result, and wait for a go-ahead before continuing. Commit at each checkpoint with a clear message.

**Milestone 0: setup.** Repository skeleton, packaging, test runner, linting, continuous integration running the tests. Resolve the open questions in section 10.
*Checkpoint: the questions are answered and an empty package installs and passes a trivial test.*

**Milestone 1: viewer on synthetic data.** Write a generator for a small fake dataset (one reference genome of about 200 genes, three comparison genomes, a correlation band with planted high-correlation blocks, planted rearrangements, inversions and missing orthologs including missing anchors, three or four operon prediction sets that partly disagree and include overlapping units, and start and 3' end sites including some planted inside operons). Build the complete viewer against it: triangle, gene row, stacked operon tracks with the track chooser, start and 3' end marks in their strand lanes, comparison rows with the missing-anchor behavior, navigation, hover, search, URL state.
*Checkpoint: Brian opens the page and reacts to the look and feel. This is the cheapest point to change the design, so get it in front of him early and expect a round of changes.*

**Milestone 2: ingest and bundle.** GenBank parsing, configuration loading and validation, output writing. The viewer now shows real gene order for the tuberculosis genomes, with no orthologs or correlations yet.
*Checkpoint: real gene rows for all six genomes, correct labels and strands, spot-checked against NCBI.*

**Milestone 3: orthology.** Reciprocal best hits, ortholog table output, supplied-table input.
*Checkpoint: ortholog counts per genome reported and plausible (closer relatives should share more genes with H37Rv than distant ones, with allowance for *M. leprae* gene loss). Comparison rows are colored. Compare with the screenshot at Rv2244.*

**Milestone 4: correlation.** Expression data selection per section 8.2, correlation computation, banding.
*Checkpoint: the full tuberculosis demo. Side-by-side comparison with the screenshot per section 8.6.*

**Milestone 5: operons.** Multiple supplied prediction sets, the two built-in heuristics, overlapping units, and the track chooser wired to real data. Obtain published sets per section 8.3.
*Checkpoint: three or four operon tracks on the demo, selectable. Brian reviews places where the sets disagree and where the heat map disagrees with them.*

**Milestone 5b: transcript site marks.** Site file loading (including GFF3 and BED), genome version check, placement on the schematic row, classification against visible operon tracks, toggles and condition filter. Obtain published sets per section 8.4.
*Checkpoint: start and 3' end marks on the demo. Brian reviews a few operons he knows, and decides the default for which classes of site are shown.*

**Milestone 6: generalization check.** Build a browser for an unrelated organism with different characteristics (for example a Gram-negative with plasmids) to shake out tuberculosis-specific assumptions. Synthetic or public expression data is fine. The point is to exercise the pipeline.
*Checkpoint: a second working browser, and a list of anything that had to be fixed.*

**Milestone 7: documentation and release preparation.** README (what it is, a screenshot, install, quick start, building the demo, building your own, data formats, limitations, how to cite, history and credit for the original), `docs/data_formats.md`, example configuration, licence file, changelog, version 0.1.0.
*Checkpoint: Brian reviews the README and decides whether and when to make the repository public.*

---

## 10. Questions to ask Brian before or during milestone 0

1. Repository and package name. "operon-correlation-browser" and `ocb` are placeholders.
2. Licence. MIT and BSD-3-Clause are the common choices for a tool like this. He should also check whether his current employer has any say over open-source releases.
3. Where the repository will live (personal GitHub account or an organization).
4. Whether to publish the demo on GitHub Pages.
5. How he wants to be credited, and whether former colleagues or the Broad Institute and TBDB should be acknowledged.
6. Whether automatic flipping of opposite-strand comparison rows (section 6.5) should be on by default.
7. Where the stacked operon tracks sit relative to the gene row (section 6.4). Settle this at the milestone 1 checkpoint.

Already decided, do not re-ask: the missing-anchor behavior (section 6.5) and multiple selectable operon prediction sets (section 6.4).

Do not block on questions 3 to 5. They are only needed by milestone 7.

---

## 11. Testing

- Unit tests for each stage against the small synthetic fixtures: GenBank parsing (including multi-record files, pseudogenes, RNA genes, missing and duplicated identifiers), reciprocal best hits on a toy proteome with a known answer, correlation with missing values and zero-variance genes, banding with wrap-around, operon prediction with known gaps, configuration validation errors.
- An end-to-end test that builds a site from the fixtures and checks that the output data has the expected structure and values.
- Tests must not need network access or a multi-gigabyte download. Tests that need the external search tool are skipped with a clear message when it is not installed, and run in continuous integration where it is.
- For the viewer, at minimum a scripted check (a headless browser is fine) that the page loads the fixture build without console errors, draws the expected number of genes and diamonds, and that navigation changes the center gene. Also look at it yourself in a real browser at each checkpoint. A page that passes structural checks can still look wrong.
- State plainly in each checkpoint report what was tested and what was not.

---

## 12. Working agreements

- Keep the repository local or private. Do not create a public repository, push to a public remote, or publish to GitHub Pages or PyPI until Brian says so explicitly.
- Do not commit downloaded data, credentials or large binaries.
- When a published dataset, accession or licence detail matters, check the current source rather than relying on this document or on memory. Section 3 says which facts were verified and which were not.
- When something in this plan turns out to be wrong or a better approach appears, say so and propose the change rather than silently following or silently deviating.
- Keep dependencies few and mainstream. Every extra install step loses users.
- Prefer clear code over clever code. The likely readers are biologists who program.
- Report at each checkpoint in a few bullet points: what was done, what was verified, what is uncertain, what decision is needed.
