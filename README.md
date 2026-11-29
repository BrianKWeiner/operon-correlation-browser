# Operon Correlation Browser

**See which neighboring genes in a bacterial genome are switched on and off together, and whether related species keep them side by side.**

Genes that work together in bacteria often sit next to each other and are transcribed as one unit, an operon. Two independent kinds of evidence point to such units. The first is co-expression: across hundreds of experiments, genes in one operon rise and fall together. The second is conserved gene order: genes that must work together tend to stay together over evolution, even in distant species. The Operon Correlation Browser puts both in one picture for every gene in a genome, so a block of strong correlation over a run of genes that stays intact across species stands out at a glance.

`ocb` builds that browser for any prokaryotic genome from a GenBank file, related genomes and an expression matrix. The result is a static web site: open `index.html` in a browser, with no server, database or internet connection needed. The repository includes a complete *Mycobacterium tuberculosis* H37Rv example.

![The browser centered on atpH (Rv1307) in M. tuberculosis H37Rv](docs/images/browser_2026-11-29.png)

*Centered on atpH in the ten-gene ATP synthase operon, which makes the enzyme every cell uses to turn a proton gradient into ATP. The solid red block along the base marks genes that rise and fall together across 2,228 RNA-seq samples; the four colored bars below them are published operon predictions, each a letter per publication, with chevrons showing the direction of transcription; the rows at the bottom show the same genes, in the same colors, still side by side in all five related genomes. The switch at the top right redraws everything from the microarray data or from both compendia pooled.*

## Quick start

**Look at the tuberculosis browser** (no install beyond Python 3 and curl):

```bash
git clone https://github.com/BrianKWeiner/operon-correlation-browser
cd operon-correlation-browser
scripts/get_demo.sh            # downloads the prebuilt site from the latest release and opens it
```

**Build the tuberculosis browser from the processed data** (a 130 MB download; no DIAMOND or domain databases needed):

```bash
git clone https://github.com/BrianKWeiner/operon-correlation-browser
cd operon-correlation-browser
python3 -m venv .venv && .venv/bin/pip install -e .                # Python 3.10+
scripts/get_data.sh                     # processed data from the latest release, checksums verified
cd examples/tuberculosis
../../.venv/bin/ocb build config.yaml --stage correlate
../../.venv/bin/ocb build config.yaml --stage operons
../../.venv/bin/ocb build config.yaml --stage bundle
../../.venv/bin/ocb serve site
```

The same tables are useful on their own; [the processed data](#processed-data) describes them.

**Rebuild the tuberculosis browser from the original sources** (downloads about 2 GB; the first run takes a couple of hours, mostly NCBI downloads, and reruns reuse everything already downloaded):

```bash
git clone https://github.com/BrianKWeiner/operon-correlation-browser
cd operon-correlation-browser
python3 -m venv .venv && .venv/bin/pip install -e ".[annotate]"   # Python 3.10+
conda install -c bioconda diamond blast                            # orthologs; COG domains
cd examples/tuberculosis
../../.venv/bin/python fetch_data.py                       # 6 genomes from NCBI (GenBank)
../../.venv/bin/ocb build config.yaml --stage ingest       # gene tables the scripts below need
../../.venv/bin/python -I build_expression.py              # GEO microarray compendium
../../.venv/bin/python -I categorize_samples.py            # condition classes for the microarrays
../../.venv/bin/python -I build_expression_rnaseq.py       # GEO RNA-seq compendium + combined set
../../.venv/bin/python -I fetch_operons.py                 # published operon maps
../../.venv/bin/python -I fetch_sites.py                   # transcription start sites and 3' ends
../../.venv/bin/ocb build config.yaml                      # all stages; writes site/
../../.venv/bin/ocb serve site                             # or open site/index.html
```

Details of each step are in [the tuberculosis example](#the-m-tuberculosis-h37rv-example).

**Build a browser for your own genome:**

```bash
pip install git+https://github.com/BrianKWeiner/operon-correlation-browser
ocb init my_genome             # writes my_genome/config.yaml (commented) and my_genome/data/
#   put your GenBank files and expression matrix in my_genome/data/, edit the paths in config.yaml
ocb validate my_genome/config.yaml
ocb build my_genome/config.yaml
ocb serve my_genome/site       # or double-click my_genome/site/index.html
```

The sections below explain [what the picture shows](#reading-the-picture) and [what each input file looks like](#3-add-your-files).

## Reading the picture

- **The triangle** is a heat map of co-expression. Each diamond is the Pearson correlation between the two genes at the ends of its diagonals, measured across every sample in the expression data. Diamonds along the bottom compare next-door neighbors; higher rows compare genes further apart. Red means the two genes rise and fall together; blue means they move in opposite directions.
- **The gene row** shows the reference genome in order, with gene symbols underneath. Arrows point in the direction of transcription.
- **The genome bar** above the figure is the whole replicon from left to right, with a megabase scale and a red caret at the centered gene. Colored markers above the track mark runs of neighboring genes in the same broad class: ribosomal proteins, amino acid biosynthesis, energy, Mce transporters, ESX secretion, polyketide and lipid biosynthesis, PE/PPE and toxin-antitoxin in the tuberculosis build. Click a marker to jump to the middle of that group, or anywhere else on the bar to jump to the nearest gene. The classes are declared in the config (`gene_classes:`) as name and product patterns, so any organism can have its own.
- **The class key** under that bar stays invisible until the pointer is over the bar, or something inside it takes focus, so the colors are explained on demand instead of occupying the top of the page at all times.
- **The data switch** in the top right of the figure chooses the expression data: in the tuberculosis browser RNA-seq, microarrays, or both pooled. Its hover text explains why r runs hotter on one than another: RNA-seq counts reads and separates levels over a wide dynamic range, while a microarray's probes saturate at the top of their range and sink into background at the bottom, which compresses real differences and pulls r toward zero. Measured over all stored pairs, the standard deviation of r is 0.189 for RNA-seq, 0.152 for microarray and 0.156 for the two pooled.
- **Group switches** sit in the white wedges either side of the triangle, one per layer: operons, promoters and terminators, junctions and predicted binding sites, with a reset on each side that returns to the quiet default of operon predictions only. Each row is measured against the space actually free beside the triangle, so they never cover data.
- **Operon bars** under the genes show published operon predictions, one row per publication, newest first. Each row is labeled with a single colored letter rather than a cramped name: hover it for the publication and source, click it to open the paper. Letter and color are set per set in the config (`letter:` and `color:`). Each bar takes its track's color, carries a thin contrasting edge so a pale one does not wash out, and is filled with chevrons pointing the way the unit is transcribed.
- **Hovering an operon bar** draws a large arrow around that whole unit in the gene row, filled behind the genes so the gaps between them close up and the group reads as one transcript. The unit's gene symbols step down clear of the arrow so they stay readable, and the part of the triangle where every diamond compares two genes of that unit is outlined.
- **Genes a data set never measured** are named rather than left blank. In the tuberculosis build the tRNA, rRNA and ncRNA genes carry no values in either compendium, so their diamonds say so ("Rvnt43 *argU* (tRNA) is not measured in RNA-seq") and clicking one reports missing data instead of drawing empty axes.
- **Pseudogenes** carry a bold badge beside their locus tag, in the gene dialog and in that missing-data message, because an Rv number with no working protein behind it often has nothing for an expression study to measure. Two kinds get it: genes the record tags `/pseudo`, and genes it keeps as a bare entry with no coding sequence at all. Rv2280 is the second kind, which is why no `/pseudo` search finds it. The badge says what a gene is, not why a given measurement is absent: of the 85 tuberculosis genes with no data in any data set, 15 are pseudogenes of either kind, and 17 pseudogenes do have data.
- **Related genomes** appear below. A gene with the same color as a reference gene is its ortholog (the same gene in another species). Black genes have no ortholog among the genes in view. Rows whose region lies on the opposite strand are flipped so they read in the same direction as the reference.

Interacting with the browser:

- **Navigate** by scrolling over the figure (down goes forward, up goes back), with the arrow buttons (1, 5 or 10 genes; hovering one makes its target gene blink), the search box (locus tag, gene name or product words such as "ATP synthase", with suggestions as you type), the keyboard (`[` `]` `{` `}`, `/` to search), or by clicking any gene to center it. A small mouse at the inner end of each pair of arrows shows which way its wheel turns, and scrolling lights the arrows pointing that way and sweeps chevrons across them. Every view has its own link.
- **Tour** walks a first-time reader through the picture in ten steps and stops at the most tightly co-expressed operons in the build, which are found at build time rather than written into the page: in the tuberculosis browser that is ATP synthase, mce1, the ribosomal protein operon, the mycolic acid genes, espACD and nuo. ATP synthase leads, because essentially every organism has it. The Tour button pulses for a couple of seconds on load, and stays quiet afterwards for anyone who has already opened it.
- **Light and dark** follow the system setting and can be switched with the button in the top right; the choice is remembered in the browser.
- **Click a diamond** for a scatter plot of the two genes across all samples, colored by experimental condition (below). The hover text on the way there is translucent so the diamonds stay visible under it; the dialog it opens is not, because that is where the numbers are read.
- **Click the center gene** for its protein domains next to those of its orthologs, with links to AlphaFold predicted structures (below).
- **Display options** switch the expression data and the color scale (including a color-blind safe one), choose which operon tracks are drawn, and turn on transcription start sites and 3' ends where a data set has them. Everything below is off by default, so the default picture stays as it was:
  - **Unexpected coupling** colors each diamond by how far its r lies above or below the genome-wide typical r for pairs with the same spacing (genes apart, orientation and, for neighbors, the gap in bp). Neighbors that are less coupled than their spacing predicts may be separated by a promoter or terminator.
  - **Junction features** add a strip under the genes with one mark per junction between same-strand neighbors: a start site at the downstream gene (filled arrowhead when the transcript is leaderless), an antisense start running back across the junction, a predicted terminator hairpin, and the share of RNA molecules that read through. Hover a mark for its values and sources.
  - **Predicted binding sites** mark each promoter where a regulator's motif matches. Every mark carries the share of that regulator's predictions the binding experiment confirmed, so a prediction from a regulator with a sharp motif counts for more than one from a regulator with a vague motif; by default only regulators at a fifth or better are drawn. Hover for the match and the regulator-to-target correlation, click for its scatter plot.
  - **Data checks** hatch diamonds whose two genes share long stretches of DNA sequence; their correlation is partly technical, because array probes cross-hybridize and RNA-seq reads map to both copies. The hover text warns about these pairs whether or not the hatching is on.

### Which experiments drive a correlation?

![Scatter plot of fhaB against fhaA, colored by condition class](docs/images/scatter_2026-11-28.png)

A correlation summarizes many experiments, and it can come mostly from one kind of condition. Clicking a diamond opens every sample as a point, colored by condition class (hypoxia, drugs, starvation and so on), with the correlation within each class on the right. An optional test, turned on with the checkbox in the dialog, then asks whether any class differs from the rest. Each experiment series contributes one vote per class, because samples within a series are not independent, and the class labels are shuffled 2,000 times to see how often a difference this large arises by chance. Classes that stand out get a ▲ or ▼ with stars; the line at the top names the strongest. In the example, fhaB and fhaA are only weakly correlated overall (r = 0.31), and the pair correlates more strongly within drug-treatment experiments.

Treat the stars as leads, not findings. They correct only across the classes of the pair on screen, and browsing many pairs turns up chance hits: about 1 random gene pair in 20 gets a star. Scanning all 3,905 neighboring pairs in the tuberculosis microarray data, no condition-specific difference survives genome-wide correction, fhaB and fhaA included, and the RNA-seq data give the same answer. These tests have limited power: for the largest condition classes, a shift smaller than about 0.15 in correlation would probably go undetected, and for small classes the limit is several times larger. The result rules out large condition-specific effects, not all of them. The test is therefore off by default. The scatter key also names any experiment series flagged for a technical problem, such as RNA-seq series in which reads are shared between overlapping genes.

### What does a hypothetical protein do?

![Gene panel for Rv3717, a hypothetical protein, with its orthologs' domains](docs/images/gene_panel_2026-11-28.png)

Many genes are annotated only as "hypothetical protein" in the reference genome, while their orthologs in other species carry a real annotation. Clicking the center gene lines up the protein domain architecture (Pfam) of the gene and its orthologs, drawn to scale, with COG functional categories. A yellow box gathers the clues, and a **3D** badge beside each protein opens its AlphaFold predicted structure. Rv3717 above, a "hypothetical protein" in H37Rv, is an N-acetylmuramoyl-L-alanine amidase (a cell-wall hydrolase) in all five related genomes and carries the matching Pfam domain.

### What does a transcription factor control?

![The Regulation tab for KstR: its binding motif as a sequence logo, the functions enriched among the genes it binds, and each target with its effect and correlation](docs/images/regulation_2026-11-29.png)

Clicking a gene that is a regulator adds a second tab to its dialog. It shows the binding motif as a sequence logo, the functions over-represented among the genes it binds, and every bound gene with three independent pieces of evidence side by side: how far the site sits from the gene's start, what happened to that gene when the regulator was overexpressed, and how the two genes correlate across the expression compendium. Correlations for these pairs are computed at build time, because the triangle itself stores only nearby pairs.

![Predicted binding sites marked in each promoter, under the gene row](docs/images/browser_tfsites_2026-11-29.png)

The three lines of evidence are worth keeping apart. Binding and the overexpression response come from the same experiment and share its assumptions; the correlation is measured on unrelated public data, so agreement between them is corroboration and disagreement is worth a look. In the tuberculosis example the regulator was overexpressed from an induced promoter, far above its natural level, so binding there need not occur at native concentrations and need not change transcription: about 16% of bound genes change expression at all. Two-thirds of the binding sites in that study lie away from gene starts and are not listed.

Enrichment is reported two ways, labeled per row. **ORA** is a hypergeometric test on the bound set: it says what a regulon is for. **GSEA** ranks the bound genes by how strongly they are bound and asks whether a category sits at the strong end: it says which part of a regulon the regulator grips hardest. On the tuberculosis data ORA finds far more (105 results against 7), but the only significant result for DosR came from GSEA, so both are kept. Benjamini-Hochberg is applied within each regulator, method and ontology, and only q ≤ 0.1 reaches the browser.

## Build a browser for your own organism

### 1. Install

```bash
pip install git+https://github.com/BrianKWeiner/operon-correlation-browser
```

Python 3.10 or later. Two optional tools, both on bioconda (`conda install -c bioconda diamond blast`):

- [DIAMOND](https://github.com/bbuchfink/diamond) finds orthologs. You can skip it if you supply your own ortholog table.
- BLAST+ (`rpsblast`) and `pip install "operon-correlation-browser[annotate] @ git+https://github.com/BrianKWeiner/operon-correlation-browser"` add COG categories and Pfam domains. The databases (about 0.9 GB) are downloaded once.
- `alphafold: true` under `annotation:` in the config links each protein to its [AlphaFold DB](https://alphafold.ebi.ac.uk/) predicted structure through UniProt (a small download per genome, no extra tools). The gene panel then shows a **3D** link beside every protein that has a prediction.

### 2. Start a project

```bash
ocb init my_genome
```

This writes `my_genome/config.yaml`, a commented template, and an empty `my_genome/data/` folder.

### 3. Add your files

| What | Format | Where to get it |
|---|---|---|
| Reference genome | GenBank flat file (`.gbk` or `.gbk.gz`); several records, such as plasmids, are fine | [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/genome/): download the "GenBank flat file" |
| Related genomes (up to 10) | GenBank flat files, closest first | Same |
| Expression data | Tab-separated matrix: first column gene ID, one column per sample, log-scale values (log2 ratios, log2 intensities, log2(CPM+1), log2(TPM+1)); blanks allowed | Your own experiments, or public data from [GEO](https://www.ncbi.nlm.nih.gov/geo/) |
| Samples table (recommended) | Tab-separated: sample ID, then columns such as the experiment series each sample came from | |
| Condition classes (optional) | Tab-separated: `sample`, `category` | Drives the scatter-plot colors and the driver test |
| Operon predictions (optional) | Tab-separated: `gene`, `operon`, optional `condition` | Published supplements, or your own |
| Start sites and 3' ends (optional) | Tab-separated: `replicon`, `position`, `strand`, `type` (`start` or `end`), optional `class`, `condition`, `score` | dRNA-seq, Term-seq or similar |
| Junction features (optional) | Tab-separated: `upstream`, `downstream` (gene IDs), and any of `start` (`none`, `leadered`, `leaderless`), `antisense` (0/1), `terminator` (`none`, `noncanonical`, `canonical`) with `terminator_mfe`, `readthrough` (0 to 1) with `readthrough_n`; `junctions:` in the config | Your own site maps and terminator predictions; see `examples/tuberculosis/build_extras.py` |
| Per-gene tables (optional) | Tab-separated: `gene`, then the columns listed under `columns:`, optional `note`; shown in the gene dialog (`gene_tables:` in the config) | Essentiality screens or any other per-gene calls |
| Regulator targets (optional) | Tab-separated: `regulator`, `target`, optional `distance`, `effect` (`IND`, `REP`, `no`, `NA`), `effect_size`, `effect_p`; `regulators:` in the config | ChIP-seq or equivalent binding data, with a perturbation experiment if you have one |
| Regulator motifs (optional) | Tab-separated: `regulator`, `consensus`, optional `pwm` (A,C,G,T per position, positions separated by `;`), `e_value`, `n_sites` | Motif discovery on your own binding data |
| Predicted sites (optional) | Tab-separated: `regulator`, `target`, `offset`, `strand`, `score`, `p`, `matched_sequence`, `chip`, `precision` | A motif scan of promoters, calibrated against the binding data |
| Gene classes (optional) | `gene_classes:` in the config: a list of `label`, `color`, `name_pattern` and `product_pattern`, plus `min_run`; runs of that many neighboring matches become arcs on the genome dial | Your own view of what the landmarks of the genome are |
| Enrichment (optional) | Tab-separated: `regulator`, `ontology`, `method`, `label`, `n_hit`, `n_set`, `stat`, `q`; already corrected and filtered | Any enrichment tool; see `examples/tuberculosis/build_enrichment.py` |
| Flagged series (optional) | Tab-separated: `series`, `reason`; `flagged_series:` under an expression data set | Your own quality checks |

Gene pairs that share long stretches of DNA sequence are found automatically from the reference genome (at least 20% of the shorter gene's 25-mers, not counting any physical overlap); `similar_pairs: false` in the config turns this off.

Gene IDs in the expression matrix must match the reference genome's locus tags; gene names and other qualifiers listed in `id_qualifiers` also match. `ocb validate` reports the match rate.

You can also supply a ready-made correlation matrix instead of expression values (`correlation:` in the config; square, or long format with columns `gene_a`, `gene_b`, `r`).

### 4. Build and open

```bash
ocb validate my_genome/config.yaml   # checks files and gene-ID match rates
ocb build my_genome/config.yaml      # writes my_genome/site/
```

Open `my_genome/site/index.html`. To change one part, re-run a single stage: `ocb build config.yaml --stage correlate` (stages: `ingest`, `orthology`, `annotate`, `correlate`, `operons`, `bundle`).

### Normalizing expression data from many experiments

Pooling public experiments without normalization mostly measures differences between laboratories and platforms. In the *M. tuberculosis* microarray compendium, random gene pairs had a median correlation of 0.98 on the pooled raw values. Z-scoring each gene within each experiment series removes these baseline shifts. It also separated operon-like neighbors (same strand, under 40 bp apart) from opposite-strand neighbors best (AUC 0.91). So give `ocb` a samples table and set:

```yaml
expression:
  - key: main
    matrix: data/expression.tsv.gz
    samples: data/samples.tsv
    center_by: series        # a column of the samples table
    scale: zscore
```

Several expression data sets can sit side by side (for example microarray and RNA-seq); the viewer shows a switch between them.

### Viewing and sharing a browser

The site needs no server: double-click `index.html`. To share it with others on your network, or if your browser restricts local files, serve it:

```bash
ocb serve my_genome/site                    # this computer only, opens a browser
ocb serve my_genome/site --host 0.0.0.0     # reachable from other computers on the network
scripts/serve.sh my_genome/site 8000        # the same with plain Python, no ocb install
```

### Putting a browser online

The site is plain HTML, JavaScript and data files, so any static host works, including GitHub Pages. Correlations are stored only for nearby gene pairs (30 genes either side), which keeps the main data file small; per-sample values for the scatter plots load only when a diamond is clicked. Mark any data set you are not allowed to redistribute with `redistribute: false`, then build the public version with:

```bash
ocb build config.yaml --public --output site_public
```

If the new browser replaces an older site that had one page per gene, `gene_pages: true` in the config also writes one small redirect page per gene, so an old link such as `Rv3504.html` opens `index.html#Rv3504`. The tuberculosis example turns this on, matching the 2007 site's addresses; the pages add about 1.5 MB.

## The *M. tuberculosis* H37Rv example

`examples/tuberculosis/` rebuilds the original browser with current public data. Each script downloads into `data/` (git-ignored, never committed), skips files it already has, and can be rerun after an interruption. Downloaded files are treated as data only, hence `python -I`. NCBI is queried at most three times per second.

| Step | What it does | Download |
|---|---|---|
| `python fetch_data.py` | The six genomes as GenBank files, checked against `CHECKSUMS.sha256` | 30 MB |
| `ocb build config.yaml --stage ingest` | Gene tables in `work/`, which the scripts below use to map identifiers | |
| `python -I build_expression.py` | Searches GEO for *M. tuberculosis* microarray series, downloads each series matrix and platform table, keeps H37Rv and H37Rv-derived samples, maps probes to Rv locus tags; writes `data/expression_microarray*.tsv` with a reason for every rejected series and sample | 240 MB |
| `python -I categorize_samples.py` | Assigns each microarray sample a condition class for the scatter plots | |
| `python -I build_expression_rnaseq.py` | The same for processed RNA-seq tables in GEO, then the combined microarray + RNA-seq set | 450 MB |
| `python -I fetch_operons.py` | Published operon maps (needs DIAMOND to map one set's CDC1551 locus tags) | small |
| `python -I fetch_sites.py` | Published transcription start sites and 3' ends | small |
| `python -I build_regulators.py --meme BIN --scan BIN --genome data/NC_000962.3.gbk.gz` | Regulator targets and binding motifs from the Minch 2015 supplement, which it downloads; `--meme` derives position weight matrices from the peak sequences, one process per regulator; `--scan` then looks for those motifs in every promoter and records how often each regulator's predictions the ChIP experiment confirmed | small |
| `python -I build_enrichment.py --kegg-dir DIR` | COG and KEGG enrichment of each regulator's bound genes, by hypergeometric test and by pre-ranked GSEA | |
| `python -I build_extras.py` | Junction features from the site maps (start-site class, antisense starts); with `--analysis DIR`, also terminator calls, SEnd-seq readthrough, essentiality calls and flagged RNA-seq series from per-junction and per-gene tables of the follow-up analysis | |
| `ocb build config.yaml` | Orthologs, Pfam/COG domains (about 1 GB of databases, once), AlphaFold links, correlations; writes `site/` | 1 GB |

`python -I check_expression_null.py` is an optional check that operon-like neighbors correlate more than chance in each compendium. `python -I package_release.py` packages the processed data and the public site for a release.

Both expression builders can also make a separate, broader set without touching the shipped tables. `--strains extended` also keeps the laboratory strains CDC1551, Erdman and H37Ra; `--strains extended+bcg` also keeps *M. bovis* BCG and *M. bovis*, naming the strain in `strain_call` and mapping BCG and *M. bovis* locus tags in RNA-seq tables to Rv tags (`bovis_map.py`; about 13 MB of GenBank records, once). `--series` limits the run to listed series (`GSE1,GSE2` or `@file`), `--out-dir` writes the tables elsewhere, `--exclude-used` skips samples already used in a given samples table, and `--sample-details` adds the sample description and protocols. For example:

```bash
../../.venv/bin/python -I build_expression_rnaseq.py --strains extended+bcg --series @series.txt \
    --out-dir extra --exclude-used data/expression_rnaseq_samples.tsv --sample-details
```

The default (`--strains h37rv`) builds the shipped compendium.

### Processed data

Each [release](https://github.com/BrianKWeiner/operon-correlation-browser/releases/latest) carries the processed inputs of the tuberculosis browser, so you can rebuild it, or reuse the tables, without repeating the downloads. Data never go into the git history.

| Release file | Contents |
|---|---|
| `ocb-tuberculosis-data.zip` (130 MB) | Everything `config.yaml` reads, at the paths it expects: the six genomes; the microarray, RNA-seq and combined expression matrices (genes × GEO samples, log2, as deposited and not normalized across series); per-sample and per-series tables recording strain, value type, transform and the reason for every rejection; condition classes; the Roback 2007 and Uplekar 2013 operon maps; the Cortes 2013, D'Halluin 2023 and Ju 2024 start and 3' end maps; the junction features, essentiality calls and flagged RNA-seq series; the regulator targets, binding motifs, predicted sites and enrichment; and the gene, ortholog, Pfam, COG and AlphaFold tables. Includes `DATA_README.txt` and SHA256 checksums. |
| `ocb-tuberculosis-site.zip` (45 MB) | The finished public browser; `scripts/get_demo.sh` downloads and opens it. |

The REMap operon maps are not included, because their supplement carries no reuse licence; a build from the release simply skips them, and `fetch_operons.py` downloads them for a local build. GEO data are public, and none of the series used carries an explicit reuse restriction. The operon maps keep their CC BY-NC license and the site maps their CC BY license. Cite the GEO series (listed with PubMed IDs in the `*_series.tsv` files) and the original publications when you use these data.

| Part | Source |
|---|---|
| Reference | *M. tuberculosis* H37Rv, NC_000962.3 |
| Related genomes | *M. leprae* TN, *M. avium* 104, *M. smegmatis* MC2 155, *Rhodococcus* sp. RHA1, *Streptomyces avermitilis* MA-4680 |
| Expression | Microarray: 3,170 public H37Rv samples from 130 GEO series (61 platforms, about 1,800 of them dual-dye), as deposited. RNA-seq: 2,231 samples from 123 GEO series, from the submitters' processed tables. Each z-scored within each series; the viewer switches between microarray, RNA-seq and both combined |
| Operons | REMap, Pelly et al. 2016 ([PMID 27450008](https://pubmed.ncbi.nlm.nih.gov/27450008/)), stationary then exponential phase, local builds only because its data carry no reuse licence; Uplekar et al. 2013 ([PMID 23222129](https://pubmed.ncbi.nlm.nih.gov/23222129/)); Roback et al. 2007 ([PMID 17652327](https://pubmed.ncbi.nlm.nih.gov/17652327/)) |
| Start sites and 3' ends | Cortes et al. 2013 dRNA-seq ([PMID 24268774](https://pubmed.ncbi.nlm.nih.gov/24268774/)); D'Halluin et al. 2023 Term-seq ([PMID 37096044](https://pubmed.ncbi.nlm.nih.gov/37096044/)); Ju et al. 2024 SEnd-seq ([PMID 38418874](https://pubmed.ncbi.nlm.nih.gov/38418874/)) |
| Regulator binding | ChIP-seq of 143 FLAG-tagged regulators and the matched overexpression experiments, Minch et al. 2015 ([PMID 25581030](https://pubmed.ncbi.nlm.nih.gov/25581030/)), CC BY 4.0. Motifs re-derived from the released peak sequences with MEME; 68 of 127 regulators get a full matrix. Predicted sites from a FIMO scan of promoters at p ≤ 1e-5, each carrying its regulator's measured confirmation rate |
| Enrichment | COG from this build's own annotation; KEGG pathways for *M. tuberculosis* H37Rv from the KEGG REST API |
| Junction features | Start-site class and antisense starts from the three site maps; terminator hairpins from a ViennaRNA scan of each junction (canonical: at least 10 kcal/mol followed by four or more U); readthrough from Ju et al. 2024 SEnd-seq molecules (GEO GSE211992, log phase) |
| Essentiality | TnSeq, DeJesus et al. 2017 ([PMID 28096490](https://pubmed.ncbi.nlm.nih.gov/28096490/)); CRISPRi, Bosch et al. 2021 ([PMID 34297925](https://pubmed.ncbi.nlm.nih.gov/34297925/)); both CC BY 4.0 |
| Domains | Pfam 39.0 (gathering thresholds) and COG via CDD 3.22; predicted structures from AlphaFold DB via UniProt |

## How it works

1. **Ingest** reads the GenBank files: genes, products, strands, protein sequences.
2. **Orthology** finds reciprocal best hits with DIAMOND between the reference and each related genome. Each reference gene gets at most one ortholog per genome, so paralogs and gene families are a known limitation.
3. **Annotate** (optional) assigns Pfam domains with HMMER and COG categories with RPS-BLAST, and links proteins to AlphaFold DB structures through UniProt.
4. **Correlate** normalizes the expression data and computes Pearson correlations between genes within 30 positions of each other, wrapping around circular chromosomes.
5. **Operons** reads the operon prediction files.
6. **Bundle** writes the site: one HTML page, the viewer script, and the data.

## History

This is a rebuild of the Operon Correlation Browser that ran on the Tuberculosis Database (TBDB) from about 2007. The original was assembled from Perl scripts, MATLAB-rendered images and one pre-drawn page per gene, and its source code is lost. This version reproduces the idea and the look, and generalizes it to any prokaryote.

The operon correlation view was first released as part of TBDB, developed at the Broad Institute and Stanford University. Brian Weiner was the original contributor of the Operon Correlation Browser in that release, while at the Broad Institute, and is a co-author of both TBDB papers. I thank the TBDB team. If you use the browser, please also cite TBDB:

- Reddy TB, Riley R, Wymore F, et al. TB database: an integrated platform for tuberculosis research. *Nucleic Acids Res.* 2009;37(Database issue):D499-D508. [doi:10.1093/nar/gkn652](https://doi.org/10.1093/nar/gkn652)
- Galagan JE, Sisk P, Stolte C, Weiner B, et al. TB database 2010: overview and update. *Tuberculosis (Edinb).* 2010;90(4):225-235. [doi:10.1016/j.tube.2010.03.010](https://doi.org/10.1016/j.tube.2010.03.010)

## Development

```bash
uv venv && uv pip install -e ".[dev]"
.venv/bin/pytest                     # offline; DIAMOND tests skip if it is absent

# Headless viewer tests
uv pip install -e ".[viewer-test]" && .venv/bin/playwright install chromium

# A small synthetic site, handy when working on the viewer
.venv/bin/python -m ocb.synthetic site_synthetic
```

## License

MIT for the code. Data sets keep their own licenses: the Roback and Uplekar operon maps are CC BY-NC; the start-site and 3' end maps are CC BY. Cite the original publications when you use them.
