# Operon Correlation Browser

**See which neighboring genes in a bacterial genome are switched on and off together, and whether related species keep them side by side.**

Genes that work together in bacteria often sit together and are transcribed as one unit, an operon. Two independent kinds of evidence point to such a unit: co-expression, because its genes rise and fall together across hundreds of experiments, and conserved gene order, because genes that must work together tend to stay together over evolution. This browser puts both in one picture for every gene in a genome, so a block of strong correlation that stays intact across species stands out at a glance.

`ocb` builds that browser for any prokaryotic genome from a GenBank file, related genomes and an expression matrix. The result is a static web site: open `index.html` in a browser, with no server, database or internet connection needed. The repository includes complete examples for *Mycobacterium tuberculosis* H37Rv, *Escherichia coli* K-12 MG1655 and *Bacillus subtilis* 168.

![The browser centered on atpH (Rv1307) in M. tuberculosis H37Rv](docs/images/browser_2026-11-29.png)

*Centered on atpH in the ten-gene ATP synthase operon. The red block along the base marks genes rising and falling together across 2,228 RNA-seq samples; the four colored bars below are published operon predictions, one letter per publication, chevrons showing the direction of transcription; the rows at the bottom show the same genes, in the same colors, still side by side in all five related genomes.*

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

**Build the E. coli browser from the processed data:**

```bash
cd examples/ecoli
scripts/get_data.sh ecoli               # or download ocb-ecoli-data.zip from the latest release
../../.venv/bin/ocb build config.yaml --stage correlate
../../.venv/bin/ocb build config.yaml --stage operons
../../.venv/bin/ocb build config.yaml --stage bundle
../../.venv/bin/ocb serve site
```

Rebuilding E. coli from the original sources follows the same shape as tuberculosis, with
scripts that are organism-general rather than per-example:

```bash
cd examples/ecoli
../../.venv/bin/python fetch_data.py                   # 8 genomes from NCBI
../../.venv/bin/ocb build config.yaml --stage ingest
../../.venv/bin/python -I build_expression.py          # GEO RNA-seq harvest (ocb.geo)
../../.venv/bin/python -m ocb.categorize config.yaml   # condition classes for the scatter
../../.venv/bin/python -I fetch_operons.py             # ODB4 operons
../../.venv/bin/python -I fetch_sites.py               # Cappable-seq TSS, Adams 3' ends
../../.venv/bin/python -I fetch_regulators.py          # proChIPdb binding and motifs
../../.venv/bin/ocb build config.yaml
```

Before trusting a new compendium, measure whether it carries any operon signal at all:

```bash
.venv/bin/python -m ocb.check_null examples/ecoli/config.yaml
```

It reports the chance that a co-transcribed adjacent pair out-correlates an adjacent
opposite-strand pair. The opposite-strand control is matched for chromosomal position and
batch, so the gap between them is what co-transcription adds over proximity alone. A
compendium near 0.5 cannot see operons and no interface will fix that.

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

- **The triangle** is a heat map of co-expression. Each diamond is the Pearson correlation between the two genes at the ends of its diagonals. The bottom row compares next-door neighbors; higher rows compare genes further apart. Red means they rise and fall together, blue means they move in opposite directions.
- **The gene row** shows the reference genome in order, arrows pointing the way each gene is transcribed, symbols underneath.
- **The genome bar** above the figure is the whole replicon, with a megabase scale and a red caret at the centered gene. Colored markers above it mark runs of neighboring genes of one kind: ribosomal proteins, amino acid biosynthesis, energy, Mce transporters, ESX secretion, lipid biosynthesis, PE/PPE and toxin-antitoxin in the tuberculosis build. Click a marker to jump to that group, anywhere else to jump to the nearest gene. The classes are declared in the config (`gene_classes:`), so any organism can have its own. Their key appears while the pointer is over the bar.
- **The data switch** chooses the expression data: RNA-seq, microarrays, or both pooled. Its hover text explains why r runs hotter on one than another. RNA-seq counts reads and separates levels over a wide dynamic range; a microarray's probes saturate at the top and sink into background at the bottom, which compresses real differences and pulls r toward zero. The standard deviation of r is 0.189 for RNA-seq, 0.152 for microarray and 0.156 pooled.
- **Group switches** in the white wedges beside the triangle turn whole layers on and off: operons, promoters and terminators, junctions, predicted binding sites. A reset on each side returns to the default of operon predictions only.
- **Operon bars** under the genes show published predictions, one row per publication, newest first, each labeled with a colored letter (`letter:` and `color:` in the config). A bar carries its track's color and chevrons pointing the way the unit is transcribed. Hover one and a large arrow wraps the whole unit in the gene row, filled behind the genes so the group reads as a single transcript, while the matching block of the triangle is outlined.
- **Genes a data set never measured** say so rather than going blank: in the tuberculosis build the tRNA, rRNA and ncRNA genes carry no values, so their diamonds read "Rvnt43 *argU* (tRNA) is not measured in RNA-seq" and clicking one reports missing data instead of drawing empty axes.
- **Pseudogenes** carry a badge beside their locus tag, since an Rv number with no working protein behind it often has nothing to measure. Two kinds get it: those the record tags `/pseudo`, and those it keeps as a bare gene entry with no coding sequence (Rv2280 is the second kind, which no `/pseudo` search finds). The badge says what a gene is, not why a measurement is absent: of the 85 tuberculosis genes with no data anywhere, 15 are pseudogenes, and 17 pseudogenes do have data.
- **Related genomes** appear below. Same color as a reference gene means ortholog; black means no ortholog among the genes in view. Rows on the opposite strand are flipped to read in the same direction as the reference.

Interacting with the browser:

- **Navigate** by scrolling over the figure (down forward, up back), with the arrow buttons (1, 5 or 10 genes), the search box (locus tag, gene name or product words such as "ATP synthase"), the keyboard (`[` `]` `{` `}`, `/` to search), or by clicking any gene. A small mouse beside each pair of arrows shows which way its wheel turns, and scrolling lights the arrows pointing that way. Every view has its own link.
- **Tour** walks a first-time reader through the picture in ten steps, stopping at the most tightly co-expressed operons in the build, which are found at build time rather than written into the page: ATP synthase, mce1, the ribosomal proteins, the mycolic acid genes, espACD and nuo. ATP synthase leads, because essentially every organism has one.
- **Light and dark** follow the system setting, switchable top right, remembered in the browser.
- **Click a diamond** for a scatter plot of the two genes across all samples, colored by condition (below). **Click the center gene** for its protein domains beside its orthologs' (below).
- **Display options** switch the expression data and the color scale (including a color-blind safe one), choose which operon tracks are drawn, and turn on start sites and 3' ends. Everything below is off by default:
  - **Unexpected coupling** colors each diamond by how far its r sits above or below the typical r for pairs at the same spacing (genes apart, orientation and, for neighbors, the gap in bp). A neighbor less coupled than its spacing predicts may be separated by a promoter or terminator.
  - **Junction features** add a strip under the genes, one mark per junction between same-strand neighbors: a start site at the downstream gene (filled arrowhead when leaderless), an antisense start, a predicted terminator hairpin, and the share of RNA molecules reading through.
  - **Predicted binding sites** mark promoters where a regulator's motif matches. Each carries the share of that regulator's predictions the binding experiment confirmed, so a sharp motif counts for more than a vague one; by default only regulators at a fifth or better are drawn.
  - **Data checks** hatch diamonds whose genes share long stretches of DNA, where correlation is partly technical: array probes cross-hybridize and reads map to both copies. The hover text warns about these pairs whether or not hatching is on.

### Which experiments drive a correlation?

![Scatter plot of fhaB against fhaA, colored by condition class](docs/images/scatter_2026-11-28.png)

A correlation summarizes many experiments, and it can come mostly from one kind of condition. Clicking a diamond opens every sample as a point, colored by condition class, with the correlation within each class on the right. An optional test then asks whether any class differs from the rest. Each experiment series casts one vote per class, because samples within a series are not independent, and the labels are shuffled 2,000 times. Classes that stand out get a ▲ or ▼ with stars. Above, fhaB and fhaA are weakly correlated overall (r = 0.31) but correlate more strongly within drug-treatment experiments.

Treat the stars as leads, not findings. They correct only across the classes of the pair on screen, and about 1 random pair in 20 gets one. Scanning all 3,905 neighboring pairs, no condition-specific difference survives genome-wide correction in either compendium, fhaB and fhaA included. Power is limited: for the largest classes a shift below about 0.15 in r would go undetected, and for small classes the limit is several times larger. That rules out large condition-specific effects, not all of them, which is why the test is off by default. The key also names any series flagged for a technical problem.

### What does a hypothetical protein do?

![Gene panel for Rv3717, a hypothetical protein, with its orthologs' domains](docs/images/gene_panel_2026-11-28.png)

Many genes are annotated only as "hypothetical protein" while their orthologs elsewhere carry a real annotation. Clicking the center gene lines up its Pfam domain architecture against its orthologs', drawn to scale, with COG categories, and a **3D** badge opens each AlphaFold predicted structure. Rv3717 above is a "hypothetical protein" in H37Rv and an N-acetylmuramoyl-L-alanine amidase, a cell-wall hydrolase, in all five related genomes, with the matching domain.

### What does a transcription factor control?

![The Regulation tab for KstR: its binding motif as a sequence logo, the functions enriched among the genes it binds, and each target with its effect and correlation](docs/images/regulation_2026-11-29.png)

A regulator's dialog gains a second tab: its binding motif as a sequence logo, the functions over-represented among the genes it binds, and every bound gene with three independent pieces of evidence side by side: how far the site sits from the gene's start, what happened to that gene when the regulator was overexpressed, and how the two correlate across the compendium. These correlations are computed at build time, because the triangle stores only nearby pairs.

![Predicted binding sites marked in each promoter, under the gene row](docs/images/browser_tfsites_2026-11-29.png)

Keep the three apart. Binding and the overexpression response come from one experiment and share its assumptions; the correlation comes from unrelated public data, so agreement is corroboration and disagreement is worth a look. In the tuberculosis example the regulator was overexpressed far above its natural level, so binding need not occur at native concentrations or change transcription: about 16% of bound genes change expression at all. Two-thirds of that study's sites lie away from gene starts and are not listed.

Enrichment is reported two ways, labeled per row. **ORA** is a hypergeometric test on the bound set: it says what a regulon is for. **GSEA** ranks bound genes by binding strength and asks whether a category sits at the strong end: it says which part of a regulon the regulator grips hardest. ORA finds far more here (105 results against 7), but DosR's only significant result came from GSEA, so both are kept. Benjamini-Hochberg is applied within each regulator, method and ontology, and only q ≤ 0.1 reaches the browser.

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

Pooling public experiments without normalization mostly measures differences between laboratories and platforms: in the *M. tuberculosis* microarray compendium, random gene pairs correlated at a median of 0.98 on pooled raw values. Z-scoring each gene within each series removes those baseline shifts, and separated operon-like neighbors (same strand, under 40 bp apart) from opposite-strand neighbors best (AUC 0.91). So give `ocb` a samples table and set:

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

The site is plain HTML, JavaScript and data files, so any static host works, GitHub Pages included. Correlations are stored only for pairs within 30 genes, which keeps the main data file small, and per-sample values load only when a diamond is clicked. Mark any data set you may not redistribute with `redistribute: false`, then build the public version with:

```bash
ocb build config.yaml --public --output site_public
```

If the browser replaces an older site with one page per gene, `gene_pages: true` writes a small redirect per gene, so an old link such as `Rv3504.html` opens `index.html#Rv3504`. The tuberculosis example turns this on to match the 2007 addresses, at about 1.5 MB.

## The *M. tuberculosis* H37Rv example

`examples/tuberculosis/` rebuilds the original browser from current public data. Each script downloads into `data/` (git-ignored), skips what it already has, and can be rerun after an interruption. Downloaded files are treated as data only, hence `python -I`. NCBI is queried at most three times per second.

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

Both expression builders can make a broader set without touching the shipped tables. `--strains extended` adds the laboratory strains CDC1551, Erdman and H37Ra; `--strains extended+bcg` also adds *M. bovis* and BCG, naming the strain in `strain_call` and mapping their locus tags to Rv tags (`bovis_map.py`, about 13 MB once). `--series` limits the run (`GSE1,GSE2` or `@file`), `--out-dir` writes elsewhere, `--exclude-used` skips samples already in a samples table, `--sample-details` adds descriptions and protocols:

```bash
../../.venv/bin/python -I build_expression_rnaseq.py --strains extended+bcg --series @series.txt \
    --out-dir extra --exclude-used data/expression_rnaseq_samples.tsv --sample-details
```

The default (`--strains h37rv`) builds the shipped compendium.

### Processed data

Each [release](https://github.com/BrianKWeiner/operon-correlation-browser/releases/latest) carries the processed inputs of the tuberculosis browser, so you can rebuild it, or reuse the tables, without repeating the downloads. Data never go into the git history.

| Release file | Contents |
|---|---|
| `ocb-tuberculosis-data.zip` (130 MB) | Everything `config.yaml` reads, at the paths it expects: the six genomes; the three expression matrices (genes × GEO samples, log2, as deposited) with per-sample and per-series tables recording strain, value type, transform and the reason for every rejection; condition classes; the operon maps; the start and 3' end maps; junction features, essentiality calls and flagged series; regulator targets, motifs, predicted sites and enrichment; and the gene, ortholog, Pfam, COG and AlphaFold tables. With `DATA_README.txt` and SHA256 checksums. |
| `ocb-tuberculosis-site.zip` (45 MB) | The finished public browser; `scripts/get_demo.sh` downloads and opens it. |

The REMap operon maps are left out, because their supplement carries no reuse license: a build from the release skips them, and `fetch_operons.py` downloads them for a local build. GEO data are public, and no series used carries an explicit reuse restriction. The operon maps keep their CC BY-NC license and the site maps their CC BY license. Cite the GEO series (with PubMed IDs in the `*_series.tsv` files) and the original publications.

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

## The *E. coli* K-12 MG1655 example

Built the same way as the tuberculosis one, and deliberately from sources that permit
redistribution, so the public bundle holds everything the local build does.

| | |
|---|---|
| Reference | *E. coli* K-12 MG1655, [NC_000913.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000913.3). b-numbers are still the RefSeq `locus_tag`, so published tables join exactly |
| Related genomes | *Shigella flexneri* 2a 301, *Salmonella* Typhimurium LT2, *Klebsiella pneumoniae* MGH 78578, *Yersinia pestis* CO92, *Pseudomonas aeruginosa* PAO1, *Vibrio cholerae* N16961, *Burkholderia pseudomallei* K96243. Ordered by orthologs retained (68.7% down to 35.3%), not by taxonomic distance, because the two disagree: a reduced genome caps how many one-to-one orthologs can exist, so Pseudomonas outranks the closer Vibrio |
| Expression | 2,476 samples from 85 public GEO RNA-seq series, harvested by `ocb.geo`. Counts as log2(CPM+1), TPM/FPKM as log2(x+1), each gene z-scored within its series. **Operon-pair AUC 0.884**, measured with `ocb.check_null` (median *r* 0.615 for operon-like pairs against 0.213 for opposite-strand neighbours and 0.089 for random pairs) |
| Operons | Operon DataBase v4 ([PMID 21051344](https://pubmed.ncbi.nlm.nih.gov/21051344/)), 2,843 literature-curated operons, CC BY 4.0. RegulonDB is deliberately absent: its EULA forbids serving the data, deriving from it or disclosing it. EcoCyc permits redistribution and is the natural addition, but its flat files come through a request form |
| Start sites and 3' ends | Cappable-seq, Ettwiller et al. 2016 ([PMID 26951544](https://pubmed.ncbi.nlm.nih.gov/26951544/)), 16,359 TSS, CC BY 4.0 with a CC0 waiver over the data, lifted from U00096.2 to NC_000913.3 by flanking sequence; Adams et al. 2021 ([PMID 33460557](https://pubmed.ncbi.nlm.nih.gov/33460557/)), 4,188 3' ends in three conditions plus Rho-dependent regions, CC0 and already on NC_000913.3 |
| Regulator binding | proChIPdb ([PMID 34791440](https://pubmed.ncbi.nlm.nih.gov/34791440/)), MIT licence, pinned to a commit: 49 regulators, 26,668 regulator-target pairs and MEME-ChIP motifs, all on NC_000913.3. Binding only, with no matched overexpression as the tuberculosis set has, so a row means a regulator binds a promoter, not that it changes that gene. Lally et al. 2025, the larger 139-regulator compendium, is CC BY-NC-**ND** and so is cited rather than bundled |
| Domains | Pfam and COG as for tuberculosis |

Two caveats travel with the compendium and are repeated in the interface, because they
change how a single correlation should be read. One series, GSE206047, contributes 46% of
the samples, so this is not an even sample of conditions. And 47 of the 85 series had their
table columns matched to samples by column order rather than by name; those samples carry
`column_order_unverified = 1` and can be excluded from the samples table.

The harvest also drops samples whose organism is not the reference. That is not pedantry:
GEO's `[Organism]` filter matches at the series level, and GSE206047 alone holds 1,120
*E. coli* and 224 *B. subtilis* samples, so without a per-sample check 189 *B. subtilis*
samples would sit in this compendium with counts against *E. coli* genes.

## The *B. subtilis* 168 example

The thinnest compendium of the three, and the one that most clearly shows sample count is
not what matters.

| | |
|---|---|
| Reference | *B. subtilis* 168, [NC_000964.3](https://www.ncbi.nlm.nih.gov/nuccore/NC_000964.3). Note the tags: the classic `BSU00010` survives only as `old_locus_tag`, RefSeq having renamed it `BSU_00010`, so `id_qualifiers` order decides whether every downstream join works |
| Related genomes | *B. licheniformis*, *B. anthracis*, *Listeria monocytogenes*, *S. aureus*, *Enterococcus faecalis*, *Clostridioides difficile*, *Streptococcus pneumoniae*. Ordered by orthologs retained (67.2% to 20.1%), which again disagrees with taxonomy: *C. difficile* is the deepest split in the set yet outranks the closer *S. pneumoniae*, because at 2,211 genes the latter is too small to supply more one-to-one orthologs |
| Expression | 548 samples from 22 GEO RNA-seq series. **Operon-pair AUC 0.909**, measured, which is *higher* than the E. coli compendium reaches with four times the samples (median *r* 0.803 against 0.322 for opposite-strand neighbours, 0.149 random) |
| Operons | Operon DataBase v4, 658 curated operons, CC BY 4.0, plus BSGatlas transcripts for local builds only |
| 3' ends | Mandell et al. 2021 ([PMID 33835023](https://pubmed.ncbi.nlm.nih.gov/33835023/)), **CC0**: 23,456 ends in wild type and in NusA-depleted, nusG-deleted and double backgrounds, plus 4,200 intrinsic terminators |
| Regulation | Arrieta-Ortiz et al. 2015 ([PMID 26577401](https://pubmed.ncbi.nlm.nih.gov/26577401/)), CC BY 4.0: 3,040 curated interactions over 153 regulators, each signed. Unlike the E. coli track this carries direction; unlike it, it carries no coordinates |
| Domains | Pfam and COG as for the others |

Two tracks are absent for licensing reasons, and the browser says so rather than leaving an
empty toggle. **Start sites**: BSGatlas has 3,390, but only 7 come from sources cleared for
reuse, 2,684 deriving from Nicolas et al. 2012 alone. **Binding sites**: no redistributable
genome-wide map exists. DBTBS holds 1,475 relations with motif positions but carries its
authors' copyright and offers no bulk download, and GEO has only four sequence-specific
transcription-factor ChIP-seq series for this organism, the rest profiling condensin and
replication proteins.

The same two caveats as E. coli apply and are shown in the interface: one series
(GSE206047) is 36% of the samples, and 48% of samples had their table column matched by
order rather than by name.

## The *P. aeruginosa* PAO1 example

The newest of the four, and the one with the richest regulatory layer. No release bundle
yet: build it locally with `python examples/pseudomonas/fetch_data.py` followed by
`ocb build examples/pseudomonas/config.yaml`.

| | |
|---|---|
| Reference | *P. aeruginosa* PAO1, [NC_002516.2](https://www.ncbi.nlm.nih.gov/nuccore/NC_002516.2), 5,602 genes |
| Related genomes | *P. putida* KT2440, *P. syringae* DC3000, *Burkholderia cenocepacia* J2315, *Stenotrophomonas maltophilia* K279a, *E. coli* K-12, *Acinetobacter baumannii* AYE, *B. subtilis* 168. Ordered by orthologs retained (59.1% down to 19.5%), a wider span than either of the other two sets and one that reaches across a phylum. No second *P. aeruginosa* strain is included on purpose: at 99% identity PA14 has the same gene order whether or not anything is conserving it, so it cannot answer the question the comparison rows exist to ask. Taxonomy and retention disagree sharply here, Burkholderia being the most distant Proteobacterium in the set yet retaining more than the same-order *Acinetobacter*, because its 7,353 genes leave more room for one-to-one orthologs |
| Expression | 595 samples from 60 public GEO RNA-seq series. **Operon-pair AUC 0.925**, measured, the highest of the four organisms on a quarter of E. coli's samples |
| Operons | Operon DataBase v4, CC BY 4.0: 31 literature-curated operons and 491 conserved-operon calls. Read the conserved set with care. These are predictions from conserved gene order, which is exactly what the comparison rows beneath the figure already display, so agreement between the two is the same evidence shown twice rather than corroboration. ODB4 also emits one call per genome a unit is conserved in, so the 992 multi-gene rows collapse to 491 distinct member sets; the support count is kept in each unit's ID |
| Start sites | Wurtzel et al. 2012 ([PMID 23028334](https://pubmed.ncbi.nlm.nih.gov/23028334/)), CC BY: 1,872 start sites |
| 3' ends | Konikkat et al. 2021 ([PMID 34252072](https://pubmed.ncbi.nlm.nih.gov/34252072/)), CC BY: 7,111 ends, of which 4,977 fall inside a transcription unit. ARNold's computational terminator scans from the same paper are deliberately excluded |
| Regulator binding | Huang et al. 2026 ([PMID 41989285](https://pubmed.ncbi.nlm.nih.gov/41989285/)), CC BY 4.0, from GEO GSE241603 and GSE271817: **170 regulators and 34,511 regulator-target pairs**, the largest binding track in this repository. Called directly against NC_002516.2, so no coordinate transfer is involved. PseudoCAP (terms undeclared) and PRODORIC (CC BY-NC) are therefore not needed |
| Domains | Pfam and COG as for the others |

Both transcript-structure papers measured **PA14**, whose chromosome is 273 kb longer than
PAO1's and differently arranged, so their coordinates cannot be lifted by position.
`pa14_map.py` derives the tag map from Wurtzel's own Table S7, which lists each unit's PA14
genes beside their PAO1 homologs in matching order: 3,505 rows, no length mismatches, 5,304
tag pairs. Features then travel as a gene anchor plus an offset, a start site as its 5' UTR
length and a 3' end as its offset from a stop codon, and anything more than 500 bp from its
anchor is dropped rather than guessed. These remain PA14 measurements drawn on PAO1, and
where the strains differ the mark is wrong.

Two caveats on the expression layer, shown in the interface: GEO yield was the lowest of
the four at 60 usable series from 320 (Pseudomonas deposits skew toward raw data), and 41
of those 60 had their table columns matched by order rather than by name.

## How it works

1. **Ingest** reads the GenBank files: genes, products, strands, protein sequences.
2. **Orthology** finds reciprocal best hits with DIAMOND between the reference and each related genome. Each reference gene gets at most one ortholog per genome, so paralogs and gene families are a known limitation.
3. **Annotate** (optional) assigns Pfam domains with HMMER and COG categories with RPS-BLAST, and links proteins to AlphaFold DB structures through UniProt.
4. **Correlate** normalizes the expression data and computes Pearson correlations between genes within 30 positions of each other, wrapping around circular chromosomes.
5. **Operons** reads the operon prediction files.
6. **Bundle** writes the site: one HTML page, the viewer script, and the data.

## History

This rebuilds the Operon Correlation Browser that ran on the Tuberculosis Database (TBDB) from about 2007. The original was Perl scripts, MATLAB-rendered images and one pre-drawn page per gene; its source is lost. This version reproduces the idea and the look, and generalizes it to any prokaryote.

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
