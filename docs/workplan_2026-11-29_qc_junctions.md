# Work plan: data-quality marks, junction features, essentiality (2026-11-29)

Goal: carry what the follow-up analyses learned back into the browser without crowding the
picture. Rule for every new visual: it lives in Display options and is off by default. Text in
tooltips and dialogs costs nothing on screen, so warnings also appear there whatever the options.

## 1. Data-quality fixes

| Item | Change | Default |
|---|---|---|
| 1a Near-identical neighbors | Build stage finds reference gene pairs within the view band that share at least 20% of the shorter gene's distinct DNA 25-mers on either strand, not counting any physical overlap (protein 5-mer Jaccard at 0.8, the multi-copy analysis threshold, found no nearby pairs). Their high r is partly technical (probe cross-hybridization, shared reads). Viewer: option "Mark near-identical gene pairs" hatches those diamonds; the diamond tooltip and the scatter dialog always say so. | mark off, text always |
| 1b Flagged series | Expression datasets may list series flagged for a technical problem (`flagged_series:` TSV with series and reason). TB RNA-seq: the 3 series flagged for read sharing between overlapping genes. Viewer: those samples are named in the scatter tooltip, and the scatter key lists them when they are present. | text only |
| 1c Condition-class test | The genome-wide scan and the pre-registered tests found no condition-specific coupling, and the per-pair test has little power. Option "Condition-class test (exploratory)" shows the vs-rest column and summary in scatter plots. | off |
| 1d README | Power caveat on the "no condition-specific difference" sentence. | n/a |

## 2. Junction strip

A thin row under the gene names with one small mark per same-strand junction. Generic input
(`junctions:` in the config): a TSV keyed by upstream and downstream gene, with any of:

- `start`: none / leadered / leaderless (sense start site at the downstream gene)
- `antisense`: 1 when an antisense start transcribes back across the junction
- `terminator`: none / noncanonical / canonical (hairpin caller), with `terminator_mfe`
- `readthrough`, `readthrough_n`: share of upstream molecules that continue past the downstream start

Each feature has its own toggle in a "Junction features" options section, all off. Hover gives the
values and sources. TB builder `examples/tuberculosis/build_extras.py`:

- start class and crossing antisense from the site maps already in `data/sites/` (Cortes 2013
  exponential, Shell 2015, Ju 2024), with the definitions of the follow-up analyses: leaderless =
  sense start within 3 nt of the start codon (Shell or Ju leaderless class); leadered = sense start
  300 to 4 nt upstream, after the upstream gene's start; crossing antisense = antisense start from
  the upstream gene's 3' end to 300 nt into the downstream gene.
- terminator calls and SEnd-seq readthrough imported from per-junction tables made by the analysis
  pipeline (ViennaRNA scan; molecule counts from Ju et al. 2024 reads, GEO GSE211992), with their
  provenance recorded. Both inputs are optional.

## 3. Additions

| Item | Change | Default |
|---|---|---|
| 3a Essentiality | Generic `gene_tables:` (TSV keyed by gene) shown in the gene dialog. TB: DeJesus 2017 TnSeq call, Bosch 2021 CRISPRi call and vulnerability index (both CC BY 4.0), and a "possible polar effect" note when a CRISPRi-essential, TnSeq-non-essential gene sits just upstream of a CRISPRi-essential gene on the same strand. | dialog only |
| 3b Unexpected coupling | Color option: r minus the r expected for pairs at that distance and orientation (and, for neighbors, that intergenic gap), computed in the viewer from the genome-wide band. Diverging colors; tooltip gives r, expected and difference. | off (r) |

## 4. Operon track order

Newest to oldest, stationary before exponential: REMap (stationary), REMap (exponential),
Uplekar 2013, Roback 2007. Public builds omit REMap.

## 5. Review and release

- Tests for each item (offline fixtures).
- Expert panel on screenshots (default view, every option on, dialogs): is anything visually
  overwhelming? Fix, then re-check.
- Rebuild the TB site, update README screenshots and text, commit, push; replace the release site
  and data zips.

## Not added

The 18-candidate boundary list (open checks), drug fingerprints, starvation start sites, the pause
motif, and sign-flip or condition-specific module views (null or not replicated).

## Panel review (2026-11-29)

Three reviewers (visualization design, TB transcription biology, accessibility) judged the
features not visually overwhelming; all new visuals stay off by default. Changes made from their
reports:

- Junction marks sit in a 2 x 2 grid centered on each gap, in a light band labeled "intergenic",
  with a key line drawn from the same glyphs. Glyphs differ from the mapped-site marks: teal TSS
  arrow (solid head = leaderless), purple bent antisense arrow, grey stem-loop for a predicted
  hairpin (not a red T, which means a mapped 3' end), and a filled meter; readthrough with fewer
  than 20 molecules is not drawn rather than drawn empty.
- Junction tooltip: one line per mark, no citations (sources on the checkboxes and in About).
  Junction text appears in diamond tooltips only when the strip is on.
- "Unexpected coupling" renamed "Correlation vs typical"; its own purple-green palette, scale
  plus or minus 0.5 (95% of differences are below 0.35); key "lower / typical / higher".
- Hatching two-tone so it shows on light and dark diamonds; legend "similar sequence: r may be
  technical"; the warning names the cause for the data set on screen.
- Scatter test: headline "No class passes q < 0.05 (exploratory; not the same as no difference)";
  non-significant cells blank; key explains the dash.
- Options regrouped: "Diamonds show" (with hatching), Colors, operons, mapped sites, junction
  strip, Scatter plots. Junction strip keyboard-reachable as one tab stop with arrow keys.
- Split track placement keeps the configured order (REMap above, published maps below).
- Essentiality header names the growth medium; vulnerability label gives its direction; polar
  note states the conclusion.
