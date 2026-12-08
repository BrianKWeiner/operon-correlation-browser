# Work plan: correlation descent and local block structure (2026-12-08)

Deferred. Nothing here runs until the E. coli and B. subtilis expression compendia are built and
have passed `check_expression_null.py`. This file exists so the design is fixed before any statistic
is computed, in the same spirit as `preregistration_E22.md` in `condition_operons`.

Origin: Brian's own question, first raised around 2006. Take gene 1 of an operon, correlate it with
gene 2, then gene 3, then gene 4, and ask whether co-expression decays along the operon. Then ask
whether operons are more tightly coupled in some organisms than others.

## 1. What the literature already settles

Two searches (2026-12-08) covered position-dependent expression, position-dependent correlation,
cross-species tightness, and methods for the whole correlation block. Findings that change the plan:

**The measurement has not been done as a correlation.** No paper plots Pearson or Spearman between
two same-operon genes against their separation. The near misses deliberately exclude exactly these
pairs: Pannier et al. 2017 (PLoS ONE 12:e0174887) write that they "deliberately excluded pairs of
coregulated genes originating from the same operon as for operonic transcription, coregulation and
distance are confounded." Junier and Rivoire 2016 do the same. Every operon caller that uses
expression (Sabatti 2002, Rockhopper, BioCyc's 2024 predictor) reads only the adjacent pair, which
is the first cell of the first row.

**But the adjacent claim is published, and recently.** Jagadeesan et al. 2025, Sci Adv
11(20):eadl3570, took all 4,573 same-operon gene pairs across 833 E. coli operons and plotted the
mean absolute difference in stress response strength against separation in gene units. Result:
linear decay **only in operons without internal TSSs**, and a wave otherwise, fitted as
`A0 + A*L + B*sin(k*L)`, with internal promoters refreshing the signal downstream. Replicated in
B. subtilis, C. glutamicum and H. pylori. The words "Pearson", "Spearman" and "correlation
coefficient" do not appear in the paper.

This is the paper to position against, not to ignore. It predicts our answer. Any write-up that does
not stratify by internal TSS will be told, correctly, that it re-measured polarity plus internal
promoters.

**Polarity itself is real but heterogeneous, not a smooth universal gradient.** About 43% of E. coli
operons show differential expression of polycistronic genes (Conway 2014, mBio 5:e01442-14); roughly
half of M. pneumoniae polycistronic operons decay "in a staircase-like manner" (Guell 2009, Science
326:1268); 12% of E. coli operons show differential decay at 2-fold (Dar and Sorek 2018, PLoS Genet
14:e1007354). Laing et al. 2006 found the population-level trend present in S. coelicolor and
**absent in E. coli**. Claiming a general 5'-to-3' gradient overstates the evidence.

**Cross-species tightness has not been compared, and the one datapoint is striking.** Laing et al.
2006 (Genome Biol 7:R46) report mean Pearson for known operon pairs: **0.34 in S. coelicolor against
0.74 in E. coli**, with random pairs at 0.06 and 0.40 respectively. Twenty years old, two species,
never followed up.

**The whole-triangle question has a precedent, in human.** Soler-Oliva et al. 2017 (PLoS Comput Biol
13:e1005708) adapted TopDom, a Hi-C TAD caller, to a gene-by-gene correlation matrix and called
"co-expression domains". Doing this on a bacterial genome with operons as ground truth appears to be
novel.

## 2. The two claims, stated so they can fail

**C1 (descent).** Within an operon, co-expression between the first gene and gene k decays with k,
beyond what gene k's measurement reliability and the genome-wide distance profile already explain.

**C2 (cross-species tightness).** Operons in some organisms are more tightly coupled than in others,
beyond what compendium composition explains.

Both are stated as excess over a null, not as raw values. A raw r reported per organism is not
evidence for C2 and must not be presented as such.

## 3. Confounds, in the order they will bite

### 3a. Reliability attenuation (the one that could produce C1 on its own)

This is the central threat and neither published treatment addresses it directly.

Observed correlation is attenuated by measurement error: `r_obs = r_true * sqrt(rel_i * rel_j)`.
Polarity means promoter-distal genes have lower transcript abundance. Lower abundance means a worse
count-noise ratio, so lower reliability, so **every correlation involving a 3' gene is attenuated,
including correlations with genes outside the operon.**

So an operon with constant true coupling and ordinary polarity will show correlation descent
anyway. The descent would be real as a measurement and empty as biology.

Control: for each gene k, estimate its reliability independently of the operon, from its correlation
with a distance-matched set of genes elsewhere in the genome, or from replicate pairs within series.
Then ask whether `r(1,k)` falls faster than `sqrt(rel_1 * rel_k)` predicts. **If it does not, C1 is
dead and that is a publishable negative**, because it would mean the descent people would expect to
see is an artifact of the technology Brian already suspected in 2006.

### 3b. Internal TSSs and terminators

Jagadeesan et al. show this dominates the shape. Stratify every analysis by whether an internal TSS
falls between the two genes. The site maps are already in the config as `site_sets`, so this is a
join, not new data. In Mtb use Cortes 2013 (over 4,000 TSSs); in E. coli, Cappable-seq; in
B. subtilis, the BSGatlas TSS features.

### 3c. Compendium composition (the one Brian named, and it is worse than he thinks)

Powers et al. 2015 (Front Microbiol 6:650) measured this within one organism. The same E. coli gene
pair, `lexA-dinF`, gives r = 0.86 in the full 907-sample compendium, 0.87 in one 212-sample subset,
0.56 in another, and **0.34 in a 94-sample subset**. They state explicitly that sample count is not
the explanation and that it is "due primarily to the experimental conditions of the samples". Mean
within-operon r rises from 0.72 to 0.88 depending on how often a pair is sampled in both on and off
states.

That range, 0.34 to 0.87 within a single species, is **wider than the entire S. coelicolor to
E. coli gap** that C2 would be trying to explain. Powers et al. pooled all six of their species and
never reported per-species numbers.

Consequence for this project, stated plainly: **the browser currently shows per-organism correlation
on a raw Pearson scale, which is exactly the comparison Bergmann et al. declined to make in 2004.**
Three organisms side by side invites the reader to compare tightness across them. That comparison is
not currently supported by anything.

Fixes, none of which have been applied to bacterial operons:
- Match on effective connectivity rather than a fixed threshold (Bergmann et al. 2004, PLoS Biol
  2:e9), who refused a fixed-correlation comparison for this reason.
- Mutual rank instead of raw r (Obayashi and Kinoshita 2009, DNA Res 16:249), validated across four
  species with compendia from 632 to 5,188 arrays.
- Express tightness as a **contrast against same-organism opposite-strand adjacent pairs**, which
  this project already computes for the operon-pair AUC. A contrast cancels much of the
  compendium-composition effect that a raw r does not. This is the cheapest fix and reuses existing
  machinery.

### 3d. Effective sample size

A few hundred samples are not a few hundred independent observations. Replicates and time courses
make nominal n overstate the information, so every null calibrated on nominal n is anti-conservative.
Estimate `n_eff` from the eigenvalue spectrum of the sample-by-sample correlation matrix and use it
everywhere, including the Fisher-z variance `1/(n_eff - 3)`. Expect this to matter more than the
choice between candidate nulls.

## 4. Statistics

Compute on Fisher z, not raw r, throughout.

**For C1.** Per operon, regress z(1,k) on k, stratified by internal-TSS status, with the 3a
reliability prediction as an offset. Report the slope's excess over that offset. Also fit the
Jagadeesan sine form so the result is directly comparable to theirs.

**For the block (the "is there more in the triangle" question).** In order of cost:

1. `rho(d)` genome-wide for d = 1..15, split by strand orientation. The single most important
   descriptive object, and what makes everything else legible. Junier and Rivoire's `Gamma(d)` is the
   citable precedent.
2. A whitened layer `W_ij = (z_ij - mu_d) / sigma_d`. **The viewer already subtracts the expected r
   at that distance and orientation (`resid` mode, `viewer.js:162`), but does not divide by the
   spread.** Adding `sigma_d` turns a difference into a z-score. Small change, high value.
3. TopDom-style `binSignal` boundary score on W, following Soler-Oliva et al. (window 4), drawn as a
   per-gene track.
4. Leading-eigenvalue variance fraction per window, swept over window sizes 2, 5, 10, 15 (Mezey et
   al. 2008, BMC Evol Biol 8:2). **Sign-agnostic**, so immune to the negative-r problem.

**What not to do.** Mutual information buys nothing here. At n = 200 with 10 bins the naive MI bias
is about 0.203 nats while the true MI of an r = 0.5 pair is 0.144 nats: the bias exceeds the signal.
Song et al. 2012 put the usable threshold at m > 300 and found biweight midcorrelation beats MI
anyway. O-information over 15 genes needs every 14-dimensional marginal, roughly 3e11 samples
nonparametrically; the one tractable route (Gaussian copula) reduces to log-determinants of
submatrices of the correlation matrix and is a re-summary of the triangle, not an escape from it.
Do not run ARACNE's DPI inside an operon block: DPI assumes a chain, co-transcription is a common
cause, so it will delete real edges.

Hi-C methods whose statistic is a mean or difference of entries transfer (insulation score, TopDom,
HiCseg, Armatus). Those built on ratios do not: the directionality index and Arrowhead both divide
by a quantity that, with signed correlations, approaches zero.

## 5. Nulls

No published null exists for "does this local block hold more structure than expected". Building one
is the methodological contribution.

- **Primary: circular locus shift.** Recompute the statistic at every origin along the circular
  chromosome and rank the observed value. Every draw is a real block from the same genome at the
  same n, so banding, autocorrelation and positive-semidefiniteness are handled exactly.
- **Secondary: fitted banded-Toeplitz Gaussian at n_eff.** Answers a different question (structured
  relative to a stationary genome) and the two must not be conflated in captions.
- **Genome-wide FDR** via circular block bootstrap, block length exceeding the longest operon.
- **Not random matrix theory.** Marchenko-Pastur assumes a population covariance of identity. Our
  banding alone puts the top eigenvalue at 3 to 5 against an MP edge of 1.49, so MP would call the
  banding "signal" at four times the threshold.

Report the margin above the null, never the raw statistic.

## 6. Expected outcome, stated in advance

**C1: partially real, mostly explained.** Expect a descent to be visible and expect most of it to be
accounted for by 3a reliability attenuation plus 3b internal TSSs. The residual, if any, is the
result. Jagadeesan et al. found linear decay only in operons without internal TSSs, which is
consistent with the residual being small but nonzero.

**C2: not supported at the resolution available.** Expect the compendium-composition spread (0.34 to
0.87 within one species, per Powers et al.) to swamp any genuine between-organism difference. The
useful deliverable here is most likely a **negative with a method attached**: a demonstration that
raw cross-organism tightness comparisons are uninterpretable, plus the contrast-based statistic that
would be interpretable.

Writing both of these down now so that a positive result has to survive them.

## 7. Prerequisites

1. E. coli and B. subtilis expression compendia built, with measured operon-pair AUCs replacing the
   `TO BE MEASURED` placeholders in both configs.
2. `operon_sets` populated, so same-operon pairs can be identified at all.
3. `site_sets` populated, for the 3b stratification. This is the one that most constrains the
   schedule, since internal-TSS status is not optional.
4. Mtb can serve as the pilot and needs none of the above: its compendium is built (4,058 genes by
   5,401 samples) and its operon and TSS sets are already in the config. **Run the whole plan on Mtb
   first.** If C1 dies on 3a there, it will die everywhere, and that is worth knowing before
   spending the GEO download time on two more organisms.

## 8. What changes in the browser regardless of the outcome

- Divide the existing `resid` mode by `sigma_d` so it reads as a z-score.
- Add `rho(d)` to the About panel, per organism. It is the context every other number needs.
- If three organisms ship side by side, the documentation must say that raw correlations are not
  comparable across them, and why. This is a correctness issue in the current design, not a
  nice-to-have.
