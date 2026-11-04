## ESM2 score thresholds.
##
## Calibrated 2026-05-18 against the proteome-wide masked-marginal scan
## (results/esm2/esm2_proteome_scan.tsv), via quantile-matching against the
## legacy WT-marginal thresholds. See analysis/05_gene_level/13_calibrate_esm_thresholds.R
## for the derivation.
##
##   Legacy threshold (WT-marginal)  ->  Masked-marginal equivalent
##                              -1   ->   +2.21   (top  1.1% tolerated)
##                              -2   ->   +1.32   (top  3.4% tolerated)
##                              -3   ->   +0.36   (top 11.5% tolerated)
##
## Update these constants if the proteome scan source changes (different
## model, different methodology) — downstream callers reference them by name
## so the recalibration only needs to happen here.

## "ESM votes deleterious" gate (mech_esm flag in candidate consensus).
## Used by build_missense_candidates() and build_vus_candidates().
ESM_SCORE_DELETERIOUS <- 1.32

## "ESM votes tolerated" gate. Used by the pred-vs-ESM quadrant classifier
## in 02_score_all_missense_figures.R. Variants above this are called
## "tolerated" by ESM (the most-tolerated ~1% of substitutions).
ESM_SCORE_TOLERATED <- 2.21

## "ESM strongly votes tolerated" gate. Used by the novel-mechanism surprise
## filter in 08_candidate_tables.R: ESM saying "this should be neutral" +
## screen depletion = candidate for novel biology. Top ~11% of substitutions.
ESM_SCORE_STRONG_TOLERATED <- 0.36
