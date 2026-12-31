# Package index

## Package overview

- [`plasmomicrohapcnv`](https://eppicenter.github.io/plasmomicrohapcnv/reference/plasmomicrohapcnv-package.md)
  [`plasmomicrohapcnv-package`](https://eppicenter.github.io/plasmomicrohapcnv/reference/plasmomicrohapcnv-package.md)
  : plasmomicrohapcnv: Copy Number Variation from Microhaplotype Panel
  Coverage

## Core class

The MicrohapCNV R6 class carries your column mapping and panel
annotation, normalises coverage and calls copy number; microhap_cnv() is
a convenience constructor.

- [`MicrohapCNV`](https://eppicenter.github.io/plasmomicrohapcnv/reference/MicrohapCNV-class.md)
  : MicrohapCNV
- [`microhap_cnv()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/microhap_cnv.md)
  : Create a MicrohapCNV

## Normalisation

- [`size_factor_normalize()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/size_factor_normalize.md)
  : Median-of-ratios size factors, in log2 space
- [`center_on_reference()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/center_on_reference.md)
  : Centre each target on the reference samples
- [`center_within_batch()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/center_within_batch.md)
  : Centre each target within its sequencing batch
- [`center_targets()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/center_targets.md)
  : Centre targets, dispatching on the centering mode
- [`svd_denoise()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_denoise.md)
  : Remove latent sample factors
- [`gc_correct()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/gc_correct.md)
  : Regress out probe GC content and insert length

## Batch handling

- [`infer_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/infer_batches.md)
  : Infer sequencing batches from coverage profiles
- [`check_inferred_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/check_inferred_batches.md)
  : Check inferred batches for contamination by the signal
- [`batch_prevalence()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/batch_prevalence.md)
  : Per-batch prevalence at a locus
- [`batch_centering_status()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/batch_centering_status.md)
  : Batches that could not be centred on themselves
- [`svd_confounding()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_confounding.md)
  : How much of each batch the latent-factor basis spans
- [`batch_enrichment()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/batch_enrichment.md)
  : Are a locus's top calls concentrated in one batch?
- [`interaction_size()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/interaction_size.md)
  : Size of the target-by-batch interaction
- [`adj_rand()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/adj_rand.md)
  : Adjusted Rand index

## Dispersion model

- [`fit_nb()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/fit_nb.md)
  : Fit an intercept-only negative-binomial GLM per target
- [`nb_ratio()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/nb_ratio.md)
  : Log2 ratios and inverse-variance weights from the NB fit

## Probe evaluation

- [`probe_summary()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/probe_summary.md)
  : Per-probe power and threshold summary
- [`flag_unstable_probes()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/flag_unstable_probes.md)
  : Flag probes too dispersed to be trusted
- [`depth_null()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/depth_null.md)
  : Depth-stratified null

## Calling

- [`call_threshold()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_threshold.md)
  : Duplication-calling threshold for one score vector
- [`z_for_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/z_for_locus.md)
  : Per-locus threshold in null SDs, honouring the coherence constraint
- [`locus_mixture()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/locus_mixture.md)
  : Split a locus score into two copy-number components
- [`score_gene()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/score_gene.md)
  : Inverse-variance weighted locus score
- [`prevalence()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/prevalence.md)
  : Prevalence on a callable denominator

## Copy number estimation

Beyond one copy versus more than one. Valid only on a monoclonal cohort,
because coverage confounds copy number with the fraction of the
infection carrying the extra copies, and capped by how close adjacent
copy states sit in log space.

- [`copy_number()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/copy_number.md)
  : Estimate copy number, for a monoclonal cohort only
- [`cn_resolution()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_resolution.md)
  : Adjacent copy states, and how far apart the assay puts them
- [`cn_cap()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_cap.md)
  : Highest copy number the assay can still resolve
- [`calibrate_cn_slope()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/calibrate_cn_slope.md)
  : Calibrate the log2-per-copy slope from samples of known copy number

## Panel annotation

Target annotation with coordinates and two tiers of QC: hard-QC targets
are never used, soft-QC targets are excluded from normalisation and
batch clustering but remain callable.

- [`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md)
  : Build a panel annotation
- [`read_panel_bed()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/read_panel_bed.md)
  : Read a BED-like panel file
- [`locus_span()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/locus_span.md)
  : Genomic geometry of a locus or set of probes
- [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md)
  : Resolve a locus to the targets it covers
- [`set_gene_ids()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/set_gene_ids.md)
  : Assign gene ids to a loaded panel from a table

## Plotting

- [`plot_log2()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/plot_log2.md)
  : Plot log2 ratios by call
- [`plot_probe_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/plot_probe_power.md)
  : Plot per-probe power at a locus

## Deletions

Deletions are not the mirror image of duplications: the alternative is
zero counts, which amplification failure produces just as readily. These
ask whether a zero could have meant anything in this sample, and
calibrate the answer against loci believed present.

- [`dropout_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_power.md)
  : Power to detect a deletion
- [`deletion_floor()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_floor.md)
  : Empirical false-positive floor for deletion calls
- [`dropout_sensitivity()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_sensitivity.md)
  : Does a deletion candidate survive tightening the sample gate?
- [`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md)
  : Call a deletion at one locus
- [`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md)
  : Calibrate deletion calling against loci believed present
- [`reciprocal_signal()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/reciprocal_signal.md)
  : Score a reciprocal copy-number event
- [`deletion_blind_spot()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_blind_spot.md)
  : Where a one-sided deletion would be invisible

## Validation

- [`spike_in()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/spike_in.md)
  : In-silico spike-in
- [`auc()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/auc.md)
  : Area under the ROC curve

## Parameters and data

- [`default_cnv_params()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/default_cnv_params.md)
  : Default tuning parameters
- [`cnv_example`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_example.md)
  : Example microhaplotype panel coverage
