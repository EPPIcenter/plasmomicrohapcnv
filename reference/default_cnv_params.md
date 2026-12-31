# Default tuning parameters

The values every workflow starts from. Any of them can be overridden by
name in
[`microhap_cnv()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/microhap_cnv.md).

## Usage

``` r
default_cnv_params()
```

## Value

A named list.

## Sample and target QC

Applied when the object is created. Samples go first, and targets are
then judged on the samples that remain. What fails is absent from
`$get_coverage()`, and from the calls; the data passed in are not
modified. `$get_qc()` returns the measurements, and `$set_qc()` changes
the thresholds.

- `min_counts_per_target`:

  Counts a sample needs at a target for that target to be covered. `1`.
  It decides what QC counts as covered and nothing else: a passing
  sample keeps its counts below this, and calling still treats any count
  above zero as present. Setting low counts to zero would make them look
  like deletions.

- `min_targets_per_sample`:

  Covered targets a sample needs. `NA` scales it to the panel: 60% of
  the targets available, and never more than 100. Available means in the
  panel, not a hard-QC failure, and covered in at least one sample.

- `min_counts_per_sample`:

  Total counts a sample needs. `2000`.

- `min_sample_frac_per_target`:

  Fraction of samples that must cover a target. `0.85`.

- `goi_min_sample_frac`:

  The same for targets in `exclude_loci`, which may be missing for a
  biological reason. `0.40`.

## Latent factors

`n_svd` is the number of sample-level factors removed. `NA` scales it to
a tenth of the normalisation targets, and never more than 10. Too many
factors for a small panel describe individual samples rather than shared
structure, which shifts scores by enough to create and to hide
duplications.

Setting either scaled parameter to a number uses that number unchanged.
The values in use are in the object's `params`.

## Calling parameters

All thresholds are in null standard deviations unless stated.

- `dup_l2r`:

  Log2 ratio one extra copy produces. `0.90`, slightly below the
  theoretical 1, for the attenuation seen in polyclonal samples.

- `min_sep`:

  Least separation between the one-copy level and `dup_l2r` (`dup_sep`)
  at a sample's depth for it to be callable. `4`.

- `min_probe_frac`:

  Fraction of a locus's probes that must be covered for a sample to be
  callable, never fewer than three where the locus has that many. `0.4`.

- `z_call_lo`:

  How far above one copy a sample must sit to be called `dup` by
  `$call()`, and below which it may be called `no_dup`. `3`. This is the
  threshold of the standalone call.

- `z_below_dup`:

  How far below `dup_l2r` a sample may sit and still be called `dup`; at
  or beyond it a sample may be called `no_dup`. `2`.

- `z_call`:

  Cap on the cohort-wide threshold behind `above_threshold`, which
  `$call_segment()` combines across loci. `4`. It does **not** gate the
  standalone call; that is `z_call_lo`.

- `threshold_rule`, `min_headroom`:

  How the cohort-wide threshold is chosen below the cap; see
  [`z_for_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/z_for_locus.md).

The standalone rules leave no sample uncalled only when `dup_sep` equals
`z_call_lo + z_below_dup`. Away from that, samples that meet neither
rule are reported as ambiguous; see the `$call()` method of
[MicrohapCNV](https://eppicenter.github.io/plasmomicrohapcnv/reference/MicrohapCNV-class.md).
