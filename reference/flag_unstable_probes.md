# Flag probes too dispersed to be trusted

Screens the probes being called on, as opposed to the clustering-feature
filter in
[`infer_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/infer_batches.md).
A probe whose reference-null dispersion is an outlier contributes noise,
and averaging it into a locus-level score does not dilute it — it
dominates. On one panel a single probe sat at 13x the panel median and
made a pooled score useless.

## Usage

``` r
flag_unstable_probes(R, probes, ref_neg, panel_targets, max_ratio = 2)
```

## Arguments

- R:

  Matrix of log2 ratios.

- probes:

  Probes to screen.

- ref_neg:

  Null sample names.

- panel_targets:

  Targets defining the panel-typical dispersion.

- max_ratio:

  Dispersion ratio above which a probe is flagged.

## Value

A tibble sorted by dispersion, with `FLAG_unstable`.

## Details

A flagged probe is not dropped automatically: it may be the only
coverage at a position. It must never enter an unweighted average.
