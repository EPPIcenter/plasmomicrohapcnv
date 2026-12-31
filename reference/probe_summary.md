# Per-probe power and threshold summary

**Run this before calling a locus.** `dup_sep` — the number of null
standard deviations between one and two copies — decides both whether a
locus is callable at all and which threshold is coherent for it.

## Usage

``` r
probe_summary(
  R,
  probes,
  ref_neg,
  cov_mat = NULL,
  panel_targets = NULL,
  dup_l2r = 0.9,
  z_call = 4,
  min_sep = 4,
  min_headroom = 1.5,
  rule = c("midpoint", "headroom")
)
```

## Arguments

- R:

  Matrix of log2 ratios.

- probes:

  Probes to summarise.

- ref_neg:

  Sample names forming the null (reference, non-duplicated).

- cov_mat:

  Optional count matrix, to report depth.

- panel_targets:

  Optional target set, to report dispersion relative to the panel.

- dup_l2r:

  Log2 ratio a true duplication produces. The default allows for the
  attenuation measured on real data; the theoretical value is 1.

- z_call:

  Default threshold in null SDs.

- min_sep:

  `dup_sep` required for a locus to be callable.

- min_headroom:

  Headroom below `dup_sep` required to use `z_call`, under
  `rule = "headroom"`.

- rule:

  Threshold rule; see
  [`z_for_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/z_for_locus.md).

## Value

A tibble, one row per probe, sorted by `dup_sep`.
