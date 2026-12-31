# Empirical false-positive floor for deletion calls

The rate at which loci you believe are present nevertheless show zero
coverage, among samples
[`dropout_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_power.md)
considers callable. This is the number to quote as a deletion
false-positive rate, because the fitted zero probability is not
calibrated – it ran 12 to 446 times optimistic on development data.

## Usage

``` r
deletion_floor(cov, control_probes, norm_targets, ...)
```

## Arguments

- cov:

  Sample x target count matrix.

- control_probes:

  Targets at loci believed present in every sample. Supply a named list
  to get one row per control locus.

- norm_targets:

  Targets used for the size factor.

- ...:

  Passed to
  [`dropout_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_power.md).

## Value

A tibble, one row per control locus.

## Details

Choose controls that are well covered and not copy-number variable in
your population, and use several: the floor varied fivefold across four
controls on one panel (0.05% to 0.51%), and the spread is itself the
useful information. A candidate locus whose zero rate sits inside that
spread is not evidence of deletion. On development data a gene of real
clinical interest had a 0.63% zero rate that looked like a finding, and
0.012% once dropout-prone samples were excluded – below the control
floor, so no signal at all.

## Examples

``` r
if (FALSE) { # \dontrun{
deletion_floor(cov, list(ctrlA = probes_a, ctrlB = probes_b), norm_targets)
} # }
```
