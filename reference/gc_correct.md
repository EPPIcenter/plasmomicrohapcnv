# Regress out probe GC content and insert length

Fits `log2ratio ~ ns(GC, 3) + ns(length, 3)` per sample on the
normalisation targets and residualises every target. The design matrix
is shared across samples, so one solve gives all coefficients.

## Usage

``` r
gc_correct(R, panel, norm_targets)
```

## Arguments

- R:

  Matrix of log2 ratios.

- panel:

  Panel annotation with `target_name`, `insert_gc`, `insert_len`.

- norm_targets:

  Targets used to fit.

## Value

`R` with GC and length effects removed.

## Details

In development this removed a systematic centering offset but did not
improve ranking, so it is off by default; keep it for unbiased effect
sizes.
