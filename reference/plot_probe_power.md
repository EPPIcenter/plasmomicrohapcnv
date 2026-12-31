# Plot per-probe power at a locus

`dup_sep` per probe with the callability bar drawn in, ordered as
[`probe_summary()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/probe_summary.md)
returns it. Use it to decide which probes to pool: a probe well below
the bar contributes noise to a pooled score, and one with high
dispersion dominates it.

## Usage

``` r
plot_probe_power(profile, min_sep = 4, title = NULL)
```

## Arguments

- profile:

  A tibble from `MicrohapCNV$profile_probes()`.

- min_sep:

  The callability bar, drawn as a dashed line.

- title:

  Plot title.

## Value

A `ggplot` object.

## Examples

``` r
if (FALSE) { # \dontrun{
plot_probe_power(cnv$profile_probes("geneA"))
} # }
```
