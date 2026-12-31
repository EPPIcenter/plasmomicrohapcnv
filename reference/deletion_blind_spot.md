# Where a one-sided deletion would be invisible

A deletion that runs from a break to the end of a chromosome removes
everything distal to the break. Whether the panel notices depends
entirely on where its targets sit, and the answer is often that a wide
window is unobservable. This reports that window.

## Usage

``` r
deletion_blind_spot(
  panel,
  locus,
  direction = c("distal", "proximal"),
  usable = NULL
)
```

## Arguments

- panel:

  A
  [`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md).

- locus:

  Gene id(s), target name(s) or region(s); see
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md).

- direction:

  `"distal"` for breaks losing everything at higher coordinates,
  `"proximal"` for the reverse.

- usable:

  Targets that produce data, and so can witness where a deletion stops.
  Defaults to every target not failing hard QC; `$blind_spot()` passes
  the targets that survived QC in the analysis.

## Value

A one-row tibble: the flanking probes, the size of the blind window, and
how many targets lie beyond the locus.

## Details

It exists because the failure is silent. On one panel the usable probes
for a clinically important gene sat 24 kb centromere-side of it, with
**no** targets between them and the gene and **none** distal to it. Any
break inside that 24 kb window removed the gene while leaving every
usable probe intact, so one of the two known deletion mechanisms was
undetectable – and nothing in the output said so. Prevalence from such a
panel is a lower bound on one mechanism, not an estimate of deletion
frequency.

## Examples

``` r
deletion_blind_spot(cnv_panel(cnv_example$panel), "geneB")
#> # A tibble: 1 × 7
#>   locus chrom direction nearest_retained_probe blind_window_bp n_probes_beyond
#>   <chr> <chr> <chr>     <chr>                            <dbl>           <int>
#> 1 geneB chr3  distal    t024                             27040               2
#> # ℹ 1 more variable: detectable_only_by_locus_probes <lgl>
```
