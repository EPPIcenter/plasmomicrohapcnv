# Example microhaplotype panel coverage

A small, anonymised coverage dataset for trying the package out and for
its tests. It is a heavily reduced amplicon panel run: 400 samples over
67 targets, with two adjacent loci that a duplication spans.

## Usage

``` r
cnv_example
```

## Format

A list of four elements.

- counts:

  Tibble, one row per sample x target: `specimen_name`, `target_name`,
  `reads`.

- panel:

  Tibble of target annotation ready for
  [`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md):
  `target_name`, `gene_id`, `chrom`, `start`, `end`, `qc_soft`,
  `qc_reason`. Four targets carry a tandem repeat and are marked
  soft-QC.

- batch:

  Named character vector of batch labels, one per sample.

- truth:

  Named logical vector, one per sample: whether independent evidence
  supports a duplication. Use it to score a rule, not to build one.

## The two loci

`geneA` is densely tiled (6 probes over ~2.3 kb) and `geneB` is a single
probe ~27 kb away. Both sit inside the same amplified segment, so both
must be given to `exclude_loci`. This is the configuration the package
is built for, and the fixture reproduces its central lesson: neither
locus is convincing alone – `geneA` because its probes vary in quality,
`geneB` because one probe cannot corroborate itself – while requiring
both raises precision substantially.

One `geneA` probe has roughly seven times the panel's typical
dispersion. It is left in deliberately, so that `$profile_probes()` and
the unstable-probe warning have something to find.

## What this data is not

A downsampled fixture, not a study. Specific things not to read into it:

- **Prevalence is inflated by construction** (~8%). Positives were kept
  preferentially so that a conjunction has something to work on.

- **Power is lower than the source data.** 60 normalisation targets
  instead of several hundred leaves `dup_sep` around 4 rather than 6, so
  `geneA` does not clear the callability bar here. That makes it a
  better teaching example and a worse panel.

- **Nothing is identifiable.** Sample and target names are generated,
  coordinates are shifted onto a fictional contig, counts are thinned,
  and no metadata beyond batch is carried. Distances, dispersion and
  depth structure are preserved because the method depends on them;
  provenance is not.

The panel is small, so the defaults that scale with panel size
(`min_targets_per_sample` and `n_svd`) take lower values here than on a
panel of several hundred targets; see
[`default_cnv_params()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/default_cnv_params.md).

## Examples

``` r
cnv <- microhap_cnv(
  cnv_example$counts, cnv_example$panel,
  counts_col = "reads", sample_col = "specimen_name", target_col = "target_name",
  batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"))
#> min_targets_per_sample set to 41 for a panel of 67 targets.
cnv$profile_probes("geneB")
#> n_svd set to 6 for 60 normalisation targets.
#> # A tibble: 1 × 12
#>   probe depth null_centre null_sd dispersion_vs_panel dup_sep callable z_used
#>   <chr> <dbl>       <dbl>   <dbl>               <dbl>   <dbl> <lgl>     <dbl>
#> 1 t025   1016     -0.0213   0.190               0.875    4.75 TRUE       2.37
#> # ℹ 4 more variables: headroom <dbl>, coherent <lgl>, threshold <dbl>,
#> #   null_exceedance <dbl>
```
