# plasmomicrohapcnv

Call gene copy number from the read coverage of a targeted
microhaplotype panel, amplicon or molecular inversion probe.

A gene with two copies is sequenced about twice as often as a
single-copy one, and more copies raise its coverage further, but
coverage also varies with DNA input, library prep and how well each
target amplifies. plasmomicrohapcnv starts from an allele table, removes
those effects, and compares each sample with others of similar depth.
Each sample is then called `dup`, `no_dup`, or not callable when the
data cannot tell the two apart.

It can also look for deletions, and use a larger cohort as a reference
for a run that is too small to analyse alone.

## Installation

Install from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("EPPIcenter/plasmomicrohapcnv")
```

The plotting functions also need ggplot2.

## Example

You need two tables:

- **Counts:** one row per sample, target and allele, with a read or UMI
  count. Rows for the same sample and target are summed.
- **Panel:** one row per target. Only `target_name` is required. With
  `gene_id` you can call a gene by name, and with `chrom`, `start` and
  `end` a region.

The package includes a small anonymised amplicon run in which some
samples carry a duplication covering two loci, `geneA` and `geneB`:

``` r

library(plasmomicrohapcnv)

cnv <- microhap_cnv(
  cnv_example$counts, cnv_example$panel,
  sample_col   = "specimen_name",
  target_col   = "target_name",
  counts_col   = "reads",
  batch        = cnv_example$batch,
  exclude_loci = c("geneA", "geneB"))
#> min_targets_per_sample set to 41 for a panel of 67 targets.
cnv
#> <MicrohapCNV>
#>   coverage: 399 samples x 66 targets
#>   sample QC: 399 of 400 pass (0 below 41 targets, 1 below 2000 counts)
#>   target QC: 66 of 67 pass
```

`exclude_loci` matters most. List the locus you are testing, its
neighbours, and anything else that varies in copy number in your
samples, so they are not used for normalisation. If you leave out
`batch`, batches are inferred from the coverage.

Then call a locus:

``` r

calls <- cnv$call("geneB")
#> n_svd set to 6 for 60 normalisation targets.
calls[1:5, c("specimen_name", "l2r", "z", "cov_call", "callable")]
#> # A tibble: 5 × 5
#>   specimen_name     l2r       z cov_call callable
#>   <chr>           <dbl>   <dbl> <chr>    <lgl>   
#> 1 S0001          0.185   1.55   no_dup   TRUE    
#> 2 S0002         -0.214  -1.24   no_dup   TRUE    
#> 3 S0003         -0.0585 -0.207  no_dup   TRUE    
#> 4 S0004          0.0353  0.0189 <NA>     FALSE   
#> 5 S0005         -0.376  -1.96   no_dup   TRUE

prevalence(calls)
#> # A tibble: 1 × 5
#>   n_callable n_dup   prev     lo    hi
#>        <int> <int>  <dbl>  <dbl> <dbl>
#> 1        328    28 0.0854 0.0575 0.121
```

``` r

plot_log2(calls, title = "geneB")
```

![Boxplots of the log2 ratio at geneB for samples called no_dup, not
callable and dup. The dup group sits near the dashed line marking the
expected ratio for a
duplication.](reference/figures/README-log2-by-call-1.png)

`l2r` is the log2 ratio to one copy: near 0 for a single copy, close to
1 for two copies, and higher for more. Samples that are not callable are
left out of the prevalence.

If your panel covers a second locus in the same duplication, you can
also require both to agree:

``` r

both <- cnv$call_segment(c("geneA", "geneB"))
sum(both$is_dup)
#> [1] 22
```

The example data records which samples are truly duplicated. `geneB`
alone gets 23 of its 28 calls right, and requiring both loci gets 19 of
22: fewer wrong calls, but some real duplications are missed.

## Learn more

- [`vignette("getting-started")`](https://eppicenter.github.io/plasmomicrohapcnv/articles/getting-started.md):
  the example above in full, with QC and probe checks.
- [`vignette("basic-approach")`](https://eppicenter.github.io/plasmomicrohapcnv/articles/basic-approach.md):
  analysing your own data step by step, including runs too small to
  analyse alone.
- [`vignette("method")`](https://eppicenter.github.io/plasmomicrohapcnv/articles/method.md):
  how each step works and why.
- [`vignette("deletions")`](https://eppicenter.github.io/plasmomicrohapcnv/articles/deletions.md):
  when a zero count can be called a deletion.

These are articles on the package website, and their sources are in the
`vignettes` folder. To open them from R, add `dependencies = TRUE` and
`build_vignettes = TRUE` when you install.

Please report problems on the [issue
tracker](https://github.com/EPPIcenter/plasmomicrohapcnv/issues).
