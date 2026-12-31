# How much of each batch the latent-factor basis spans

[`svd_denoise()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_denoise.md)
removes the leading sample-space components of the normalisation targets
from every target, including the locus under test. That is safe while
the event is spread across batches and unsafe when it is not: if carrier
status coincides with a batch, and that batch is a direction in the
basis, the signal is removed along with the noise.

## Usage

``` r
svd_confounding(R, batch, k, fit_targets, max_captured = 0.25, U = NULL)
```

## Arguments

- R:

  Matrix of log2 ratios, after centering — the same matrix
  [`svd_denoise()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_denoise.md)
  is given.

- batch:

  Named vector of batch labels.

- k:

  Number of components removed; match `n_svd`.

- fit_targets:

  Targets the basis is fitted on; match the normalisation set.

- max_captured:

  Fraction above which a batch is flagged.

- U:

  The basis that was actually removed, as carried on a
  [`svd_denoise()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_denoise.md)
  result in its `svd_u` attribute. Strongly preferred: recomputing the
  SVD from the **denoised** matrix finds nothing, because those
  components are precisely what has been subtracted from it, and every
  batch then reads near zero. `NULL` recomputes from `R`, which is only
  correct if `R` is the matrix as it stood before denoising.

## Value

A tibble, one row per batch, most-captured first.

## Details

The number reported is the fraction of a batch indicator's variance
lying in the span of the first `k` left singular vectors — an upper
bound on how much of a signal confined to that batch the denoising step
can take away.

Batch centering normally removes batch structure before the SVD ever
sees it, so these numbers are small. They rise when a batch **fell back
to global centering** for want of `batch_min_n` reference samples, which
leaves its structure intact for the basis to pick up. On development
simulations a well-centred batch read 0.004 to 0.008; a batch that had
no reference samples of its own, and was consequently uncorrected, read
0.476.

## Examples

``` r
if (FALSE) { # \dontrun{
svd_confounding(cnv$get_ratios(), cnv$get_batches()$batch, 10,
                cnv$get_norm_targets())
} # }
```
