# Batches that could not be centred on themselves

[`center_within_batch()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/center_within_batch.md)
needs `min_n` reference samples inside a batch before it will use that
batch's own median; below that it uses the global one, which silently
leaves the batch's target-by-batch bias in place. That fallback is the
upstream cause of a high
[`svd_confounding()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_confounding.md)
reading, so it is worth being able to see directly.

## Usage

``` r
batch_centering_status(batch, ref_samples, min_n = 50, samples = NULL)
```

## Arguments

- batch:

  Named vector of batch labels.

- ref_samples:

  The reference set — with known negatives this is `ref_neg`, which is
  what makes the fallback easy to trigger unintentionally.

- min_n:

  Match `batch_min_n`.

- samples:

  Rows of the matrix being centred. `batch` is commonly built from a QC
  table and covers every sample ever sequenced, while
  [`center_within_batch()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/center_within_batch.md)
  only ever sees `batch[rownames(C)]`. Without this the function reports
  batches the centering step never touched: on one real panel a batch of
  415 samples, **all** of which failed sample QC and contributed no rows
  at all, came back as a centering fallback.

## Value

A tibble, one row per batch present in `samples`, fallbacks first.
