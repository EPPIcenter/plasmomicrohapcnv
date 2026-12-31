# Centre targets, dispatching on the centering mode

Centre targets, dispatching on the centering mode

## Usage

``` r
center_targets(
  C,
  ref_samples,
  mode = c("batch", "global"),
  batch = NULL,
  min_n = 50
)
```

## Arguments

- C:

  Size-factor-corrected log2 matrix.

- ref_samples:

  Reference sample names.

- mode:

  One of `"batch"` (use `batch`), `"global"` (ignore batch).

- batch:

  Named vector of batch labels; required when `mode = "batch"`.

- min_n:

  Passed to
  [`center_within_batch()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/center_within_batch.md).

## Value

The centred matrix.
