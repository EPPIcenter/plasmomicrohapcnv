# Centre each target within its sequencing batch

Library preparation introduces probe-specific amplification bias that
differs *between* batches, so the bias is a target x batch interaction
rather than a per-sample scalar. Global per-target centering removes
only the average bias and leaves each batch's own deviation intact; on
the panels this package was developed against that residual is 0.574
log2, more than half a duplication.

## Usage

``` r
center_within_batch(C, ref_samples, batch, min_n = 50)
```

## Arguments

- C:

  Size-factor-corrected log2 matrix.

- ref_samples:

  Reference sample names.

- batch:

  Named character vector of batch labels, names matching `rownames(C)`.

- min_n:

  Reference samples a batch needs to centre on itself.

## Value

The centred matrix.

## Details

Batches with fewer than `min_n` reference samples fall back to the
global median.
