# Centre each target on the reference samples

Subtracts the per-target reference median, giving a log2 ratio relative
to one copy.

## Usage

``` r
center_on_reference(C, ref_samples)
```

## Arguments

- C:

  Size-factor-corrected log2 matrix.

- ref_samples:

  Reference sample names.

## Value

A list with `R` (log2 ratios), `mu` (per-target centre) and `mad`
(per-target robust scale; `NA` for targets with no spread).
