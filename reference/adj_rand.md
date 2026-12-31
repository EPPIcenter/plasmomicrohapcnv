# Adjusted Rand index

Agreement between two partitions, used to compare inferred batches
against a recorded batch label.

## Usage

``` r
adj_rand(a, b)
```

## Arguments

- a, b:

  Vectors of cluster labels of equal length.

## Value

A numeric scalar; 1 is perfect agreement, 0 is chance.
