# Area under the ROC curve

Rank-based, so it is threshold-free. At low prevalence this is a far
more informative comparison than a correlation across all samples, which
is dominated by the undoubled majority where every method is measuring
noise.

## Usage

``` r
auc(pos, neg)
```

## Arguments

- pos, neg:

  Numeric vectors of scores for positives and negatives.

## Value

A numeric scalar.
