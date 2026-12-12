# Helper function to prepare the `universe` parameter

This function extracts all detected proteins in a
[`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
or a `glystats` result. It can be readily passed to the `universe`
parameter of all `glyfun` functions.

## Usage

``` r
detected_universe(x)
```

## Arguments

- x:

  A
  [`glyexp::GlycoproteomicSE()`](https://glycoverse.github.io/glyexp/reference/GlycoproteomicSE.html)
  or a `glystats` result with a `protein` column. If the result
  specifies an `exp_type`, it must be `"glycoproteomics"` or
  `"traitproteomics"`.

## Value

A character vector of protein UniProt IDs.

## Examples

``` r
library(glyexp)
gp_se <- real_experiment
universe <- detected_universe(gp_se)
length(universe)
#> [1] 4262
universe[1:5]
#> [1] "P08185" "P04196" "P04196" "P04196" "P10909"
```
