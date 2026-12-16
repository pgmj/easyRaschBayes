# Re-anchor a DIF result without refitting

Applies a different anchor to the posterior draws of a
[`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)
result. The anchor only moves the split between impact and DIF in each
draw, so the DIF model does not need to be refitted. Use it to compare
anchors, for example when the Gini criterion is about as high for two
items (see `anchor_criterion` and `anchor_plot`) and you want to anchor
on both.

## Usage

``` r
dif_reanchor(
  dif_result,
  anchor = NULL,
  anchor_items = NULL,
  prob = NULL,
  rope = NULL
)
```

## Arguments

- dif_result:

  A result of
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)
  with a fitted DIF model (`refit = TRUE`).

- anchor:

  `"gini"` or `"mean"`, as in
  [`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md).
  Ignored when `anchor_items` is given. When both are `NULL` (the
  default), the anchor of `dif_result` is kept.

- anchor_items:

  Optional character vector of item names to anchor on. Overrides
  `anchor`.

- prob, rope:

  Width of the credible intervals and half-width of the ROPE. `NULL`
  (the default) keeps the values of the original call.

## Value

A list with the same elements as
[`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md),
with `summary`, `impact`, `dif_draws`, `impact_draws`, `anchor`,
`anchor_items`, `anchor_plot` and `plot` for the new anchor. The DIF
model, the spacing contrasts (which need no anchor) and the anchor
criterion are the same as in `dif_result`, except that `spacing` follows
`prob` and `rope`.

## See also

[`dif_statistic`](https://pgmj.github.io/easyRaschBayes/dev/reference/dif_statistic.md)

## Examples

``` r
# \donttest{
# dif_uni from the examples of dif_statistic():
# dif_both <- dif_reanchor(dif_uni, anchor_items = c("q6", "q7"))
# dif_both$summary
# }
```
