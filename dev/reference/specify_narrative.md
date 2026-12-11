# vector specifying one narrative restriction

The class narrative specifies a single narrative restriction.

## Usage

``` r
specify_narrative(
  start,
  periods = 1,
  type = "S",
  sign = 1,
  shock = 1,
  var = NA
)
```

## Arguments

- start:

  positive integer - the period in which the narrative starts, as a row
  of the data including the first p lags (greater than the number of
  lags), e.g. October 1979 is row 178 of monetary.

- periods:

  positive integer - the number of periods the narrative restriction
  lasts. For type "S" the sign restriction applies to the shock in every
  period; for types "A" and "B" it applies to the cumulative
  contribution of the shocks from period start to start + periods - 1,
  as in Antolín-Díaz & Rubio-Ramírez (2018).

- type:

  character - the type of the narrative restriction (one of "S", "A",
  "B"), where: "S" for restrictions on structural shocks; "A" for type A
  restrictions on historical decomposition, i.e. if the absolute value
  of the historical decomposition of shock to var is the greatest/least
  among all shocks; "B" for type B restrictions on historical
  decomposition, i.e. if the absolute value of the historical
  decomposition of shock to var is the greater/less than the sum of all
  other shocks.

- sign:

  integer - the sign of the narrative restriction (1 or -1).

- shock:

  positive integer - the index of the shock to which the narrative
  restriction applies.

- var:

  positive integer - the index of the variable to which the narrative
  restriction applies.

## Value

An object of class `narrative` specifying one narrative restriction.

## Examples

``` r
# specify a narrative restriction
narrative       = specify_narrative(
                    start = 178, 
                    periods = 1, 
                    type = "S", 
                    sign = 1, 
                    shock = 1, 
                    var = 6
                  )
# use it to specify the model
specification   = specify_bsvarSIGN$new(monetary, sign_narrative = list(narrative))
```
