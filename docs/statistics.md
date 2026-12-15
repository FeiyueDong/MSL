# Statistics

Include `<msl/statistics.hpp>` and use `msl::statistics`. The four individual
headers under `msl/statistics/` can also be included directly. Input sequences
are borrowed `std::span<const double>` views. They must be nonempty and finite.
Invalid arguments throw `std::invalid_argument`. Functions retain every sample.

```cpp
#include <msl/statistics.hpp>

int main() {
    using namespace msl::statistics;
    const double x[]{4, 1, 2, 3}, y[]{-5, 1, -1, -3};
    const double p[]{0.75, 0.25, 0.5};
    const auto d = describe(x);           // count 4, mean 2.5, variance 1.25
    const auto q = quantile(x, p);        // 3.25, 1.75, 2.5
    const auto line = fit_affine(x, y);   // slope -2, intercept 3
    return d.count == 4 && q[2] == 2.5 && line.slope == -2 ? 0 : 1;
}
```

## Moments

`descriptive.hpp` exposes the following operations. Scalar results are doubles.

| Call | Definition for N observations |
|---|---|
| `mean(x)` | μ = Σxᵢ / N |
| `variance(x, ddof = 0)` | Σ(xᵢ − μ)² / (N − ddof) |
| `stddev(x, ddof = 0)` | Square root of the same centered second moment |
| `rms(x)` | √(Σxᵢ² / N) |
| `describe(x, ddof = 0)` | `descriptive_result` with `count` (size_t), `minimum`, `maximum`, `mean`, `variance`, `stddev`, `rms` |

The population convention is the default. Use `ddof = 1` for sample variance.
The unsigned `ddof` must be less than N. It affects variance and standard
deviation only. Variance has squared input units. Other measurements have
input units. The combined operation reuses moments and does no sorting.

The implementation scales by powers of two, accumulates with compensation
and keeps the center as an anchor plus a displacement. Constant inputs have
exactly zero dispersion. Standard deviation and RMS are restored independently
of the rounded variance. An unrepresentable result follows double arithmetic
and can overflow to infinity or underflow to a subnormal or zero. A finite
standard deviation can therefore accompany an infinite or zero variance.

## Quantiles and robust dispersion

`quantile.hpp` provides `quantile(x, p)` for a scalar probability and
`quantile(x, probabilities)` for a span of probabilities. The latter returns a
`std::vector<double>`. The overload `quantile(x, probabilities, output)` writes
to a separate `std::span<double>` of exactly the same length as the request.
One sorted copy serves all probabilities, preserving request order and
duplicates. Every probability must be finite and in [0, 1].

For sorted values v indexed from zero, set h = (N − 1)p, j = floor(h) and
g = h − j. Interpolate linearly between v[j] and v[min(j + 1, N − 1)] with
weight g on the upper value. All results have input units.

- `median(x)` is Q(0.5).
- `iqr(x)` is Q(0.75) − Q(0.25).
- `mad(x)` is median(|xᵢ − median(x)|), with no consistency multiplier.

## Paired observations

`correlation.hpp` and `regression.hpp` require equal lengths. Write u = x − μx,
v = y − μy. Pearson and affine regression require at least two samples.
Proportional regression accepts one or more samples.

| Call | Result |
|---|---|
| `pearson(x, y)` | Dimensionless (u · v) / (‖u‖ ‖v‖), NaN for a constant input |
| `fit_proportional(x, y)` | a = (x · y) / (x · x), b = 0 |
| `fit_affine(x, y)` | a = (u · v) / (u · u), b = μy − a μx |

Both fits return `linear_fit_result` with `slope` a in y units per x unit,
`intercept` b in y units and `residual_rms` = √(Σ(yᵢ − axᵢ − b)² / N) in y
units. The residual is evaluated in scaled coordinates before rounding the
reported coefficients. A zero reference for the proportional fit or a constant
reference for the affine fit makes the solution nonunique and throws
`std::runtime_error`. For lagged Pearson correlations see [Signal](signal.md).
