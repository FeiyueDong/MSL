/**
**  MSL - Modern Scientific Library
**
**  Copyright 2025 - 2026, Dong Feiyue, All Rights Reserved.
**
** Project: MSL
** File: quantile.hpp
** -----
** Author: Dong Feiyue (FeiyueDong@outlook.com)
*/

#ifndef MSL_STATISTICS_QUANTILE_HPP
#define MSL_STATISTICS_QUANTILE_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

namespace msl::statistics {
namespace detail {
inline double interpolate(std::span<const double> sorted, double p) {
    const double h = (sorted.size() - 1) * p;
    const auto j = static_cast<std::size_t>(h);
    if (j >= sorted.size() - 1)
        return sorted.back();
    if (h - j == 0.5)
        return std::midpoint(sorted[j], sorted[j + 1]);
    return std::lerp(sorted[j], sorted[j + 1], h - j);
}

inline std::vector<double> ordered(std::span<const double> x) {
    if (x.empty() || !std::all_of(x.begin(), x.end(), [](double v) {
            return std::isfinite(v);
        }))
        throw std::invalid_argument(
            "Quantile: finite nonempty sample required");
    std::vector<double> values(x.begin(), x.end());
    std::sort(values.begin(), values.end());
    return values;
}
} // namespace detail

inline void quantile(std::span<const double> x,
                     std::span<const double> probabilities,
                     std::span<double> output) {
    if (probabilities.size() != output.size())
        throw std::invalid_argument("Quantile: incorrect output length");
    for (double p : probabilities)
        if (!(p >= 0 && p <= 1))
            throw std::invalid_argument("Quantile: probability outside [0,1]");
    const auto values = detail::ordered(x);
    for (std::size_t i = 0; i < output.size(); ++i)
        output[i] = detail::interpolate(values, probabilities[i]);
}

inline std::vector<double> quantile(std::span<const double> x,
                                    std::span<const double> probabilities) {
    std::vector<double> out(probabilities.size());
    quantile(x, probabilities, out);
    return out;
}

inline double quantile(std::span<const double> x, double probability) {
    double out;
    quantile(x, {&probability, 1}, {&out, 1});
    return out;
}

inline double median(std::span<const double> x) { return quantile(x, 0.5); }

inline double iqr(std::span<const double> x) {
    const auto values = detail::ordered(x);
    return detail::interpolate(values, 0.75)
           - detail::interpolate(values, 0.25);
}

inline double mad(std::span<const double> x) {
    auto values = detail::ordered(x);
    const double mid = detail::interpolate(values, 0.5);
    // Only outer observations can be more than DBL_MAX from the median.
    // Cap those distances without rescaling (and losing tiny central gaps).
    for (double &v : values) {
        const double limit = std::numeric_limits<double>::max();
        if (std::signbit(v) != std::signbit(mid)
            && std::abs(v) > limit - std::abs(mid))
            v = limit;
        else
            v = std::abs(v - mid);
    }
    std::sort(values.begin(), values.end());
    return detail::interpolate(values, 0.5);
}
} // namespace msl::statistics

#endif // MSL_STATISTICS_QUANTILE_HPP
