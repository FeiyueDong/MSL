/**
**  MSL - Modern Scientific Library
**
**  Copyright 2025 - 2026, Dong Feiyue, All Rights Reserved.
**
** Project: MSL
** File: correlation.hpp
** -----
** Author: Dong Feiyue (FeiyueDong@outlook.com)
*/

#ifndef MSL_STATISTICS_CORRELATION_HPP
#define MSL_STATISTICS_CORRELATION_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>

#include "descriptive.hpp"

namespace msl::statistics {
namespace detail {

struct paired_moments {
    coordinates a, b;
    double xx, xy, yy;
};

inline paired_moments moments(std::span<const double> x,
                              std::span<const double> y,
                              bool center,
                              bool validate = true) {
    if (x.size() != y.size() || x.size() < (center ? 2u : 1u))
        throw std::invalid_argument(
            "Statistics: invalid paired sample lengths");
    const auto a = measure(x, center, validate),
               b = measure(y, center, validate);
    compensated_sum xx, xy, yy;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double u = a.centered(x[i]), v = b.centered(y[i]);
        xx.add(u * u);
        xy.add(u * v);
        yy.add(v * v);
    }
    return {a, b, xx.value(), xy.value(), yy.value()};
}

inline double correlation(const paired_moments &m) {
    if (m.xx == 0 || m.yy == 0)
        return std::numeric_limits<double>::quiet_NaN();
    return std::clamp(m.xy / std::sqrt(m.xx * m.yy), -1., 1.);
}
} // namespace detail

inline double pearson(std::span<const double> x, std::span<const double> y) {
    return detail::correlation(detail::moments(x, y, true));
}
} // namespace msl::statistics

#endif // MSL_STATISTICS_CORRELATION_HPP
