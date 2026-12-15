/**
**  MSL - Modern Scientific Library
**
**  Copyright 2025 - 2026, Dong Feiyue, All Rights Reserved.
**
** Project: MSL
** File: regression.hpp
** -----
** Author: Dong Feiyue (FeiyueDong@outlook.com)
*/

#ifndef MSL_STATISTICS_REGRESSION_HPP
#define MSL_STATISTICS_REGRESSION_HPP

#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "correlation.hpp"
#include "descriptive.hpp"

namespace msl::statistics {
struct linear_fit_result {
    double slope{}, intercept{}, residual_rms{};
};

namespace detail {
inline linear_fit_result
fit(std::span<const double> x, std::span<const double> y, bool affine) {
    const auto m = moments(x, y, affine);
    if (m.xx == 0)
        throw std::runtime_error("Linear fit: rank deficient reference");
    const double slope = m.xy / m.xx;
    // Compute residuals before restoring units. Even a slope outside the
    // double range can describe a perfect fit with zero residual.
    compensated_sum squares;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double r =
            std::fma(-slope, m.a.centered(x[i]), m.b.centered(y[i]));
        squares.add(r * r);
    }
    const double intercept =
        std::fma(-slope, m.a.anchor / m.a.scale, m.b.anchor / m.b.scale)
        + std::fma(-slope, m.a.offset, m.b.offset);
    return {std::scalbn(slope, m.b.exponent - m.a.exponent),
            affine ? intercept * m.b.scale : 0.,
            m.b.scale * std::sqrt(squares.value() / x.size())};
}
} // namespace detail

inline linear_fit_result fit_proportional(std::span<const double> x,
                                          std::span<const double> y) {
    return detail::fit(x, y, false);
}

inline linear_fit_result fit_affine(std::span<const double> x,
                                    std::span<const double> y) {
    return detail::fit(x, y, true);
}
} // namespace msl::statistics

#endif // MSL_STATISTICS_REGRESSION_HPP
