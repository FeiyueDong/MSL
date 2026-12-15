/**
**  MSL - Modern Scientific Library
**
**  Copyright 2025 - 2026, Dong Feiyue, All Rights Reserved.
**
** Project: MSL
** File: descriptive.hpp
** -----
** Author: Dong Feiyue (FeiyueDong@outlook.com)
*/

#ifndef MSL_STATISTICS_DESCRIPTIVE_HPP
#define MSL_STATISTICS_DESCRIPTIVE_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

namespace msl::statistics {
namespace detail {

// Neumaier summation also handles a new term larger than the running sum.
struct compensated_sum {
    double sum{}, correction{};
    void add(double value) {
        const double next = sum + value;
        correction += std::abs(sum) >= std::abs(value) ? (sum - next) + value
                                                       : (value - next) + sum;
        sum = next;
    }
    double value() const { return sum + correction; }
};

// Keep the mean as an anchor plus a scaled displacement. Rounding the mean
// to the input grid before subtraction can erase half-ulp displacements.
struct coordinates {
    double low, high;
    int exponent{};
    double scale{1}, anchor{}, offset{};

    double centered(double x) const { return (x - anchor) / scale - offset; }
    double average() const {
        return std::clamp(std::fma(offset, scale, anchor), low, high);
    }
    double peak() const { return std::max(std::abs(low), std::abs(high)); }
};

inline coordinates
measure(std::span<const double> x, bool center = true, bool validate = true) {
    if (x.empty())
        throw std::invalid_argument("Statistics: empty input");
    coordinates c{x.front(), x.front()};
    for (double v : x) {
        if (validate && !std::isfinite(v))
            throw std::invalid_argument("Statistics: finite samples required");
        c.low = std::min(c.low, v);
        c.high = std::max(c.high, v);
    }
    if (c.peak() != 0) {
        c.exponent = std::ilogb(c.peak());
        c.scale = std::scalbn(1., c.exponent);
    }
    if (center) {
        // Avoid opposite-sign subtraction at the ends of the double range.
        if (c.low >= 0 || c.high <= 0)
            c.anchor = x.front();
        compensated_sum total;
        for (double v : x)
            total.add((v - c.anchor) / c.scale);
        c.offset = total.value() / x.size();
    }
    return c;
}

inline double mean_square(std::span<const double> x,
                          const coordinates &c,
                          std::size_t ddof = 0) {
    compensated_sum squares;
    for (double v : x) {
        const double t = c.centered(v);
        squares.add(t * t);
    }
    return squares.value() / (x.size() - ddof);
}
} // namespace detail

struct descriptive_result {
    std::size_t count{};
    double minimum{}, maximum{}, mean{};
    double variance{}, stddev{}, rms{};
};

inline double mean(std::span<const double> x) {
    return detail::measure(x).average();
}

inline double rms(std::span<const double> x) {
    const auto raw = detail::measure(x, false);
    return std::min(raw.peak(),
                    raw.scale * std::sqrt(detail::mean_square(x, raw)));
}

inline descriptive_result describe(std::span<const double> x,
                                   std::size_t ddof = 0) {
    if (ddof >= x.size())
        throw std::invalid_argument(
            "Statistics: ddof must be less than sample count");
    const auto c = detail::measure(x);
    const double v = detail::mean_square(x, c, ddof);
    const double sd = c.scale * std::sqrt(v);
    // Population RMS follows from the centered second moment, even when
    // variance itself does not fit in a double.
    const double avg = c.average();
    const double root =
        std::hypot(c.anchor / c.scale + c.offset,
                   std::sqrt(v * ((x.size() - ddof) / double(x.size()))));
    return {x.size(),
            c.low,
            c.high,
            avg,
            std::scalbn(v, 2 * c.exponent),
            ddof == 0 ? std::min(c.peak(), sd) : sd,
            std::min(c.peak(), c.scale * root)};
}

inline double variance(std::span<const double> x, std::size_t ddof = 0) {
    return describe(x, ddof).variance;
}

inline double stddev(std::span<const double> x, std::size_t ddof = 0) {
    return describe(x, ddof).stddev;
}
} // namespace msl::statistics

#endif // MSL_STATISTICS_DESCRIPTIVE_HPP
