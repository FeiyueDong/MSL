/**
**  MSL - Modern Scientific Library
**
**  Copyright 2025 - 2026, Dong Feiyue, All Rights Reserved.
**
** Project: MSL
** File: cross_covariance.hpp
** -----
** Author: Dong Feiyue (FeiyueDong@outlook.com)
*/

#ifndef MSL_CROSS_COVARIANCE_HPP
#define MSL_CROSS_COVARIANCE_HPP

#include "fft.hpp"
#include "statistics/correlation.hpp"
#include "statistics/descriptive.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

namespace msl::signal {

/**
 * @brief Compute an unbiased cross-covariance sequence for real signals.
 *
 * The result contains lags `-max_lag, ..., 0, ..., max_lag`. For lag `k`,
 * the convention is `sum(x[n + k] * y[n]) / (N - abs(k))`, matching MATLAB
 * `xcov(x, y, max_lag, "unbiased")`. Both input means are removed before the
 * lag products are formed.
 */
inline std::vector<double> xcov_unbiased(std::span<const double> x,
                                         std::span<const double> y,
                                         size_t max_lag) {
    if (x.size() != y.size()) {
        throw std::invalid_argument(
            "Unbiased cross-covariance: signals must have the same length");
    }
    if (x.empty()) {
        throw std::invalid_argument(
            "Unbiased cross-covariance: signals must not be empty");
    }
    if (max_lag >= x.size()) {
        throw std::invalid_argument(
            "Unbiased cross-covariance: max_lag must be less than signal "
            "length");
    }

    const double x_mean = std::accumulate(x.begin(), x.end(), 0.0) / x.size();
    const double y_mean = std::accumulate(y.begin(), y.end(), 0.0) / y.size();
    std::vector<double> result(2 * max_lag + 1, 0.0);

    for (std::ptrdiff_t lag = -static_cast<std::ptrdiff_t>(max_lag);
         lag <= static_cast<std::ptrdiff_t>(max_lag);
         ++lag) {
        const size_t x_start = lag > 0 ? static_cast<size_t>(lag) : 0;
        const size_t y_start = lag < 0 ? static_cast<size_t>(-lag) : 0;
        const size_t count = x.size() - static_cast<size_t>(std::abs(lag));
        double sum = 0.0;
        for (size_t i = 0; i < count; ++i) {
            sum += (x[x_start + i] - x_mean) * (y[y_start + i] - y_mean);
        }
        result[static_cast<size_t>(lag
                                   + static_cast<std::ptrdiff_t>(max_lag))] =
            sum / static_cast<double>(count);
    }
    return result;
}

/**
 * @brief Compute all lags from `-(N-1)` through `N-1`.
 */
inline std::vector<double> xcov_unbiased(std::span<const double> x,
                                         std::span<const double> y) {
    if (x.empty()) {
        throw std::invalid_argument(
            "Unbiased cross-covariance: signals must not be empty");
    }
    return xcov_unbiased(x, y, x.size() - 1);
}

namespace detail {
inline std::size_t
correlation_size(std::size_t n, std::size_t m, std::size_t lag) {
    if (n != m || n < 2 || lag > n - 2
        || lag > (std::numeric_limits<std::size_t>::max() - 1) / 2
        || n > static_cast<std::size_t>(
               std::numeric_limits<std::ptrdiff_t>::max()))
        throw std::invalid_argument(
            "Normalized cross-correlation: invalid lengths/lag");
    return 2 * lag + 1;
}

inline std::size_t correlation_fft_size(std::size_t n) {
    // Eigen's KissFFT plan key packs the direction bit into a signed int.
    constexpr auto limit = std::bit_floor(
        static_cast<unsigned>(std::numeric_limits<int>::max() / 2));
    if (n > limit / 2)
        throw std::invalid_argument(
            "Normalized cross-correlation: FFT too long");
    return std::bit_ceil(2 * n - 1);
}

inline double local_pearson(std::span<const double> x,
                            std::span<const double> y) {
    return statistics::detail::correlation(
        statistics::detail::moments(x, y, true, false));
}

struct lag_moments {
    double sum{}, energy{};
};

struct correlation_series {
    std::vector<lag_moments> prefix;
    std::vector<std::complex<double>> spectrum;

    correlation_series(std::span<const double> x,
                       std::size_t nfft,
                       const statistics::detail::coordinates &c)
        : prefix(x.size() + 1) {
        std::vector<double> values(nfft);
        statistics::detail::compensated_sum sum, energy;
        for (std::size_t i = 0; i < x.size(); ++i) {
            const double v = c.centered(x[i]);
            values[i] = v;
            sum.add(v);
            energy.add(v * v);
            prefix[i + 1] = {sum.value(), energy.value()};
        }
        spectrum = fft(values);
    }

    lag_moments overlap(std::size_t start, std::size_t count) const {
        const auto a = prefix[start], b = prefix[start + count];
        const double sum = b.sum - a.sum;
        return {sum, b.energy - a.energy - sum * sum / count};
    }
};
} // namespace detail

/// Direct Pearson on each overlap. Positive k compares x[n+k] with y[n].
inline void xcorr_normalized(std::span<const double> x,
                             std::span<const double> y,
                             std::span<double> output,
                             std::size_t max_lag) {
    if (output.size() != detail::correlation_size(x.size(), y.size(), max_lag))
        throw std::invalid_argument(
            "Normalized cross-correlation: wrong output length");
    for (std::size_t i = 0; i < x.size(); ++i)
        if (!std::isfinite(x[i]) || !std::isfinite(y[i]))
            throw std::invalid_argument(
                "Normalized cross-correlation: finite inputs required");
    for (std::size_t j = 0; j < output.size(); ++j) {
        const auto ax = j > max_lag ? j - max_lag : 0;
        const auto by = j < max_lag ? max_lag - j : 0;
        const auto count = x.size() - ax - by;
        output[j] =
            detail::local_pearson(x.subspan(ax, count), y.subspan(by, count));
    }
}

inline std::vector<double> xcorr_normalized(std::span<const double> x,
                                            std::span<const double> y,
                                            std::size_t max_lag) {
    std::vector<double> out(
        detail::correlation_size(x.size(), y.size(), max_lag));
    xcorr_normalized(x, y, out, max_lag);
    return out;
}

/// Linear FFT product sums with overlap-local centering and normalization.
inline void xcorr_normalized_fft(std::span<const double> x,
                                 std::span<const double> y,
                                 std::span<double> output,
                                 std::size_t max_lag) {
    if (output.size() != detail::correlation_size(x.size(), y.size(), max_lag))
        throw std::invalid_argument("FFT correlation: wrong output length");
    const auto nfft = detail::correlation_fft_size(x.size());
    const auto cx = statistics::detail::measure(x);
    const auto cy = statistics::detail::measure(y);
    // Check the original values. A scaled array may lose local variation.
    if (cx.low == cx.high || cy.low == cy.high) {
        std::fill(output.begin(),
                  output.end(),
                  std::numeric_limits<double>::quiet_NaN());
        return;
    }
    detail::correlation_series a(x, nfft, cx), b(y, nfft, cy);
    for (std::size_t i = 0; i < nfft; ++i)
        a.spectrum[i] *= std::conj(b.spectrum[i]);
    const auto products = ifft_real(a.spectrum);
    for (std::size_t j = 0; j < output.size(); ++j) {
        const auto ax = j > max_lag ? j - max_lag : 0;
        const auto by = j < max_lag ? max_lag - j : 0;
        const auto count = x.size() - ax - by;
        const auto u = a.overlap(ax, count), v = b.overlap(by, count);
        // Prefix subtraction and FFT roundoff scale with full-record
        // energy. Limit amplification from either variance to about 1e4.
        if (u.energy > 1e-4 * a.prefix.back().energy
            && v.energy > 1e-4 * b.prefix.back().energy) {
            const double product = products[by ? nfft - by : ax];
            const double r = (product - u.sum * v.sum / count)
                             / std::sqrt(u.energy * v.energy);
            if (std::abs(r)
                <= 1 + 64 * std::numeric_limits<double>::epsilon()) {
                output[j] = std::clamp(r, -1., 1.);
                continue;
            }
        }
        output[j] =
            detail::local_pearson(x.subspan(ax, count), y.subspan(by, count));
    }
}

inline std::vector<double> xcorr_normalized_fft(std::span<const double> x,
                                                std::span<const double> y,
                                                std::size_t max_lag) {
    const auto size = detail::correlation_size(x.size(), y.size(), max_lag);
    detail::correlation_fft_size(x.size());
    std::vector<double> out(size);
    xcorr_normalized_fft(x, y, out, max_lag);
    return out;
}
} // namespace msl::signal

#endif // MSL_CROSS_COVARIANCE_HPP
