/**
**  MSL - Modern Scientific Library
**
**  Copyright 2025 - 2026, Dong Feiyue, All Rights Reserved.
**
** Project: MSL
** File: coherence.hpp
** -----
** Author: Dong Feiyue (FeiyueDong@outlook.com)
*/

#ifndef MSL_SIGNAL_COHERENCE_HPP
#define MSL_SIGNAL_COHERENCE_HPP

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace msl::signal {

/// Pointwise |Pxy|^2 / (Pxx Pyy) on spectra with common time support.
inline void
magnitude_squared_coherence(std::span<const double> pxx,
                            std::span<const double> pyy,
                            std::span<const std::complex<double>> pxy,
                            std::span<double> output) {
    if (pxx.size() != pyy.size() || pxx.size() != pxy.size()
        || pxx.size() != output.size())
        throw std::invalid_argument("Coherence: inconsistent spectrum lengths");
    constexpr double undefined = std::numeric_limits<double>::quiet_NaN();
    for (std::size_t k = 0; k < output.size(); ++k) {
        const auto a = pxx[k], b = pyy[k];
        const auto z = pxy[k];
        if (a < 0 || b < 0 || !std::isfinite(a) || !std::isfinite(b)
            || !std::isfinite(z.real()) || !std::isfinite(z.imag()))
            throw std::invalid_argument(
                "Coherence: expected finite spectra and nonnegative power");
        if (a == 0 || b == 0) {
            output[k] = undefined;
            continue;
        }
        // Normalize components before taking their norm, including when
        // both powers and the cross spectrum are subnormal.
        const double large = std::sqrt(std::max(a, b)),
                     small = std::sqrt(std::min(a, b));
        const double r = std::hypot(z.real() / large, z.imag() / large) / small;
        if (r > 1 + 64 * std::numeric_limits<double>::epsilon())
            output[k] = undefined;
        else
            output[k] = std::min(1., r * r);
    }
}

inline std::vector<double>
magnitude_squared_coherence(std::span<const double> pxx,
                            std::span<const double> pyy,
                            std::span<const std::complex<double>> pxy) {
    std::vector<double> out(pxx.size());
    magnitude_squared_coherence(pxx, pyy, pxy, out);
    return out;
}
} // namespace msl::signal

#endif // MSL_SIGNAL_COHERENCE_HPP
