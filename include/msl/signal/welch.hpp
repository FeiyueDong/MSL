/**
**  MSL - Modern Scientific Library
**
**  Copyright 2025 - 2026, Dong Feiyue, All Rights Reserved.
**
** Project: MSL
** File: welch.hpp
** -----
** Author: Dong Feiyue (FeiyueDong@outlook.com)
*/

#ifndef MSL_SIGNAL_WELCH_HPP
#define MSL_SIGNAL_WELCH_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <eigen3/unsupported/Eigen/FFT>

#include "matrix/complex_matrix_owned.hpp"
#include "matrix/matrix_conversion.hpp"
#include "matrix/real_matrix_owned.hpp"
#include "matrix/real_matrix_view.hpp"
#include "statistics/descriptive.hpp"

namespace msl::signal {

enum class DetrendMode { None, Constant };
enum class SpectrumSides { TwoSided, OneSided };
enum class WelchScaling { Physical, Normalized };

struct welch_options {
    std::size_t segment_length{1024};
    std::size_t noverlap{512};
    std::size_t nfft{0};
    double sampling_rate{1.0};
    DetrendMode detrend{DetrendMode::None};
    SpectrumSides sides{SpectrumSides::TwoSided};
};

struct welch_result {
    std::vector<double> frequencies;
    matrix::matrixd psd;
    matrix::matrixc cpsd;
    std::vector<std::array<std::size_t, 2>> pairs;
    std::size_t segment_count{}, segment_length{}, nfft{};
    // Multiply each returned Sij by scales[i] and scales[j] for physical units.
    std::vector<double> scales;
};

namespace detail {
using welch_column = std::span<const double>;
using welch_pair = std::array<std::size_t, 2>;

inline std::size_t welch_bins(const welch_options &o) {
    const auto n = o.nfft ? o.nfft : o.segment_length;
    if (o.noverlap >= o.segment_length || n < o.segment_length
        || n > std::numeric_limits<int>::max() / 2 || !(o.sampling_rate > 0)
        || !std::isfinite(o.sampling_rate)
        || (o.detrend != DetrendMode::None
            && o.detrend != DetrendMode::Constant)
        || (o.sides != SpectrumSides::OneSided
            && o.sides != SpectrumSides::TwoSided))
        throw std::invalid_argument("Welch: invalid options");
    return o.sides == SpectrumSides::OneSided ? n / 2 + 1 : n;
}

// Each frame has a power-of-two scale. Align exponents before accumulating
// products so even two very large (or very small) amplitudes can be paired.
struct spectrum_scale {
    int common{};
    bool initialized{};
    std::vector<int> per_bin;

    int exponent(std::size_t k) const {
        return per_bin.empty() ? common : per_bin[k];
    }

    template <class T, class Product>
    void accumulate(std::span<T> out, int incoming, Product product) {
        if (!initialized) {
            common = incoming;
            initialized = true;
        }
        // Keep ordinary frames on the same scale, with ample headroom for
        // FFT gains and the segment sum. Disjoint bands at extreme scales
        // need independent exponents to preserve the quieter bins.
        if (per_bin.empty() && std::abs(incoming - common) <= 450) {
            const double scale = std::scalbn(1., incoming - common);
            for (std::size_t k = 0; k < out.size(); ++k)
                out[k] += product(k) * scale;
            return;
        }
        if (per_bin.empty())
            per_bin.assign(out.size(), common);
        for (std::size_t k = 0; k < out.size(); ++k) {
            const T term = product(k);
            if (term == T{})
                continue;
            int &e = per_bin[k];
            if (out[k] == T{})
                e = incoming;
            if (incoming > e) {
                out[k] *= std::scalbn(1., e - incoming);
                e = incoming;
            }
            out[k] += term * std::scalbn(1., incoming - e);
        }
    }
};

inline welch_result compute_welch(std::span<const welch_column> columns,
                                  std::span<const welch_pair> pairs,
                                  welch_column window,
                                  const welch_options &o,
                                  WelchScaling scaling,
                                  bool autos = true) {
    const auto bins = welch_bins(o), length = o.segment_length;
    const auto nfft = o.nfft ? o.nfft : length;
    const auto channels = columns.size();
    if (!channels || columns.front().size() < length || window.size() != length
        || (scaling != WelchScaling::Physical
            && scaling != WelchScaling::Normalized))
        throw std::invalid_argument("Welch: invalid input, window or scaling");
    const auto max_cols = std::vector<std::complex<double>>{}.max_size() / bins;
    if (channels > max_cols || pairs.size() > max_cols)
        throw std::invalid_argument("Welch: matrix size overflow");
    for (auto [a, b] : pairs)
        if (a >= channels || b >= channels)
            throw std::invalid_argument("Welch: invalid channel index");

    const auto step = length - o.noverlap;
    const auto count = 1 + (columns.front().size() - length) / step;
    std::vector<int> units(channels);
    for (std::size_t j = 0; j < channels; ++j) {
        if (columns[j].size() != columns.front().size())
            throw std::invalid_argument("Welch: unequal column lengths");
        for (double v : columns[j])
            if (!std::isfinite(v))
                throw std::invalid_argument("Welch: nonfinite input");
    }

    // Remove a common window scale before both the FFT and normalization.
    const auto w = statistics::detail::measure(window, false);
    const double energy = statistics::detail::mean_square(window, w) * length;
    const double physical_energy = std::scalbn(energy, 2 * w.exponent);
    if (!(physical_energy > 0) || !std::isfinite(physical_energy))
        throw std::invalid_argument(
            "Welch: window energy must be finite and positive");
    std::vector<double> weights(length);
    for (std::size_t i = 0; i < length; ++i)
        weights[i] = window[i] / w.scale;

    welch_result result;
    result.segment_count = count;
    result.segment_length = length;
    result.nfft = nfft;
    result.pairs.assign(pairs.begin(), pairs.end());
    result.frequencies.resize(bins);
    for (std::size_t k = 0; k < bins; ++k)
        result.frequencies[k] = (double(k) / nfft) * o.sampling_rate;
    result.psd = matrix::matrixd(bins, autos ? channels : 0);
    result.cpsd = matrix::matrixc(bins, pairs.size());

    const bool single = o.sides == SpectrumSides::OneSided;
    Eigen::FFT<double> engine;
    if (single)
        engine.SetFlag(Eigen::FFT<double>::HalfSpectrum);
    matrix::matrixc frames(bins, channels);
    std::vector<double> input(nfft);
    std::vector<int> exponents(channels);
    std::vector<bool> active(channels);
    std::vector<spectrum_scale> auto_scales(channels),
        cross_scales(pairs.size());
    for (std::size_t s = 0; s < count; ++s) {
        for (std::size_t j = 0; j < channels; ++j) {
            const auto segment = columns[j].subspan(s * step, length);
            const bool center = o.detrend == DetrendMode::Constant;
            // With no detrending, zero-weight observations cannot contribute
            // to the frame and must not determine its scale.
            if (!center) {
                for (std::size_t i = 0; i < length; ++i)
                    input[i] = weights[i] == 0 ? 0 : segment[i];
            }
            const auto samples =
                center ? segment : welch_column(input.data(), length);
            const auto c = statistics::detail::measure(samples, center, false);
            double peak = 0;
            for (std::size_t i = 0; i < length; ++i) {
                input[i] = c.centered(samples[i]) * weights[i];
                peak = std::max(peak, std::abs(input[i]));
            }
            active[j] = peak != 0;
            if (!active[j])
                continue;
            int exponent = c.exponent;
            // Leave room for squaring and exponent alignment.
            if (peak < 0x1p-128) {
                const int shift = std::ilogb(peak);
                for (std::size_t i = 0; i < length; ++i)
                    input[i] = std::scalbn(input[i], -shift);
                exponent += shift;
            }
            exponents[j] = exponent;
            if (scaling == WelchScaling::Normalized
                && (!auto_scales[j].initialized || exponent > units[j]))
                units[j] = std::max(
                    std::ilogb(std::numeric_limits<double>::denorm_min()),
                    exponent);
            auto f = frames.column(j);
            if (nfft == 1)
                f[0] = input[0];
            else
                engine.fwd(f.data(), input.data(), nfft);
            if (autos) {
                auto out = result.psd.column(j);
                auto_scales[j].accumulate(
                    out, 2 * exponents[j], [&](std::size_t k) {
                        return std::norm(f[k]);
                    });
            }
        }
        for (std::size_t j = 0; j < pairs.size(); ++j) {
            const auto [a, b] = pairs[j];
            if (!active[a] || !active[b])
                continue;
            auto out = result.cpsd.column(j);
            const auto x = frames.column(a), y = frames.column(b);
            cross_scales[j].accumulate(
                out, exponents[a] + exponents[b], [&](std::size_t k) {
                    return x[k] * std::conj(y[k]);
                });
        }
    }

    int fs_exp;
    const double divisor =
        std::frexp(o.sampling_rate, &fs_exp) * energy * count;
    for (int e : units)
        result.scales.push_back(std::scalbn(1., e));
    const auto density = [&](double value, std::size_t k, int exponent) {
        const bool twice = single && k != 0 && k != nfft - k;
        return std::scalbn(value / divisor, exponent - fs_exp + int(twice));
    };
    for (std::size_t j = 0; j < result.psd.cols(); ++j) {
        auto out = result.psd.column(j);
        for (std::size_t k = 0; k < bins; ++k)
            out[k] =
                density(out[k], k, auto_scales[j].exponent(k) - 2 * units[j]);
    }
    for (std::size_t j = 0; j < pairs.size(); ++j) {
        auto out = result.cpsd.column(j);
        const auto [a, b] = pairs[j];
        for (std::size_t k = 0; k < bins; ++k) {
            const int e = cross_scales[j].exponent(k) - units[a] - units[b];
            out[k] = {density(out[k].real(), k, e),
                      density(out[k].imag(), k, e)};
        }
    }
    return result;
}
} // namespace detail

/// All auto-spectra plus only the ordered cross-spectra requested in pairs.
inline welch_result welch(std::span<const std::span<const double>> columns,
                          std::span<const std::array<std::size_t, 2>> pairs,
                          std::span<const double> window,
                          const welch_options &options,
                          WelchScaling scaling = WelchScaling::Physical) {
    return detail::compute_welch(columns, pairs, window, options, scaling);
}

inline welch_result welch(matrix::const_matrixd_view data,
                          std::span<const std::array<std::size_t, 2>> pairs,
                          std::span<const double> window,
                          const welch_options &options,
                          WelchScaling scaling = WelchScaling::Physical) {
    if (!data.rows()
        || data.cols() > std::numeric_limits<std::size_t>::max() / data.rows())
        throw std::invalid_argument("Welch: invalid matrix shape");
    std::vector<std::span<const double>> columns;
    columns.reserve(data.cols());
    for (std::size_t j = 0; j < data.cols(); ++j)
        columns.push_back(data.column(j));
    return welch(columns, pairs, window, options, scaling);
}

inline std::vector<double> psd_welch(std::span<const double> x,
                                     std::span<const double> window,
                                     const welch_options &options) {
    const auto result = welch({&x, 1}, {}, window, options);
    const auto values = result.psd.column(0);
    return {values.begin(), values.end()};
}

inline void psd_welch(std::span<const double> x,
                      std::span<double> output,
                      std::span<const double> window,
                      const welch_options &options) {
    if (output.size() != detail::welch_bins(options))
        throw std::invalid_argument("PSD Welch: wrong output length");
    const auto result = welch({&x, 1}, {}, window, options);
    const auto values = result.psd.column(0);
    std::copy(values.begin(), values.end(), output.begin());
}

namespace detail {
inline welch_result cross_density(welch_column x,
                                  welch_column y,
                                  welch_column window,
                                  const welch_options &options) {
    const welch_column columns[]{x, y};
    const welch_pair pair{0, 1};
    return compute_welch(
        columns, {&pair, 1}, window, options, WelchScaling::Physical, false);
}
} // namespace detail

inline std::vector<std::complex<double>>
cpsd_welch(std::span<const double> x,
           std::span<const double> y,
           std::span<const double> window,
           const welch_options &options) {
    const auto result = detail::cross_density(x, y, window, options);
    const auto values = result.cpsd.column(0);
    return {values.begin(), values.end()};
}

inline void cpsd_welch(std::span<const double> x,
                       std::span<const double> y,
                       std::span<std::complex<double>> output,
                       std::span<const double> window,
                       const welch_options &options) {
    if (output.size() != detail::welch_bins(options))
        throw std::invalid_argument("CPSD Welch: wrong output length");
    const auto result = detail::cross_density(x, y, window, options);
    const auto values = result.cpsd.column(0);
    std::copy(values.begin(), values.end(), output.begin());
}
} // namespace msl::signal

#endif // MSL_SIGNAL_WELCH_HPP
