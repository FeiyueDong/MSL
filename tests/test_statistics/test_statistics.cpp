#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "../test_utils.hpp"
#include "msl/statistics.hpp"

using namespace msl::statistics;

template <class Error = std::invalid_argument>
bool rejects(auto call) {
    try {
        call();
    } catch (const Error &) {
        return true;
    }
    return false;
}

int main() {
    const double huge = std::numeric_limits<double>::max();
    const std::vector<double> x{4, 1, 2, 3}, y{-5, 1, -1, -3}, flat(4, 0.1);
    TEST_CASE("Population and sample moments") {
        const auto d = describe(x);
        EXPECT_EQ(d.count, 4u);
        EXPECT_EQ(d.minimum, 1.);
        EXPECT_EQ(d.maximum, 4.);
        EXPECT_EQ(d.mean, 2.5);
        EXPECT_NEAR(d.variance, 1.25, 1e-15);
        EXPECT_NEAR(d.rms * d.rms, d.mean * d.mean + d.variance, 2e-15);
        EXPECT_NEAR(variance(x, 1), 5. / 3, 1e-15);
        EXPECT_EQ(stddev(flat), 0.);
        EXPECT_EQ(mean(flat), 0.1);
        const double adjacent[]{1e16, 1e16 + 2};
        EXPECT_EQ(stddev(adjacent), 1.);
        for (double peak : {huge, 1e-250}) {
            const double v[]{peak, -peak};
            EXPECT_NEAR(rms(v) / peak, 1., 1e-15);
            EXPECT_NEAR(stddev(v) / peak, 1., 1e-15);
            EXPECT_TRUE(peak > 1 ? std::isinf(variance(v)) : variance(v) == 0);
        }
        EXPECT_TRUE(rejects([&] { variance(x, 4); }));
        EXPECT_TRUE(rejects([] { mean({}); }));
        EXPECT_TRUE(rejects([] { mean(std::vector<double>{NAN}); }));
    }
    while (false)
        ;
    TEST_CASE("Linear quantiles and raw deviations") {
        const double p[]{1, .25, 0, .25, .5};
        EXPECT_TRUE(quantile(x, p)
                    == std::vector<double>({4, 1.75, 1, 1.75, 2.5}));
        EXPECT_EQ(median(x), 2.5);
        EXPECT_EQ(mad(x), 1.);
        EXPECT_EQ(iqr(x), 1.5);
        EXPECT_EQ(x.front(), 4.);
        const double ends[]{-huge, huge}, outlier[]{-huge, huge, huge};
        EXPECT_EQ(median(ends), 0.);
        EXPECT_EQ(mad(ends), huge);
        EXPECT_EQ(mad(outlier), 0.);
        EXPECT_TRUE(rejects([&] { quantile(x, NAN); }));
        EXPECT_TRUE(rejects([&] { quantile(x, p, {}); }));
    }
    while (false)
        ;
    TEST_CASE("Paired moments and least squares") {
        EXPECT_NEAR(pearson(x, y), -1., 1e-15);
        EXPECT_NEAR(pearson(x, x), 1., 1e-15);
        EXPECT_TRUE(std::isnan(pearson(x, flat)));
        const auto a = fit_affine(x, y);
        EXPECT_NEAR(a.slope, -2., 1e-15);
        EXPECT_NEAR(a.intercept, 3., 1e-15);
        EXPECT_NEAR(a.residual_rms, 0., 1e-15);
        const double u[]{1, 1}, v[]{2, 4}, zero[]{0, 0};
        const auto b = fit_proportional(u, v);
        EXPECT_EQ(b.slope, 3.);
        EXPECT_EQ(b.intercept, 0.);
        EXPECT_EQ(b.residual_rms, 1.);
        EXPECT_TRUE(
            rejects<std::runtime_error>([&] { fit_proportional(zero, v); }));
        EXPECT_TRUE(rejects<std::runtime_error>([&] { fit_affine(flat, x); }));
        EXPECT_TRUE(rejects([&] { pearson(x, u); }));
    }
    while (false)
        ;
    return msl::test::summary();
}
