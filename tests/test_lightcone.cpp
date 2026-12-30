#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "dark_matter_detail.hpp"
#include "lightcone.hpp"

namespace {

using lightcone::Map;
using lightcone::Shell;
using lightcone::Vector;

std::vector<float> sky(Map const &map, int nside) {
    std::stringstream stream;
    map.write(stream);
    std::int32_t header[3];
    stream.read(reinterpret_cast<char *>(header), sizeof(header));
    EXPECT_EQ(header[0], nside);
    std::vector<float> values(12 * nside * nside);
    if (header[2] < 0) {
        EXPECT_EQ(header[1], 0);
        EXPECT_EQ(header[2], -1);
    } else if (header[1] >= 0 && header[1] <= header[2] && header[2] < int(values.size())) {
        auto const count = header[2] + 1 - header[1];
        stream.read(reinterpret_cast<char *>(values.data() + header[1]), count * sizeof(float));
        EXPECT_GT(values[header[1]], 0);
        EXPECT_GT(values[header[2]], 0);
    } else {
        ADD_FAILURE() << "Invalid map bounds";
    }
    EXPECT_TRUE(stream.good());
    EXPECT_EQ(stream.peek(), std::char_traits<char>::eof());
    return values;
}

TEST(Lightcone, SizeAndEmptyMap) {
    EXPECT_EQ(lightcone::resolution(-1, 100000), 1);
    EXPECT_EQ(lightcone::resolution(-1, 200000), 2);
    EXPECT_EQ(lightcone::resolution(-1, 1000000), 4);
    EXPECT_EQ(lightcone::resolution(8192, 0), 8192);
    for (int n : {-2, 0, 3, 8193, 16384})
        EXPECT_THROW(lightcone::resolution(n, 0), std::invalid_argument);
    EXPECT_EQ(sky(Map(1), 1), std::vector<float>(12));
}

TEST(Lightcone, NestedProjectionInvertsRingCenters) {
    // Invert the HEALPix ring equations independently of the forward projection.
    // Decode local coordinates bit by bit, including all polar and belt faces.
    for (int n : {1, 2, 4, 16, 32}) {
        for (int id = 0; id < 12 * n * n; ++id) {
            int const face = id / (n * n);
            int x = 0, y = 0;
            for (int bit = 1; bit < n; bit *= 2) {
                if (id & (bit * bit))
                    x += bit;
                if (id & (2 * bit * bit))
                    y += bit;
            }
            int const ring = (2 + face / 4) * n - x - y - 1;
            int const octant = 2 * (face % 4) + (face / 4 != 1);
            int const nr = ring < n ? ring : ring > 3 * n ? 4 * n - ring : n;
            double const cap = 1. - double(nr * nr) / (3 * n * n);
            double const z = ring < n ? cap : ring > 3 * n ? -cap :
                2. * (2 * n - ring) / (3 * n);
            double const phi = std::numbers::pi / 4 * (octant + double(x - y) / nr);
            double const rho = std::sqrt(1 - z * z);
            ASSERT_EQ(lightcone::nestedPixel(n, {rho * std::cos(phi), rho * std::sin(phi), z}),
                id) << "Nside=" << n;
        }
    }
    EXPECT_THROW(lightcone::nestedPixel(0, {1, 0, 0}), std::invalid_argument);
    EXPECT_EQ(lightcone::nestedPixel(8192, {0, 0, 1}), 8192 * 8192 - 1);
    EXPECT_EQ(lightcone::nestedPixel(8192, {0, 0, -1}), 8 * 8192 * 8192);
}

TEST(Lightcone, ProjectionRespectsLongitudeSeamAtBeltEdges) {
    // The negative longitude is one ulp below a full turn after wrapping.
    double const x = std::sqrt(5.);
    for (int n : {1, 2, 16, 8192}) {
        for (double z : {-2., 2.}) {
            int const west = lightcone::nestedPixel(n, {x, -1.5e-15, z});
            int const east = lightcone::nestedPixel(n, {x, 1.5e-15, z});
            EXPECT_EQ(west / (n * n), z < 0 ? 11 : 3);
            EXPECT_EQ(east / (n * n), z < 0 ? 8 : 0);
            EXPECT_EQ(west, lightcone::nestedPixel(n, {x, -1.e-10, z}));
            EXPECT_EQ(east, lightcone::nestedPixel(n, {x, 1.e-10, z}));
        }
    }
}

TEST(Lightcone, RoundedLongitudesStayOnTheirSideOfEachMeridian) {
    for (int n : {1, 2, 16, 8192}) {
        for (double z : {-2., 0., 2.}) {
            // Rotate from +x through all four meridians. At the equator
            // each meridian is also a pixel boundary for even Nside.
            for (int q = 0; q < 4; ++q) {
                auto const pixel = [&](double y) {
                    Vector ray{1., y, z};
                    for (int k = 0; k < q; ++k)
                        ray = {-ray[1], ray[0], z};
                    return lightcone::nestedPixel(n, ray);
                };
                EXPECT_EQ(pixel(-0x1p-55), pixel(-1.e-10));
                EXPECT_EQ(pixel(0x1p-55), pixel(1.e-10));
                EXPECT_EQ(pixel(-0.), pixel(0.));
                if (z != 0) {
                    int const first = z > 0 ? 0 : 8;
                    EXPECT_EQ(pixel(-0x1p-55) / (n * n), first + (q + 3) % 4);
                    EXPECT_EQ(pixel(0.) / (n * n), first + q);
                }
            }
        }
        EXPECT_EQ(lightcone::nestedPixel(n, {-0x1p-600, -0x1p-600, 0x1p600}) / (n * n), 2);
    }
}

TEST(Lightcone, ProjectionIgnoresDirectionScale) {
    for (double z : {-4., 1., 4.}) {
        int const pixel = lightcone::nestedPixel(8192, {1., -2., z});
        for (double s : {0x1p-1074, 0x1p-520, 0x1p510, 0x1p1021})
            EXPECT_EQ(lightcone::nestedPixel(8192, {s, -2 * s, z * s}), pixel);
    }
    EXPECT_THROW(lightcone::nestedPixel(1, {}), std::domain_error);
    EXPECT_THROW(lightcone::nestedPixel(1, {1, std::numeric_limits<double>::infinity(), 0}),
        std::domain_error);
}

TEST(Lightcone, EndpointOnlyOnceAndNoApex) {
    Map map(1);
    for (auto const limits : {std::array{0.5, 0.25}, std::array{0.25, 0.}}) {
        Shell shell(map, 1., limits[0], limits[1]);
        shell.observe({.25, 0, 0}, {}, 2.);
        shell.observe({0, 0, 0}, {}, 3.);
        shell.observe({.5, 0, 0}, {}, 5.);
    }
    std::vector<float> expected(12);
    expected[4] = 32;
    EXPECT_EQ(sky(map, 1), expected);
}

TEST(Lightcone, MovingParticleAtObserverHasNoDirection) {
    Map map(1);
    double const x = 3. / 65536;
    Shell(map, 1, .5, 0).observe({x, 0, 0}, {-x, 0, 0}, 1);
    EXPECT_EQ(sky(map, 1), std::vector<float>(12));
}

TEST(Lightcone, TinyRadiusIsDistinctFromTheApexAndBelongsToOneShell) {
    constexpr double r = 0x1p-540;
    constexpr double mass = 0x1p-1000;
    for (double inner : {0., r, 2 * r}) {
        Map map(1);
        Shell(map, 1., .5, inner).observe({r, 0, 0}, {}, mass);
        if (inner == r)
            Shell(map, 1., r, 0.).observe({r, 0, 0}, {}, mass);
        std::vector<float> expected(12);
        if (inner <= r)
            expected[4] = 0x1p80f;
        EXPECT_EQ(sky(map, 1), expected);
    }
}

TEST(Lightcone, TransverseDriftRetainsTheNearApexDiscriminant) {
    // At the endpoint x=0 and y=r. Moving back at half the cone speed
    // gives x=r/sqrt(3) and a squared emission radius of 4 r^2 / 3.
    for (double outer : {.5, 0x1p-200}) {
        Map map(1);
        Shell(map, 1., outer, 0.).observe({outer / 2, 0x1p-400, 0}, {-outer / 2, 0, 0}, 0x1p-800);
        std::vector<float> expected(12);
        expected[5] = .75f;
        EXPECT_EQ(sky(map, 1), expected);
    }
}

TEST(Lightcone, RadialAndTransverseMotionWithMassWeights) {
    Map map(1);
    Shell shell(map, 10, 1, .5);
    shell.observe({.625, 0, 0}, {.25, 0, 0}, 1.125);
    shell.observe({.875, 0, 0}, {-.25, 0, 0}, 2.25);
    shell.observe({.75, .125, 0}, {0, -.25, 0}, .5625);
    std::vector<float> expected(12);
    expected[4] = 7;
    EXPECT_EQ(sky(map, 1), expected);
    EXPECT_THROW(shell.observe({}, {.5, 0, 0}, 1), std::domain_error);
}

TEST(Lightcone, PeriodicReplicasAndUnitBoxAperture) {
    Map map(1);
    Shell shell(map, 2, 3., .5);
    shell.observe({.5, .5, .5}, {}, .75);
    // One near image and three images with exactly one negative coordinate.
    // With two or more negatives the squared radius exceeds 4.
    auto const values = sky(map, 1);
    double sum = 0;
    for (float value : values)
        sum += value;
    EXPECT_NEAR(sum, 1 + 3 * .75 / 2.75, 1.e-7);
    map.clear();
    EXPECT_EQ(sky(map, 1), std::vector<float>(12));
}

TEST(Lightcone, CrossingWeightsAreIndependentOfDistanceUnits) {
    for (double length : {1., 0x1p300, 0x1p-300, 0x1p511, 0x1p-530}) {
        SCOPED_TRACE(length);
        double const mass = length * length;
        Map map(1);
        Shell const shell(map, length, .75 * length, .5 * length);
        // Both sides of the midpoint. The two roots are 2/5 and 3/5,
        // so the emission radii are 13/20 and 3/5 of the box length.
        shell.observe({.625 * length, 0, 0}, {.0625 * length, 0, 0}, mass);
        std::vector<float> expected(12);
        expected[4] = 400.f / 169;
        EXPECT_EQ(sky(map, 1), expected);
        map.clear();
        shell.observe({.5625 * length, 0, 0}, {.0625 * length, 0, 0}, mass);
        expected[4] = 25.f / 9;
        EXPECT_EQ(sky(map, 1), expected);
    }
}

TEST(Lightcone, RescalingPreservesHalfOpenShellAndAperture) {
    for (double length : {1., 0x1p300, 0x1p-300}) {
        SCOPED_TRACE(length);
        double const mass = length * length;
        Map map(1);
        for (double outer : {.5 * length, .25 * length}) {
            Shell const shell(map, length, outer, outer / 2);
            shell.observe({.25 * length, 0, 0}, {}, mass);
        }
        std::vector<float> expected(12);
        expected[4] = 16;
        EXPECT_EQ(sky(map, 1), expected);
        map.clear();
        // The axial images at r=L belong to the aperture. The twelve
        // diagonal images at sqrt(2) L cross the same shell outside it.
        Shell(map, length, 1.5 * length, .75 * length).observe({}, {}, mass);
        for (int pixel : {0, 4, 5, 6, 7, 8})
            expected[pixel] = 1;
        EXPECT_EQ(sky(map, 1), expected);
    }
}

TEST(Lightcone, ObserveThePostKickUnwrappedDrift) {
    Map map(1);
    Shell shell(map, 1, .25, 0);
    dark_matter::Particle body{{.9375, 0, 0}, {}, 1};
    // Unwrapped x = -.0625 + .125 f. Crossing at f=5/6, r=1/24.
    dark_matter::detail::kickDrift(body, {1, 0, 0}, .5, .25, 1, &shell);
    EXPECT_EQ(body.position[0], .0625);
    EXPECT_EQ(body.momentum[0], .5);
    std::vector<float> expected(12);
    expected[4] = 576;
    EXPECT_EQ(sky(map, 1), expected);
}

TEST(Lightcone, AdjacentShellsShareTheStoredPeriodicEndpoint) {
    constexpr double r = 1. / 64;
    for (double const sign : {-1., 1.}) {
        for (double const distance : {std::nextafter(2 * r, 0.), 2 * r, std::nextafter(2 * r, 1.)}) {
            for (double const inner : {std::nextafter(r, 0.), r, std::nextafter(r, 1.)}) {
                Map first(1), second(1);
                Shell const shell(first, 1., .125, inner);
                double const start = sign > 0 ? 1 - r : r;
                dark_matter::Particle body{{start, 0, 0}, {sign * distance, 0, 0}, 1};
                dark_matter::detail::kickDrift(body, {}, 0., 1., 1., &shell);
                // Rounding after the periodic translation puts all these
                // drifts at the same stored distance from the observer.
                ASSERT_EQ(body.position[0], sign > 0 ? r : 1 - r);
                Shell(second, 1., inner, r / 2).observe(body.position, {}, 1.);
                std::vector<float> expected(12), empty(12);
                expected[sign > 0 ? 4 : 6] = 4096;
                EXPECT_EQ(sky(first, 1), inner <= r ? expected : empty);
                EXPECT_EQ(sky(second, 1), inner <= r ? empty : expected);

                // Exercise the direct, unwrapped drift interface as well.
                Map direct(1);
                Shell(direct, 1., .125, inner).observe({start, 0, 0}, body.momentum, 1.);
                EXPECT_EQ(sky(direct, 1), sky(first, 1));
            }
        }
    }
}

TEST(Lightcone, ANewPeriodicImageEntersTheApertureDuringTheDrift) {
    Map map(1);
    Shell shell(map, 1, 1.25, .75);
    // The replica initially at -1.0625 crosses at f=.5, exactly on r=L.
    shell.observe({.9375, 0, 0}, {.125, 0, 0}, 1);
    std::vector<float> expected(12);
    // The six neighbors of the periodic origin lie on the axes.
    for (int pixel : {0, 4, 5, 6, 7, 8})
        expected[pixel] = 1.;
    EXPECT_EQ(sky(map, 1), expected);
}

TEST(Lightcone, SparseGapsAndDoublePrecisionAccumulation) {
    Map map(64);
    map.add({0, 0, 1}, 1.);
    for (int i = 0; i < 32; ++i)
        map.add({0, 0, 1}, 1. / (1 << 25));
    map.add({0, 0, -1}, 2.);
    std::vector<float> expected(12 * 4096);
    expected[4095] = 1. + 1. / (1 << 20);
    expected[8 * 4096] = 2.;
    EXPECT_EQ(sky(map, 64), expected);
    map.clear();
    EXPECT_EQ(sky(map, 64), std::vector<float>(expected.size()));
}

}    // namespace
