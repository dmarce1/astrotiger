#pragma once

#include <numbers>

// Explicit transport and diagonally implicit sources share weights at orders 2-4.
// Kennedy & Carpenter, Appl. Numer. Math. 44 (2003), 139-181. Rational coefficients
// as in SUNDIALS 6.7.0, src/arkode/arkode_butcher_{erk,dirk}.def.
template <int order>
struct ImexRungeKutta {
    static_assert(order >= 1 && order <= 4);

    static constexpr int stageCount() {
        constexpr int counts[] = {2, 3, 4, 6};
        return counts[order - 1];
    }

    static constexpr double a(int const i, int const j) {
        return kTable.transport[i][j];
    }

    static constexpr double implicitA(int const i, int const j) {
        return kTable.source[i][j];
    }

    static constexpr double b(int const i) {
        if constexpr (order == 1) {
            return a(1, i);
        }
        return implicitB(i);
    }

    static constexpr double implicitB(int const i) {
        return implicitA(stageCount() - 1, i);
    }

    static constexpr double c(int const i) {
        return kTable.nodes[i];
    }

    static constexpr double cfl() {
        return 1.0;
    }

private:
    struct Table {
        double transport[stageCount()][stageCount()];
        double source[stageCount()][stageCount()];
        double nodes[stageCount()];
    };

    static constexpr Table kTable = [] {
        if constexpr (order == 1) {
            // ARS(1,1,1). The second stage solves U1 = U0 + dt T(U0) + dt S(U1).
            return Table{.transport = {{}, {1, 0}}, .source = {{}, {0, 1}}, .nodes = {0, 1}};
        } else if constexpr (order == 2) {
            // L-stable ARK2, Giraldo, Kelly & Constantinescu (2013), Eq. 3.10.
            constexpr double gamma = 1 - std::numbers::sqrt2 / 2;
            constexpr double b = std::numbers::sqrt2 / 4;
            constexpr double a32 = (3 + 2 * std::numbers::sqrt2) / 6;
            return Table{.transport = {{}, {2 * gamma}, {1 - a32, a32}},
                .source = {{}, {gamma, gamma}, {b, b, gamma}},
                .nodes = {0, 2 * gamma, 1}};
        } else if constexpr (order == 3) {
            // ARK3(2)4L[2]SA
            constexpr double gamma = 1767732205903.0 / 4055673282236.0;
            return Table{
                .transport = {{}, {2 * gamma},
                    {5535828885825.0 / 10492691773637.0, 788022342437.0 / 10882634858940.0},
                    {6485989280629.0 / 16251701735622.0, -4246266847089.0 / 9704473918619.0,
                        10755448449292.0 / 10357097424841.0}},
                .source = {{}, {gamma, gamma},
                    {2746238789719.0 / 10658868560708.0, -640167445237.0 / 6845629431997.0, gamma},
                    {1471266399579.0 / 7840856788654.0, -4482444167858.0 / 7529755066697.0,
                        11266239266428.0 / 11593286722821.0, gamma}},
                .nodes = {0, 2 * gamma, 3.0 / 5, 1}};
        } else {
            // ARK4(3)6L[2]SA
            return Table{
                .transport = {{}, {0.5}, {13861.0 / 62500, 6889.0 / 62500},
                    {-116923316275.0 / 2393684061468.0, -2731218467317.0 / 15368042101831.0,
                        9408046702089.0 / 11113171139209.0},
                    {-451086348788.0 / 2902428689909.0, -2682348792572.0 / 7519795681897.0,
                        12662868775082.0 / 11960479115383.0, 3355817975965.0 / 11060851509271.0},
                    {647845179188.0 / 3216320057751.0, 73281519250.0 / 8382639484533.0,
                        552539513391.0 / 3454668386233.0, 3354512671639.0 / 8306763924573.0,
                        4040.0 / 17871}},
                .source = {{}, {0.25, 0.25}, {8611.0 / 62500, -1743.0 / 31250, 0.25},
                    {5012029.0 / 34652500, -654441.0 / 2922500, 174375.0 / 388108, 0.25},
                    {15267082809.0 / 155376265600.0, -71443401.0 / 120774400,
                        730878875.0 / 902184768, 2285395.0 / 8070912, 0.25},
                    {82889.0 / 524892, 0, 15625.0 / 83664, 69875.0 / 102672, -2260.0 / 8211, 0.25}},
                .nodes = {0, 0.5, 83.0 / 250, 31.0 / 50, 17.0 / 20, 1}};
        }
    }();
};

// ARS(1,1,1) needs only one transport increment. The final implicit
// solve operates directly on the state after the explicit update.
template <int order>
struct ImexTransport : ImexRungeKutta<order> {
    static constexpr int stageCount() {
        return order == 1 ? 1 : ImexRungeKutta<order>::stageCount();
    }
};
