// Generate Legendre volume, derivative, trace and lift operators.
#include <algorithm>
#include <cassert>
#include <charconv>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "definitions.hpp"
#include "dg/dg_layout.hpp"
#include "dg/generate_tensor.hpp"
#include "indent.hpp"
#include "util.hpp"

template <typename T>
std::vector<int> sortWithPermutation(
    std::vector<T>& vec, std::function<bool(T const&, T const&)> const& less) {
    std::vector<std::pair<T, int>> paired;
    paired.reserve(vec.size());
    for (int i = 0; i < static_cast<int>(vec.size()); ++i) {
        paired.emplace_back(vec[i], i);
    }
    std::stable_sort(paired.begin(), paired.end(),
        [less](auto const& a, auto const& b) { return less(a.first, b.first); });
    std::vector<int> permutation(paired.size());
    for (int i = 0; i < int(permutation.size()); i++) {
        vec[i] = std::move(paired[i].first);
        permutation[i] = paired[i].second;
    }
    return permutation;
}

using Real = long double;
constexpr auto kTiny = 4 * std::numeric_limits<Real>::epsilon();

static Indent indent{};

struct Variant {
    std::string scalar;
    std::string type;
    bool packedConstants;

    static std::string literal(std::string const& scalar, Real const value) {
        std::ostringstream out;
        out << std::scientific;
        if (scalar == "float") {
            out << std::setprecision(std::numeric_limits<float>::max_digits10 - 1)
                << static_cast<float>(value) << 'f';
        } else {
            out << std::setprecision(std::numeric_limits<double>::max_digits10 - 1)
                << static_cast<double>(value);
        }
        return out.str();
    }
};

static Variant variant;

struct Constants {
    std::string packedDeclarations;
    std::map<std::string, size_t> packedIndexes;

    std::string operator()(Real const constant) {
        // Use a temporary index until all coefficients in this kernel are known.
        auto const it = indexes_.try_emplace(constant, indexes_.size()).first;
        return "@" + std::to_string(it->second);
    }
    std::string emit(std::string_view body) {
        std::ostringstream code;
        std::vector<size_t> ranks(indexes_.size());
        size_t rank = 0;
        for (auto const& [value, index] : indexes_) {
            auto const literal = Variant::literal(variant.scalar, value);
            if (variant.packedConstants) {
                // Share each broadcast across the file and avoid local static guards.
                auto const [it, inserted] = packedIndexes.try_emplace(literal, packedIndexes.size() + 1);
                ranks[index] = it->second;
                if (inserted) {
                    packedDeclarations += "static " + variant.type + " const k" +
                        std::to_string(it->second) + "(" + literal + ");\n";
                }
            } else {
                ranks[index] = ++rank;
                code << indent + "constexpr " << variant.scalar << " k" << rank << " = "
                     << literal << ";\n";
            }
        }
        indexes_.clear();
        while (!body.empty()) {
            auto const pos = body.find('@');
            code << body.substr(0, pos);
            if (pos == std::string_view::npos) {
                break;
            }
            size_t index;
            auto const [end, error] =
                std::from_chars(body.data() + pos + 1, body.data() + body.size(), index);
            if (error != std::errc{}) {
                throw std::logic_error("Invalid DG coefficient reference");
            }
            code << 'k' << ranks.at(index);
            body.remove_prefix(end - body.data());
        }
        return code.str();
    }

private:
    struct LessThan {
        bool operator()(Real const a, Real const b) const {
            return b - a > kTiny;
        }
    };
    std::map<Real, size_t, LessThan> indexes_;
};

static Constants getConstant;
using Matrix = std::vector<std::vector<Real>>;

Matrix createMatrix(int N, int M = -1) {
    if (M < 0) {
        M = N;
    }
    return std::vector<std::vector<Real>>(N, std::vector<Real>(M, 0.0L));
}

Matrix identityMatrix(int N) {
    auto I = createMatrix(N);
    for (int n = 0; n < N; n++) {
        I[n][n] = Real(1);
    }
    return I;
}

Matrix matrixTranspose(Matrix const& A) {
    int rows = A.size(), cols = A[0].size();
    Matrix AT(cols, std::vector<Real>(rows));
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) {
            AT[j][i] = A[i][j];
        }
    }
    return AT;
}

Matrix matrixMultiply(Matrix const& A, Matrix const& B) {
    int rows = A.size(), cols = B[0].size(), inner = A[0].size();
    assert(A[0].size() == B.size());
    Matrix C(rows, std::vector<Real>(cols, 0.0L));
    for (int i = 0; i < rows; ++i) {
        for (int k = 0; k < inner; ++k) {
            for (int j = 0; j < cols; ++j) {
                C[i][j] += A[i][k] * B[k][j];
            }
        }
    }
    return C;
}

Matrix matrixInverse(Matrix const& A) {
    int const N = A.size();
    for (auto const& row : A) {
        if (int(row.size()) != N) {
            throw std::runtime_error("Matrix is not square");
        }
    }
    Matrix I = identityMatrix(N);
    Matrix B = A;
    for (int i = 0; i < N; ++i) {
        //	std::cout << matrixToString(A) << "\n";
        int pivot = i;
        if (B[i][i] < std::sqrt(std::numeric_limits<Real>::epsilon())) {
            Real maxB = B[i][i];
            for (int row = i + 1; row < N; ++row) {
                if (std::abs(B[row][i]) > std::abs(maxB)) {
                    maxB = B[row][i];
                    pivot = row;
                }
            }
        }
        if (std::abs(B[pivot][i]) < std::sqrt(std::numeric_limits<Real>::epsilon())) {
            throw std::runtime_error("Matrix is singular or nearly singular");
        }
        if (pivot != i) {
            std::swap(B[i], B[pivot]);
            std::swap(I[i], I[pivot]);
        }
        Real diag = B[i][i];
        for (int j = 0; j < N; ++j) {
            B[i][j] /= diag;
            I[i][j] /= diag;
        }
        for (int k = 0; k < N; ++k) {
            if (k == i) {
                continue;
            }
            Real factor = B[k][i];
            for (int j = 0; j < N; ++j) {
                B[k][j] -= factor * B[i][j];
                I[k][j] -= factor * I[i][j];
            }
        }
    }
    return I;
}

Matrix leftInverse(Matrix const& R) {
    // (Rt * R)^-1 * Rt   R
    Matrix Rt = matrixTranspose(R);
    Matrix RtR = matrixMultiply(Rt, R);
    Matrix RtR_inv = matrixInverse(RtR);
    return matrixMultiply(RtR_inv, Rt);
}

Matrix rightInverse(Matrix const& L) {
    // L   Lt (L * Lt)^-1
    Matrix Lt = matrixTranspose(L);
    Matrix LLt = matrixMultiply(L, Lt);
    Matrix LLt_inv = matrixInverse(LLt);
    auto result = matrixMultiply(Lt, LLt_inv);
    return result;
}

Matrix kroneckerProduct(Matrix const& A, Matrix const& B) {
    int const NR = A.size();
    int const NC = A[0].size();
    int const MR = B.size();
    int const MC = B[0].size();
    int const LR = NR * MR;
    int const LC = NC * MC;
    auto C = createMatrix(LR, LC);
    for (int nr = 0; nr < NR; nr++) {
        for (int nc = 0; nc < NC; nc++) {
            for (int mr = 0; mr < MR; mr++) {
                for (int mc = 0; mc < MC; mc++) {
                    C[nr * MR + mr][nc * MC + mc] = A[nr][nc] * B[mr][mc];
                }
            }
        }
    }
    return C;
}

std::string matrixToString(Matrix const& A) {
    char* ptr;
    std::string str;
    for (int n = 0; n < (int) A.size(); n++) {
        for (int m = 0; m < (int) A[n].size(); m++) {
            if (asprintf(&ptr, "%6.3Lf ", (Real) A[n][m]) == 0) {
                assert(false);
            }
            str += ptr;
            free(ptr);
        }
        str += "\n";
    }
    str += "\n";
    return str;
}

enum class TransformDirection : int { forward, backward };

struct QuadraturePoint {
    Real position;    // Local coordinate in [-1, 1].
    Real weight;      // Quadrature weight on the reference interval.
};

Real legendreP(int n, Real x, int m = 0) {
    if (std::abs(x) != Real(1)) {
        return std::sqrt(Real(1) / ipow(Real(1) - x * x, m)) * std::assoc_legendre(n, m, x);
    } else {
        Real value = Real(1);
        // At +1 the mth derivative is (n+m)! / ((n-m)! 2^m m!).
        for (int k = 1; k <= m; ++k) {
            value *= Real((n + k) * (n + 1 - k)) / Real(2 * k);
        }
        return Real((x < Real(0)) ? nonepow(n + m) : +1) * value;
    }
}

std::vector<QuadraturePoint> gaussQuadrature(int nodeCount, Quadrature quadrature) {
    constexpr Real kPi = std::numbers::pi_v<Real>;
    std::vector<QuadraturePoint> results;
    switch (quadrature) {
    case Quadrature::gaussLegendre: {
        for (int pointIndex = 0; pointIndex < nodeCount; pointIndex++) {
            QuadraturePoint point;
            Real theta, rootEquationDerivative, rootEquation;
            Real newTheta = kPi * (Real(1) - Real(2 * pointIndex + 1) / Real(2) / Real(nodeCount));
            do {
                theta = newTheta;
                point.position = std::cos(theta);
                rootEquation = legendreP(nodeCount, point.position);
                rootEquationDerivative = legendreP(nodeCount, point.position, 1) * std::sin(theta);
                newTheta = theta + rootEquation / rootEquationDerivative;
            } while (std::abs(theta - newTheta) > kTiny);
            point.weight = Real(2) /
                (sqr(legendreP(nodeCount, point.position, 1)) * (Real(1) - sqr(point.position)));
            results.push_back(point);
        }
        break;
    }
    case Quadrature::gaussLobatto: {
        // The supported rules have at most one pair of interior nonzero roots of P'_(n-1).
        Real const edge = Real(2) / (nodeCount * (nodeCount - 1));
        switch (nodeCount) {
        case 2:
            return {{-1, edge}, {1, edge}};
        case 3:
            return {{-1, edge}, {0, Real(4) / 3}, {1, edge}};
        case 4: {
            Real const x = std::sqrt(Real(1) / 5);
            Real const w = Real(5) / 6;
            return {{-1, edge}, {-x, w}, {x, w}, {1, edge}};
        }
        case 5: {
            Real const x = std::sqrt(Real(3) / 7);
            Real const w = Real(49) / 90;
            return {{-1, edge}, {-x, w}, {0, Real(32) / 45}, {x, w}, {1, edge}};
        }
        default:
            throw std::invalid_argument("Unsupported Lobatto node count");
        }
    }
    }
    return results;
}

Matrix transformMatrix1D(TransformDirection transformDirection, int modeCount, int nodeCount,
    Quadrature quadratureType, bool isDerivative = false) {
    Matrix transform;
    if (transformDirection == TransformDirection::forward) {
        int const dOrder = isDerivative ? 1 : 0;
        transform = createMatrix(modeCount, nodeCount);
        auto const quadratureRules = gaussQuadrature(nodeCount, quadratureType);
        for (int modeIndex = 0; modeIndex < modeCount; modeIndex++) {
            for (int nodeIndex = 0; nodeIndex < nodeCount; nodeIndex++) {
                Real const position = quadratureRules[nodeIndex].position;
                Real const weight = quadratureRules[nodeIndex].weight;
                transform[modeIndex][nodeIndex] =
                    weight /* * inverseMass*/ * legendreP(modeIndex, position, dOrder);
            }
        }
    } else {
        assert(!isDerivative);
        transform = createMatrix(nodeCount, modeCount);
        auto const quadratureRules = gaussQuadrature(nodeCount, quadratureType);
        for (int modeIndex = 0; modeIndex < modeCount; modeIndex++) {
            for (int nodeIndex = 0; nodeIndex < nodeCount; nodeIndex++) {
                Real const position = quadratureRules[nodeIndex].position;
                transform[nodeIndex][modeIndex] = legendreP(modeIndex, position);
            }
        }
    }
    return transform;
}

std::string matrixVectorProduct(
    std::vector<std::string>& v, Matrix const& A, std::vector<std::string> const& x) {
    std::string code;
    size_t const M = x.size();
    size_t const N = A.size();
    //	std::cout << matrixToString(A) << "\n";
    if (v.size() != N) {
        std::cout << matrixToString(A) << "\n";
        printf("---- %li %li %li %li\n", v.size(), A.size(), A[0].size(), x.size());
    }
    assert(v.size() == N);
    assert(A[0].size() == M);

    for (size_t n = 0; n < N; n++) {
        if (v[n] == "") {
            continue;
        }
        struct Less {
            bool operator()(Real a, Real b) const {
                if (std::abs(a - b) < kTiny) {
                    return false;
                } else {
                    return a < b;
                }
            }
        };
        std::map<Real, std::vector<std::pair<int, size_t>>, Less> terms;
        for (size_t m = 0; m < M; m++) {
            Real const coefficient = A[n][m];
            Real const magnitude = std::abs(coefficient);
            if (!x[m].empty() && magnitude >= kTiny) {
                Real const key = std::abs(magnitude - 1) < 4 * kTiny ? 1 : magnitude;
                terms[key].emplace_back(coefficient > 0 ? 1 : -1, m);
            }
        }
        if (terms.empty()) {
            v[n].clear();
            continue;
        }

        // Start with a unit coefficient, or a short product independent of the longer sums.
        auto const seedCost = [](auto const& term) {
            return term.first == 1 ? size_t(0) : term.second.size();
        };
        auto const seed = std::ranges::min_element(terms, {}, seedCost);
        std::string result;
        auto const accumulate = [&](auto const& term) {
            auto const& [coefficient, group] = term;
            bool const unit = coefficient == 1;
            std::string factor = unit ? "" : getConstant(coefficient);
            std::string operand;
            for (auto const& [sign, index] : group) {
                if (!operand.empty()) {
                    operand += sign > 0 ? " + " : " - ";
                } else if (sign < 0) {
                    if (!unit && group.size() == 1) {
                        factor = "-" + factor;
                    } else {
                        operand += "-";
                    }
                }
                operand += x[index];
            }
            if (unit) {
                result = operand;
            } else if (result.empty()) {
                result = factor + " * " + (group.size() == 1 ? operand : "(" + operand + ")");
            } else {
                result = "fma(" + factor + ", " + operand + ", " + result + ")";
            }
        };
        accumulate(*seed);
        for (auto it = terms.begin(); it != terms.end(); ++it) {
            if (it != seed) {
                accumulate(*it);
            }
        }
        if (result != v[n]) {
            code += indent + v[n] + " = " + result + ";\n";
        }
    }
    return code;
}

Matrix permutationMatrix(int N, int modeCount, int modeDimensions) {
    std::vector<int> ones(N, -1);
    int M = 0;
    for (int targetDeg = 0; targetDeg < modeCount; targetDeg++) {
        for (int i = 0; i < N; i++) {
            int deg = 0;
            int k = i;
            for (int j = 0; j < modeDimensions; j++) {
                deg += k % modeCount;
                k /= modeCount;
            }
            if (deg == targetDeg) {
                ones[i] = M++;
            }
        }
    }
    Matrix P = createMatrix(M, N);
    for (int n = 0; n < N; n++) {
        if (ones[n] >= 0) {
            P[ones[n]][n] = Real(1.0);
        }
    }
    return P;
}

// Enumerate volume and face powers in the order used by permutationMatrix.
std::vector<std::vector<int>> modePowers(int dimensions, int order) {
    std::vector<std::vector<int>> modes;
    modes.reserve(binco(order + dimensions - 1, dimensions));
    std::vector<int> powers(dimensions);
    int const count = ipow(order, dimensions);
    for (int degree = 0; degree < order; ++degree) {
        for (int i = 0; i < count; ++i) {
            int total = 0;
            int k = i;
            for (int d = dimensions - 1; d >= 0; --d) {
                powers[d] = k % order;
                total += powers[d];
                k /= order;
            }
            if (total == degree) {
                modes.push_back(powers);
            }
        }
    }
    return modes;
}

std::string generateModeTable(int dimensions, int order) {
    auto const modes = modePowers(dimensions, order);
    int const lowerModes = binco(order + dimensions - 2, dimensions);
    std::vector<int> directions(modes.size());
    std::ostringstream code;
    code << "template <typename T>\nstruct DgModeTable<T, " << dimensions << ", " << order
         << ", Degree::total> {\n"
         << "    static constexpr int lowIndex(dg::Axis, int const j) { return j; }\n"
         << "    static constexpr std::array<std::array<DgModePair<T>, " << lowerModes
         << ">, " << dimensions << "> pairs{{\n";
    for (int d = 0; d < dimensions; ++d) {
        code << "        {{";
        // Subtracting e_d from modes with a positive d power preserves graded lexicographic order.
        int low = 0;
        for (size_t high = 0; high < modes.size(); ++high) {
            int const power = modes[high][d];
            if (power > 0) {
                code << (low ? ", " : "") << "{" << high << ", T(1) / T(" << 2 * power - 1 << ")}";
                ++directions[high];
                ++low;
            }
        }
        assert(low == lowerModes);
        code << "}},\n";
    }
    code << "    }};\n    static constexpr std::array<int, " << modes.size() << "> directionCount{";
    for (size_t m = 0; m < directions.size(); ++m) {
        code << (m ? ", " : "") << directions[m];
    }
    code << "};\n};\n\n";
    return code.str();
}

Matrix traceMatrix(int D, int modeCount, dg::Face const traceFace, bool lift = false) {
    dg::Axis const traceDim = dg::face2axis(traceFace);
    dg::Sign const traceSign = dg::face2sign(traceFace);
    auto const from = modePowers(D, modeCount);
    auto const to = modePowers(D - 1, modeCount);
    size_t const bigSize = from.size();
    size_t const smallSize = to.size();
    Matrix P = createMatrix(smallSize, bigSize);
    for (size_t n = 0; n < smallSize; n++) {
        for (size_t m = 0; m < bigSize; m++) {
            bool flag = true;
            for (int d = 0; d < D - 1; d++) {
                if ((to[n][d] != from[m][d + int(d >= traceDim)])) {
                    flag = false;
                }
            }
            if (flag) {
                int const degree = from[m][traceDim];
                int const sign = (degree & 1) ? traceSign : 1;
                // In a lift the tangential mass factors cancel. Only the
                // reciprocal squared norm of the normal polynomial remains.
                P[n][m] = lift ? sign * (degree + 0.5L) : sign;
            }
        }
    }
    if (lift) {
        return matrixTranspose(P);
    } else {
        return P;
    }
}

std::vector<int> totalOrderPermute(int dimensionCount, int modeCount) {
    std::function<bool(std::vector<int> const&, std::vector<int> const&)> const less =
        [](std::vector<int> const& a, std::vector<int> const& b) {
            int aSum = std::accumulate(a.begin(), a.end(), 0);
            int bSum = std::accumulate(b.begin(), b.end(), 0);
            for (int i = 0; i < int(a.size()); i++) {
                if (aSum < bSum) {
                    return true;
                } else if (aSum > bSum) {
                    return false;
                }
                aSum = aSum - a[i];
                bSum = bSum - b[i];
            }
            return false;
        };
    int const flatSize = std::pow(modeCount, dimensionCount);
    std::vector<std::vector<int>> allowed;
    std::vector<int> indices(dimensionCount, 0);
    for (int index = 0; index < flatSize; index++) {
        int const deg = std::accumulate(indices.begin(), indices.end(), 0);
        if (deg < modeCount) {
            allowed.push_back(indices);
        }
        if (index + 1 < flatSize) {
            int dim = dimensionCount;
            while (++indices[--dim] == modeCount) {
                indices[dim] = 0;
            }
        }
    }
    return sortWithPermutation(allowed, less);
}

Matrix permutationToMatrix(std::vector<int> const& permutation) {
    auto P = createMatrix(permutation.size());
    int const N = P.size();
    for (int n = 0; n < N; n++) {
        P[n][permutation[n]] = Real(1);
    }
    return P;
}

std::string slot(int const i, std::string const& buffer = "data", bool const strided = false) {
    return buffer + "[" + std::to_string(i) + (strided && i ? " * stride]" : "]");
}

std::vector<std::string> generateVariableNames(
    std::string const& name, int count, bool const strided = false) {
    std::vector<std::string> names(count);
    for (int nameIndex = 0; nameIndex < count; nameIndex++) {
        names[nameIndex] = slot(nameIndex, name, strided);
    }
    return names;
}

std::vector<std::string> generateVariableNames(char name, int count) {
    return generateVariableNames(std::string(1, name), count);
}

std::string generateArgumentDeclaration(char name, int count, std::string type) {
    return std::string("std::array<") + type + std::string(", ") + std::to_string(count) +
        std::string("> const& ") + std::string(1, name);
}

std::string generateVariableDeclaration(char name, int count, std::string type) {
    return indent + std::string("std::array<") + type + std::string(", ") + std::to_string(count) +
        std::string("> ") + std::string(1, name) + ";\n";
}

Matrix stiffnessMatrix(int dimensionCount, int modeCount, int derivDimension) {
    auto S = createMatrix(modeCount);
    auto const rules = gaussQuadrature(modeCount + 1, Quadrature::gaussLegendre);
    for (int n = 0; n < modeCount; n++) {
        for (int m = 0; m < modeCount; m++) {
            S[n][m] = Real(0);
            for (auto const& rule : rules) {
                Real const x = rule.position;
                Real const w = rule.weight;
                S[n][m] += w * legendreP(n, x, 1) * legendreP(m, x);
            }
        }
    }
    auto S3d = identityMatrix(1);
    ;
    for (int dimension = dimensionCount - 1; dimension >= 0; dimension--) {
        S3d = kroneckerProduct(dimension == derivDimension ? S : identityMatrix(modeCount), S3d);
    }
    auto const P1 = permutationMatrix(S3d[0].size(), modeCount, dimensionCount);
    S3d = matrixMultiply(P1, matrixMultiply(S3d, matrixTranspose(P1)));
    return S3d;
}

Matrix massMatrix(int dimensionCount, int N, bool inverse) {
    auto M = createMatrix(N);
    // Legendre orthogonality gives a diagonal mass matrix exactly.
    for (int n = 0; n < N; ++n) {
        M[n][n] = inverse ? Real(2 * n + 1) / 2 : Real(2) / (2 * n + 1);
    }
    auto M3d = M;
    for (int dimension = dimensionCount - 2; dimension >= 0; dimension--) {
        M3d = kroneckerProduct(M3d, M);
    }
    auto const P1 = permutationMatrix(M3d[0].size(), N, dimensionCount);
    M3d = matrixMultiply(P1, matrixMultiply(M3d, matrixTranspose(P1)));
    return M3d;
}
std::string tag(int D, int O) {
    return std::string("Dim") + std::to_string(D) + "Order" + std::to_string(O);
}

// Bernstein coefficients of P_k(x) on [-1, 1], elevated from degree k to n.
Matrix bernsteinMatrix(int const order) {
    int const n = order - 1;
    auto matrix = createMatrix(order);
    for (int i = 0; i <= n; ++i) {
        for (int k = 0; k <= n; ++k) {
            int sum = 0;
            for (int j = std::max(0, i + k - n); j <= std::min(i, k); ++j) {
                sum += nonepow(k - j) * sqr(binco(k, j)) * binco(n - k, i - j);
            }
            matrix[i][k] = Real(sum) / binco(n, i);
        }
    }
    return matrix;
}

// Column k contains P_k(2t-1) in powers of t on [0, 1].
Matrix taylorMatrix(int const order) {
    auto matrix = createMatrix(order);
    for (int k = 0; k < order; ++k) {
        for (int i = 0; i <= k; ++i) {
            matrix[i][k] = nonepow(k - i) * binco(k, i) * binco(k + i, i);
        }
    }
    return matrix;
}

std::string generateTaylor(
    int const dimensions, int const order, bool const inverse, bool const separate) {
    auto const powers = modePowers(dimensions, order);
    auto const matrix = inverse ? matrixInverse(taylorMatrix(order)) : taylorMatrix(order);
    int const count = powers.size();
    auto weights = createMatrix(count);
    bool const line = dimensions == 1;
    auto const inputs = generateVariableNames(separate ? "input" : "data", count, line);
    auto outputs = generateVariableNames(separate ? "output" : "data", count, line);
    // Each power only depends on modes of the same or higher degree. The
    // graded ordering lets us write low degrees first without saving any input.
    for (int i = 0; i < count; ++i) {
        for (int j = i; j < count; ++j) {
            Real value = 1;
            for (int d = 0; d < dimensions; ++d) {
                value *= matrix[powers[i][d]][powers[j][d]];
            }
            weights[i][j] = value;
        }
    }
    std::string code;
    indent++;
    if (order > 1) {
        code += indent + "using std::fma;\n";
        auto const body = matrixVectorProduct(outputs, weights, inputs);
        code += getConstant.emit(body);
    } else if (separate) {
        code += indent + "output[0] = input[0];\n";
    }
    indent--;
    return code;
}

// Overwrite (a, b) with (a-b, a+b). For endpoints use the two signed
// sums directly so a cancellation in one result cannot affect the other.
std::string differenceAndSum(std::string const& a, std::string const& b, bool const direct) {
    if (direct) {
        std::string code = indent + "{\n";
        indent++;
        code += indent + variant.type + " const saved = " + a + " - " + b + ";\n";
        code += indent + b + " = " + a + " + " + b + ";\n";
        code += indent + a + " = saved;\n";
        indent--;
        code += indent + "}\n";
        return code;
    }
    std::string code = indent + a + " = " + a + " - " + b + ";\n";
    code += indent + b + " = fma(" + getConstant(2) + ", " + b + ", " + a + ");\n";
    return code;
}

// Keep even modes at the left of a line, odd modes at the right. These are
// also the slots holding sums and differences after folding the Gauss pairs.
int modeSlot(int degree, int order) {
    return degree % 2 == 0 ? degree / 2 : order - 1 - degree / 2;
}

// Each parity block has at most two rows for orders 1 through 4. Delay
// the first store until both dot products have consumed the original pair.
std::string parityBlock(
    std::vector<std::string> y, Matrix const& weights, std::vector<std::string> const& x) {
    assert(y.size() <= 2);
    if (y.size() == 1) {
        return matrixVectorProduct(y, weights, x);
    }
    std::string code = indent + "{\n";
    indent++;
    auto const first = std::exchange(y[0], variant.type + " const saved");
    code += matrixVectorProduct(y, weights, x);
    code += indent + first + " = saved;\n";
    indent--;
    code += indent + "}\n";
    return code;
}

std::string analyzeLine(
    std::vector<std::string> const& line, Matrix weights, bool const fold, bool const direct) {
    int const order = line.size();
    std::string code;
    if (fold) {
        for (int i = 0; i < order / 2; ++i) {
            int const j = order - 1 - i;
            code += differenceAndSum(line[j], line[i], direct);
            for (size_t r = 0; r < weights.size(); ++r) {
                weights[r][i] = weights[r][j];
                weights[r][r % 2 == 0 ? j : i] = 0;
            }
        }
    }
    for (int parity = 0; parity < 2 && parity < int(weights.size()); ++parity) {
        Matrix block;
        std::vector<std::string> y;
        for (int r = parity; r < int(weights.size()); r += 2) {
            block.push_back(std::move(weights[r]));
            y.push_back(line[modeSlot(r, order)]);
        }
        code += parityBlock(y, block, line);
    }
    return code;
}

std::string synthesizeParity(std::vector<std::string> const& line, Matrix const& weights,
    int const count) {
    int const order = line.size();
    std::string code;
    assert(count > 1);
    // With just one odd mode, fuse it into E+O below. Otherwise form both blocks.
    int const blocks = count == 4 ? 2 : 1;
    for (int parity = 0; parity < blocks; ++parity) {
        std::vector<std::string> x, y;
        for (int k = parity; k < count; k += 2) {
            x.push_back(line[modeSlot(k, order)]);
        }
        Matrix block;
        for (int k = parity; k < order; k += 2) {
            int const row = modeSlot(k, order);
            y.push_back(line[row]);
            block.emplace_back();
            for (int m = parity; m < count; m += 2) {
                block.back().push_back(weights[row][m]);
            }
        }
        // Extra nodes have no corresponding input mode. Evaluate them first,
        // while the even coefficients are still available (including the center).
        if (y.size() > x.size()) {
            std::vector<std::string> extra(y.begin() + x.size(), y.end());
            code += matrixVectorProduct(extra, Matrix(block.begin() + x.size(), block.end()), x);
            y.resize(x.size());
            block.resize(x.size());
        }
        if (x.size() == 2) {
            code += parityBlock(y, block, x);
        }
    }
    return code;
}

std::string synthesizeLine(std::vector<std::string> const& line, Matrix const& weights,
    int const count, bool const direct) {
    int const order = line.size();
    auto code = synthesizeParity(line, weights, count);
    // Work from the inside out so the last slot retains mode 1 until its last use.
    for (int i = order / 2 - 1; i >= 0; --i) {
        int const j = order - 1 - i;
        if (count == 4 || weights[j][1] == 1) {
            code += differenceAndSum(line[i], line[j], direct);
        } else {
            auto const c = getConstant(weights[j][1]);
            code += indent + line[j] + " = fma(" + c + ", " + line.back() + ", " + line[i] + ");\n";
            code += indent + line[i] + " = fma(" + getConstant(2) + ", " + line[i] + ", -" + line[j] + ");\n";
        }
    }
    return code;
}

// Walk a total-degree expansion one axis at a time. A constant line can
// feed every child directly. At the last axis the smaller reflected control
// is even - abs(odd), so no full tensor of controls is ever written.
std::string generateBernsteinMinimum(int const dimensions, int const order) {
    indent++;
    std::string code = indent + "using std::abs;\n";
    code += indent + "using std::fma;\n";
    if (variant.type == variant.scalar) {
        code += indent + "using std::min;\n";
    } else {
        // libstdc++ 13's SIMD min has different floating point attributes,
        // preventing inlining of the surrounding FMAs on GCC.
        code += indent + "auto const min = [](auto a, auto b) { stdx::where(b < a, a) = b; return a; };\n";
    }
    auto const matrix = bernsteinMatrix(order);
    using Modes = std::map<std::vector<int>, std::string>;
    Modes modes;
    for (auto const& powers : modePowers(dimensions, order)) {
        modes.emplace(powers, "input[" + std::to_string(modes.size()) + "]");
    }
    std::string body;
    for (int axis = 0; axis < dimensions; ++axis) {
        auto const id = std::to_string(axis);
        auto const index = "i" + id;
        Modes next;
        for (auto const& suffix : modePowers(dimensions - axis - 1, order)) {
            int const count = order - std::accumulate(suffix.begin(), suffix.end(), 0);
            auto powers = suffix;
            powers.insert(powers.begin(), 0);
            if (count == 1) {
                next.emplace(suffix, modes.at(powers));
                continue;
            }
            auto const name = "a" + id + "_" + std::to_string(next.size());
            body += indent + variant.type + " " + name + "[" + std::to_string(order) + "];\n";
            auto const line = generateVariableNames(name, order, false);
            for (int k = 0; k < count; ++k) {
                powers.front() = k;
                body += indent + line[modeSlot(k, order)] + " = " + modes.at(powers) + ";\n";
            }
            if (axis + 1 == dimensions) {
                body += synthesizeParity(line, matrix, order);
                auto const middle = order == 3 ? line[1] : line[1] + " - abs(" + line[2] + ")";
                auto const result = "min(" + line[0] + " - abs(" + line.back() + "), " + middle + ")";
                if (axis == 0) {
                    body += indent + "return " + result + ";\n";
                } else {
                    body += indent + "minimum = min(minimum, " + result + ");\n";
                }
            } else {
                body += synthesizeLine(line, matrix, count, true);
                next.emplace(suffix, name + "[" + index + "]");
            }
        }
        if (axis + 1 < dimensions) {
            modes = std::move(next);
            body += indent + "for (int " + index + " = 0; " + index + " < " +
                std::to_string(order) + "; ++" + index + ") {\n";
            indent++;
        }
    }
    for (int axis = 1; axis < dimensions; ++axis) {
        indent--;
        body += indent + "}\n";
    }
    if (dimensions > 1) {
        code += indent + variant.type + " minimum(std::numeric_limits<" +
            variant.scalar + ">::infinity());\n";
        body += indent + "return minimum;\n";
    }
    code += getConstant.emit(body);
    indent--;
    return code;
}

struct TransformLine {
    std::vector<std::string> inputs, outputs;
    std::string arithmetic;
};

// At axis zero the graded prefix overlaps the tensor lines. Prefer lines
// that can write their results without destroying another line's inputs.
// Break cycles by saving only the values that would be overwritten.
std::string emitLines(std::vector<TransformLine> lines) {
    std::string code;
    int saved = 0;
    while (!lines.empty()) {
        auto const conflicts = [&](TransformLine const& line) {
            int count = 0;
            for (auto const& dest : line.outputs) {
                if (!dest.empty()) {
                    for (auto const& other : lines) {
                        count += &line != &other && std::ranges::contains(other.inputs, dest);
                    }
                }
            }
            return count;
        };
        auto const next = std::ranges::min_element(lines, {}, conflicts);
        auto line = std::move(*next);
        lines.erase(next);
        for (auto const& dest : line.outputs) {
            if (dest.empty()) {
                continue;
            }
            for (auto& other : lines) {
                auto const it = std::ranges::find(other.inputs, dest);
                if (it != other.inputs.end()) {
                    *it = "keep" + std::to_string(saved++);
                    code += indent + variant.type + " const " + *it + " = " + dest + ";\n";
                }
            }
        }
        if (line.inputs.size() == 1 && line.outputs.size() == 1) {
            code += indent + line.outputs.front() + " = " + line.inputs.front() + ";\n";
            continue;
        }
        code += indent + "{\n";
        indent++;
        for (size_t i = 0; i < line.inputs.size(); ++i) {
            auto const& src = line.inputs[i];
            auto const assignment = "tmp" + std::to_string(i) + " = ";
            auto const first = line.arithmetic.find(assignment);
            if (src.empty()) {
                // A pruned mode has no input. Declare it at its first write.
                assert(first != std::string::npos);
                auto const last = line.arithmetic.rfind(assignment);
                line.arithmetic.insert(first, variant.type + (first == last ? " const " : " "));
            } else {
                code += indent + variant.type + (first == std::string::npos ? " const " : " ") +
                    assignment + src + ";\n";
            }
        }
        code += line.arithmetic;
        for (size_t i = 0; i < line.outputs.size(); ++i) {
            if (!line.outputs[i].empty()) {
                size_t const source = line.inputs.size() == 1 ? 0 : i;
                code += indent + line.outputs[i] + " = tmp" + std::to_string(source) + ";\n";
            }
        }
        indent--;
        code += indent + "}\n";
    }
    return code;
}

enum class Grid { gaussLegendre, gaussLobatto, bernstein };

std::string generateTransform(int const dimensions, int const order, Grid const grid,
    bool const synthesize, bool const separate, int const derivative = -1) {
    bool const bernstein = grid == Grid::bernstein;
    bool const lobatto = grid == Grid::gaussLobatto;
    int const width = order + int(lobatto);
    int const limit = order - int(derivative >= 0);
    bool const direct = lobatto || bernstein;
    std::string code;
    indent++;
    std::string body;
    if (width > 1 && limit > 0) {
        code += indent + "using std::fma;\n";
        // A disjoint contraction can compact its last axis on the first pass.
        // Expansion uses the output itself for all intermediate passes.
        bool const contract = separate && !synthesize;
        int const lastWidth = contract ? limit : width;
        std::string const work = separate && synthesize ? "output" : "data";
        if (contract && dimensions > 1) {
            code += indent + "std::array<" + variant.type + ", " +
                std::to_string(ipow(width, dimensions - 1) * lastWidth) + "> data;\n";
        }
        std::map<std::vector<int>, int> graded;
        for (auto const& powers : modePowers(dimensions, limit)) {
            graded.emplace(powers, graded.size());
        }
        std::vector<std::string> x;
        for (int i = 0; i < width; ++i) {
            x.push_back("tmp" + std::to_string(i));
        }
        // When axis one has its own loop, a constant along axis zero can
        // be shared by every iteration until the last one overwrites it.
        bool const shareConstants = dimensions > 3 || (dimensions == 3 && width >= 4);
        bool const unrollPlanes = dimensions == 3 && order == 3 && !lobatto && !synthesize;
        // Three z-pass results per plane occupy slots outside the retained
        // y-z triangle. The y pass consumes them and leaves those slots dead.
        std::map<int, std::string> transient;
        if (unrollPlanes) {
            for (int y = 0; y < width; ++y) {
                for (int z = limit - y; z < limit; ++z) {
                    int const i = modeSlot(y, width) * lastWidth + modeSlot(z, lastWidth);
                    transient.emplace(i, "t" + std::to_string(i));
                }
            }
        }
        auto const direction =
            synthesize ? TransformDirection::backward : TransformDirection::forward;
        auto const quadrature = lobatto ? Quadrature::gaussLobatto : Quadrature::gaussLegendre;
        auto const transform = bernstein ?
            (synthesize ? bernsteinMatrix(order) : matrixInverse(bernsteinMatrix(order))) :
            transformMatrix1D(direction, order, width, quadrature);
        // At the active axis the prefix contains nodes and the suffix contains
        // modes. Each suffix defines a disjoint set of lines with the same weights.
        for (int pass = 0; pass < dimensions; ++pass) {
            int const axis = synthesize ? pass : dimensions - 1 - pass;
            int const suffix = dimensions - 1 - axis;
            // Loop over leading nodal axes, leaving at most one unrolled
            // prefix axis. The remaining axes already hold graded modes.
            int const tiledAxes = std::min(axis, std::max(0, dimensions - 2));
            bool const tile = tiledAxes > 0;
            int const sliceSize = ipow(width, dimensions - tiledAxes - 1) * lastWidth;
            bool const readInput = contract && pass == 0;
            std::string const row = tile ? "row" : work;
            std::string const nodeBuffer = readInput ? (tile ? "source" : "input") : row;
            std::string const modeBuffer = separate ? (synthesize ? "input" : "output") : "data";
            // Fuse the two innermost passes when a plane fits in registers.
            bool const fuse = width < 4 && axis >= dimensions - 2;
            if (tile && (!fuse || axis == (synthesize ? dimensions - 2 : dimensions - 1))) {
                if (unrollPlanes) {
                    // Process the two endpoints before the center, which enters
                    // the final axis only after the endpoints have been paired.
                    body += indent + "#pragma GCC unroll 3\n";
                    body += indent + "for (int p = 0; p < 3; ++p) {\n";
                    indent++;
                    body += indent + "int const plane = p == 0 ? 2 : p - 1;\n";
                    for (auto const& [i, name] : transient) {
                        body += indent + variant.type + " " + name + ";\n";
                    }
                } else {
                    if (dimensions == 4 && bernstein && order == 3 && axis == 1) {
                        // Unrolling all three slices spills the shared modes on AVX2.
                        body += indent + "#pragma GCC unroll 1\n";
                    }
                    body += indent + "for (int plane = 0; plane < " +
                        std::to_string(ipow(width, tiledAxes)) + "; ++plane) {\n";
                    indent++;
                }
                if (readInput) {
                    body += indent + variant.type + " const* const source = input.data() + plane * " +
                        std::to_string(ipow(width, dimensions - tiledAxes)) + ";\n";
                }
                body += indent + variant.type + "* const row = " + work + ".data() + plane * " +
                    std::to_string(sliceSize) + ";\n";
            }
            std::vector<TransformLine> lines;
            int const stride = suffix == 0 ? 1 : ipow(width, suffix - 1) * lastWidth;
            auto const differentiated = axis == derivative ?
                transformMatrix1D(direction, order, width, quadrature, true) :
                Matrix{};
            auto const& matrix = axis == derivative ? differentiated : transform;
            for (auto const& powers : modePowers(suffix, limit)) {
                int offset = 0;
                int count = limit;
                Real mass = 1;
                for (int d = 0; d < suffix; ++d) {
                    int const extent = d + 1 == suffix ? lastWidth : width;
                    offset = offset * extent + modeSlot(powers[d], extent);
                    count -= powers[d];
                    mass *= powers[d] + int(axis + 1 + d == derivative) + 0.5L;
                }
                Matrix weights;
                if (!synthesize) {
                    for (int k = 0; k < count; ++k) {
                        // P0' is zero. Store the P(k+1)' row in the compact degree-k slot.
                        int const degree = k + int(axis == derivative);
                        weights.push_back(matrix[degree]);
                        if (axis == 0 && !bernstein) {
                            for (auto& value : weights.back()) {
                                value *= (degree + 0.5L) * mass;
                            }
                        }
                    }
                }
                // Keep paired rounding when only the highest row was pruned
                // in anticipation of a derivative on a subsequent pass.
                bool const fold = count > 1 || (derivative >= 0 && derivative < axis);
                for (int prefix = 0; prefix < ipow(width, axis - tiledAxes); ++prefix) {
                    int const base = prefix * width * stride + offset;
                    std::vector<std::string> nodes(width), modes(width);
                    for (int i = 0; i < width; ++i) {
                        int const index = base + i * stride;
                        nodes[i] = slot(index, nodeBuffer, dimensions == 1);
                        if (axis == 1 && transient.contains(index)) {
                            nodes[i] = transient.at(index);
                        }
                    }
                    for (int k = 0; k < count; ++k) {
                        int const i = modeSlot(k, width);
                        if (axis == 0) {
                            auto degree = powers;
                            degree.insert(degree.begin(), k);
                            modes[i] = slot(graded.at(degree), modeBuffer, dimensions == 1);
                        } else if (readInput) {
                            int const index = prefix * lastWidth + modeSlot(k, lastWidth);
                            modes[i] = transient.contains(index) ? transient.at(index) : slot(index, row);
                        } else if (axis == 2 && transient.contains(base + i)) {
                            modes[i] = transient.at(base + i);
                        } else if (synthesize && shareConstants && axis == 1 && k == count - 1) {
                            // This mode is constant along axis zero. Read the last plane's
                            // copy until the last iteration consumes it in place.
                            modes[i] = slot((width - 1) * sliceSize + base + i * stride, work);
                        } else {
                            modes[i] = nodes[i];
                        }
                    }
                    if (synthesize && count == 1) {
                        // A constant mode feeds every node from a single load.
                        if (shareConstants && axis == 0) {
                            nodes = {nodes.back()};
                        }
                        std::erase(nodes, modes.front());
                        if (!nodes.empty()) {
                            lines.push_back({{modes.front()}, std::move(nodes), {}});
                        }
                        continue;
                    }
                    indent++;
                    auto arithmetic = synthesize ? synthesizeLine(x, matrix, count, direct) :
                                                   analyzeLine(x, weights, fold, direct);
                    indent--;
                    if (synthesize) {
                        nodes.swap(modes);
                    }
                    lines.push_back({std::move(nodes), std::move(modes), std::move(arithmetic)});
                }
            }
            if (axis == 1 && (unrollPlanes || (synthesize && shareConstants))) {
                // Consume short lines before the full line needs both parity blocks.
                std::ranges::reverse(lines);
            }
            body += emitLines(std::move(lines));
            if (unrollPlanes && axis == 1) {
                // Let GCC keep the final six modes in registers (one analysis
                // plane or two derivative planes). This compiler barrier confines
                // earlier results to data without emitting a hardware fence.
                body += indent + "if (p == " + std::to_string(derivative < 0 ? 1 : 0) + ") {\n";
                indent++;
                body += indent + (separate ? "asm volatile(\"\" : \"+m\"(data));\n" :
                                            "asm volatile(\"\" ::: \"memory\");\n");
                indent--;
                body += indent + "}\n";
            }
            if (tile && (!fuse || axis == (synthesize ? dimensions - 1 : dimensions - 2))) {
                indent--;
                body += indent + "}\n";
            }
        }
    }
    if (separate && width == 1 && limit > 0) {
        body += indent + "output[0] = input[0];\n";
    }
    code += getConstant.emit(body);
    indent--;
    return code;
}

std::string genMassMatrix(int dimensionCount, int modeCount) {
    std::string hppCode, code1, code2;
    int const size = binco(modeCount + dimensionCount - 1, dimensionCount);
    std::string arrayType = "std::array<T, kTriangleSize<" + std::to_string(dimensionCount) + ", " +
        std::to_string(modeCount) + ">>";
    code1 += "template <typename T>\n";
    auto inputs = generateVariableNames("input", size);
    auto outputs = generateVariableNames("output", size);
    code1 += indent + arrayType + " ";
    code1 += "dgMassInverse" + tag(dimensionCount, modeCount);
    code1 += "(" + arrayType + " const& input) {\n";
    indent++;
    code1 += indent + "using std::fma;\n";
    code1 += indent + "using U = typename ElementType<T>::type;\n";
    code2 += indent + arrayType + " output;\n";
    auto A = massMatrix(dimensionCount, modeCount, true);
    code2 += matrixVectorProduct(outputs, A, inputs);
    hppCode += code1 + getConstant.emit(code2);
    hppCode += indent + "return output;\n";
    indent--;
    hppCode += "}\n";
    return hppCode;
}

std::string genStiffnessMatrix(int dimensionCount, int modeCount) {
    std::string hppCode, code1, code2;
    int const size = binco(modeCount + dimensionCount - 1, dimensionCount);
    std::string arrayType = "std::array<T, kTriangleSize<" + std::to_string(dimensionCount) + ", " +
        std::to_string(modeCount) + ">>";
    code1 += "\n";
    code1 += "template <typename T>\n";
    auto inputs = generateVariableNames("input", size);
    auto outputs = generateVariableNames("output", size);
    code1 += indent + arrayType + " ";
    code1 += "dgStiffness" + tag(dimensionCount, modeCount);
    code1 += "(int const dimension, " + arrayType + " const& input) {\n";
    indent++;
    code1 += indent + "using std::fma;\n";
    code1 += indent + "using U = typename ElementType<T>::type;\n";
    code2 += indent + arrayType + " output;\n";
    if (dimensionCount > 1) {
        code2 += std::string(indent);
    }
    for (int dim = 0; dim < dimensionCount; dim++) {
        if (dimensionCount > 1) {
            if (dim == dimensionCount - 1) {
                code2 += "/*";
            }
            code2 += "if(dimension == " + std::to_string(dim) + ")";
            if (dim == dimensionCount - 1) {
                code2 += "*/";
            }
            code2 += " {\n";
            indent++;
        }
        auto A = stiffnessMatrix(dimensionCount, modeCount, dim);
        code2 += matrixVectorProduct(outputs, A, inputs);
        if (dimensionCount > 1) {
            indent--;
            code2 += indent + "}";
            if (dim + 1 < dimensionCount) {
                code2 += " else ";
            } else {
                code2 += "\n";
            }
        }
    }
    hppCode += code1 + getConstant.emit(code2);
    hppCode += indent + "return output;\n";
    indent--;
    hppCode += "}\n";
    return hppCode;
}
std::string genTrace(int dimensions, int order, bool lift) {
    int const volume = binco(order + dimensions - 1, dimensions);
    int const surface = binco(order + dimensions - 2, dimensions - 1);
    auto const inputs = generateVariableNames(
        "input", lift ? surface : volume, dimensions == 1);
    auto outputs = generateVariableNames(
        "output", lift ? volume : surface, dimensions == 1);
    std::string code;
    indent++;
    if (lift) {
        std::reverse(outputs.begin(), outputs.end());
    }
    std::string body = indent + (dimensions == 1 ? "switch (sign) {\n" : "switch (face) {\n");
    for (dg::Face face = 0; face < 2 * dimensions; ++face) {
        int const label = dimensions == 1 ? dg::face2sign(face) : face;
        body += indent +
            (face + 1 == 2 * dimensions ? "default:\n" : "case " + std::to_string(label) + ":\n");
        indent++;
        if (dimensions == 4 && order == 3 && lift) {
            // Keep this smaller lift inline but defer its loads until dispatch.
            body += indent + "asm volatile(\"\" ::: \"memory\");\n";
        }
        auto matrix = traceMatrix(dimensions, order, face, lift);
        // In graded order a face index never exceeds the volume index
        // contributing to it. Contract forwards or expand backwards for aliasing.
        if (lift) {
            std::reverse(matrix.begin(), matrix.end());
        }
        body += matrixVectorProduct(outputs, matrix, inputs);
        body += indent + "break;\n";
        indent--;
    }
    code += getConstant.emit(body);
    code += indent + "}\n";
    indent--;
    return code;
}

constexpr int kMaxOrder = 4;
std::string const banner = "// Generated by src/codegen.cpp.\n";

std::string totalBody(int const dim, int const order, bool const lobatto, std::string const& op,
    bool const separate) {
    Grid const grid = lobatto ? Grid::gaussLobatto : Grid::gaussLegendre;
    if (op == "analyze" || op == "synthesize") {
        return generateTransform(dim, order, grid, op == "synthesize", separate);
    }
    if (op == "derivative") {
        if (dim == 1) {
            return generateTransform(dim, order, grid, false, separate, 0);
        }
        if (order == 1) {
            return {};
        }
        std::string body = "    switch (axis) {\n";
        indent++;
        for (int axis = 0; axis < dim; ++axis) {
            body += indent + (axis + 1 == dim ? "default" : "case " + std::to_string(axis)) + ": {\n";
            body += generateTransform(dim, order, grid, false, separate, axis);
            body += indent + "    break;\n";
            body += indent + "}\n";
        }
        indent--;
        return body + "    }\n";
    }
    if (op == "trace" || op == "lift") {
        return genTrace(dim, order, op == "lift");
    }
    if (op == "legendre2Bernstein" || op == "bernstein2Legendre") {
        return generateTransform(dim, order, Grid::bernstein, op == "legendre2Bernstein", separate);
    }
    return generateTaylor(dim, order, op == "taylor2Legendre", separate);
}

// Each order shares its concrete strided 1D routines with the tensor sweeps.
std::string lineKernel(int const order, bool const lobatto, std::string const& op) {
    auto const& type = variant.type;
    std::string const sign = (op == "trace" || op == "lift") ? "dg::Sign const sign, " : "";
    return "static inline void " + lineName(op, lobatto) + "(" + sign + type +
        " const* input, " + type + "* output, int const stride) {\n" +
        totalBody(1, order, lobatto, op, true) + "}\n\n";
}

struct KernelArguments {
    std::string index;
    std::string inputType;
    std::string outputType;
    int resultSize;
    int capacity;

    std::string parameters(bool const restricted) const {
        auto const argument = [&](std::string const& type, std::string const& name) {
            return type + (restricted && type.ends_with('&') ? " __restrict__ " : " ") + name;
        };
        std::string const prefix = index == "face" ? "dg::Face const face, " :
            index == "axis" ? "dg::Axis const axis, " : "";
        return prefix + argument(inputType, "input") + ", " + argument(outputType, "output");
    }
};

KernelArguments kernelArguments(std::string const& op, int const dim, int const order,
    int const width, bool const tensor) {
    auto const array = [](int const n) {
        return "std::array<" + variant.type + ", " + std::to_string(n) + ">";
    };
    auto const modes = [&](int const d) {
        return tensor ? ipow(order, d) : binco(order + d - 1, d);
    };
    int const volume = modes(dim);
    int const nodes = ipow(width, dim);
    if (op == "trace") {
        int const surface = modes(dim - 1);
        return {"face", array(volume) + " const&",
            "std::span<" + variant.type + ", " + std::to_string(surface) + ">", surface, surface};
    }
    if (op == "lift" || op == "synthesize" || op == "legendre2Bernstein") {
        int const from = op == "lift" ? modes(dim - 1) : volume;
        int const to = op == "lift" ? volume : nodes;
        return {op == "lift" ? "face" : "",
            "std::span<" + variant.type + " const, " + std::to_string(from) + ">",
            array(to) + "&", to, to};
    }
    if (op == "legendre2Taylor" || op == "taylor2Legendre") {
        return {"", array(volume) + " const&", array(volume) + "&", volume, volume};
    }
    // Contractions write a compact result, but in-place sweeps need the entire input buffer.
    int const result = op != "derivative" ? volume :
        tensor ? (order - 1) * ipow(order, dim - 1) : binco(order + dim - 2, dim);
    return {op == "derivative" ? "axis" : "", array(nodes) + " const&",
        "std::span<" + variant.type + ">", result, nodes};
}

std::string kernelBody(int const dim, int const order, int const width, bool const tensor,
    std::string const& op, KernelArguments const& args) {
    auto const body = [&](bool const separate) {
        if (dim == 1) {
            std::string const sign = args.index == "face" ? "dg::face2sign(face), " : "";
            return "    " + lineName(op, width != order) + "(" + sign +
                "input.data(), output.data(), 1);\n";
        }
        return tensor ? tensorBody(dim, order, width, op, separate, variant.type) :
                        totalBody(dim, order, width != order, op, separate);
    };
    // Traces contract forwards and lifts expand backwards for either buffer layout.
    if (args.index == "face") {
        return "    assert(input.data() == output.data() || "
            "dg_detail::disjoint(input, output, output.size()));\n" + body(true);
    }
    std::string code = "    assert(dg_detail::validPlacement(placement, input, output, " +
        std::to_string(args.resultSize) + ", " + std::to_string(args.capacity) + "));\n";
    if (dim == 1 || width == 1 || args.resultSize == 0 ||
        (!tensor && (op == "legendre2Taylor" || op == "taylor2Legendre"))) {
        return code + body(true);
    }
    auto const nested = [](std::string const& text) {
        std::istringstream input(text);
        std::string result, line;
        while (std::getline(input, line)) {
            result += "    " + line + "\n";
        }
        return result;
    };
    code += "    if (placement == Placement::inPlace) {\n";
    if (args.outputType.ends_with('&')) {
        code += "        " + args.outputType + " data = output;\n";
    } else {
        auto const size = std::to_string(args.capacity);
        code += "        std::span<" + variant.type + ", " + size +
            "> data = output.first<" + size + ">();\n";
    }
    code += nested(body(false));
    code += "        return;\n    }\n";
    // Only these disjoint sweeps had consistent gains from restricted references.
    if (op != "synthesize" && op != "legendre2Bernstein" && op != "legendre2Taylor") {
        return code + body(true);
    }
    code += "    [](" + args.parameters(true) + ") {\n";
    code += nested(body(true));
    code += "    }(input, output);\n";
    return code;
}

std::string generateOrder(int const order, std::string& declarations) {
    std::string source = banner + R"(#include <array>
#include <cassert>
#include <cmath>
)";
    if (variant.type != variant.scalar) {
        source += "#include <experimental/simd>\n";
    }
    source += R"(#include <span>

#include "dg/dg_declarations.hpp"

)";
    size_t const constantsBegin = source.size();
    getConstant.packedDeclarations.clear();
    getConstant.packedIndexes.clear();
    for (int dim = 1; dim <= 4; ++dim) {
        for (bool const tensor : {false, true}) {
            std::string const shape = variant.type + ", " + std::to_string(dim) + ", " +
                std::to_string(order);
            std::string const degree = tensor ? "Degree::tensor" : "Degree::total";
            auto const emit = [&](std::string const& name, bool const lobatto,
                                  std::initializer_list<std::string> const operations) {
                int const width = order + int(lobatto);
                declarations += "template <>\nstruct " + name + " {\n";
                for (auto const& op : operations) {
                    if (dim == 1 && !tensor) {
                        source += lineKernel(order, lobatto, op);
                    }
                    auto const args = kernelArguments(op, dim, order, width, tensor);
                    if (!tensor && op == "legendre2Bernstein") {
                        auto const params = args.inputType + " input";
                        declarations += "    static " + variant.type + " bernsteinMinimum(" + params + ")";
                        if (order == 1) {
                            declarations += " { return input[0]; }\n";
                        } else if (order == 2) {
                            // Independent affine slopes, in the same order as the full sweep.
                            declarations += " {\n        using std::abs;\n        return input[0]";
                            for (int d = dim; d > 0; --d) {
                                declarations += " - abs(input[" + std::to_string(d) + "])";
                            }
                            declarations += ";\n    }\n";
                        } else {
                            declarations += ";\n";
                        }
                    }
                    bool const face = args.index == "face";
                    auto const params = args.parameters(false) + (face ? "" : ", Placement const placement");
                    declarations += "    static void " + op + "(" + params +
                        (face ? ");\n" : " = Placement::outOfPlace);\n");
                    source += "[[gnu::flatten]] void " + name + "::" + op + "(\n    " +
                        params + ") {\n" + kernelBody(dim, order, width, tensor, op, args) + "}\n\n";
                }
                declarations += "};\n\n";
            };
            emit("DgModalKernels<" + shape + ", " + degree + ">", false,
                {"trace", "lift", "legendre2Bernstein",
                    "bernstein2Legendre", "legendre2Taylor", "taylor2Legendre"});
            for (bool const lobatto : {false, true}) {
                std::string const rule = lobatto ? "gaussLobatto" : "gaussLegendre";
                emit("DgKernels<" + shape + ", Quadrature::" + rule + ", " + degree + ">",
                    lobatto, {"analyze", "synthesize", "derivative"});
            }
        }
    }
    if (!getConstant.packedDeclarations.empty()) {
        source.insert(constantsBegin, getConstant.packedDeclarations + "\n");
    }
    source.pop_back();
    return source;
}

// Produce whole moment vectors in lockstep. Only the final axis consumes
// the reflected controls directly. The earlier axes still need both signs.
std::string generateM1Line(int order, int count, bool last) {
    auto const width = std::to_string(order);
    auto const matrix = bernsteinMatrix(order);
    std::string code = "    template <typename Moment>\n    [[gnu::always_inline]] static ";
    code += last ? "void finish(auto const &emit, " : "auto expand(";
    for (int k = 0; k < count; ++k) {
        code += (k ? ", " : "") + std::string("Moment const &x") + std::to_string(k);
    }
    code += ") {\n";
    if (!last || order > 2) {
        code += "        using T = typename Moment::value_type;\n";
    }
    code += "        std::array<Moment, " + width + "> line;\n";
    indent++;
    indent++;
    std::vector<std::string> line;
    for (int k = 0; k < order; ++k) {
        line.push_back("line[" + std::to_string(k) + "][f]");
    }
    std::string body = indent + "for (size_t f = 0; f < x0.size(); ++f) {\n";
    indent++;
    for (int k = 0; k < count; ++k) {
        body += indent + line[modeSlot(k, order)] + " = x" + std::to_string(k) + "[f];\n";
    }
    body += last ? synthesizeParity(line, matrix, count) : synthesizeLine(line, matrix, count, true);
    indent--;
    body += indent + "}\n";
    if (body.find('@') != std::string::npos) {
        code += indent + "using Scalar = typename ElementType<T>::type;\n";
        code += indent + "using std::fma;\n";
    }
    code += getConstant.emit(body);
    if (last) {
        for (int i = 0; i < order / 2; ++i) {
            auto const even = "line[" + std::to_string(i) + "]";
            auto const odd = "line[" + std::to_string(order - i - 1) + "]";
            for (auto const sign : {" - ", " + "}) {
                code += indent + "{\n";
                indent++;
                code += indent + "Moment control;\n";
                code += indent + "for (size_t f = 0; f < x0.size(); ++f) {\n";
                code += indent + "    control[f] = " + even + "[f]" + sign + odd + "[f];\n";
                code += indent + "}\n";
                code += indent + "emit(control);\n";
                indent--;
                code += indent + "}\n";
            }
        }
        if (order % 2) {
            code += indent + "emit(line[" + std::to_string(order / 2) + "]);\n";
        }
    } else {
        code += indent + "return line;\n";
    }
    indent--;
    indent--;
    return code + "    }\n\n";
}

// Total-degree modes shrink to a graded suffix after each axis. Broadcast
// constant lines without duplicating their storage or reloading the input.
std::string generateM1Total(int dimensions, int order) {
    std::string code = "    static void total(std::integral_constant<int, " +
        std::to_string(dimensions) + ">, auto const &read, auto const &emit) {\n";
    using Modes = std::map<std::vector<int>, std::string>;
    Modes modes;
    for (auto const &powers : modePowers(dimensions, order)) {
        modes.emplace(powers, "read(" + std::to_string(modes.size()) + ")");
    }
    indent++;
    indent++;
    for (int axis = 0; axis < dimensions; ++axis) {
        int const remaining = dimensions - axis - 1;
        auto const id = std::to_string(axis);
        Modes next;
        for (auto const &suffix : modePowers(remaining, order)) {
            int const count = order - std::accumulate(suffix.begin(), suffix.end(), 0);
            auto powers = suffix;
            powers.insert(powers.begin(), 0);
            auto const name = "a" + id + "_" + std::to_string(next.size());
            if (count == 1) {
                if (axis == 0) {
                    code += indent + "auto const " + name + " = " + modes.at(powers) + ";\n";
                }
                next.emplace(suffix, axis == 0 ? name : modes.at(powers));
                continue;
            }
            code += indent + (remaining ? "auto const " + name + " = expand(" : "finish(emit, ");
            for (int k = 0; k < count; ++k) {
                powers.front() = k;
                code += (k ? ", " : "") + modes.at(powers);
            }
            code += ");\n";
            next.emplace(suffix, name + "[i" + id + "]");
        }
        if (remaining) {
            modes = std::move(next);
            code += indent + "for (int i" + id + " = 0; i" + id + " < " +
                std::to_string(order) + "; ++i" + id + ") {\n";
            indent++;
        }
    }
    for (int i = 1; i < dimensions; ++i) {
        indent--;
        code += indent + "}\n";
    }
    indent--;
    indent--;
    return code + "    }\n";
}

std::string generateM1Kernels() {
    variant = {"Scalar", "T", false};
    std::string code = banner + R"(#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "container_arithmetic.hpp"

namespace dg_detail {

template <int order>
struct M1Bernstein;

)";
    for (int n = 2; n <= kMaxOrder; ++n) {
        code += "template <>\nstruct M1Bernstein<" + std::to_string(n) + "> {\n";
        for (int count = 2; count <= n; ++count) {
            code += generateM1Line(n, count, false);
        }
        code += generateM1Line(n, n, true);
        for (int d = 1; d <= 4; ++d) {
            code += generateM1Total(d, n);
        }
        code += "};\n\n";
    }
    return code + "}    // namespace dg_detail\n";
}

std::string generateMinimumFile() {
    std::string source = banner + R"(#include <algorithm>
#include <cmath>
#include <experimental/simd>
#include <limits>
#include <span>

#include "dg/dg_declarations.hpp"

)";
    size_t const constantsBegin = source.size();
    getConstant.packedDeclarations.clear();
    getConstant.packedIndexes.clear();
    for (int order = 3; order <= kMaxOrder; ++order) {
        for (int dim = 1; dim <= 4; ++dim) {
            auto const args = kernelArguments("legendre2Bernstein", dim, order, order, false);
            source += "[[gnu::flatten]] " + variant.type + " DgModalKernels<" + variant.type +
                ", " + std::to_string(dim) + ", " + std::to_string(order) +
                ", Degree::total>::bernsteinMinimum(\n    " + args.inputType + " input) {\n" +
                generateBernsteinMinimum(dim, order) + "}\n\n";
        }
    }
    if (!getConstant.packedDeclarations.empty()) {
        source.insert(constantsBegin, getConstant.packedDeclarations + "\n");
    }
    source.pop_back();
    return source;
}

void generateVariants(std::filesystem::path const& root, std::string const& scalar,
    bool const packed, std::string& declarations) {
    for (bool const simd : {false, true}) {
        std::string const type = simd ? "stdx::native_simd<" + scalar + ">" : scalar;
        std::string const name = simd ? "simd_" + scalar : scalar;
        variant = {scalar, type, packed && simd};
        toFile(generateMinimumFile(), root / "src/dg" / ("dg_" + name + "_minimum.cpp"));
        for (int order = 1; order <= kMaxOrder; ++order) {
            auto const file = "dg_" + name + "_" + std::to_string(order) + ".cpp";
            toFile(generateOrder(order, declarations), root / "src/dg" / file);
        }
    }
}

int main(int argc, char* argv[]) {
    std::filesystem::path outputDir = ".";
    bool packed = false;
    for (int i = 1; i < argc; ++i) {
        std::string_view const arg(argv[i]);
        if (arg == "--output-dir" && i + 1 < argc) {
            outputDir = argv[++i];
        } else if (arg == "--packed-constants") {
            packed = true;
        } else {
            std::cerr << "usage: codegen [--output-dir path] [--packed-constants]\n";
            return 1;
        }
    }
    std::string hppCode = banner + R"(#pragma once

#include <array>
#include <type_traits>

#include "dg/dg_layout.hpp"

)";
    for (int dim = 1; dim <= 4; ++dim) {
        for (int order = 1; order <= kMaxOrder; ++order) {
            hppCode += generateModeTable(dim, order);
        }
    }
    hppCode += R"(template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre>
constexpr std::array<T, dimensions> getQuadraturePoint(int flatIndex) {
    static_assert(order >= 1 && order <= 4);
    constexpr int kWidth = order + int(rule == Quadrature::gaussLobatto);
    using Scalar = typename ElementType<T>::type;
    constexpr auto kPoints = [] {
)";
    for (auto const rule : {Quadrature::gaussLegendre, Quadrature::gaussLobatto}) {
        bool const lobatto = rule == Quadrature::gaussLobatto;
        std::string const name = lobatto ? "gaussLobatto" : "gaussLegendre";
        for (int order = 1; order <= kMaxOrder; ++order) {
            auto const points = gaussQuadrature(order + int(lobatto), rule);
            hppCode += "        if constexpr (rule == Quadrature::" + name + " && order == " +
                std::to_string(order) + ") {\n";
            for (bool const single : {true, false}) {
                std::string const scalar = single ? "float" : "double";
                hppCode += single ? "            if constexpr (std::is_same_v<Scalar, float>) {\n" :
                                    "            } else {\n";
                hppCode += "                return std::array<" + scalar + ", kWidth>{";
                for (size_t i = 0; i < points.size(); ++i) {
                    Real const x = points[i].position;
                    hppCode += (i ? ", " : "") + Variant::literal(scalar, std::abs(x) < kTiny ? 0 : x);
                }
                hppCode += "};\n";
            }
            hppCode += "            }\n        }\n";
        }
    }
    hppCode += R"(    }();
    std::array<T, dimensions> result;
    for (int d = dimensions - 1; d >= 0; --d) {
        result[d] = kPoints[flatIndex % kWidth];
        flatIndex /= kWidth;
    }
    return result;
}
)";
    toFile(hppCode, outputDir / "include/dg/dg_tables.hpp");
    std::string declarations = banner + R"(#pragma once

#include <array>
#include <cmath>
#include <experimental/simd>
#include <span>

#include "dg/dg_layout.hpp"

namespace stdx = std::experimental;

// Use inPlace for a shared prefix and outOfPlace for disjoint buffers.
// Trace and lift accept either layout without a placement argument.
template <typename T, int dimensions, int order, Degree degree>
struct DgModalKernels;

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total>
struct DgKernels;

)";
    toFile(generateM1Kernels(), outputDir / "include/dg/dg_m1_kernels.hpp");
    generateVariants(outputDir, "float", packed, declarations);
    generateVariants(outputDir, "double", packed, declarations);
    declarations.pop_back();
    toFile(declarations, outputDir / "include/dg/dg_declarations.hpp");
    return 0;
}
