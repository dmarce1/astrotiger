// Generate Legendre volume, derivative, trace and lift operators.
#include <algorithm>
#include <cassert>
#include <charconv>
#include <functional>
#include <iomanip>
#include <iostream>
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

struct Constants {
    std::string operator()(Real const constant) {
        // Use a temporary index until all coefficients in this kernel are known.
        auto const it = indexes_.try_emplace(constant, indexes_.size()).first;
        return "@" + std::to_string(it->second);
    }
    std::string emit(std::string_view body) {
        std::ostringstream code;
        code << std::setprecision(15) << std::scientific;
        std::vector<size_t> ranks(indexes_.size());
        size_t rank = 0;
        for (auto const& [value, index] : indexes_) {
            ranks[index] = ++rank;
            code << indent + "constexpr U k" << rank << " = U(" << value << ");\n";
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

enum class Quadrature : int { gaussLegendre, gaussLobatto };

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
        for (int k = 1; k < m; k++) {
            value *= Real(n + k) / Real(2 * k * (n - k));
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
        Real const baseWeight = Real(2) / Real(nodeCount * (nodeCount - 1));
        QuadraturePoint edgePoint = {-Real(1), baseWeight};
        results.push_back(edgePoint);
        for (int pointIndex = 1; pointIndex < nodeCount - 1; pointIndex++) {
            QuadraturePoint point;
            Real theta, rootEquationDerivative, rootEquation;
            Real newTheta = kPi * (Real(1) - Real(2 * pointIndex + 1) / Real(2) / Real(nodeCount));
            do {
                theta = newTheta;
                point.position = std::cos(theta);
                rootEquation = legendreP(nodeCount - 1, point.position, 1);
                rootEquationDerivative =
                    legendreP(nodeCount - 1, point.position, 2) * std::sin(theta);
                newTheta = theta + rootEquation / rootEquationDerivative;
            } while (Real(newTheta) != std::nextafter(Real(theta), Real(newTheta)));
            point.weight = baseWeight / sqr(legendreP(nodeCount - 1, point.position));
            results.push_back(point);
        }
        edgePoint.position = -edgePoint.position;
        results.push_back(edgePoint);
        break;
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
        code += indent + v[n] + " = " + result + ";\n";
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
         << "> {\n    static constexpr std::array<std::array<DgModePair<T>, " << lowerModes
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

Matrix traceMatrix(int D, int modeCount, int traceFace, bool inverse = false) {
    int const traceDim = traceFace >> 1;
    int const traceSign = 2 * (traceFace & 1) - 1;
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
                int sign = (from[m][traceDim] & 1) ? traceSign : 1;
                P[n][m] = sign;
            }
        }
    }
    if (inverse) {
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

template <Quadrature quadratureType = Quadrature::gaussLegendre>
Matrix transformMatrix(int dimensionCount, int modeCount, TransformDirection transformDirection,
    int transformDimension, int derivDimension = -1) {
    auto A = identityMatrix(1);
    Matrix B;
    std::vector<int> sizes;
    for (int thisDimension = dimensionCount - 1; thisDimension >= 0; thisDimension--) {
        int const nodeCount = modeCount + int(quadratureType == Quadrature::gaussLobatto);
        if (thisDimension < transformDimension) {
            A = kroneckerProduct(identityMatrix(nodeCount), A);
        } else if (thisDimension > transformDimension) {
            A = kroneckerProduct(identityMatrix(modeCount), A);
        } else /*if( thisDimension == transformDimension*/ {
            auto const transform = transformMatrix1D(transformDirection, modeCount, nodeCount,
                quadratureType, derivDimension == transformDimension);
            A = kroneckerProduct(transform, A);
        }
    }
    int const columnCount = A[0].size();
    int const rowCount = A.size();
    if (transformDirection == TransformDirection::forward) {
        auto const P1 =
            permutationMatrix(columnCount, modeCount, dimensionCount - transformDimension - 1);
        auto const P2 = permutationMatrix(rowCount, modeCount, dimensionCount - transformDimension);
        A = matrixMultiply(P2, matrixMultiply(A, matrixTranspose(P1)));
    } else {
        auto const P1 =
            permutationMatrix(columnCount, modeCount, dimensionCount - transformDimension);
        auto const P2 =
            permutationMatrix(rowCount, modeCount, dimensionCount - transformDimension - 1);
        A = matrixMultiply(P2, matrixMultiply(A, matrixTranspose(P1)));
    }
    return A;
}

std::vector<std::string> generateVariableNames(std::string const& name, int count, int offset = 0) {
    std::vector<std::string> names(count);
    for (int nameIndex = 0; nameIndex < count; nameIndex++) {
        names[nameIndex] = name + "[" + std::to_string(nameIndex + offset) + "]";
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

// Overwrite (a, b) with (a-b, a+b) without a temporary.
std::string differenceAndSum(std::string const& a, std::string const& b) {
    std::string code = indent + a + " = " + a + " - " + b + ";\n";
    code += indent + b + " = fma(U(2), " + b + ", " + a + ");\n";
    return code;
}

// Keep even modes at the left of a line, odd modes at the right. These are
// also the slots holding sums and differences after folding the Gauss pairs.
int modeSlot(int degree, int order) {
    return degree % 2 == 0 ? degree / 2 : order - 1 - degree / 2;
}

std::string slot(int i) {
    return "data[" + std::to_string(i) + "]";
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
    auto const first = std::exchange(y[0], "T const saved");
    code += matrixVectorProduct(y, weights, x);
    code += indent + first + " = saved;\n";
    indent--;
    code += indent + "}\n";
    return code;
}

std::string analyzeLine(std::vector<std::string> const& line, Matrix weights, bool fold) {
    int const order = line.size();
    std::string code;
    if (fold) {
        for (int i = 0; i < order / 2; ++i) {
            int const j = order - 1 - i;
            code += differenceAndSum(line[j], line[i]);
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

std::string synthesizeLine(std::vector<std::string> const& line, Matrix const& weights, int count) {
    int const order = line.size();
    std::string code;
    if (count == 1) {
        for (int i = 1; i < order; ++i) {
            code += indent + line[i] + " = " + line[0] + ";\n";
        }
        return code;
    }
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
        if (x.size() == 1) {
            // The constant term already occupies the first even slot.
            if (y.size() == 2) {
                code += indent + y[1] + " = " + x[0] + ";\n";
            }
        } else {
            code += parityBlock(y, block, x);
        }
    }
    // Work from the inside out so the last slot retains mode 1 until its last use.
    for (int i = order / 2 - 1; i >= 0; --i) {
        int const j = order - 1 - i;
        if (count == 4) {
            code += differenceAndSum(line[i], line[j]);
        } else {
            auto const c = getConstant(weights[j][1]);
            code += indent + line[j] + " = fma(" + c + ", " + line.back() + ", " + line[i] + ");\n";
            code += indent + line[i] + " = fma(U(2), " + line[i] + ", -" + line[j] + ");\n";
        }
    }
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
                    code += indent + "T const " + *it + " = " + dest + ";\n";
                }
            }
        }
        code += indent + "{\n";
        indent++;
        for (size_t i = 0; i < line.inputs.size(); ++i) {
            auto const& src = line.inputs[i];
            auto const assignment = "x" + std::to_string(i) + " = ";
            auto const first = line.arithmetic.find(assignment);
            if (src.empty()) {
                // A pruned mode has no input. Declare it at its first write.
                assert(first != std::string::npos);
                auto const last = line.arithmetic.rfind(assignment);
                line.arithmetic.insert(first, first == last ? "T const " : "T ");
            } else {
                code += indent + (first == std::string::npos ? "T const " : "T ") +
                    assignment + src + ";\n";
            }
        }
        code += line.arithmetic;
        for (size_t i = 0; i < line.outputs.size(); ++i) {
            if (!line.outputs[i].empty()) {
                code += indent + line.outputs[i] + " = x" + std::to_string(i) + ";\n";
            }
        }
        indent--;
        code += indent + "}\n";
    }
    return code;
}

std::string generateTransform(int dimensions, int order, bool synthesize, int derivative = -1) {
    int const limit = order - int(derivative >= 0);
    std::string const name = synthesize ? "synthesize" :
        derivative < 0                  ? "analyze" :
                                          "derivative" + std::to_string(derivative);
    // GCC can leave a call to the SIMD helper for every FMA when a translation
    // unit instantiates many orders and element types.
    std::string code =
        indent + "[[gnu::flatten]] static void " + name + "(Nodes& data) {\n";
    indent++;
    std::string body;
    if (order > 1) {
        code += indent + "using std::fma;\n";
        code += indent + "using U = typename ElementType<T>::type;\n";
        std::map<std::vector<int>, int> graded;
        for (auto const& powers : modePowers(dimensions, limit)) {
            graded.emplace(powers, graded.size());
        }
        std::vector<std::string> x;
        for (int i = 0; i < order; ++i) {
            x.push_back("x" + std::to_string(i));
        }
        // Low orders fit both inner passes in registers. At order four, give
        // each pass its own plane loop so it can reuse the weights across planes.
        bool const splitPlanes = dimensions == 3 && order == 4;
        bool const unrollPlanes = dimensions == 3 && order == 3 && !synthesize;
        // Three z-pass results per plane occupy slots outside the retained
        // y-z triangle. The y pass consumes them and leaves those slots dead.
        std::map<int, std::string> transient;
        if (unrollPlanes) {
            for (int y = 0; y < order; ++y) {
                for (int z = limit - y; z < limit; ++z) {
                    int const i = modeSlot(y, order) * order + modeSlot(z, order);
                    transient.emplace(i, "t" + std::to_string(i));
                }
            }
        }
        // At the active axis the prefix contains nodes and the suffix contains
        // modes. Each suffix defines a disjoint set of lines with the same weights.
        for (int pass = 0; pass < dimensions; ++pass) {
            int const axis = synthesize ? pass : dimensions - 1 - pass;
            int const suffix = dimensions - 1 - axis;
            bool const tile = dimensions == 3 && axis > 0;
            if (tile && (splitPlanes || axis == (synthesize ? 1 : 2))) {
                if (unrollPlanes) {
                    // Process the two endpoints before the center, which enters
                    // the final axis only after the endpoints have been paired.
                    body += indent + "#pragma GCC unroll 3\n";
                    body += indent + "for (int p = 0; p < 3; ++p) {\n";
                    indent++;
                    body += indent + "int const plane = p == 0 ? 2 : p - 1;\n";
                    for (auto const& [i, name] : transient) {
                        body += indent + "T " + name + ";\n";
                    }
                } else {
                    body += indent + "for (int plane = 0; plane < " + std::to_string(order) +
                        "; ++plane) {\n";
                    indent++;
                }
                body += indent + "auto* const row = data.data() + plane * " +
                    std::to_string(order * order) + ";\n";
            }
            std::vector<TransformLine> lines;
            int const stride = ipow(order, suffix);
            auto const matrix = transformMatrix1D(
                synthesize ? TransformDirection::backward : TransformDirection::forward, order,
                order, Quadrature::gaussLegendre, axis == derivative);
            for (auto const& powers : modePowers(suffix, limit)) {
                int offset = 0;
                int count = limit;
                Real mass = 1;
                for (int d = 0; d < suffix; ++d) {
                    offset = offset * order + modeSlot(powers[d], order);
                    count -= powers[d];
                    mass *= powers[d] + int(axis + 1 + d == derivative) + 0.5L;
                }
                Matrix weights;
                if (!synthesize) {
                    for (int k = 0; k < count; ++k) {
                        // P0' is zero. Store the P(k+1)' row in the compact degree-k slot.
                        int const degree = k + int(axis == derivative);
                        weights.push_back(matrix[degree]);
                        if (axis == 0) {
                            for (auto& value : weights.back()) {
                                value *= (degree + 0.5L) * mass;
                            }
                        }
                    }
                }
                // Keep paired rounding when only the highest row was pruned
                // in anticipation of a derivative on a subsequent pass.
                bool const fold = count > 1 || (derivative >= 0 && derivative < axis);
                for (int prefix = 0; prefix < ipow(order, axis - int(tile)); ++prefix) {
                    int const base = prefix * order * stride + offset;
                    std::vector<std::string> nodes(order), modes(order);
                    for (int i = 0; i < order; ++i) {
                        int const index = base + i * stride;
                        nodes[i] = (tile ? "row[" : "data[") + std::to_string(index) + "]";
                        if (axis == 1 && transient.contains(index)) {
                            nodes[i] = transient.at(index);
                        }
                    }
                    for (int k = 0; k < count; ++k) {
                        int const i = modeSlot(k, order);
                        if (axis == 0) {
                            auto degree = powers;
                            degree.insert(degree.begin(), k);
                            modes[i] = slot(graded.at(degree));
                        } else if (axis == 2 && transient.contains(base + i)) {
                            modes[i] = transient.at(base + i);
                        } else if (synthesize && splitPlanes && axis == 1 && k == count - 1) {
                            // This mode is constant along axis zero. Read the last plane's
                            // copy until the last iteration consumes it in place.
                            modes[i] = slot((order - 1) * order * order + base + i * stride);
                        } else {
                            modes[i] = nodes[i];
                        }
                    }
                    if (synthesize && splitPlanes && axis == 0 && count == 1) {
                        // Only the last plane needs a copy of the constant.
                        lines.push_back({{modes.front()}, {nodes.back()}, {}});
                        continue;
                    }
                    indent++;
                    auto arithmetic = synthesize ? synthesizeLine(x, matrix, count) :
                                                   analyzeLine(x, weights, fold);
                    indent--;
                    if (synthesize) {
                        nodes.swap(modes);
                    }
                    lines.push_back({std::move(nodes), std::move(modes), std::move(arithmetic)});
                }
            }
            if (axis == 1 && (unrollPlanes || (synthesize && splitPlanes))) {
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
                body += indent + "asm volatile(\"\" : \"+m\"(data));\n";
                indent--;
                body += indent + "}\n";
            }
            if (tile && (splitPlanes || axis == (synthesize ? 2 : 1))) {
                indent--;
                body += indent + "}\n";
            }
        }
    }
    code += getConstant.emit(body);
    indent--;
    code += indent + "}\n";
    return code;
}

std::string generateGaussLobattoSynthesize(int dimensionCount, int modeCount) {
    std::string hppCode;
    int nodeCount = modeCount + 1;
    int const nodeCount3d = ipow(nodeCount, dimensionCount);
    int const modeCount3d = binco(modeCount + dimensionCount - 1, dimensionCount);
    std::vector<Matrix> factors;
    std::vector<std::string> inputs, outputs;
    auto const genArray = [](std::string typeName, int count) {
        return std::string("std::array<") + typeName + ", " + std::to_string(count) + ">";
    };
    hppCode += "\n";
    inputs = decltype(inputs)();
    outputs = decltype(outputs)();
    std::string functionTag = tag(dimensionCount, modeCount);
    std::string functionName = "dgAnalyze" + functionTag;
    int inCount = modeCount3d;
    int outCount = nodeCount3d;
    factors.clear();
    functionName = "dgSynthesizeGaussLobatto" + functionTag;
    hppCode += "template <typename T>\n";
    outputs = generateVariableNames("input", inCount);
    hppCode += "std::array<T, kSquareSize<" + std::to_string(dimensionCount) + ", " +
        std::to_string(nodeCount) + ">> ";
    hppCode += functionName;
    hppCode += "(std::array<T, kTriangleSize<" + std::to_string(dimensionCount) + ", " +
        std::to_string(modeCount) + ">> const& input) {\n";
    std::string deferredCode;
    indent++;
    hppCode += indent + "using std::fma;\n";
    std::vector<int> arraySizes;
    arraySizes = std::vector<int>(1, inCount);
    factors.clear();
    for (int transformDimension = 0; transformDimension < dimensionCount; transformDimension++) {
        factors.push_back(transformMatrix<Quadrature::gaussLobatto>(
            dimensionCount, modeCount, TransformDirection::backward, transformDimension));
    }
    for (int transformDimension = 0; transformDimension < dimensionCount; transformDimension++) {
        auto const sz = factors[transformDimension].size();
        arraySizes.push_back(sz);
    }
    int bufferSize, currentSize;
    bufferSize = *(std::max_element(arraySizes.begin() + 1, arraySizes.end() - 1));
    currentSize = arraySizes[0] + arraySizes[1];
    for (int i = 0; i < dimensionCount - 2; i++) {
        currentSize -= arraySizes[i];
        currentSize += arraySizes[i + 2];
        bufferSize = std::max(bufferSize, currentSize);
    }
    hppCode += indent + "using U = typename ElementType<T>::type;\n";
    hppCode += indent + genArray("T", bufferSize) + " buffer;\n";
    int bufferOffset;
    bufferOffset = 0;
    for (int transformDimension = 0; transformDimension < dimensionCount; transformDimension++) {
        auto const& A = factors[transformDimension];
        inputs = std::move(outputs);
        if (transformDimension != (dimensionCount - 1)) {
            outputs = generateVariableNames("buffer", A.size(), bufferOffset);
            if (bufferOffset == 0) {
                bufferOffset = A.size();
            } else {
                bufferOffset = 0;
            }
        } else {
            outputs = generateVariableNames("output", outCount);
            hppCode += indent + genArray("T", A.size()) + " output;\n";
        }
        //		std::cout << functionTag << "\n";
        deferredCode += matrixVectorProduct(outputs, A, inputs);
    }
    hppCode += getConstant.emit(deferredCode);
    hppCode += indent + "return output;\n";
    indent--;
    hppCode += indent + "}\n\n";
    return hppCode;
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
std::string genTrace(int dimensions, int order, bool inverse) {
    int const volume = binco(order + dimensions - 1, dimensions);
    int const surface = binco(order + dimensions - 2, dimensions - 1);
    auto const inputs = generateVariableNames("input", inverse ? surface : volume);
    auto outputs = generateVariableNames("output", inverse ? volume : surface);
    std::string const name = inverse ? "traceInverse" : "trace";
    std::string code =
        indent + "static void " + name + "(int const face, auto const& input, auto& output) {\n";
    indent++;
    if (inverse) {
        code += indent + "using U = typename ElementType<T>::type;\n";
        std::reverse(outputs.begin(), outputs.end());
    }
    std::string body = indent + "switch (face) {\n";
    for (int face = 0; face < 2 * dimensions; ++face) {
        body += indent +
            (face + 1 == 2 * dimensions ? "default:\n" : "case " + std::to_string(face) + ":\n");
        indent++;
        auto matrix = traceMatrix(dimensions, order, face, inverse);
        // In graded order a face index never exceeds the volume index
        // contributing to it. Contract forwards or expand backwards for aliasing.
        if (inverse) {
            if (dimensions > 1) {
                matrix = matrixMultiply(matrix, massMatrix(dimensions - 1, order, false));
            }
            matrix = matrixMultiply(massMatrix(dimensions, order, true), matrix);
            std::reverse(matrix.begin(), matrix.end());
        }
        body += matrixVectorProduct(outputs, matrix, inputs);
        body += indent + "break;\n";
        indent--;
    }
    code += getConstant.emit(body);
    code += indent + "}\n";
    indent--;
    code += indent + "}\n";
    return code;
}

std::string generateKernels(int dimensions, int order) {
    std::string code = "template <typename T>\nstruct DgKernels<T, " + std::to_string(dimensions) +
        ", " + std::to_string(order) + "> {\n";
    indent++;
    code +=
        indent + "using Nodes = std::array<T, " + std::to_string(ipow(order, dimensions)) + ">;\n";
    code += generateTransform(dimensions, order, false);
    code += generateTransform(dimensions, order, true);
    for (int axis = 0; axis < dimensions; ++axis) {
        code += generateTransform(dimensions, order, false, axis);
    }
    code += indent + "static void derivative(int const axis, Nodes& data) {\n";
    indent++;
    code += indent + "switch (axis) {\n";
    for (int axis = 0; axis < dimensions; ++axis) {
        auto const i = std::to_string(axis);
        code += indent + (axis + 1 == dimensions ? "default" : "case " + i) +
            ": return derivative" + i + "(data);\n";
    }
    code += indent + "}\n";
    indent--;
    code += indent + "}\n";
    code += genTrace(dimensions, order, false);
    code += genTrace(dimensions, order, true);
    indent--;
    return code + "};\n\n";
}

int main(int argc, char* argv[]) {
    std::filesystem::path outputDir = "generated_source";
    if (argc == 3 && std::string(argv[1]) == "--output-dir") {
        outputDir = argv[2];
    } else if (argc != 1) {
        std::cerr << "usage: codegen [--output-dir path]\n";
        return 1;
    }
    std::string hppCode;
    hppCode += "// Generated Legendre DG operators. Edit src/codegen.cpp to regenerate.\n";
    hppCode += "#pragma once\n";
    hppCode += "\n";
    hppCode += "#include <algorithm>\n#include <array>\n#include <cmath>\n\n";
    hppCode += "#include \"util.hpp\"\n\n";
    hppCode += "enum class Quadrature : int {\n";
    hppCode += "    gaussLegendre, gaussLobatto\n";
    hppCode += "};\n";
    hppCode += "\n";
    hppCode += indent + "template <int dimensions, int order>\n";
    hppCode +=
        indent + "constexpr int kTriangleSize = binco(order + dimensions - 1, dimensions);\n";
    hppCode += indent + "\n";
    hppCode += indent + "template <int dimensions, int order>\n";
    hppCode += indent + "constexpr int kSquareSize = ipow(order, dimensions);\n";
    hppCode += indent + "\n";
    hppCode += R"(
template <typename T>
struct DgModePair {
    int high;
    T slopeFactor;
};

template <typename T, int dimensions, int order>
struct DgModeTable;

template <typename T, int dimensions, int order>
struct DgKernels;

)";
    // The generated parity products support up to two rows per block.
    int const maxOrder = 4;
    for (int dim = 1; dim <= 3; ++dim) {
        for (int order = 1; order <= maxOrder; ++order) {
            hppCode += generateModeTable(dim, order);
            hppCode += generateKernels(dim, order);
        }
    }
    hppCode += R"(
template <typename T, int dimensions, int order>
auto& dgAnalyzeInPlace(std::array<T, kSquareSize<dimensions, order>>& data) {
    if constexpr (dimensions > 0) {
        DgKernels<T, dimensions, order>::analyze(data);
    }
    return data;
}

template <typename T, int dimensions, int order>
auto& dgAnalyzeDerivativeInPlace(int const axis, std::array<T, kSquareSize<dimensions, order>>& data) {
    DgKernels<T, dimensions, order>::derivative(axis, data);
    return data;
}

template <typename T, int dimensions, int order>
auto& dgSynthesizeInPlace(std::array<T, kSquareSize<dimensions, order>>& data) {
    if constexpr (dimensions > 0) {
        DgKernels<T, dimensions, order>::synthesize(data);
    }
    return data;
}

template <typename T, int dimensions, int order>
auto& dgTraceInPlace(int const face, std::array<T, kTriangleSize<dimensions, order>>& data) {
    DgKernels<T, dimensions, order>::trace(face, data, data);
    return data;
}

template <typename T, int dimensions, int order>
auto& dgTraceInverseInPlace(int const face, std::array<T, kTriangleSize<dimensions, order>>& data) {
    DgKernels<T, dimensions, order>::traceInverse(face, data, data);
    return data;
}

template <typename T, int dimensions, int order>
auto dgAnalyze(std::array<T, kSquareSize<dimensions, order>> const& input) {
    if constexpr (dimensions == 0) {
        return input;
    } else {
        auto data = input;
        dgAnalyzeInPlace<T, dimensions, order>(data);
        std::array<T, kTriangleSize<dimensions, order>> output;
        std::copy_n(data.begin(), output.size(), output.begin());
        return output;
    }
}

template <typename T, int dimensions, int order>
auto dgAnalyzeDerivative(int const axis, std::array<T, kSquareSize<dimensions, order>> const& input) {
    std::array<T, kTriangleSize<dimensions, order - 1>> output;
    if constexpr (order > 1) {
        auto data = input;
        dgAnalyzeDerivativeInPlace<T, dimensions, order>(axis, data);
        std::copy_n(data.begin(), output.size(), output.begin());
    }
    return output;
}

template <typename T, int dimensions, int order>
auto dgSynthesize(std::array<T, kTriangleSize<dimensions, order>> const& input) {
    std::array<T, kSquareSize<dimensions, order>> output;
    std::copy(input.begin(), input.end(), output.begin());
    dgSynthesizeInPlace<T, dimensions, order>(output);
    return output;
}

template <typename T, int dimensions, int order>
auto dgTrace(int const face, std::array<T, kTriangleSize<dimensions, order>> const& input) {
    std::array<T, kTriangleSize<dimensions - 1, order>> output;
    DgKernels<T, dimensions, order>::trace(face, input, output);
    return output;
}

template <typename T, int dimensions, int order>
auto dgTraceInverse(int const face, std::array<T, kTriangleSize<dimensions - 1, order>> const& input) {
    std::array<T, kTriangleSize<dimensions, order>> output;
    DgKernels<T, dimensions, order>::traceInverse(face, input, output);
    return output;
}

)";
    hppCode += indent + "template <typename T, int dimensions, int order>\n";
    hppCode += "std::array<T, dimensions> getQuadraturePoint(int const flatIndex) {\n";
    indent++;
    for (int dim = 1; dim <= 3; dim++) {
        if (dim == 1) {
            hppCode += std::string(indent);
        }
        hppCode += "if constexpr (dimensions == " + std::to_string(dim) + ") {\n";
        indent++;
        for (int order = 1; order <= 4; order++) {
            if (order == 1) {
                hppCode += std::string(indent);
            }
            auto Q = gaussQuadrature(order, Quadrature::gaussLegendre);
            hppCode += "if constexpr (order == " + std::to_string(order) + ") {\n";
            indent++;
            bool first = true;
            hppCode += indent +
                "constexpr std::array<std::array<T, dimensions>, kSquareSize<dimensions, order>> "
                "kPoints{{\n";
            indent++;
            hppCode += std::string(indent);
            int cnt = 0;
            for (int iii = 0; iii < ipow(order, dim); iii++) {
                std::vector<int> I;
                int k = iii;
                for (int d = 0; d < dim; d++) {
                    I.push_back(k % order);
                    k /= order;
                }
                std::reverse(I.begin(), I.end());
                if (first) {
                    first = false;
                } else {
                    hppCode += ", ";
                }
                if (cnt == 1) {
                    hppCode += "\n" + std::string(indent);
                    cnt = 0;
                }
                hppCode += "{";
                for (int d = 0; d < dim; d++) {
                    char* ptr;
                    if (std::abs(Q[I[d]].position) < 1e-14) {
                        Q[I[d]].position = 0.0L;
                    }
                    if (asprintf(&ptr, "T(%24.17Le)", Real(Q[I[d]].position)) == 0) {
                        assert(false);
                    }
                    hppCode += ptr;
                    free(ptr);
                    if (d + 1 < dim) {
                        hppCode += ", ";
                    }
                }
                hppCode += "}";
                cnt++;
            }
            indent--;
            hppCode += "\n" + std::string(indent) + "}};\n";
            hppCode += indent + "return kPoints[flatIndex];\n";
            indent--;
            hppCode += indent + "}";
            if (order < 4) {
                hppCode += " else ";
            } else {
                hppCode += "\n";
            }
        }
        indent--;
        hppCode += indent + "}";
        if (dim < 3) {
            hppCode += " else ";
        } else {
            hppCode += "\n";
        }
    }
    indent--;
    hppCode += indent + "}\n";
    hppCode += "\n";

    toFile(hppCode, outputDir / "dg_transforms.hpp");
    return 0;
}
