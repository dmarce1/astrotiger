// Generate Legendre volume, derivative, trace and lift operators.
#include <algorithm>
#include <cassert>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <numeric>
#include <regex>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "definitions.hpp"
#include "indent.hpp"
#include "util.hpp"

int elementCount(std::string const& input, std::string const& arrayName) {
    std::regex accessRegex(R"(\b)" + arrayName + R"(\[(\d+)\])");

    std::set<int> usedIndices;
    std::istringstream iss(input);
    std::string line;
    std::vector<std::string> lines;

    while (std::getline(iss, line)) {
        lines.push_back(line);
        if (line.find(arrayName + "[") != std::string::npos &&
            line.find("std::array") == std::string::npos) {
            for (std::sregex_iterator it(line.begin(), line.end(), accessRegex), end; it != end;
                ++it) {
                usedIndices.insert(std::stoi((*it)[1]));
            }
        }
    }
    return usedIndices.size();
}

std::string renumberArrayIndices(std::string const& input, std::string const& arrayName) {
    std::regex accessRegex(R"(\b)" + arrayName + R"(\[(\d+)\])");

    std::set<int> usedIndices;
    std::istringstream iss(input);
    std::string line;
    std::vector<std::string> lines;

    while (std::getline(iss, line)) {
        lines.push_back(line);
        if (line.find(arrayName + "[") != std::string::npos &&
            line.find("std::array") == std::string::npos) {
            for (std::sregex_iterator it(line.begin(), line.end(), accessRegex), end; it != end;
                ++it) {
                usedIndices.insert(std::stoi((*it)[1]));
            }
        }
    }

    // Step 2: build remapping table
    std::map<int, int> remap;
    int newIndex = 0;
    for (int oldIndex : usedIndices) {
        remap[oldIndex] = newIndex++;
    }

    // Step 3: apply substitution manually
    std::ostringstream result;
    for (auto const& l : lines) {
        if (l.find(arrayName + "[") != std::string::npos &&
            l.find("std::array") == std::string::npos) {
            std::string rebuilt;
            std::sregex_iterator it(l.begin(), l.end(), accessRegex), end;
            size_t lastPos = 0;

            for (; it != end; ++it) {
                rebuilt.append(l.begin() + lastPos, (*it)[0].first);
                int oldIdx = std::stoi((*it)[1].str());
                rebuilt.append(arrayName + "[" + std::to_string(remap[oldIdx]) + "]");
                lastPos = (*it)[0].second - l.begin();
            }

            rebuilt.append(l.begin() + lastPos, l.end());
            result << rebuilt << '\n';
        } else {
            result << l << '\n';
        }
    }

    return result.str();
}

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
    Constants(std::string const& name = "C")
      : name_(name) {
        setType("T");
    }
    std::string operator()(Real constant) {
        auto iterator = indexes_.find(constant);
        if (iterator == indexes_.end()) {
            indexes_.insert(std::make_pair(constant, nextIndex_++));
            iterator = indexes_.find(constant);
            values_.push_back(constant);
        }
        return name_ + std::to_string(iterator->second);
    }
    std::string getCode() const {
        std::ostringstream code;
        std::ostringstream line;
        for (size_t i = 0; i < values_.size(); i++) {
            code << indent + "static U const " + name_ + std::to_string(i) + " = ";
            code << "U(" << std::setprecision(15) << std::scientific << values_[i] << ");\n";
        }
        return code.str();
    }
    void reset() {
        *this = Constants{};
    }
    void setType(std::string type) {
        type_ = type;
    }

private:
    struct LessThan {
        bool operator()(Real a, Real b) const {
            return b - a > kTiny;
        }
    };
    std::map<Real, int, LessThan> indexes_;
    std::vector<Real> values_;
    std::string type_;
    std::string name_ = "C";
    int nextIndex_ = 0;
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

Matrix permutationMatrix(int N, int modeCount, int triIndexCount) {
    std::vector<int> ones(N, -1);
    int M = 0;
    for (int targetDeg = 0; targetDeg < modeCount; targetDeg++) {
        for (int i = 0; i < N; i++) {
            int deg = 0;
            int k = i;
            for (int j = 0; j < triIndexCount; j++) {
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

Matrix traceMatrix(int D, int modeCount, int traceFace, bool inverse = false) {
    int const traceDim = traceFace >> 1;
    int const traceSign = 2 * (traceFace & 1) - 1;
    std::vector<std::vector<int>> from, to;
    size_t bigSize = binco(modeCount + D - 1, D);
    size_t smallSize = binco(modeCount + D - 2, D - 1);
    for (int targetDeg = 0; targetDeg < modeCount; targetDeg++) {
        for (int i = 0; i < ipow(modeCount, D); i++) {
            int deg = 0;
            int k = i;
            std::vector<int> indices(D);
            for (int j = 0; j < D; j++) {
                indices[D - j - 1] = k % modeCount;
                deg += k % modeCount;
                k /= modeCount;
            }
            if (deg == targetDeg) {
                from.push_back(indices);
            }
        }
        for (int i = 0; i < ipow(modeCount, D - 1); i++) {
            int deg = 0;
            int k = i;
            std::vector<int> indices(D - 1);
            for (int j = 0; j < D - 1; j++) {
                indices[D - j - 2] = k % modeCount;
                deg += k % modeCount;
                k /= modeCount;
            }
            if (deg == targetDeg) {
                to.push_back(indices);
            }
        }
    }
    // printf("%i %i\n", to.size(), smallSize);
    assert(to.size() == smallSize);
    assert(from.size() == bigSize);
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

std::string fmaDeclarations() {
    return indent + "using std::fma;\n" + (indent + "using math::fma;\n");
}

std::string batchDispatch(std::string const& functionName, int outputSize) {
    std::string code = "#if __has_include(<experimental/simd>)\n";
    code += indent + "if constexpr (std::is_same_v<T, std::valarray<double>> || "
                     "std::is_same_v<T, std::valarray<float>>) {\n";
    // Keep SIMD FMA helpers inline even in the largest generated kernels.
    code += indent + "    return dg_detail::transformBatch<" + std::to_string(outputSize) +
        ">(input, [] [[gnu::flatten]] (auto const& x) { return " + functionName + "(x); });\n";
    code += indent + "}\n";
    code += "#endif\n";
    return code;
}

// Overwrite (a, b) with (a-b, a+b) without a temporary.
std::string differenceAndSum(std::string const& a, std::string const& b) {
    std::string code = indent + a + " = " + a + " - " + b + ";\n";
    code += indent + b + " = fma(U(2), " + b + ", " + a + ");\n";
    return code;
}

enum class ParityStage { analyzeInput, analyzeBuffer, synthesize };

std::string parityProduct(std::vector<std::string>& outputs, Matrix const& A,
    std::vector<std::string> const& inputs, int order, ParityStage stage) {
    // Rows on a line share their first nonzero column after total-degree packing.
    // This is the first Gauss node in analysis and the constant mode in synthesis.
    std::map<size_t, std::vector<size_t>> lines;
    for (size_t row = 0; row < A.size(); ++row) {
        auto const first = std::find_if(A[row].begin(), A[row].end(),
            [](Real value) { return std::abs(value) >= kTiny; });
        size_t const column = first - A[row].begin();
        if (first == A[row].end() || inputs[column].empty()) {
            outputs[row].clear();
        } else {
            lines[column].push_back(row);
        }
    }

    std::string code;
    for (auto const& [first, rows] : lines) {
        std::vector<size_t> columns;
        for (size_t i = first; i < inputs.size(); ++i) {
            if (std::abs(A[rows.front()][i]) >= kTiny) {
                columns.push_back(i);
            }
        }
        assert(int(stage == ParityStage::synthesize ? rows.size() : columns.size()) == order);
        std::vector<std::string> x, y;
        for (auto i : columns) {
            x.push_back(inputs[i]);
        }
        auto weights = createMatrix(rows.size(), columns.size());
        for (size_t r = 0; r < rows.size(); ++r) {
            y.push_back(outputs[rows[r]]);
            for (size_t i = 0; i < columns.size(); ++i) {
                weights[r][i] = A[rows[r]][columns[i]];
            }
        }

        std::string combine;
        if (stage == ParityStage::synthesize) {
            // Keep copies and single FMAs on short lines. Otherwise store the even
            // and odd contributions in the slots for -x and +x, respectively.
            if (x.size() > 2) {
                for (int i = 0; i < order / 2; ++i) {
                    int const j = order - 1 - i;
                    for (size_t k = 0; k < x.size(); ++k) {
                        weights[k % 2 == 0 ? j : i][k] = 0;
                    }
                    if (x.size() == 3) {
                        // A single odd term can be fused directly into both results.
                        auto const c = getConstant(weights[j][1]);
                        combine += indent + y[j] + " = fma(" + c + ", " + x[1] + ", " + y[i] + ");\n";
                        combine += indent + y[i] + " = fma(-" + c + ", " + x[1] + ", " + y[i] + ");\n";
                        y[j].clear();
                    } else {
                        combine += differenceAndSum(y[i], y[j]);
                    }
                }
            }
        } else if (rows.size() > 2) {
            bool const firstStage = stage == ParityStage::analyzeInput;
            for (int i = 0; i < order / 2; ++i) {
                int const j = order - 1 - i;
                auto const even = firstStage ? "parity[" + std::to_string(i) + "]" : x[i];
                auto const odd = firstStage ? "parity[" + std::to_string(j) + "]" : x[j];
                if (firstStage) {
                    code += indent + even + " = " + x[i] + " + " + x[j] + ";\n";
                    code += indent + odd + " = " + x[j] + " - " + x[i] + ";\n";
                } else {
                    code += differenceAndSum(odd, even);
                }
                x[i] = even;
                x[j] = odd;
                for (size_t r = 0; r < rows.size(); ++r) {
                    // The first active row is even, including the derivative of P1.
                    weights[r][i] = weights[r][j];
                    weights[r][r % 2 == 0 ? j : i] = 0;
                }
            }
        }
        code += matrixVectorProduct(y, weights, x);
        code += combine;
    }
    return code;
}

std::string generateAnalyze(int dimCount, int modeCount, int derivDim = -1) {
    std::string hppCode;
    int nodeCount = modeCount;
    int const nodeCount3d = ipow(nodeCount, dimCount);
    int const modeCount3d = binco(modeCount + dimCount - 1, dimCount);
    std::vector<Matrix> factors;
    std::vector<std::string> inputs, outputs;
    auto const genArray = [](std::string typeName, int count) {
        return std::string("std::array<") + typeName + ", " + std::to_string(count) + ">";
    };
    hppCode += "\n";
    inputs = decltype(inputs)();
    outputs = decltype(outputs)();
    std::string functionTag = tag(dimCount, modeCount);
    std::string functionName = "dgAnalyze" +
        ((derivDim >= 0) ? (std::string("Deriv") + std::to_string(derivDim)) : std::string("")) +
        functionTag;
    int inCount = nodeCount3d;
    int outCount = modeCount3d;
    factors.clear();
    hppCode += "template <typename T>\n";
    outputs = generateVariableNames("input", inCount);
    hppCode += "std::array<T, kTriangleSize<" + std::to_string(dimCount) + ", " +
        std::to_string(modeCount - int(derivDim >= 0)) + ">> ";
    hppCode += functionName;
    hppCode += "(std::array<T, kSquareSize<" + std::to_string(dimCount) + ", " +
        std::to_string(modeCount) + ">> const& input) {\n";
    std::string deferredCode;
    std::vector<int> arraySizes;
    arraySizes = std::vector<int>(1, inCount);
    factors.clear();

    for (int dim = 0; dim < dimCount; dim++) {
        factors.push_back(transformMatrix(dimCount, modeCount, TransformDirection::forward, dim,
            (dim == derivDim) ? derivDim : -1));
    }
    factors[0] = matrixMultiply(massMatrix(dimCount, modeCount, true), factors[0]);
    std::reverse(factors.begin(), factors.end());
    // factors.push_back(massMatrix(dimCount, modeCount, true));
    for (int dim = 0; dim < dimCount; dim++) {
        auto const sz = factors[dim].size();
        arraySizes.push_back(sz);
    }
    indent++;
    hppCode += fmaDeclarations();
    if (!((modeCount == 1) &&
            ((derivDim + 1 == dimCount) || ((dimCount == 1) && (derivDim < 0))))) {
        hppCode += indent + "using U = typename ElementType<T>::type;\n";
    }
    // The last axis is transformed first. Differentiating it removes the constant row.
    bool const reuseParity = modeCount - int(derivDim == dimCount - 1) > 2;
    int bufferOffset = 0;
    for (int dim = 0; dim < dimCount; dim++) {
        auto const& A = factors[dim];
        inputs = std::move(outputs);
        if (dim + 1 != dimCount) {
            outputs = generateVariableNames("buffer", A.size(), bufferOffset);
            if (bufferOffset == 0) {
                bufferOffset = A.size();
            } else {
                bufferOffset = 0;
            }
        } else {
            outputs = generateVariableNames("output", outCount);
        }
        auto const stage = dim == 0 ? ParityStage::analyzeInput : ParityStage::analyzeBuffer;
        deferredCode += reuseParity ? parityProduct(outputs, A, inputs, modeCount, stage)
                                    : matrixVectorProduct(outputs, A, inputs);
    }

    if (derivDim >= 0) {
        deferredCode = renumberArrayIndices(deferredCode, "buffer");
        deferredCode = renumberArrayIndices(deferredCode, "output");
    }
    int const bufferSize = elementCount(deferredCode, "buffer");
    int const outputSize = elementCount(deferredCode, "output");
    if (reuseParity) {
        hppCode += batchDispatch(functionName, outputSize);
    }
    hppCode += getConstant.getCode();
    getConstant.reset();
    if (bufferSize) {
        hppCode += indent + genArray("T", bufferSize) + " buffer;\n";
    }
    hppCode += indent + genArray("T", outputSize) + " output;\n";
    if (reuseParity) {
        if (dimCount > 1) {
            hppCode += indent + "auto& parity = output;\n";
        } else {
            hppCode += indent + genArray("T", modeCount) + " parity;\n";
        }
    }
    hppCode += deferredCode;
    deferredCode.clear();
    hppCode += indent + "return output;\n";
    indent--;
    hppCode += indent + "}\n\n";
    return hppCode;
}

std::string generateSynthesize(int dimensionCount, int modeCount) {
    std::string hppCode;
    int nodeCount = modeCount;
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
    int outCount = nodeCount3d;
    int inCount = modeCount3d;
    factors.clear();
    functionName = "dgSynthesize" + functionTag;
    hppCode += "template <typename T>\n";
    outputs = generateVariableNames("input", inCount);
    hppCode += "std::array<T, kSquareSize<" + std::to_string(dimensionCount) + ", " +
        std::to_string(modeCount) + ">> ";
    hppCode += functionName;
    hppCode += "(std::array<T, kTriangleSize<" + std::to_string(dimensionCount) + ", " +
        std::to_string(modeCount) + ">> const& input) {\n";
    std::string deferredCode;
    indent++;
    hppCode += fmaDeclarations();
    std::vector<int> arraySizes;
    arraySizes = std::vector<int>(1, inCount);
    factors.clear();
    for (int transformDimension = 0; transformDimension < dimensionCount; transformDimension++) {
        factors.push_back(transformMatrix(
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
    if (modeCount > 1) {
        hppCode += indent + "using U = typename ElementType<T>::type;\n";
    }
    if (modeCount > 2) {
        hppCode += batchDispatch(functionName, outCount);
    }
    if (dimensionCount > 1) {
        hppCode += indent + genArray("T", bufferSize) + " buffer;\n";
    }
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
        deferredCode += modeCount > 2
            ? parityProduct(outputs, A, inputs, modeCount, ParityStage::synthesize)
            : matrixVectorProduct(outputs, A, inputs);
    }
    hppCode += std::string(getConstant.getCode());
    getConstant.reset();
    hppCode += deferredCode;
    deferredCode.clear();
    hppCode += indent + "return output;\n";
    indent--;
    hppCode += indent + "}\n\n";
    return hppCode;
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
    hppCode += fmaDeclarations();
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
    hppCode += std::string(getConstant.getCode());
    getConstant.reset();
    hppCode += deferredCode;
    deferredCode.clear();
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
    code1 += fmaDeclarations();
    code1 += indent + "using U = typename ElementType<T>::type;\n";
    code2 += indent + arrayType + " output;\n";
    auto A = massMatrix(dimensionCount, modeCount, true);
    code2 += matrixVectorProduct(outputs, A, inputs);
    hppCode += code1 + std::string(getConstant.getCode()) + code2;
    getConstant.reset();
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
    code1 += "(int dimension, " + arrayType + " const& input) {\n";
    indent++;
    code1 += fmaDeclarations();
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
    hppCode += code1 + std::string(getConstant.getCode()) + code2;

    getConstant.reset();
    hppCode += indent + "return output;\n";
    indent--;
    hppCode += "}\n";
    return hppCode;
}
// Matrix traceMatrix(int D, int modeCount, int traceDim, bool inverse = false) {

std::string genTrace(int dimensionCount, int modeCount, bool inverse) {
    std::string hppCode, code1, code2;
    int size1 = binco(modeCount + dimensionCount - 1, dimensionCount);
    int size2 = binco(modeCount + dimensionCount - 2, dimensionCount - 1);
    if (inverse) {
        std::swap(size1, size2);
    }
    std::string arrayType2 = "std::array<T, kTriangleSize<" +
        std::to_string(dimensionCount - int(inverse)) + ", " + std::to_string(modeCount) + ">>";
    std::string arrayType1 = "std::array<T, kTriangleSize<" +
        std::to_string(dimensionCount + int(inverse) - 1) + ", " + std::to_string(modeCount) + ">>";
    code1 += "\ntemplate <typename T>\n";
    auto inputs = generateVariableNames("input", size1);
    auto outputs = generateVariableNames("output", size2);
    code1 += indent + arrayType1 + " ";
    code1 += "dgTrace" + std::string(inverse ? "Inverse" : "");
    code1 += tag(dimensionCount, modeCount);
    code1 += "(int face, " + arrayType2 + " const& input) {\n";
    indent++;
    code1 += fmaDeclarations();
    code2 += indent + arrayType1 + " output;\n";
    code2 += std::string(indent);
    for (int face = 0; face < 2 * dimensionCount; face++) {
        if (face == 2 * dimensionCount - 1) {
            code2 += "/*";
        }
        code2 += "if(face == " + std::to_string(face) + ")";
        if (face == 2 * dimensionCount - 1) {
            code2 += "*/";
        }
        code2 += " {\n";
        indent++;
        Matrix A;
        if (inverse) {
            auto Tr = traceMatrix(dimensionCount, modeCount, face, inverse);
            auto const Mhi = massMatrix(dimensionCount, modeCount, true);
            auto const Mlo = massMatrix(dimensionCount - 1, modeCount, false);
            A = (dimensionCount > 1) ? matrixMultiply(Tr, Mlo) : Tr;
            A = matrixMultiply(Mhi, A);
        } else {
            A = traceMatrix(dimensionCount, modeCount, face, inverse);
        }
        code2 += matrixVectorProduct(outputs, A, inputs);
        indent--;
        code2 += indent + "}";
        if (face + 1 < 2 * dimensionCount) {
            code2 += " else ";
        } else {
            code2 += "\n";
        }
    }
    if (inverse) {
        code1 += indent + "using U = typename ElementType<T>::type;\n";
    }
    hppCode += code1 + std::string(getConstant.getCode()) + code2;
    getConstant.reset();
    hppCode += indent + "return output;\n";
    indent--;
    hppCode += "}\n";
    return hppCode;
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
    hppCode += "#include <array>\n#include <cmath>\n\n";
    hppCode += "#include \"dg_batch.hpp\"\n";
    hppCode += "#include \"tri_index.hpp\"\n\n";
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
    int const maxOrder = 4;
    for (int dim = 1; dim <= 3; dim++) {
        for (int order = 1; order <= maxOrder; order++) {
            hppCode += generateAnalyze(dim, order);
            for (int derivDim = 0; derivDim < dim; derivDim++) {
                hppCode += generateAnalyze(dim, order, derivDim);
            }
            hppCode += generateSynthesize(dim, order);
            //	hppCode += genMassMatrix(dim, order);
            // hppCode += genStiffnessMatrix(dim, order);
            hppCode += genTrace(dim, order, false);
            hppCode += genTrace(dim, order, true);
            //			hppCode += generateGaussLobattoSynthesize(dim, order);
        }
    }
    for (int iter = 0; iter <= 6; iter++) {
        if (iter == 2) {
            continue;
        }
        if (iter == 3) {
            continue;
        }
        hppCode += indent + "\n";
        //		if (iter == 1) {
        //			hppCode += indent + "template <typename T, int dimensions, int order, Quadrature
        // Q = Quadrature::gaussLegendre>\n"; 		} else {
        hppCode += indent + "template <typename T, int dimensions, int order>\n";
        //		}
        hppCode += std::string(indent);
        std::string fname, varname;
        if (iter == 0) {
            fname = "dgAnalyze";
            hppCode += "auto " + fname +
                "(std::array<T, kSquareSize<dimensions, order>> const& input) {\n";
        } else if (iter == 1) {
            fname = "dgSynthesize";
            hppCode += "auto " + fname +
                "(std::array<T, kTriangleSize<dimensions, order>> const& input) {\n";
        } else if (iter == 2) {
            fname = "dgMassInverse";
            hppCode += "auto " + fname +
                "(std::array<T, kTriangleSize<dimensions, order>> const& input) {\n";
        } else if (iter == 3) {
            fname = "dgStiffness";
            varname = "dimension, ";
            hppCode += "auto " + fname +
                "(int dimension, std::array<T, kTriangleSize<dimensions, order>> const& input) {\n";
        } else if (iter == 4) {
            varname = "face, ";
            fname = "dgTrace";
            hppCode += "auto " + fname +
                "(int face, std::array<T, kTriangleSize<dimensions, order>> const& input) {\n";
        } else if (iter == 5) {
            varname = "face, ";
            fname = "dgTraceInverse";
            hppCode += "auto " + fname +
                "(int face, std::array<T, kTriangleSize<dimensions - 1, order>> const& input) {\n";
        } else if (iter == 6) {
            varname = "dim, ";
            fname = "dgAnalyzeDerivative";
            hppCode += "auto " + fname +
                "(int dim, std::array<T, kSquareSize<dimensions, order>> const& input) {\n";
        }
        indent++;
        hppCode += fmaDeclarations();
        if (iter == 0 || iter == 1) {
            // A one-dimensional element has one scalar on each point face.
            hppCode += indent + "if constexpr (dimensions == 0) { return input; }\n";
        }
        for (int dim = 1; dim <= 3; dim++) {
            if (dim == 1) {
                hppCode += std::string(indent);
            }
            hppCode += "if constexpr (dimensions == " + std::to_string(dim) + ") {\n";
            indent++;
            for (int order = 1; order <= maxOrder; order++) {
                if (order == 1) {
                    hppCode += std::string(indent);
                }
                hppCode += "if constexpr (order == " + std::to_string(order) + ") {\n";
                indent++;
                if (iter == 6) {
                    if (dim > 1) {
                        hppCode += indent + "switch (dim) {\n";
                        for (int dim2 = 0; dim2 < dim; dim2++) {
                            if (dim2 != dim - 1) {
                                hppCode += indent + "case " + std::to_string(dim2) + ":\n";
                            } else {
                                hppCode += indent + "default:\n";
                            }
                            indent++;
                            hppCode += indent + "return dgAnalyzeDeriv" + std::to_string(dim2) +
                                tag(dim, order) + "(input);\n";
                            indent--;
                        }
                        hppCode += indent + "}\n";
                    } else {
                        hppCode +=
                            indent + "return dgAnalyzeDeriv0" + tag(dim, order) + "(input);\n";
                    }
                } else {
                    hppCode +=
                        indent + "return " + fname + tag(dim, order) + "(" + varname + "input);\n";
                }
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
    }
    hppCode += "\n";
    hppCode += indent + "template <typename T, int dimensions, int order>\n";
    hppCode += "std::array<T, dimensions> getQuadraturePoint(int flatIndex) {\n";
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

    hppCode += R"(
template <int dimensions, int order>
constexpr std::array<int, dimensions> flatToTriangular(int flatIndex) {
    constexpr auto kModes = createTriIndexMap<dimensions, order>();
    std::array<int, dimensions> result{};
    for (int d = 0; d < dimensions; ++d) {
        result[d] = kModes[flatIndex][d];
    }
    return result;
}

template <int dimensions, int order>
constexpr int triangularToFlat(std::array<int, dimensions> const& powers) {
    return TriIndex<order, dimensions>(powers);
}
)";
    toFile(hppCode, outputDir / "dg_transforms.hpp");
    getConstant.reset();
    return 0;
}
