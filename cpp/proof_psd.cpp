#include "proof_psd.hpp"

#include "exact.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace lotsolve::proof {
namespace {

using lotsolve::exact::cpp_int;

// Exact finite binary64 decomposition value = mantissa * 2^exponent, where
// |mantissa| <= 2^53 and exponent is in [-1074, 971].  Zero has mantissa 0.
struct BinaryValue {
    std::int64_t mantissa = 0;
    int exponent = 0;
};

BinaryValue decompose_binary64(double value) {
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const bool negative = (bits >> 63) != 0;
    const int biased_exponent = static_cast<int>((bits >> 52) & 0x7ffULL);
    const std::uint64_t fraction =
        bits & ((std::uint64_t{1} << 52) - 1);

    std::uint64_t magnitude = 0;
    int exponent = 0;
    if (biased_exponent == 0) {
        if (fraction == 0) {
            return BinaryValue{0, 0};
        }
        // Subnormal: fraction * 2^-1074.
        magnitude = fraction;
        exponent = -1074;
    } else {
        // Normal: (2^52 + fraction) * 2^(biased - 1023 - 52).
        magnitude = (std::uint64_t{1} << 52) | fraction;
        exponent = biased_exponent - 1023 - 52;
    }

    std::int64_t mantissa = static_cast<std::int64_t>(magnitude);
    if (negative) {
        mantissa = -mantissa;
    }
    return BinaryValue{mantissa, exponent};
}

// Fraction-free symmetric Bareiss/Schur elimination over exact integers.
// The active matrix at each step is a positive scalar multiple of the exact
// Schur complement of the original matrix.  A positive diagonal pivot is
// chosen by a symmetric permutation; every remaining diagonal is checked for
// negativity.  If all remaining diagonals are zero, PSD requires the entire
// remaining block to be zero.  Exact Bareiss division by the previous pivot
// keeps entries as integer minors (O(k^3) arithmetic, O(k^2) storage) instead
// of allowing unchecked or exponential growth.
bool integer_matrix_is_psd(std::size_t k, std::vector<cpp_int> matrix) {
    cpp_int previous_pivot = 1;
    std::size_t active = 0;

    while (active < k) {
        std::size_t pivot_index = k;
        for (std::size_t i = active; i < k; ++i) {
            const cpp_int& diagonal = matrix[i * k + i];
            if (diagonal < 0) {
                return false;
            }
            if (diagonal > 0 && pivot_index == k) {
                pivot_index = i;
            }
        }

        if (pivot_index == k) {
            // Every remaining diagonal is zero.  A PSD matrix cannot have a
            // nonzero off-diagonal entry in that situation.
            for (std::size_t i = active; i < k; ++i) {
                for (std::size_t j = i + 1; j < k; ++j) {
                    if (matrix[i * k + j] != 0) {
                        return false;
                    }
                }
            }
            return true;
        }

        if (pivot_index != active) {
            // Symmetric permutation of the active submatrix only.
            for (std::size_t column = active; column < k; ++column) {
                std::swap(
                    matrix[active * k + column],
                    matrix[pivot_index * k + column]);
            }
            for (std::size_t row = active; row < k; ++row) {
                std::swap(
                    matrix[row * k + active],
                    matrix[row * k + pivot_index]);
            }
        }

        const cpp_int pivot = matrix[active * k + active];
        for (std::size_t i = active + 1; i < k; ++i) {
            for (std::size_t j = i; j < k; ++j) {
                cpp_int left = pivot * matrix[i * k + j];
                cpp_int right = matrix[i * k + active] *
                                matrix[active * k + j];
                cpp_int numerator = left - right;
                cpp_int quotient = numerator / previous_pivot;
                cpp_int remainder = numerator - quotient * previous_pivot;
                if (remainder != 0) {
                    throw std::logic_error(
                        "internal error: non-exact Bareiss division");
                }
                matrix[i * k + j] = quotient;
                matrix[j * k + i] = quotient;
            }
        }
        previous_pivot = pivot;
        ++active;
    }
    return true;
}

}  // namespace

bool is_psd_exact(std::size_t k, const std::vector<double>& F_used) {
    if (k != 0 && k > std::numeric_limits<std::size_t>::max() / k) {
        throw std::invalid_argument("F_used dimension overflows k*k");
    }
    const std::size_t expected = k * k;
    if (F_used.size() != expected) {
        throw std::invalid_argument("F_used size must equal k*k");
    }

    // Validate every entry before making any PSD verdict.  NaN/Inf are
    // rejected first so the symmetry comparison below is well-defined.
    for (double value : F_used) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("F_used entries must be finite");
        }
    }
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t j = i + 1; j < k; ++j) {
            // IEEE == treats +0 and -0 as equal and all finite nonzeros
            // exactly; no epsilon is involved.
            if (F_used[i * k + j] != F_used[j * k + i]) {
                throw std::invalid_argument(
                    "F_used must be exactly symmetric");
            }
        }
    }
    if (k == 0) {
        return true;
    }

    std::vector<BinaryValue> values(expected);
    bool has_nonzero = false;
    int common_exponent = 0;
    for (std::size_t index = 0; index < expected; ++index) {
        values[index] = decompose_binary64(F_used[index]);
        if (values[index].mantissa != 0) {
            if (!has_nonzero || values[index].exponent < common_exponent) {
                common_exponent = values[index].exponent;
                has_nonzero = true;
            }
        }
    }
    if (!has_nonzero) {
        return true;
    }

    // Scale all entries by the common positive power of two 2^(-common_exp).
    // This preserves positive semidefiniteness and produces an exact integer
    // matrix; 0 entries remain zero regardless of the sign bit of -0.0.
    std::vector<cpp_int> matrix(expected);
    for (std::size_t index = 0; index < expected; ++index) {
        const BinaryValue& value = values[index];
        if (value.mantissa == 0) {
            continue;
        }
        const int shift = value.exponent - common_exponent;
        if (shift < 0) {
            throw std::logic_error("internal error: negative binary shift");
        }
        cpp_int magnitude = value.mantissa;
        if (magnitude < 0) {
            magnitude = -magnitude;
        }
        magnitude <<= static_cast<unsigned>(shift);
        if (value.mantissa < 0) {
            magnitude = -magnitude;
        }
        matrix[index] = std::move(magnitude);
    }

    return integer_matrix_is_psd(k, std::move(matrix));
}

}  // namespace lotsolve::proof
