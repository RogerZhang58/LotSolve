#pragma once

#include <cstddef>
#include <vector>

namespace lotsolve::proof {

// Exact positive-semidefiniteness test for the prepared factor covariance
// matrix F_used under proof model ashare-decimal-fp64-v1.
//
// Each entry is interpreted as the exact finite IEEE-754 binary64 value
// (including subnormals and signed zero), not as a decimal literal, and is
// treated as an exact dyadic rational.  The input must be a finite symmetric
// k x k row-major matrix.  +0.0 and -0.0 are equal.
//
// Returns true iff the exact matrix is positive semidefinite.  Returns false
// if it has a negative direction.  Throws std::invalid_argument before making
// a verdict when k*k overflows, the shape is wrong, any entry is NaN/Inf, or
// any off-diagonal pair differs (even by one ULP).
//
// This is only the PSD prerequisite.  It does not construct a certificate or
// witness, apply psd_shift, repair the matrix, or communicate a solver result.
bool is_psd_exact(std::size_t k, const std::vector<double>& F_used);

}  // namespace lotsolve::proof
