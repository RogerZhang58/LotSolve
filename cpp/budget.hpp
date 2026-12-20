#pragma once

#include <cstdint>
#include <exception>
#include <functional>
#include <vector>

namespace lotsolve::budget {

// Result of the P2 linear relaxation budget subproblem (plan sections 5.2/6.4).
//
// The input describes R nonempty CSR rows of states.  Row r owns flattened
// global indices [offsets[r], offsets[r+1]); within a row, weights are strictly
// increasing and nonnegative.  `score` is the already-shifted per-state score
// (a - kappa*h - risk_price_i * w), so no risk or fee term is recomputed here.
//
// The oracle maximizes the sum of per-row mixed scores
//
//     sum_r sum_j score[r,j] * x[r,j]
//
// subject to per-row convex combinations (x[r,j] >= 0, sum_j x[r,j] = 1) and
//
//     lower <= sum_r sum_j w[r,j] * x[r,j] <= upper.
//
// On success, left/right/right_fraction have one entry per CSR row (size
// offsets.size() - 1).  For row r the returned mixture places weight
// (1 - right_fraction[r]) on global state left[r] and right_fraction[r] on
// global state right[r].  The two states are either the same singleton
// (left == right, right_fraction == 0) or two adjacent vertices of that row's
// upper concave hull, so interior original states skipped by the hull are
// never referenced.  total_weight and objective are recomputed directly from
// this returned mixture.
//
// price is the clipped budget dual value: clamp(0, p_free, p_used), where
// p_free is the slope of the first segment with unused capacity (-inf if none)
// and p_used is the slope of the last segment with positive usage (+inf if
// none).  A partially filled segment yields its own slope for both.  Thus a
// flat/free interior has price 0, an upper-binding budget has nonnegative
// price, a lower-binding budget has nonpositive price, and equality is free to
// take either sign.
//
// Numerics and failure policy:
//   * Hull cross-products and sums use wide (long double) arithmetic; slope
//     ordering is a deterministic strict weak order with no tolerance
//     (nonincreasing slope, then row, left, right) and O(M log M) sorting.
//   * Inputs are validated before any indexed access.  Invalid shapes/offsets,
//     empty rows, negative/decreasing/duplicate weights, nonfinite weights,
//     scores or bounds, and lower > upper throw std::invalid_argument.
//   * Feasibility overlap uses a tiny boundary tolerance scaled to double
//     representation error (8 * eps_double * scale) only to avoid false
//     infeasibility on ordinary decimal equalities; it is not used in slope
//     comparison and produces no pruning, bounds, or certificates.  A budget
//     disjoint from [sum minima, sum maxima] beyond that FP roundoff policy
//     returns feasible == false.  This is a CPU numeric oracle, not a
//     certification routine.
//   * Returned weights and objectives are recomputed from the stored double
//     mixture as left - fraction * left + fraction * right, not from a
//     pre-rounded (1 - fraction) mass.  Fixed terms, rounded extended-precision
//     products, and their fma residuals are all added to one small
//     non-overlapping floating expansion (fsum-style grow via error-free
//     TwoSum with nonzero partials retained until all rows are accumulated).
//     The expansion is collapsed only after all contributions, so small signed
//     terms survive cross-row cancellation instead of being lost to a single
//     scalar correction.  This is not arbitrary precision: practical accuracy
//     still depends on the extended-precision significand (64 bits on x86) and
//     exponent range, so extreme exponent spans or entries beyond that format's
//     exact range still round in extended precision before conversion to
//     double.  The reconstructed total is checked against each bound with local
//     tolerance 8 * eps_double * max(min-normal, abs(total) + abs(bound)),
//     never against unused attainable capacity or the other endpoint; a
//     mixture whose stored fraction rounds outside that local tolerance throws
//     std::overflow_error.
//   * When strictly positive segments fit inside the feasible budget interval
//     without clamping, they are all taken in full and nonpositive segments
//     are left unused, avoiding a spurious residual fraction, skipped positive
//     segment, or fabricated nonzero price from capacity summation roundoff.
//   * Infeasible results have feasible == false, empty mixture vectors and
//     zero scalar fields.  Finite extended-precision results that cannot be
//     represented as finite doubles (or any nonfinite computation) throw
//     std::overflow_error rather than returning usable NaN/Inf values.
struct BudgetSolution {
    bool feasible = false;
    std::vector<std::int64_t> left;
    std::vector<std::int64_t> right;
    std::vector<double> right_fraction;
    double total_weight = 0.0;
    double objective = 0.0;
    double price = 0.0;
};

// Cooperative cancellation raised by the optional interruptible overload.
// Legacy solve_linear_budget callers retain the original non-throwing API.
class Interrupted : public std::exception {
  public:
    const char* what() const noexcept override {
        return "budget oracle interrupted";
    }
};

BudgetSolution solve_linear_budget(
    const std::vector<std::int64_t>& offsets,
    const std::vector<double>& w,
    const std::vector<double>& score,
    double lower,
    double upper);

// Same oracle with bounded batched polling of should_stop.  Throws Interrupted
// without returning partial work when should_stop reports true.
BudgetSolution solve_linear_budget(
    const std::vector<std::int64_t>& offsets,
    const std::vector<double>& w,
    const std::vector<double>& score,
    double lower,
    double upper,
    const std::function<bool()>& should_stop);

}  // namespace lotsolve::budget
