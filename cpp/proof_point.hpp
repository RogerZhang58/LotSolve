#pragma once

#include <boost/multiprecision/cpp_int.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

#include "input.hpp"

namespace lotsolve::proof {

using boost::multiprecision::cpp_rational;

// Exact per-asset state constants under proof model ashare-decimal-fp64-v1.
//
// Preconditions for exact_state:
//   * solver_input is an already validated, immutable SolverInputV1 produced
//     by input::build_solver_input;
//   * the caller intends target_shares as an already-legal share state (for
//     example from the validated domain).  exact_state is NOT a trading-rule,
//     budget, cap, or PSD feasibility checker.  Use evaluate_point (which
//     delegates share legality to evaluate::evaluate) for full validation.
//
// exact_state guards asset_index < solver_input.n and
// 0 <= target_shares <= 2**53-1 before accessing arrays or taking the
// difference from qprior.  It performs only O(1) per-asset arithmetic and no
// O(N) setup, so a later full-domain proof scan can call it per state.
// Prices, amounts, and fees use the ORIGINAL exact::Decimal fields; B, F_used,
// d_used, alpha_eff, lambda_risk, eta_turnover, and the variance cap use exact
// binary64 rational values, never floating intermediates.
struct ExactState {
    cpp_rational w;              // p_i * q_i / A
    cpp_rational model_fee_cny;  // C_i^m for the net buy/sell leg vs qprior
    cpp_rational turnover;       // |w_i - w_i^0| (no halving)
    cpp_rational h;              // d_i * w_i^2
    cpp_rational a;              // alpha_i*w_i - fee/A - eta*|w_i-w_i^0|
};

// Exact point recomputation for proof model ashare-decimal-fp64-v1.
//
// evaluate_point first invokes evaluate::evaluate solely as the share-legality
// precondition.  Any exception from that owner (wrong shape, negative or
// oversize shares, banned/illegal trades, sales beyond sellable) propagates
// and no result is returned.  Floating values from that call are never read
// for proof arithmetic or decisions.
//
// Rejects a mismatched proof_model_id or fee mode (including an unsupported
// mode value or an exact-mode fee model without a positive rounding unit).
// No PSD check, repair, clamping, or psd_shift reapplication is performed.
// Strict feasibility uses the closed exact budget
// A - allowed_under <= market_value <= A + allowed_over and, when enabled,
// exact variance <= exact binary64 hard cap, with no epsilon.
//
// objective_model is the exact model objective for the point.  When feasible
// is false (for example legal but outside the closed budget or above the hard
// variance cap), objective_model is retained only as a diagnostic and is NOT
// a feasible lower bound.  No status, published-double rounding, or optimality
// claim is produced.
struct PointEvaluation {
    cpp_rational market_value_cny;
    cpp_rational model_fee_cny;
    cpp_rational turnover;
    std::vector<cpp_rational> g;  // original-factor exposure B^T w
    cpp_rational variance;        // g^T F_used g + sum h
    cpp_rational objective_model;  // sum a - lambda_risk * variance
    bool budget_ok = false;
    bool cap_ok = false;
    bool feasible = false;
};

ExactState exact_state(
    const input::SolverInputV1& solver_input,
    std::size_t asset_index,
    std::int64_t target_shares);

PointEvaluation evaluate_point(
    const input::SolverInputV1& solver_input,
    const std::vector<std::int64_t>& q);

}  // namespace lotsolve::proof
