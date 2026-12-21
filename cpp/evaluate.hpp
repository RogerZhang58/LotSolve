#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "input.hpp"

namespace lotsolve::evaluate {

struct EvaluationResult {
    std::int64_t schema_version = 0;
    std::string proof_model_id;
    std::string fee_mode;

    std::vector<std::int64_t> q;
    std::vector<std::int64_t> buy;
    std::vector<std::int64_t> sell;
    std::vector<double> w;
    std::vector<double> g;

    double alpha_exposure = 0.0;
    double systematic_variance = 0.0;
    double idiosyncratic_variance = 0.0;
    double risk_variance = 0.0;
    double model_fee_total = 0.0;
    double actual_fee_total = 0.0;
    double gross_buy_notional = 0.0;
    double gross_sell_notional = 0.0;
    double gross_traded_notional = 0.0;
    double turnover = 0.0;
    double net_cash_required = 0.0;
    double market_value = 0.0;
    double objective_model = 0.0;
    double objective_exact_fees = 0.0;
    double native_objective = 0.0;

    bool has_exact_units = false;
    std::vector<exact::cpp_int> exact_fee_units;  // N * 2 * 4
    std::vector<double> actual_fee_breakdown;  // N * 2 * 4
};

void validate_shares(
    const input::SolverInputV1& solver_input,
    const std::vector<std::int64_t>& target_q);

EvaluationResult evaluate(
    const input::SolverInputV1& solver_input,
    const std::vector<std::int64_t>& target_q);

}  // namespace lotsolve::evaluate
