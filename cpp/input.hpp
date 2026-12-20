#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "exact.hpp"
#include "fees.hpp"

namespace lotsolve::input {

struct RawFeeSpecV1 {
    std::string aggregation;
    std::string rounding_mode;
    std::string rounding_unit_cny;
    std::string minimum_commission_cny;
    std::string commission_rate;
    std::string sell_tax_rate;
    std::string buy_other_rate;
    std::string sell_other_rate;
    std::string buy_slippage_rate;
    std::string sell_slippage_rate;
};

// Input values before native validation and decimal conversion.
struct RawSolverInputV1 {
    std::size_t factor_count = 0;
    std::int64_t schema_version = 0;
    std::string proof_model_id;
    std::vector<double> alpha_eff;
    std::vector<std::uint8_t> alpha_omitted;
    std::vector<double> B;
    std::vector<double> F_used;
    std::vector<double> d_used;
    double psd_shift = 0.0;
    std::vector<double> price;
    std::vector<std::string> price_decimal;
    std::vector<std::int64_t> qprior;
    std::vector<std::int64_t> sellable;
    std::vector<std::int64_t> buy_upper;
    std::vector<std::int64_t> buy_increment;
    std::vector<std::int64_t> sell_increment;
    std::vector<std::int64_t> min_buy_shares;
    std::vector<std::int64_t> min_sell_shares;
    std::vector<std::uint8_t> buy_allowed;
    std::vector<std::uint8_t> sell_allowed;
    std::vector<std::uint8_t> odd_lot_sell_allowed;
    double planning_notional_cny = 0.0;
    double allowed_under_cny = 0.0;
    double allowed_over_cny = 0.0;
    double lambda_risk = 0.0;
    double eta_turnover = 0.0;
    std::string planning_notional_cny_decimal;
    std::string allowed_under_cny_decimal;
    std::string allowed_over_cny_decimal;
    bool has_hard_variance_cap = false;
    double hard_variance_cap = 0.0;
    std::string fee_mode;
    RawFeeSpecV1 fee_spec;
    bool has_warm_start = false;
    std::vector<std::int64_t> warm_start_q;
};

// Validated native SolverInputV1 with exact decimal price/fee types and
// precomputed per-share fee ratios.
struct SolverInputV1 {
    std::int64_t schema_version = 0;
    std::string proof_model_id;
    std::size_t n = 0;
    std::size_t k = 0;

    std::vector<double> alpha_eff;
    std::vector<std::uint8_t> alpha_omitted;
    std::vector<double> B;
    std::vector<double> F_used;
    std::vector<double> d_used;
    double psd_shift = 0.0;

    std::vector<double> price;
    std::vector<exact::Decimal> price_decimal;

    std::vector<std::int64_t> qprior;
    std::vector<std::int64_t> sellable;
    std::vector<std::int64_t> buy_upper;
    std::vector<std::int64_t> buy_increment;
    std::vector<std::int64_t> sell_increment;
    std::vector<std::int64_t> min_buy_shares;
    std::vector<std::int64_t> min_sell_shares;
    std::vector<std::uint8_t> buy_allowed;
    std::vector<std::uint8_t> sell_allowed;
    std::vector<std::uint8_t> odd_lot_sell_allowed;

    double planning_notional_cny = 0.0;
    double allowed_under_cny = 0.0;
    double allowed_over_cny = 0.0;
    double lambda_risk = 0.0;
    double eta_turnover = 0.0;
    exact::Decimal planning_notional_cny_decimal;
    exact::Decimal allowed_under_cny_decimal;
    exact::Decimal allowed_over_cny_decimal;

    bool has_hard_variance_cap = false;
    double hard_variance_cap = 0.0;

    fees::FeeMode fee_mode = fees::FeeMode::Exact;
    fees::FeeModel fee_model;

    bool has_warm_start = false;
    std::vector<std::int64_t> warm_start_q;
};

SolverInputV1 build_solver_input(const RawSolverInputV1& raw);

}  // namespace lotsolve::input
