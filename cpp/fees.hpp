#pragma once

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "exact.hpp"

namespace lotsolve::fees {

enum class RoundingMode { HalfUp, Ceiling, Floor };
enum class FeeMode { Exact, ConservativeUpperBound };

struct FeeSpecV1 {
    std::string aggregation;
    std::string rounding_mode;
    exact::Decimal rounding_unit;
    exact::Decimal minimum_commission;
    exact::Decimal commission_rate;
    exact::Decimal sell_tax_rate;
    exact::Decimal buy_other_rate;
    exact::Decimal sell_other_rate;
    exact::Decimal buy_slippage_rate;
    exact::Decimal sell_slippage_rate;
};

struct FeeModel {
    FeeMode mode = FeeMode::Exact;
    RoundingMode rounding = RoundingMode::HalfUp;
    bool unit_positive = false;
    exact::Decimal unit;
    double unit_double = 0.0;
    exact::Decimal minimum_commission;

    struct Security {
        // Rate * exact price per share in decimal monetary units for each side/component.
        // Component order: commission, tax, other, slippage.
        // Side order: buy, sell.
        exact::Decimal rate_price[2][4];
        // Precomputed per-share rate * price / unit ratios (positive unit).
        exact::Rational over_unit[2][4];
        exact::Rational minimum_over_unit;
        int active_components[2] = {0, 0};
    };

    std::vector<Security> securities;
};

struct FeeEvaluation {
    bool has_units = false;
    std::vector<exact::cpp_int> exact_units;  // N * 2 * 4, row-major
    std::vector<double> actual_components;  // N * 2 * 4, monetary units
    double actual_total = 0.0;
    double model_total = 0.0;
};

// Scalar per-order pricing kernel shared by full evaluation and per-asset
// state tables.  ``side`` is 0 for buy and 1 for sell.  Non-positive share
// quantities are a zero trade with zero fee and zero units.
struct PricedLeg {
    double actual = 0.0;
    double model = 0.0;
    std::array<double, 4> components{};
    std::array<exact::cpp_int, 4> units{};
};

FeeModel build_fee_model(
    const FeeSpecV1& spec,
    const std::vector<exact::Decimal>& prices,
    FeeMode mode);

PricedLeg price_leg(
    const FeeModel& model,
    const FeeModel::Security& security,
    int side,
    std::int64_t shares);

FeeEvaluation evaluate_fees(
    const FeeModel& model,
    const std::vector<std::int64_t>& buy,
    const std::vector<std::int64_t>& sell);

}  // namespace lotsolve::fees
