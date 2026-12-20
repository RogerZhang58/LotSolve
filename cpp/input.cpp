#include "input.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

#include "domain.hpp"

namespace lotsolve::input {
namespace {

using exact::Decimal;
using exact::cpp_int;

std::int64_t require_nonnegative_exact(std::int64_t value, const char* name) {
    if (value < 0) {
        throw std::invalid_argument(std::string(name) + " must be non-negative");
    }
    if (value > domain::kMaxExactShareCount) {
        throw std::invalid_argument(
            std::string(name) +
            " exceeds the exact integer share limit 2**53-1");
    }
    return value;
}

std::int64_t require_positive_exact(std::int64_t value, const char* name) {
    if (value <= 0) {
        throw std::invalid_argument(std::string(name) + " must be positive");
    }
    if (value > domain::kMaxExactShareCount) {
        throw std::invalid_argument(
            std::string(name) +
            " exceeds the exact integer share limit 2**53-1");
    }
    return value;
}

void require_finite(double value, const char* name) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument(std::string(name) + " must be finite");
    }
}

void validate_money_decimal(
    double float_value,
    const std::string& decimal_text,
    bool strictly_positive,
    const std::string& name,
    Decimal& parsed) {
    require_finite(float_value, name.c_str());
    if (strictly_positive) {
        if (float_value <= 0.0) {
            throw std::invalid_argument(name + " must be positive");
        }
    } else if (float_value < 0.0) {
        throw std::invalid_argument(name + " must be non-negative");
    }
    parsed = exact::parse_decimal(decimal_text, name + "_decimal");
    if (strictly_positive) {
        if (exact::is_negative(parsed) || exact::is_zero(parsed)) {
            throw std::invalid_argument(name + "_decimal must be positive");
        }
    } else if (exact::is_negative(parsed)) {
        throw std::invalid_argument(name + "_decimal must be non-negative");
    }
    const Decimal canonical =
        exact::decimal_from_double_canonical(float_value, name);
    if (!exact::equal_value(parsed, canonical)) {
        throw std::invalid_argument(
            name + "_decimal does not match its canonical float value");
    }
}

void require_flag(std::uint8_t value, const char* name) {
    if (value > 1) {
        throw std::invalid_argument(std::string(name) + " must be 0 or 1");
    }
}

void require_same_length(
    std::size_t actual,
    std::size_t expected,
    const char* name) {
    if (actual != expected) {
        throw std::invalid_argument(
            std::string(name) + " must match the asset axis");
    }
}

}  // namespace

SolverInputV1 build_solver_input(const RawSolverInputV1& raw) {
    if (raw.schema_version != 1) {
        throw std::invalid_argument("unsupported SolverInputV1 schema_version");
    }
    if (raw.proof_model_id != "ashare-decimal-fp64-v1") {
        throw std::invalid_argument("unsupported proof_model_id");
    }

    const std::size_t n = raw.price.size();
    const std::size_t k = raw.factor_count;
    if (n == 0) {
        throw std::invalid_argument("at least one asset is required");
    }
    if (k != 0 && n > std::numeric_limits<std::size_t>::max() / k) {
        throw std::overflow_error("asset/factor axis size overflows size_t");
    }

    require_same_length(raw.alpha_eff.size(), n, "alpha_eff");
    require_same_length(raw.alpha_omitted.size(), n, "alpha_omitted");
    require_same_length(raw.B.size(), n * k, "B");
    if (k != 0 && k > std::numeric_limits<std::size_t>::max() / k) {
        throw std::overflow_error("factor axis size overflows size_t");
    }
    require_same_length(raw.F_used.size(), k * k, "F_used");
    require_same_length(raw.d_used.size(), n, "d_used");
    require_same_length(raw.price.size(), n, "price");
    require_same_length(raw.price_decimal.size(), n, "price_decimal");
    require_same_length(raw.qprior.size(), n, "qprior");
    require_same_length(raw.sellable.size(), n, "sellable");
    require_same_length(raw.buy_upper.size(), n, "buy_upper");
    require_same_length(raw.buy_increment.size(), n, "buy_increment");
    require_same_length(raw.sell_increment.size(), n, "sell_increment");
    require_same_length(raw.min_buy_shares.size(), n, "min_buy_shares");
    require_same_length(raw.min_sell_shares.size(), n, "min_sell_shares");
    require_same_length(raw.buy_allowed.size(), n, "buy_allowed");
    require_same_length(raw.sell_allowed.size(), n, "sell_allowed");
    require_same_length(
        raw.odd_lot_sell_allowed.size(), n, "odd_lot_sell_allowed");

    SolverInputV1 input;
    input.schema_version = raw.schema_version;
    input.proof_model_id = raw.proof_model_id;
    input.n = n;
    input.k = k;

    input.alpha_eff = raw.alpha_eff;
    input.alpha_omitted = raw.alpha_omitted;
    input.B = raw.B;
    input.F_used = raw.F_used;
    input.d_used = raw.d_used;
    input.price = raw.price;

    require_finite(raw.psd_shift, "psd_shift");
    if (raw.psd_shift < 0.0) {
        throw std::invalid_argument("psd_shift must be non-negative");
    }
    input.psd_shift = raw.psd_shift;

    for (double value : input.alpha_eff) {
        require_finite(value, "alpha_eff");
    }
    for (double value : input.B) {
        require_finite(value, "B");
    }
    for (double value : input.F_used) {
        require_finite(value, "F_used");
    }
    for (double value : input.d_used) {
        require_finite(value, "d_used");
        if (value < 0.0) {
            throw std::invalid_argument("d_used must be non-negative");
        }
    }

    input.qprior = raw.qprior;
    input.sellable = raw.sellable;
    input.buy_upper = raw.buy_upper;
    input.buy_increment = raw.buy_increment;
    input.sell_increment = raw.sell_increment;
    input.min_buy_shares = raw.min_buy_shares;
    input.min_sell_shares = raw.min_sell_shares;
    input.buy_allowed = raw.buy_allowed;
    input.sell_allowed = raw.sell_allowed;
    input.odd_lot_sell_allowed = raw.odd_lot_sell_allowed;

    for (std::size_t index = 0; index < n; ++index) {
        const std::int64_t prior =
            require_nonnegative_exact(input.qprior[index], "qprior");
        const std::int64_t sellable =
            require_nonnegative_exact(input.sellable[index], "sellable");
        const std::int64_t buy_upper =
            require_nonnegative_exact(input.buy_upper[index], "buy_upper");
        const std::int64_t buy_increment = require_positive_exact(
            input.buy_increment[index], "buy_increment");
        const std::int64_t sell_increment = require_positive_exact(
            input.sell_increment[index], "sell_increment");
        const std::int64_t min_buy = require_nonnegative_exact(
            input.min_buy_shares[index], "min_buy_shares");
        const std::int64_t min_sell = require_nonnegative_exact(
            input.min_sell_shares[index], "min_sell_shares");
        if (sellable > prior) {
            throw std::invalid_argument("sellable must not exceed qprior");
        }
        if (min_buy > 0 && min_buy % buy_increment != 0) {
            throw std::invalid_argument(
                "min_buy_shares must be a multiple of buy_increment");
        }
        if (min_sell > 0 && min_sell % sell_increment != 0) {
            throw std::invalid_argument(
                "min_sell_shares must be a multiple of sell_increment");
        }
        require_flag(input.buy_allowed[index], "buy_allowed");
        require_flag(input.sell_allowed[index], "sell_allowed");
        require_flag(input.odd_lot_sell_allowed[index], "odd_lot_sell_allowed");
        if (input.buy_allowed[index] == 0) {
            input.buy_upper[index] = 0;
        }
        if (input.buy_allowed[index] != 0) {
            const std::int64_t buy_minimum =
                min_buy > 0 ? min_buy : buy_increment;
            if (buy_upper >= buy_minimum) {
                const std::int64_t max_legal_buy =
                    (buy_upper / buy_increment) * buy_increment;
                if (prior > domain::kMaxExactShareCount - max_legal_buy) {
                    throw std::invalid_argument(
                        "qprior plus legal buy exceeds the exact "
                        "integer share limit 2**53-1");
                }
            }
        }
    }

    for (std::size_t index = 0; index < n; ++index) {
        require_flag(input.alpha_omitted[index], "alpha_omitted");
        if (input.alpha_omitted[index] != 0) {
            if (input.buy_allowed[index] != 0 ||
                input.sell_allowed[index] != 0) {
                throw std::invalid_argument(
                    "alpha_omitted may only mark a strictly frozen asset");
            }
            if (input.alpha_eff[index] != 0.0) {
                throw std::invalid_argument(
                    "alpha_eff must be zero where alpha_omitted is set");
            }
        }
    }

    input.price_decimal.reserve(n);
    for (std::size_t index = 0; index < n; ++index) {
        Decimal parsed;
        validate_money_decimal(
            input.price[index],
            raw.price_decimal[index],
            true,
            "price",
            parsed);
        input.price_decimal.push_back(parsed);
    }

    validate_money_decimal(
        raw.planning_notional_cny,
        raw.planning_notional_cny_decimal,
        true,
        "planning_notional_cny",
        input.planning_notional_cny_decimal);
    input.planning_notional_cny = raw.planning_notional_cny;

    validate_money_decimal(
        raw.allowed_under_cny,
        raw.allowed_under_cny_decimal,
        false,
        "allowed_under_cny",
        input.allowed_under_cny_decimal);
    input.allowed_under_cny = raw.allowed_under_cny;

    validate_money_decimal(
        raw.allowed_over_cny,
        raw.allowed_over_cny_decimal,
        false,
        "allowed_over_cny",
        input.allowed_over_cny_decimal);
    input.allowed_over_cny = raw.allowed_over_cny;

    require_finite(raw.lambda_risk, "lambda_risk");
    if (raw.lambda_risk < 0.0) {
        throw std::invalid_argument("lambda_risk must be non-negative");
    }
    input.lambda_risk = raw.lambda_risk;

    require_finite(raw.eta_turnover, "eta_turnover");
    if (raw.eta_turnover < 0.0) {
        throw std::invalid_argument("eta_turnover must be non-negative");
    }
    input.eta_turnover = raw.eta_turnover;

    input.has_hard_variance_cap = raw.has_hard_variance_cap;
    if (raw.has_hard_variance_cap) {
        require_finite(raw.hard_variance_cap, "hard_variance_cap");
        if (raw.hard_variance_cap < 0.0) {
            throw std::invalid_argument(
                "hard_variance_cap must be non-negative when provided");
        }
        input.hard_variance_cap = raw.hard_variance_cap;
    }

    if (raw.fee_mode == "exact") {
        input.fee_mode = fees::FeeMode::Exact;
    } else if (raw.fee_mode == "conservative_upper_bound") {
        input.fee_mode = fees::FeeMode::ConservativeUpperBound;
    } else {
        throw std::invalid_argument("unsupported fee_mode: " + raw.fee_mode);
    }

    fees::FeeSpecV1 fee_spec;
    fee_spec.aggregation = raw.fee_spec.aggregation;
    fee_spec.rounding_mode = raw.fee_spec.rounding_mode;
    fee_spec.rounding_unit_cny = exact::parse_decimal(
        raw.fee_spec.rounding_unit_cny, "fee_spec.rounding_unit_cny");
    fee_spec.minimum_commission_cny = exact::parse_decimal(
        raw.fee_spec.minimum_commission_cny,
        "fee_spec.minimum_commission_cny");
    fee_spec.commission_rate = exact::parse_decimal(
        raw.fee_spec.commission_rate, "fee_spec.commission_rate");
    fee_spec.sell_tax_rate =
        exact::parse_decimal(raw.fee_spec.sell_tax_rate, "fee_spec.sell_tax_rate");
    fee_spec.buy_other_rate = exact::parse_decimal(
        raw.fee_spec.buy_other_rate, "fee_spec.buy_other_rate");
    fee_spec.sell_other_rate = exact::parse_decimal(
        raw.fee_spec.sell_other_rate, "fee_spec.sell_other_rate");
    fee_spec.buy_slippage_rate = exact::parse_decimal(
        raw.fee_spec.buy_slippage_rate, "fee_spec.buy_slippage_rate");
    fee_spec.sell_slippage_rate = exact::parse_decimal(
        raw.fee_spec.sell_slippage_rate, "fee_spec.sell_slippage_rate");
    input.fee_model =
        fees::build_fee_model(fee_spec, input.price_decimal, input.fee_mode);

    input.has_warm_start = raw.has_warm_start;
    if (raw.has_warm_start) {
        require_same_length(raw.warm_start_q.size(), n, "warm_start_q");
        for (std::int64_t value : raw.warm_start_q) {
            require_nonnegative_exact(value, "warm_start_q");
        }
        input.warm_start_q = raw.warm_start_q;
    }

    return input;
}

}  // namespace lotsolve::input
