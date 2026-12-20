#include "proof_point.hpp"

#include <bit>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <utility>

#include "domain.hpp"
#include "evaluate.hpp"
#include "exact.hpp"
#include "fees.hpp"

namespace lotsolve::proof {
namespace {

using exact::Decimal;
using exact::cpp_int;

cpp_rational decimal_to_rational(const Decimal& value) {
    const Decimal one{cpp_int{1}, 0};
    const exact::Rational ratio = exact::ratio(value, one);
    return cpp_rational(ratio.numerator, ratio.denominator);
}

// Exact finite IEEE-754 binary64 value as a dyadic rational, including
// subnormals and signed zero.  Non-finite inputs are rejected.
cpp_rational binary64_to_rational(double value) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument("proof binary64 value must be finite");
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const bool negative = (bits >> 63) != 0;
    const int biased_exponent = static_cast<int>((bits >> 52) & 0x7ffULL);
    const std::uint64_t fraction = bits & ((std::uint64_t{1} << 52) - 1);

    cpp_int mantissa = 0;
    int exponent = 0;
    if (biased_exponent == 0) {
        if (fraction == 0) {
            return cpp_rational(0);
        }
        mantissa = fraction;
        exponent = -1074;
    } else {
        mantissa = (std::uint64_t{1} << 52) | fraction;
        exponent = biased_exponent - 1023 - 52;
    }
    if (negative) {
        mantissa = -mantissa;
    }

    cpp_rational result(mantissa);
    if (exponent >= 0) {
        const cpp_int scale = cpp_int{1} << exponent;
        result *= cpp_rational(scale);
    } else {
        const cpp_int scale = cpp_int{1} << (-exponent);
        result /= cpp_rational(scale);
    }
    return result;
}

void require_supported_model(const input::SolverInputV1& solver_input) {
    if (solver_input.proof_model_id != "ashare-decimal-fp64-v1") {
        throw std::invalid_argument(
            "proof point evaluation requires proof_model_id "
            "ashare-decimal-fp64-v1");
    }
    const fees::FeeMode mode = solver_input.fee_mode;
    if (mode != fees::FeeMode::Exact &&
        mode != fees::FeeMode::ConservativeUpperBound) {
        throw std::invalid_argument(
            "unsupported fee_mode for proof point evaluation");
    }
    if (solver_input.fee_model.mode != mode) {
        throw std::invalid_argument(
            "fee_model mode does not match solver_input.fee_mode");
    }
    if (mode == fees::FeeMode::Exact &&
        !solver_input.fee_model.unit_positive) {
        throw std::invalid_argument(
            "exact fee mode requires a positive rounding unit");
    }
}

cpp_rational leg_fee_cny(
    const input::SolverInputV1& solver_input,
    std::size_t asset_index,
    int side,
    std::int64_t shares) {
    if (shares <= 0) {
        return cpp_rational(0);
    }
    const fees::FeeModel& model = solver_input.fee_model;
    const fees::FeeModel::Security& security = model.securities[asset_index];

    if (solver_input.fee_mode == fees::FeeMode::Exact) {
        // Reuse the shared pricing kernel's exact integer units; never read
        // its floating actual/model totals or unit_double.
        const fees::PricedLeg leg =
            fees::price_leg(model, security, side, shares);
        cpp_int total_units = 0;
        for (int component = 0; component < 4; ++component) {
            total_units += leg.units[component];
        }
        if (total_units == 0) {
            return cpp_rational(0);
        }
        const Decimal fee_decimal =
            exact::multiply_by_integer(model.unit, total_units);
        return decimal_to_rational(fee_decimal);
    }

    // ConservativeUpperBound: original unrounded Decimal rate_price values,
    // minimum only for commission, plus ORIGINAL Decimal unit times the
    // precomputed active component count (zero unit is allowed).
    Decimal components[4] = {
        exact::Decimal{cpp_int{0}, 0},
        exact::Decimal{cpp_int{0}, 0},
        exact::Decimal{cpp_int{0}, 0},
        exact::Decimal{cpp_int{0}, 0},
    };
    const cpp_int share_count{shares};
    for (int component = 0; component < 4; ++component) {
        components[component] = exact::multiply_by_integer(
            security.rate_price[side][component], share_count);
    }
    if (exact::compare(components[0], model.minimum_commission) < 0) {
        components[0] = model.minimum_commission;
    }
    Decimal total = exact::Decimal{cpp_int{0}, 0};
    for (int component = 0; component < 4; ++component) {
        total = exact::add(total, components[component]);
    }
    const Decimal allowance = exact::multiply_by_integer(
        model.unit,
        cpp_int{security.active_components[side]});
    total = exact::add(total, allowance);
    return decimal_to_rational(total);
}

}  // namespace

ExactState exact_state(
    const input::SolverInputV1& solver_input,
    std::size_t asset_index,
    std::int64_t target_shares) {
    require_supported_model(solver_input);
    if (asset_index >= solver_input.n) {
        throw std::invalid_argument(
            "asset_index out of range for exact_state");
    }
    if (target_shares < 0 ||
        target_shares > domain::kMaxExactShareCount) {
        throw std::invalid_argument(
            "target_shares out of range for exact_state");
    }

    const cpp_rational notional =
        decimal_to_rational(solver_input.planning_notional_cny_decimal);
    const cpp_rational price =
        decimal_to_rational(solver_input.price_decimal[asset_index]);
    const cpp_rational shares(target_shares);
    const cpp_rational prior_shares(
        cpp_int{solver_input.qprior[asset_index]});

    cpp_rational w = (price * shares) / notional;
    const cpp_rational w_prior = (price * prior_shares) / notional;
    cpp_rational difference = w - w_prior;
    cpp_rational turnover = difference;
    if (turnover < 0) {
        turnover = -turnover;
    }

    cpp_rational model_fee(0);
    const std::int64_t prior = solver_input.qprior[asset_index];
    if (target_shares > prior) {
        model_fee = leg_fee_cny(
            solver_input,
            asset_index,
            0,
            target_shares - prior);
    } else if (target_shares < prior) {
        model_fee = leg_fee_cny(
            solver_input,
            asset_index,
            1,
            prior - target_shares);
    }

    const cpp_rational alpha =
        binary64_to_rational(solver_input.alpha_eff[asset_index]);
    const cpp_rational d =
        binary64_to_rational(solver_input.d_used[asset_index]);
    const cpp_rational eta =
        binary64_to_rational(solver_input.eta_turnover);
    cpp_rational w_squared = w * w;
    cpp_rational h = d * w_squared;
    cpp_rational alpha_term = alpha * w;
    cpp_rational fee_over_notional = model_fee / notional;
    cpp_rational turnover_penalty = eta * turnover;
    cpp_rational a = alpha_term - fee_over_notional - turnover_penalty;

    ExactState state;
    state.w = std::move(w);
    state.model_fee_cny = std::move(model_fee);
    state.turnover = std::move(turnover);
    state.h = std::move(h);
    state.a = std::move(a);
    return state;
}

PointEvaluation evaluate_point(
    const input::SolverInputV1& solver_input,
    const std::vector<std::int64_t>& q) {
    require_supported_model(solver_input);
    // Legality precondition only; its floating outputs are never consumed.
    (void)lotsolve::evaluate::evaluate(solver_input, q);

    const std::size_t n = solver_input.n;
    const std::size_t k = solver_input.k;
    const cpp_rational notional =
        decimal_to_rational(solver_input.planning_notional_cny_decimal);

    PointEvaluation result;
    result.g.assign(k, cpp_rational(0));
    cpp_rational market_value(0);
    cpp_rational model_fee(0);
    cpp_rational turnover(0);
    cpp_rational idiosyncratic(0);
    cpp_rational sum_a(0);

    for (std::size_t index = 0; index < n; ++index) {
        if (q[index] == 0 && solver_input.qprior[index] == 0) {
            continue;
        }
        const ExactState state = exact_state(solver_input, index, q[index]);
        const cpp_rational price =
            decimal_to_rational(solver_input.price_decimal[index]);
        const cpp_rational shares(cpp_int{q[index]});
        cpp_rational asset_market_value = price * shares;
        market_value += asset_market_value;
        model_fee += state.model_fee_cny;
        turnover += state.turnover;
        idiosyncratic += state.h;
        sum_a += state.a;

        for (std::size_t factor = 0; factor < k; ++factor) {
            const cpp_rational b = binary64_to_rational(
                solver_input.B[index * k + factor]);
            cpp_rational contribution = b * state.w;
            result.g[factor] += contribution;
        }
    }

    cpp_rational systematic(0);
    if (k > 0) {
        std::vector<cpp_rational> transformed(k, cpp_rational(0));
        for (std::size_t row = 0; row < k; ++row) {
            cpp_rational sum(0);
            for (std::size_t column = 0; column < k; ++column) {
                const cpp_rational f = binary64_to_rational(
                    solver_input.F_used[row * k + column]);
                cpp_rational contribution = f * result.g[column];
                sum += contribution;
            }
            transformed[row] = std::move(sum);
        }
        for (std::size_t column = 0; column < k; ++column) {
            cpp_rational contribution =
                result.g[column] * transformed[column];
            systematic += contribution;
        }
    }

    cpp_rational variance = systematic + idiosyncratic;
    const cpp_rational lambda_risk =
        binary64_to_rational(solver_input.lambda_risk);
    cpp_rational objective =
        sum_a - lambda_risk * variance;

    const cpp_rational allowed_under =
        decimal_to_rational(solver_input.allowed_under_cny_decimal);
    const cpp_rational allowed_over =
        decimal_to_rational(solver_input.allowed_over_cny_decimal);
    const cpp_rational lower_budget = notional - allowed_under;
    const cpp_rational upper_budget = notional + allowed_over;
    const bool budget_ok =
        market_value >= lower_budget && market_value <= upper_budget;

    bool cap_ok = true;
    if (solver_input.has_hard_variance_cap) {
        const cpp_rational cap =
            binary64_to_rational(solver_input.hard_variance_cap);
        cap_ok = variance <= cap;
    }

    result.market_value_cny = std::move(market_value);
    result.model_fee_cny = std::move(model_fee);
    result.turnover = std::move(turnover);
    result.variance = std::move(variance);
    result.objective_model = std::move(objective);
    result.budget_ok = budget_ok;
    result.cap_ok = cap_ok;
    result.feasible = budget_ok && cap_ok;
    return result;
}

}  // namespace lotsolve::proof
