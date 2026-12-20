#include "fees.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

namespace lotsolve::fees {
namespace {

using exact::cpp_int;

void require_non_negative(const exact::Decimal& value, const char* name) {
    if (exact::is_negative(value)) {
        throw std::invalid_argument(std::string(name) + " must be non-negative");
    }
}

void require_positive(const exact::Decimal& value, const char* name) {
    if (exact::is_negative(value) || exact::is_zero(value)) {
        throw std::invalid_argument(std::string(name) + " must be positive");
    }
}

RoundingMode parse_rounding_mode(const std::string& mode) {
    if (mode == "ROUND_HALF_UP") {
        return RoundingMode::HalfUp;
    }
    if (mode == "ROUND_CEILING") {
        return RoundingMode::Ceiling;
    }
    if (mode == "ROUND_FLOOR") {
        return RoundingMode::Floor;
    }
    throw std::invalid_argument("unsupported fee rounding_mode: " + mode);
}

cpp_int rounded_units_rational(
    const cpp_int& numerator,
    const cpp_int& denominator,
    RoundingMode mode) {
    if (numerator == 0) {
        return 0;
    }
    if (numerator < 0 || denominator <= 0) {
        throw std::runtime_error("internal fee rational is out of range");
    }
    switch (mode) {
        case RoundingMode::HalfUp:
            return (2 * numerator + denominator) / (2 * denominator);
        case RoundingMode::Ceiling:
            return (numerator + denominator - 1) / denominator;
        case RoundingMode::Floor:
            return numerator / denominator;
    }
    throw std::runtime_error("unreachable rounding mode");
}

cpp_int rounded_units_shares(
    const exact::Rational& ratio,
    std::int64_t shares,
    RoundingMode mode) {
    if (shares <= 0 || ratio.numerator == 0) {
        return 0;
    }
    return rounded_units_rational(
        ratio.numerator * shares, ratio.denominator, mode);
}

double component_value(
    const exact::Decimal& unit,
    const cpp_int& units,
    const std::string& context) {
    return exact::to_double(
        exact::multiply_by_integer(unit, units), context);
}

}  // namespace

FeeModel build_fee_model(
    const FeeSpecV1& spec,
    const std::vector<exact::Decimal>& prices,
    FeeMode mode) {
    if (spec.aggregation != "per_trade") {
        throw std::invalid_argument("unsupported fee aggregation: " + spec.aggregation);
    }
    const RoundingMode rounding = parse_rounding_mode(spec.rounding_mode);

    require_non_negative(spec.minimum_commission_cny, "minimum_commission_cny");
    require_non_negative(spec.commission_rate, "commission_rate");
    require_non_negative(spec.sell_tax_rate, "sell_tax_rate");
    require_non_negative(spec.buy_other_rate, "buy_other_rate");
    require_non_negative(spec.sell_other_rate, "sell_other_rate");
    require_non_negative(spec.buy_slippage_rate, "buy_slippage_rate");
    require_non_negative(spec.sell_slippage_rate, "sell_slippage_rate");
    require_non_negative(spec.rounding_unit_cny, "rounding_unit_cny");
    if (mode == FeeMode::Exact) {
        require_positive(spec.rounding_unit_cny, "rounding_unit_cny");
    }

    FeeModel model;
    model.mode = mode;
    model.rounding = rounding;
    model.unit = spec.rounding_unit_cny;
    model.unit_positive = !exact::is_zero(spec.rounding_unit_cny);
    model.unit_double = exact::to_double(spec.rounding_unit_cny, "rounding_unit_cny");
    model.minimum_commission = spec.minimum_commission_cny;
    model.securities.reserve(prices.size());

    const exact::Decimal zero{cpp_int{0}, 0};
    const exact::Decimal commission_active =
        (exact::is_zero(spec.commission_rate) &&
         exact::is_zero(spec.minimum_commission_cny))
            ? zero
            : exact::Decimal{cpp_int{1}, 0};
    const exact::Decimal sell_tax_active =
        exact::is_zero(spec.sell_tax_rate) ? zero
                                           : exact::Decimal{cpp_int{1}, 0};
    const exact::Decimal buy_other_active =
        exact::is_zero(spec.buy_other_rate) ? zero
                                            : exact::Decimal{cpp_int{1}, 0};
    const exact::Decimal sell_other_active =
        exact::is_zero(spec.sell_other_rate) ? zero
                                             : exact::Decimal{cpp_int{1}, 0};
    const exact::Decimal buy_slip_active =
        exact::is_zero(spec.buy_slippage_rate) ? zero
                                               : exact::Decimal{cpp_int{1}, 0};
    const exact::Decimal sell_slip_active =
        exact::is_zero(spec.sell_slippage_rate) ? zero
                                                : exact::Decimal{cpp_int{1}, 0};

    for (std::size_t index = 0; index < prices.size(); ++index) {
        const exact::Decimal& price = prices[index];
        FeeModel::Security security;

        // Buy side: commission, zero tax, other, slippage.
        security.rate_price[0][0] = exact::multiply(spec.commission_rate, price);
        security.rate_price[0][1] = zero;
        security.rate_price[0][2] = exact::multiply(spec.buy_other_rate, price);
        security.rate_price[0][3] =
            exact::multiply(spec.buy_slippage_rate, price);

        // Sell side.
        security.rate_price[1][0] = exact::multiply(spec.commission_rate, price);
        security.rate_price[1][1] = exact::multiply(spec.sell_tax_rate, price);
        security.rate_price[1][2] = exact::multiply(spec.sell_other_rate, price);
        security.rate_price[1][3] =
            exact::multiply(spec.sell_slippage_rate, price);

        security.active_components[0] =
            (exact::is_zero(commission_active) ? 0 : 1) +
            (exact::is_zero(buy_other_active) ? 0 : 1) +
            (exact::is_zero(buy_slip_active) ? 0 : 1);
        security.active_components[1] =
            (exact::is_zero(commission_active) ? 0 : 1) +
            (exact::is_zero(sell_tax_active) ? 0 : 1) +
            (exact::is_zero(sell_other_active) ? 0 : 1) +
            (exact::is_zero(sell_slip_active) ? 0 : 1);

        if (model.unit_positive) {
            for (int side = 0; side < 2; ++side) {
                for (int component = 0; component < 4; ++component) {
                    security.over_unit[side][component] = exact::ratio(
                        security.rate_price[side][component], model.unit);
                }
            }
            security.minimum_over_unit =
                exact::ratio(spec.minimum_commission_cny, model.unit);
        }
        model.securities.push_back(std::move(security));
    }
    return model;
}

PricedLeg price_leg(
    const FeeModel& model,
    const FeeModel::Security& security,
    int side,
    std::int64_t shares) {
    if (side != 0 && side != 1) {
        throw std::invalid_argument("fee side must be buy (0) or sell (1)");
    }
    PricedLeg result;
    if (shares <= 0) {
        return result;
    }

    exact::Decimal raw_components[4] = {
        exact::multiply_by_integer(
            security.rate_price[side][0], cpp_int{shares}),
        exact::multiply_by_integer(
            security.rate_price[side][1], cpp_int{shares}),
        exact::multiply_by_integer(
            security.rate_price[side][2], cpp_int{shares}),
        exact::multiply_by_integer(
            security.rate_price[side][3], cpp_int{shares}),
    };
    if (exact::compare(raw_components[0], model.minimum_commission) < 0) {
        raw_components[0] = model.minimum_commission;
    }

    cpp_int units[4] = {0, 0, 0, 0};
    if (model.unit_positive) {
        for (int component = 0; component < 4; ++component) {
            units[component] = rounded_units_shares(
                security.over_unit[side][component],
                shares,
                model.rounding);
        }
        const cpp_int minimum_units = rounded_units_rational(
            security.minimum_over_unit.numerator,
            security.minimum_over_unit.denominator,
            model.rounding);
        if (units[0] < minimum_units) {
            units[0] = minimum_units;
        }
    }

    double component_values[4] = {0.0, 0.0, 0.0, 0.0};
    if (model.unit_positive) {
        for (int component = 0; component < 4; ++component) {
            component_values[component] = component_value(
                model.unit, units[component], "actual fee component");
            result.components[component] = component_values[component];
            result.units[component] = units[component];
        }
    } else {
        for (int component = 0; component < 4; ++component) {
            component_values[component] = exact::to_double(
                raw_components[component], "actual fee component");
            result.components[component] = component_values[component];
        }
    }

    const double leg_actual =
        ((component_values[0] + component_values[1]) +
         component_values[2]) +
        component_values[3];
    result.actual_cny = leg_actual;

    double leg_model = leg_actual;
    if (model.mode == FeeMode::ConservativeUpperBound) {
        exact::Decimal raw_total = exact::add(
            exact::add(
                exact::add(raw_components[0], raw_components[1]),
                raw_components[2]),
            raw_components[3]);
        const double raw_total_cny =
            exact::to_double(raw_total, "model fee total");
        const double allowance =
            model.unit_double *
            static_cast<double>(security.active_components[side]);
        leg_model = raw_total_cny + allowance;
    }
    result.model_cny = leg_model;
    return result;
}

FeeEvaluation evaluate_fees(
    const FeeModel& model,
    const std::vector<std::int64_t>& buy,
    const std::vector<std::int64_t>& sell) {
    const std::size_t n = model.securities.size();
    if (buy.size() != n || sell.size() != n) {
        throw std::invalid_argument("fee legs must match the asset axis");
    }
    FeeEvaluation result;
    result.has_units = model.unit_positive;
    result.actual_components.assign(n * 2 * 4, 0.0);
    if (model.unit_positive) {
        result.exact_units.assign(n * 2 * 4, cpp_int{0});
    }

    const std::vector<std::int64_t>* legs[2] = {&buy, &sell};
    for (int side = 0; side < 2; ++side) {
        for (std::size_t index = 0; index < n; ++index) {
            const std::int64_t shares = (*legs[side])[index];
            if (shares <= 0) {
                continue;
            }
            const PricedLeg leg = price_leg(
                model, model.securities[index], side, shares);
            const std::size_t base =
                (index * 2 + static_cast<std::size_t>(side)) * 4;
            for (int component = 0; component < 4; ++component) {
                result.actual_components[base + component] =
                    leg.components[component];
                if (model.unit_positive) {
                    result.exact_units[base + component] =
                        leg.units[component];
                }
            }
            result.actual_total += leg.actual_cny;
            result.model_total += leg.model_cny;
        }
    }
    return result;
}

}  // namespace lotsolve::fees
