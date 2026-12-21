#include "root_cert.hpp"


#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <new>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "evaluate.hpp"
#include "exact.hpp"
#include "fees.hpp"
#include "input.hpp"
#include "proof_psd.hpp"


namespace lotsolve::root_cert {
namespace {

using Clock = std::chrono::steady_clock;
using exact::Decimal;
using fees::FeeModel;
using fees::RoundingMode;

constexpr std::uint64_t kNoEffectiveCap =
    std::numeric_limits<std::uint64_t>::max();
constexpr std::int64_t kMaxExactShare = (std::int64_t{1} << 53) - 1;

double seconds_since(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

struct Deadline {
    Clock::time_point start;
    double limit_seconds = 0.0;

    bool expired() const {
        return seconds_since(start) >= limit_seconds;
    }
};

cpp_int pow10_int(int exponent) {
    if (exponent < 0) {
        throw std::logic_error("internal negative decimal power");
    }
    cpp_int result = 1;
    cpp_int base = 10;
    int remaining = exponent;
    while (remaining > 0) {
        if ((remaining & 1) != 0) {
            result *= base;
        }
        remaining >>= 1;
        if (remaining > 0) {
            base *= base;
        }
    }
    return result;
}

const cpp_int& pow10_cached(int exponent, std::map<int, cpp_int>& cache) {
    auto position = cache.find(exponent);
    if (position != cache.end()) {
        return position->second;
    }
    auto inserted = cache.emplace(exponent, pow10_int(exponent));
    return inserted.first->second;
}

cpp_int scale_decimal(
    const Decimal& value,
    int money_exponent,
    std::map<int, cpp_int>& pow10_cache) {
    if (exact::is_zero(value)) {
        return 0;
    }
    const int shift = value.exponent + money_exponent;
    if (shift < 0) {
        throw std::logic_error("internal decimal money scale underflow");
    }
    return value.coefficient * pow10_cached(shift, pow10_cache);
}

void update_binary_exponent(double value, int& dyadic_exponent) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument("root certificate binary64 value must be finite");
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const int biased = static_cast<int>((bits >> 52) & 0x7ffULL);
    const std::uint64_t fraction = bits & ((std::uint64_t{1} << 52) - 1);
    if (biased == 0 && fraction == 0) {
        return;
    }
    const int exponent = biased == 0 ? -1074 : biased - 1023 - 52;
    if (exponent < 0) {
        dyadic_exponent = std::max(dyadic_exponent, -exponent);
    }
}

cpp_int scale_binary64(
    double value,
    int dyadic_exponent,
    const char* name) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument(
            std::string("root certificate ") + name + " must be finite");
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const bool negative = (bits >> 63) != 0;
    const int biased = static_cast<int>((bits >> 52) & 0x7ffULL);
    const std::uint64_t fraction = bits & ((std::uint64_t{1} << 52) - 1);
    if (biased == 0 && fraction == 0) {
        return 0;
    }
    std::uint64_t mantissa = 0;
    int exponent = 0;
    if (biased == 0) {
        mantissa = fraction;
        exponent = -1074;
    } else {
        mantissa = (std::uint64_t{1} << 52) | fraction;
        exponent = biased - 1023 - 52;
    }
    const int shift = exponent + dyadic_exponent;
    if (shift < 0) {
        throw std::logic_error("internal binary64 dyadic scale underflow");
    }
    cpp_int result = mantissa;
    result <<= static_cast<unsigned>(shift);
    if (negative) {
        result = -result;
    }
    return result;
}

cpp_int rounded_units_rational(
    const cpp_int& numerator,
    const cpp_int& denominator,
    RoundingMode mode) {
    if (numerator == 0) {
        return 0;
    }
    if (numerator < 0 || denominator <= 0) {
        throw std::logic_error("internal fee ratio is out of range");
    }
    switch (mode) {
        case RoundingMode::HalfUp:
            return (2 * numerator + denominator) / (2 * denominator);
        case RoundingMode::Ceiling:
            return (numerator + denominator - 1) / denominator;
        case RoundingMode::Floor:
            return numerator / denominator;
    }
    throw std::logic_error("unreachable fee rounding mode");
}

struct FastRatio {
    std::uint64_t numerator = 0;
    std::uint64_t denominator = 1;
    std::uint64_t max_shares = std::numeric_limits<std::uint64_t>::max();
};

struct FastLeg {
    bool usable = false;
    std::array<FastRatio, 4> ratios{};
};

struct FeeContext {
    const FeeModel* model = nullptr;
    cpp_int unit_int = 0;
    cpp_int minimum_units = 0;

    bool fast_ready = false;
    std::uint64_t unit_u64 = 0;
    std::uint64_t minimum_units_u64 = 0;
    std::uint64_t max_total_units = 0;
    std::vector<std::array<FastLeg, 2>> fast_legs;
};

bool small_u64(const cpp_int& value, std::uint64_t& out) {
    if (value < 0 ||
        value > std::numeric_limits<std::uint64_t>::max()) {
        return false;
    }
    out = value.convert_to<std::uint64_t>();
    return true;
}

void prepare_fast_fee_path(const FeeModel& model, FeeContext& context) {
    context.fast_ready = false;
    context.fast_legs.clear();
    std::uint64_t unit = 0;
    if (!small_u64(context.unit_int, unit) || unit == 0) {
        return;
    }
    std::uint64_t minimum = 0;
    if (!small_u64(context.minimum_units, minimum)) {
        return;
    }
    const std::uint64_t max_total =
        std::numeric_limits<std::uint64_t>::max() / unit;
    if (minimum > max_total) {
        return;
    }
    context.unit_u64 = unit;
    context.minimum_units_u64 = minimum;
    context.max_total_units = max_total;
    context.fast_legs.resize(model.securities.size());
    for (std::size_t index = 0; index < model.securities.size(); ++index) {
        const auto& security = model.securities[index];
        for (int side = 0; side < 2; ++side) {
            FastLeg& leg = context.fast_legs[index][side];
            bool usable = true;
            for (int component = 0; component < 4; ++component) {
                const auto& ratio = security.over_unit[side][component];
                if (ratio.numerator < 0) {
                    usable = false;
                    break;
                }
                if (ratio.numerator == 0) {
                    continue;
                }
                std::uint64_t numerator = 0;
                std::uint64_t denominator = 0;
                if (!small_u64(ratio.numerator, numerator) ||
                    !small_u64(ratio.denominator, denominator) ||
                    denominator == 0) {
                    usable = false;
                    break;
                }
                FastRatio& fast = leg.ratios[component];
                fast.numerator = numerator;
                fast.denominator = denominator;
                fast.max_shares =
                    std::numeric_limits<std::uint64_t>::max() / numerator;
            }
            leg.usable = usable;
        }
    }
    context.fast_ready = true;
}

const FastLeg* fast_leg_for(
    const FeeContext& context,
    std::size_t index,
    int side) {
    if (!context.fast_ready || index >= context.fast_legs.size()) {
        return nullptr;
    }
    return &context.fast_legs[index][static_cast<std::size_t>(side)];
}

bool rounded_small_units(
    const FastRatio& ratio,
    std::uint64_t shares,
    RoundingMode mode,
    std::uint64_t max_units,
    std::uint64_t& out) {
    if (ratio.numerator == 0) {
        out = 0;
        return true;
    }
    if (shares > ratio.max_shares) {
        return false;
    }
    const std::uint64_t product = ratio.numerator * shares;
    std::uint64_t units = product / ratio.denominator;
    const std::uint64_t remainder = product % ratio.denominator;
    bool round_up = false;
    switch (mode) {
        case RoundingMode::HalfUp:
            round_up = remainder >= ratio.denominator - remainder;
            break;
        case RoundingMode::Ceiling:
            round_up = remainder != 0;
            break;
        case RoundingMode::Floor:
            break;
        default:
            return false;
    }
    if (round_up) {
        if (units == std::numeric_limits<std::uint64_t>::max()) {
            return false;
        }
        ++units;
    }
    if (units > max_units) {
        return false;
    }
    out = units;
    return true;
}

bool leg_fee_fast(
    const FeeContext& context,
    const FastLeg& leg,
    std::int64_t shares,
    std::uint64_t& result) {
    if (!context.fast_ready || !leg.usable) {
        return false;
    }
    const RoundingMode mode = context.model->rounding;
    const std::uint64_t share_count = static_cast<std::uint64_t>(shares);
    const std::uint64_t max_total = context.max_total_units;
    std::uint64_t commission = 0;
    if (!rounded_small_units(
            leg.ratios[0], share_count, mode, max_total, commission)) {
        return false;
    }
    if (commission < context.minimum_units_u64) {
        commission = context.minimum_units_u64;
    }
    std::uint64_t total = commission;
    for (int component = 1; component < 4; ++component) {
        std::uint64_t part = 0;
        if (!rounded_small_units(
                leg.ratios[component], share_count, mode, max_total, part)) {
            return false;
        }
        if (part > max_total - total) {
            return false;
        }
        total += part;
    }
    result = total * context.unit_u64;
    return true;
}

// Rebuilds one net order fee from exact per-order component ratios and the
// snapshot rounding mode.  Zero shares have zero fee, including no minimum.
cpp_int leg_fee_int(
    const FeeContext& context,
    const FeeModel::Security& security,
    int side,
    std::int64_t shares,
    const FastLeg* fast_leg) {
    if (shares <= 0) {
        return 0;
    }
    std::uint64_t fast_result = 0;
    if (fast_leg != nullptr &&
        leg_fee_fast(context, *fast_leg, shares, fast_result)) {
        return cpp_int(fast_result);
    }
    const RoundingMode mode = context.model->rounding;
    const auto& commission = security.over_unit[side][0];
    cpp_int commission_units = 0;
    if (commission.numerator != 0) {
        commission_units = rounded_units_rational(
            commission.numerator * shares, commission.denominator, mode);
    }
    if (commission_units < context.minimum_units) {
        commission_units = context.minimum_units;
    }
    cpp_int total_units = commission_units;
    for (int component = 1; component < 4; ++component) {
        const auto& ratio = security.over_unit[side][component];
        if (ratio.numerator != 0) {
            total_units += rounded_units_rational(
                ratio.numerator * shares, ratio.denominator, mode);
        }
    }
    if (total_units == 0) {
        return 0;
    }
    return context.unit_int * total_units;
}

struct RowPlan {
    std::int64_t prior = 0;
    std::int64_t buy_inc = 1;
    std::int64_t sell_inc = 1;
    std::int64_t reg_first = 0;
    std::int64_t reg_last = 0;
    std::uint64_t reg_count = 0;
    std::int64_t small_amount = 0;
    std::int64_t odd_amount = 0;
    std::int64_t odd_first_lot = 0;
    std::int64_t odd_last_lot = 0;
    std::uint64_t odd_lots_count = 0;
    std::int64_t buy_first = 0;
    std::int64_t buy_last = 0;
    std::uint64_t buy_count = 0;
    std::uint64_t row_count = 1;
};

std::uint64_t first_units(std::int64_t threshold, std::int64_t increment) {
    if (increment <= 0) {
        throw std::invalid_argument("share increment must be positive");
    }
    if (threshold <= 0) {
        return 1;
    }
    std::uint64_t quotient = static_cast<std::uint64_t>(threshold / increment);
    if (threshold % increment != 0) {
        ++quotient;
    }
    return quotient == 0 ? 1 : quotient;
}

RowPlan build_row_plan(const input::SolverInputV1& solver_input, std::size_t index) {
    const std::int64_t prior = solver_input.qprior[index];
    const std::int64_t sellable = solver_input.sellable[index];
    const std::int64_t buy_upper = solver_input.buy_upper[index];
    const bool buy_allowed = solver_input.buy_allowed[index] != 0;
    const bool sell_allowed = solver_input.sell_allowed[index] != 0;
    const bool odd_allowed = solver_input.odd_lot_sell_allowed[index] != 0;
    const std::int64_t buy_inc = solver_input.buy_increment[index];
    const std::int64_t sell_inc = solver_input.sell_increment[index];
    const std::int64_t min_buy = solver_input.min_buy_shares[index];
    const std::int64_t min_sell = solver_input.min_sell_shares[index];

    if (prior < 0 || prior > kMaxExactShare) {
        throw std::invalid_argument("prior share count exceeds exact range");
    }
    if (sellable < 0 || sellable > prior) {
        throw std::invalid_argument("sellable share count is out of range");
    }
    if (buy_upper < 0 || buy_upper > kMaxExactShare) {
        throw std::invalid_argument("buy_upper must be non-negative exact");
    }
    if (buy_inc <= 0 || buy_inc > kMaxExactShare ||
        sell_inc <= 0 || sell_inc > kMaxExactShare) {
        throw std::invalid_argument("share increments must be positive");
    }
    if (min_buy < 0 || min_buy > kMaxExactShare ||
        min_sell < 0 || min_sell > kMaxExactShare) {
        throw std::invalid_argument("share minimums must be non-negative");
    }

    RowPlan plan;
    plan.prior = prior;
    plan.buy_inc = buy_inc;
    plan.sell_inc = sell_inc;

    if (buy_allowed && buy_upper > 0) {
        const std::int64_t threshold = min_buy > 0 ? min_buy : buy_inc;
        const std::uint64_t first = first_units(threshold, buy_inc);
        const std::uint64_t last = static_cast<std::uint64_t>(buy_upper / buy_inc);
        if (last >= first) {
            plan.buy_first = static_cast<std::int64_t>(first) * buy_inc;
            plan.buy_last = static_cast<std::int64_t>(last) * buy_inc;
            plan.buy_count = last - first + 1;
            if (prior > kMaxExactShare - plan.buy_last) {
                throw std::invalid_argument("legal target holding exceeds exact share bound");
            }
        }
    }

    if (sell_allowed) {
        const std::int64_t upper = std::min(prior, sellable);
        if (upper > 0) {
            const std::int64_t threshold = min_sell > 0 ? min_sell : sell_inc;
            const std::uint64_t first = first_units(threshold, sell_inc);
            const std::uint64_t last = static_cast<std::uint64_t>(upper / sell_inc);
            if (last >= first) {
                plan.reg_first = static_cast<std::int64_t>(first) * sell_inc;
                plan.reg_last = static_cast<std::int64_t>(last) * sell_inc;
                plan.reg_count = last - first + 1;
            }
            if (min_sell > 0 && prior > 0 && prior < min_sell &&
                sellable >= prior) {
                plan.small_amount = prior;
            }
            if (odd_allowed) {
                const std::int64_t remainder = prior % sell_inc;
                if (remainder != 0 && remainder <= sellable && remainder <= upper) {
                    plan.odd_amount = remainder;
                    const std::uint64_t k_min = first_units(threshold, sell_inc);
                    const std::uint64_t k_max = static_cast<std::uint64_t>(
                        (upper - remainder) / sell_inc);
                    if (k_max >= k_min) {
                        plan.odd_first_lot =
                            remainder + static_cast<std::int64_t>(k_min) * sell_inc;
                        plan.odd_last_lot =
                            remainder + static_cast<std::int64_t>(k_max) * sell_inc;
                        plan.odd_lots_count = k_max - k_min + 1;
                    }
                }
            }
        }
    }

    const std::uint64_t overlap =
        (plan.small_amount != 0 && plan.odd_amount != 0 &&
         plan.small_amount == plan.odd_amount)
            ? 1
            : 0;
    const std::uint64_t sell_count =
        plan.reg_count +
        (plan.small_amount != 0 ? 1 : 0) +
        (plan.odd_amount != 0 ? 1 : 0) +
        plan.odd_lots_count - overlap;
    if (sell_count > std::numeric_limits<std::uint64_t>::max() - 1 - plan.buy_count) {
        throw std::overflow_error("row state count overflows uint64");
    }
    plan.row_count = 1 + sell_count + plan.buy_count;
    return plan;
}

struct ScaledInputs {
    int money_exponent = 0;
    int dyadic_exponent = 0;

    cpp_int A = 0;
    cpp_int lo = 0;
    cpp_int hi = 0;
    cpp_int A2 = 0;
    std::vector<cpp_int> price;
    cpp_int unit_int = 0;

    cpp_int D = 1;
    cpp_int D2 = 1;
    cpp_int D3 = 1;
    cpp_int D4 = 1;
    cpp_int C = 0;
    cpp_int U = 0;
    cpp_int denom = 0;

    std::vector<cpp_int> AI;
    std::vector<cpp_int> DI;
    std::vector<cpp_int> BI;
    std::vector<cpp_int> FI;
    cpp_int LI = 0;
    cpp_int EI = 0;
    bool has_cap = false;
    cpp_int CI = 0;

    std::vector<cpp_int> VI;
    cpp_int MPI = 0;
    cpp_int MMI = 0;

    cpp_int etaCoef = 0;
};

bool build_scaled_inputs(
    const input::SolverInputV1& solver_input,
    const CertifyRequest& request,
    const Deadline& deadline,
    ScaledInputs& scaled) {
    const std::size_t n = solver_input.n;
    const std::size_t k = solver_input.k;
    if (n == 0) {
        throw std::invalid_argument("solver_input must contain at least one asset");
    }
    if (k != 0 && n > std::numeric_limits<std::size_t>::max() / k) {
        throw std::overflow_error("asset/factor axis size overflows size_t");
    }
    if (k != 0 && k > std::numeric_limits<std::size_t>::max() / k) {
        throw std::overflow_error("factor axis size overflows size_t");
    }
    const std::size_t nk = n * k;
    const std::size_t kk = k * k;
    if (solver_input.B.size() != nk || solver_input.F_used.size() != kk ||
        solver_input.alpha_eff.size() != n || solver_input.d_used.size() != n ||
        solver_input.price_decimal.size() != n ||
        solver_input.qprior.size() != n || solver_input.sellable.size() != n ||
        solver_input.buy_upper.size() != n ||
        solver_input.buy_increment.size() != n ||
        solver_input.sell_increment.size() != n ||
        solver_input.min_buy_shares.size() != n ||
        solver_input.min_sell_shares.size() != n ||
        solver_input.buy_allowed.size() != n ||
        solver_input.sell_allowed.size() != n ||
        solver_input.odd_lot_sell_allowed.size() != n ||
        solver_input.fee_model.securities.size() != n) {
        throw std::invalid_argument("solver_input axis shapes are inconsistent");
    }

    const fees::FeeMode mode = solver_input.fee_mode;
    if (mode != fees::FeeMode::Exact) {
        throw std::invalid_argument(
            "root certificate supports exact fee mode only");
    }
    if (solver_input.fee_model.mode != mode) {
        throw std::invalid_argument("fee_model mode does not match solver_input.fee_mode");
    }
    if (!solver_input.fee_model.unit_positive ||
        exact::is_zero(solver_input.fee_model.unit) ||
        exact::is_negative(solver_input.fee_model.unit)) {
        throw std::invalid_argument(
            "exact root certificate requires a positive rounding unit");
    }

    // Dynamic decimal money scale covering full precision of notional,
    // allowed budget offsets, every price, and the fee unit.
    int minimum_decimal_exponent = 0;
    bool saw_nonzero_decimal = false;
    const auto consider_decimal = [&](const Decimal& value) {
        if (exact::is_zero(value)) {
            return;
        }
        if (!saw_nonzero_decimal ||
            value.exponent < minimum_decimal_exponent) {
            minimum_decimal_exponent = value.exponent;
            saw_nonzero_decimal = true;
        }
    };
    consider_decimal(solver_input.planning_notional_decimal);
    consider_decimal(solver_input.allowed_under_decimal);
    consider_decimal(solver_input.allowed_over_decimal);
    consider_decimal(solver_input.fee_model.unit);
    for (const Decimal& price : solver_input.price_decimal) {
        consider_decimal(price);
    }
    scaled.money_exponent =
        (saw_nonzero_decimal && minimum_decimal_exponent < 0)
            ? -minimum_decimal_exponent
            : 0;

    std::map<int, cpp_int> pow10_cache;
    scaled.A = scale_decimal(
        solver_input.planning_notional_decimal,
        scaled.money_exponent,
        pow10_cache);
    const cpp_int allowed_under = scale_decimal(
        solver_input.allowed_under_decimal,
        scaled.money_exponent,
        pow10_cache);
    const cpp_int allowed_over = scale_decimal(
        solver_input.allowed_over_decimal,
        scaled.money_exponent,
        pow10_cache);
    if (scaled.A <= 0) {
        throw std::invalid_argument("planning notional must be positive");
    }
    scaled.lo = scaled.A - allowed_under;
    scaled.hi = scaled.A + allowed_over;
    scaled.A2 = scaled.A * scaled.A;
    scaled.price.resize(n);
    for (std::size_t index = 0; index < n; ++index) {
        if ((index & 511) == 511 && deadline.expired()) {
            return false;
        }
        scaled.price[index] = scale_decimal(
            solver_input.price_decimal[index],
            scaled.money_exponent,
            pow10_cache);
        if (scaled.price[index] <= 0) {
            throw std::invalid_argument("price_decimal must be positive");
        }
    }
    scaled.unit_int = scale_decimal(
        solver_input.fee_model.unit, scaled.money_exponent, pow10_cache);
    if (scaled.unit_int <= 0) {
        throw std::invalid_argument("fee rounding unit must be positive exact");
    }

    // Common dyadic denominator D = 2^dyadic_exponent covering every used
    // finite binary64 value including witness tangent and multipliers.
    int dyadic = 0;
    const auto consider_binary = [&](double value) {
        update_binary_exponent(value, dyadic);
    };
    consider_binary(solver_input.lambda_risk);
    consider_binary(solver_input.eta_turnover);
    for (double value : solver_input.alpha_eff) consider_binary(value);
    for (double value : solver_input.d_used) consider_binary(value);
    for (double value : solver_input.B) consider_binary(value);
    for (double value : solver_input.F_used) consider_binary(value);
    if (solver_input.has_hard_variance_cap) {
        consider_binary(solver_input.hard_variance_cap);
    }
    if (request.has_witness) {
        for (double value : request.tangent_v) consider_binary(value);
        consider_binary(request.mu_plus);
        consider_binary(request.mu_minus);
    }
    if (deadline.expired()) {
        return false;
    }
    scaled.dyadic_exponent = dyadic;
    scaled.D = cpp_int(1) << static_cast<unsigned>(dyadic);
    scaled.D2 = cpp_int(1) << static_cast<unsigned>(2 * dyadic);
    scaled.D3 = cpp_int(1) << static_cast<unsigned>(3 * dyadic);
    scaled.D4 = cpp_int(1) << static_cast<unsigned>(4 * dyadic);
    scaled.C = scaled.A * scaled.D3;
    scaled.U = scaled.A * scaled.D4;
    scaled.denom = scaled.A2 * scaled.D4;

    scaled.AI.resize(n);
    scaled.DI.resize(n);
    for (std::size_t index = 0; index < n; ++index) {
        if ((index & 511) == 511 && deadline.expired()) {
            return false;
        }
        scaled.AI[index] = scale_binary64(
            solver_input.alpha_eff[index], dyadic, "alpha_eff");
        scaled.DI[index] = scale_binary64(
            solver_input.d_used[index], dyadic, "d_used");
    }
    scaled.LI = scale_binary64(solver_input.lambda_risk, dyadic, "lambda_risk");
    scaled.EI = scale_binary64(solver_input.eta_turnover, dyadic, "eta_turnover");
    scaled.etaCoef = scaled.EI * scaled.C;
    if (solver_input.has_hard_variance_cap) {
        scaled.has_cap = true;
        scaled.CI = scale_binary64(
            solver_input.hard_variance_cap, dyadic, "hard_variance_cap");
    }
    scaled.BI.resize(nk);
    for (std::size_t index = 0; index < nk; ++index) {
        if ((index & 4095) == 4095 && deadline.expired()) {
            return false;
        }
        scaled.BI[index] = scale_binary64(
            solver_input.B[index], dyadic, "B");
    }
    scaled.FI.resize(kk);
    for (std::size_t index = 0; index < kk; ++index) {
        if ((index & 4095) == 4095 && deadline.expired()) {
            return false;
        }
        scaled.FI[index] = scale_binary64(
            solver_input.F_used[index], dyadic, "F_used");
    }
    if (request.has_witness) {
        scaled.VI.resize(k);
        for (std::size_t factor = 0; factor < k; ++factor) {
            scaled.VI[factor] = scale_binary64(
                request.tangent_v[factor], dyadic, "tangent_v");
        }
        scaled.MPI = scale_binary64(request.mu_plus, dyadic, "mu_plus");
        scaled.MMI = scale_binary64(request.mu_minus, dyadic, "mu_minus");
    }
    if (deadline.expired()) {
        return false;
    }
    return true;
}

// Exact point objective in the common A^2 D^4 scale.  Uses evaluate::validate_shares
// solely as the strict share-legality precondition, then integer arithmetic.
bool compute_point(
    const input::SolverInputV1& solver_input,
    const CertifyRequest& request,
    const ScaledInputs& scaled,
    const FeeContext& fee_context,
    const Deadline& deadline,
    bool& feasible,
    cpp_int& objective_num) {
    if (deadline.expired()) {
        return false;
    }
    lotsolve::evaluate::validate_shares(solver_input, request.q);
    if (deadline.expired()) {
        return false;
    }
    const std::size_t n = solver_input.n;
    const std::size_t k = solver_input.k;
    std::vector<cpp_int> gnum(k, cpp_int(0));
    cpp_int sum_a = 0;
    cpp_int market_value = 0;
    cpp_int idio_base = 0;
    for (std::size_t index = 0; index < n; ++index) {
        if ((index & 127) == 127 && deadline.expired()) {
            return false;
        }
        const std::int64_t target = request.q[index];
        const std::int64_t prior = solver_input.qprior[index];
        cpp_int value = scaled.price[index] * target;
        const cpp_int prev = scaled.price[index] * prior;
        const cpp_int difference = value >= prev ? value - prev : prev - value;
        cpp_int fee_int = 0;
        if (target > prior) {
            fee_int = leg_fee_int(
                fee_context,
                solver_input.fee_model.securities[index],
                0,
                target - prior,
                fast_leg_for(fee_context, index, 0));
        } else if (target < prior) {
            fee_int = leg_fee_int(
                fee_context,
                solver_input.fee_model.securities[index],
                1,
                prior - target,
                fast_leg_for(fee_context, index, 1));
        }
        cpp_int term = scaled.AI[index] * value - scaled.EI * difference;
        term *= scaled.C;
        if (fee_int != 0) {
            term -= fee_int * scaled.U;
        }
        sum_a += term;
        cpp_int value_squared = value * value;
        idio_base += scaled.DI[index] * value_squared;
        market_value += value;
        if (k != 0) {
            const cpp_int* row = &scaled.BI[index * k];
            for (std::size_t factor = 0; factor < k; ++factor) {
                gnum[factor] += row[factor] * value;
            }
        }
    }
    if (deadline.expired()) {
        return false;
    }
    cpp_int systematic_num = 0;
    if (k != 0) {
        for (std::size_t row = 0; row < k; ++row) {
            cpp_int column_sum = 0;
            const cpp_int* f_row = &scaled.FI[row * k];
            for (std::size_t column = 0; column < k; ++column) {
                column_sum += f_row[column] * gnum[column];
            }
            systematic_num += gnum[row] * column_sum;
        }
    }
    if (deadline.expired()) {
        return false;
    }
    cpp_int idio_num = idio_base * scaled.D2;
    const bool budget_ok =
        market_value >= scaled.lo && market_value <= scaled.hi;
    bool cap_ok = true;
    if (scaled.has_cap) {
        const cpp_int variance_num = systematic_num + idio_num;
        const cpp_int cap_rhs = scaled.CI * scaled.A2 * scaled.D2;
        cap_ok = variance_num <= cap_rhs;
    }
    objective_num =
        sum_a - scaled.LI * (systematic_num + idio_num);
    feasible = budget_ok && cap_ok;
    return true;
}

bool plan_domain(
    const input::SolverInputV1& solver_input,
    std::uint64_t max_states,
    const Deadline& deadline,
    std::vector<RowPlan>& plans,
    std::uint64_t& total_states) {
    const std::size_t n = solver_input.n;
    plans.clear();
    plans.reserve(n);
    total_states = 0;
    for (std::size_t index = 0; index < n; ++index) {
        if ((index & 255) == 255 && deadline.expired()) {
            return false;
        }
        RowPlan plan = build_row_plan(solver_input, index);
        if (max_states != kNoEffectiveCap) {
            if (total_states <= max_states &&
                plan.row_count > max_states - total_states) {
                throw std::overflow_error(
                    "complete root proof domain exceeds max_states capacity");
            }
        }
        if (plan.row_count >
            std::numeric_limits<std::uint64_t>::max() - total_states) {
            throw std::overflow_error("total root domain state count overflows uint64");
        }
        total_states += plan.row_count;
        plans.push_back(plan);
    }
    if (deadline.expired()) {
        return false;
    }
    return true;
}

bool compute_bound(
    const input::SolverInputV1& solver_input,
    const ScaledInputs& scaled,
    const FeeContext& fee_context,
    std::uint64_t max_states,
    const Deadline& deadline,
    bool& timed_out,
    std::uint64_t& states,
    cpp_int& upper_num,
    const CertifyRequest& request,
    CertifyResult& cert) {
    timed_out = false;
    states = 0;
    const std::size_t n = solver_input.n;
    const std::size_t k = solver_input.k;

    if (deadline.expired()) {
        timed_out = true;
        return false;
    }
    const bool psd = lotsolve::proof::is_psd_exact(k, solver_input.F_used);
    if (!psd) {
        throw std::invalid_argument(
            "F_used must be positive semidefinite for root bound certification");
    }
    if (deadline.expired()) {
        timed_out = true;
        return false;
    }

    std::vector<RowPlan> plans;
    std::uint64_t total_states = 0;
    if (!plan_domain(
            solver_input,
            max_states,
            deadline,
            plans,
            total_states)) {
        timed_out = true;
        return false;
    }

    std::vector<cpp_int> fv(k, cpp_int(0));
    cpp_int vfv_num = 0;
    if (k != 0) {
        for (std::size_t row = 0; row < k; ++row) {
            if ((row & 15) == 15 && deadline.expired()) {
                timed_out = true;
                return false;
            }
            cpp_int sum = 0;
            const cpp_int* f_row = &scaled.FI[row * k];
            for (std::size_t column = 0; column < k; ++column) {
                sum += f_row[column] * scaled.VI[column];
            }
            fv[row] = sum;
        }
        for (std::size_t row = 0; row < k; ++row) {
            vfv_num += scaled.VI[row] * fv[row];
        }
    }
    if (deadline.expired()) {
        timed_out = true;
        return false;
    }

    const cpp_int tangent_constant = scaled.LI * vfv_num * scaled.A2;
    const cpp_int budget_constant =
        (scaled.MPI * scaled.hi - scaled.MMI * scaled.lo) * scaled.C;
    const cpp_int c0 = tangent_constant + budget_constant;
    const cpp_int two_li = 2 * scaled.LI;
    const cpp_int mu_diff_d3 = (scaled.MPI - scaled.MMI) * scaled.D3;

    std::vector<cpp_int> lin(n);
    std::vector<cpp_int> quad(n);
    for (std::size_t index = 0; index < n; ++index) {
        if ((index & 127) == 127 && deadline.expired()) {
            timed_out = true;
            return false;
        }
        cpp_int bfv = 0;
        if (k != 0) {
            const cpp_int* b_row = &scaled.BI[index * k];
            for (std::size_t factor = 0; factor < k; ++factor) {
                bfv += b_row[factor] * fv[factor];
            }
        }
        const cpp_int c_num = two_li * bfv + mu_diff_d3;
        lin[index] = (scaled.AI[index] * scaled.D3 - c_num) * scaled.A;
        quad[index] = scaled.LI * scaled.DI[index] * scaled.D2;
    }
    if (deadline.expired()) {
        timed_out = true;
        return false;
    }

    // Optional path only after exact PSD, domain planning and point admission.
    if (request.try_strict && cert.point_completed && cert.feasible) {
        // The skipped suffix argument assumes nondecreasing rounded fees on
        // each side. Refuse unknown schedules instead of trusting that premise.
        for (const auto& security : solver_input.fee_model.securities) {
            for (int side=0;side<2;++side) for (int j=0;j<4;++j) {
                const auto& rate=security.over_unit[side][j];
                if (rate.numerator<0 || (rate.numerator!=0 && rate.denominator<=0))
                    throw std::invalid_argument("unsupported nonmonotone leg fee");
            }
        }
        auto fee = [&](std::size_t row, int side, std::int64_t quantity) -> cpp_int {
            return leg_fee_int(fee_context, solver_input.fee_model.securities[row],
                               side, quantity, fast_leg_for(fee_context, row, side));
        };
        auto stop = [&]() { return deadline.expired(); };
        const bool complete = strict::certify(
            scaled, request.q, plans, c0, lin, quad, cert.objective_num,
            fee, stop, cert.raw_upper_num, upper_num, cert.stats, 65536,
            !scaled.has_cap);
        timed_out = cert.stats.timed_out;
        if (complete) {
            states = total_states;
        }
        return complete;
    }

    cpp_int sum_row_max = 0;
    std::uint64_t covered = 0;
    bool aborted = false;
    for (std::size_t index = 0; index < n; ++index) {
        if (deadline.expired()) {
            aborted = true;
            break;
        }
        const RowPlan& plan = plans[index];
        const FeeModel::Security& security =
            solver_input.fee_model.securities[index];
        const std::int64_t prior = solver_input.qprior[index];
        const cpp_int prev_value = scaled.price[index] * prior;
        bool has_best = false;
        cpp_int best = 0;
        std::uint64_t row_seen = 0;
        const auto consider = [&](std::int64_t target) -> bool {
            const cpp_int value = scaled.price[index] * target;
            const cpp_int difference =
                value >= prev_value ? value - prev_value : prev_value - value;
            cpp_int fee_int = 0;
            if (target > prior) {
                fee_int = leg_fee_int(
                    fee_context,
                    security,
                    0,
                    target - prior,
                    fast_leg_for(fee_context, index, 0));
            } else if (target < prior) {
                fee_int = leg_fee_int(
                    fee_context,
                    security,
                    1,
                    prior - target,
                    fast_leg_for(fee_context, index, 1));
            }
            const cpp_int value_squared = value * value;
            cpp_int score =
                lin[index] * value - quad[index] * value_squared;
            if (fee_int != 0) {
                score -= fee_int * scaled.U;
            }
            if (scaled.etaCoef != 0 && difference != 0) {
                score -= scaled.etaCoef * difference;
            }
            if (!has_best || score > best) {
                has_best = true;
                best = std::move(score);
            }
            ++covered;
            ++row_seen;
            if ((covered & 255) == 0 && deadline.expired()) {
                return false;
            }
            return true;
        };

        if (!consider(plan.prior)) {
            aborted = true;
            break;
        }
        if (plan.reg_count != 0) {
            std::int64_t quantity = plan.reg_first;
            for (std::uint64_t step = 0; step < plan.reg_count; ++step) {
                if (!consider(plan.prior - quantity)) {
                    aborted = true;
                    break;
                }
                if (step + 1 < plan.reg_count) {
                    quantity += plan.sell_inc;
                }
            }
            if (aborted) {
                break;
            }
        }
        if (plan.small_amount != 0) {
            if (!consider(plan.prior - plan.small_amount)) {
                aborted = true;
                break;
            }
        }
        if (plan.odd_amount != 0 &&
            !(plan.small_amount != 0 &&
              plan.small_amount == plan.odd_amount)) {
            if (!consider(plan.prior - plan.odd_amount)) {
                aborted = true;
                break;
            }
        }
        if (plan.odd_lots_count != 0) {
            std::int64_t quantity = plan.odd_first_lot;
            for (std::uint64_t step = 0; step < plan.odd_lots_count; ++step) {
                if (!consider(plan.prior - quantity)) {
                    aborted = true;
                    break;
                }
                if (step + 1 < plan.odd_lots_count) {
                    quantity += plan.sell_inc;
                }
            }
            if (aborted) {
                break;
            }
        }
        if (plan.buy_count != 0) {
            std::int64_t quantity = plan.buy_first;
            for (std::uint64_t step = 0; step < plan.buy_count; ++step) {
                if (!consider(plan.prior + quantity)) {
                    aborted = true;
                    break;
                }
                if (step + 1 < plan.buy_count) {
                    quantity += plan.buy_inc;
                }
            }
            if (aborted) {
                break;
            }
        }
        if (row_seen != plan.row_count) {
            throw std::logic_error("independent domain row count mismatch");
        }
        sum_row_max += best;
    }

    states = covered;
    if (aborted || deadline.expired()) {
        timed_out = true;
        return false;
    }
    upper_num = c0 + sum_row_max;
    states = total_states;
    return true;
}

}  // namespace

CertifyResult certify_root(
    const input::SolverInputV1& solver_input,
    const CertifyRequest& request) {
    CertifyResult result;
    const Clock::time_point overall_start = request.start;
    const auto finish_elapsed = [&]() {
        result.elapsed_seconds = seconds_since(overall_start);
        result.timed_out |= result.elapsed_seconds >= request.time_limit_seconds;
    };

    if (solver_input.fee_mode != fees::FeeMode::Exact ||
        solver_input.fee_model.mode != fees::FeeMode::Exact ||
        !solver_input.fee_model.unit_positive ||
        exact::is_zero(solver_input.fee_model.unit) ||
        exact::is_negative(solver_input.fee_model.unit)) {
        throw std::invalid_argument(
            "root certificate supports exact positive-unit fee mode only");
    }
    if (request.has_witness) {
        if (request.tangent_v.size() != solver_input.k) {
            throw std::invalid_argument("tangent_v length must equal factor count");
        }
        for (double value : request.tangent_v) {
            if (!std::isfinite(value)) {
                throw std::invalid_argument("tangent_v entries must be finite");
            }
        }
        if (!std::isfinite(request.mu_plus) ||
            !std::isfinite(request.mu_minus) ||
            request.mu_plus < 0.0 || request.mu_minus < 0.0) {
            throw std::invalid_argument(
                "root bound multipliers must be finite and non-negative");
        }
    }
    if (request.has_q && request.q.size() != solver_input.n) {
        throw std::invalid_argument("q length must equal asset count");
    }
    if (!std::isfinite(request.time_limit_seconds) ||
        request.time_limit_seconds < 0.0) {
        throw std::invalid_argument(
            "time_limit_seconds must be finite and non-negative");
    }
    const Deadline deadline{overall_start, request.time_limit_seconds};

    if (!request.has_q && !request.has_witness) {
        result.timed_out = deadline.expired();
        finish_elapsed();
        return result;
    }
    if (deadline.expired()) {
        result.timed_out = true;
        finish_elapsed();
        return result;
    }

    ScaledInputs scaled;
    if (!build_scaled_inputs(solver_input, request, deadline, scaled)) {
        result.timed_out = true;
        finish_elapsed();
        return result;
    }

    FeeContext fee_context;
    fee_context.model = &solver_input.fee_model;
    fee_context.unit_int = scaled.unit_int;
    if (solver_input.fee_model.securities.empty()) {
        throw std::invalid_argument("fee_model must contain per-asset terms");
    }
    const auto& minimum_ratio =
        solver_input.fee_model.securities[0].minimum_over_unit;
    fee_context.minimum_units = rounded_units_rational(
        minimum_ratio.numerator,
        minimum_ratio.denominator,
        solver_input.fee_model.rounding);
    prepare_fast_fee_path(solver_input.fee_model, fee_context);

    // Point first: completed point survives any later partial bound timeout.
    if (request.has_q) {
        const Clock::time_point point_start = Clock::now();
        bool feasible = false;
        cpp_int objective_num = 0;
        const bool completed = compute_point(
            solver_input,
            request,
            scaled,
            fee_context,
            deadline,
            feasible,
            objective_num);
        result.point_seconds = seconds_since(point_start);
        if (completed) {
            result.point_completed = true;
            result.feasible = feasible;
            result.objective_num = std::move(objective_num);
            result.objective_den = scaled.denom;
        } else {
            result.timed_out = true;
            finish_elapsed();
            return result;
        }
    }

    if (request.has_witness) {
        const Clock::time_point bound_start = Clock::now();
        bool timed_out = false;
        std::uint64_t states = 0;
        cpp_int upper_num = 0;
        const bool complete = compute_bound(
            solver_input,
            scaled,
            fee_context,
            request.max_states,
            deadline,
            timed_out,
            states,
            upper_num, request, result);
        result.bound_seconds = seconds_since(bound_start);
        result.states = states;
        if (timed_out) {
            result.timed_out = true;
        }
        if (complete) {
            if (result.point_completed && result.feasible &&
                upper_num < result.objective_num) {
                throw std::runtime_error(
                    "exact root upper bound is strictly below feasible point objective");
            }
            // Finishing a proof and promoting a better point are independent.
            if (!request.try_strict || !result.feasible)
                result.raw_upper_num = upper_num;
            if (!result.stats.better_q.empty()) {
                CertifyRequest other = request;
                other.q = result.stats.better_q;
                bool ok = false;
                cpp_int checked = 0;
                const bool complete_point = compute_point(
                    solver_input, other, scaled, fee_context, deadline, ok, checked);
                if (!complete_point) {
                    result.timed_out = true;
                    result.stats.better_q.clear();
                } else {
                    if (!ok || checked <= result.objective_num || checked > upper_num ||
                        (std::string(result.stats.method)=="residual" && checked!=upper_num))
                        throw std::logic_error("challenger failed independent exact check");
                    result.better_objective = std::move(checked);
                }
                result.bound_seconds = seconds_since(bound_start);
            }
            result.has_upper = true;
            result.upper_num = std::move(upper_num);
            result.upper_den = scaled.denom;
        }
    }
    finish_elapsed();
    return result;
}

}  // namespace lotsolve::root_cert
