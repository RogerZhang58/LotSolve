#include "root_fast.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <new>
#include <numeric>
#include <optional>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

#include "budget.hpp"
#include "domain.hpp"
#include "evaluate.hpp"
#include "exact.hpp"
#include "fees.hpp"
#include "input.hpp"
#include "root_fast_linear.hpp"

namespace lotsolve::root_fast {
namespace {

double risk_gradient(double lambda, double exposure) {
    if (lambda <= std::numeric_limits<double>::max() / 2.0) {
        return 2.0 * lambda * exposure;
    }
    return (lambda * exposure) * 2.0;
}


using Big = boost::multiprecision::cpp_int;
using Rat = boost::multiprecision::cpp_rational;

constexpr std::size_t kMaxFwIterations = 80;
constexpr std::size_t kImproveAlternatives = 384;
constexpr std::size_t kImproveRounds = 20;
constexpr std::size_t kScanPollInterval = 256;
constexpr std::size_t kPairSearchLimit = 8192;
constexpr std::size_t kPairAssessLimit = 512;

double nonnegative_double(double value, const char* name) {
    if (!std::isfinite(value)) {
        throw std::overflow_error(
            std::string("root_fast produced non-finite ") + name);
    }
    const double converted = value < 0.0 ? 0.0 : value;
    if (!std::isfinite(converted)) {
        throw std::overflow_error(
            std::string("root_fast produced out-of-range ") + name);
    }
    return converted;
}

Big pow10_big(int exponent) {
    Big result = 1;
    Big base = 10;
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

int big_bit_length_abs(const Big& value) {
    if (value == 0) {
        return 0;
    }
    const Big magnitude = value < 0 ? -value : value;
    return static_cast<int>(boost::multiprecision::msb(magnitude)) + 1;
}

int uint64_bit_length(std::uint64_t value) {
    if (value == 0) {
        return 0;
    }
    return 64 - __builtin_clzll(value);
}

Big big_from_u128(unsigned __int128 value) {
    const std::uint64_t lo = static_cast<std::uint64_t>(value);
    const std::uint64_t hi = static_cast<std::uint64_t>(value >> 64);
    Big result = hi;
    result <<= 64;
    result += lo;
    return result;
}

Big big_from_i128(__int128 value) {
    if (value < 0) {
        unsigned __int128 magnitude =
            static_cast<unsigned __int128>(-(value + 1));
        magnitude += 1;
        return -big_from_u128(magnitude);
    }
    return big_from_u128(static_cast<unsigned __int128>(value));
}

unsigned __int128 big_to_u128_nonneg(const Big& value) {
    if (value < 0) {
        throw std::overflow_error("root_fast exact value must be non-negative");
    }
    const Big mask = (Big(1) << 64) - 1;
    const Big lo_part = value & mask;
    const Big hi_part = value >> 64;
    const std::uint64_t lo = lo_part.convert_to<std::uint64_t>();
    const std::uint64_t hi = hi_part.convert_to<std::uint64_t>();
    return (static_cast<unsigned __int128>(hi) << 64) | lo;
}

long double u128_to_ld(unsigned __int128 value) {
    const std::uint64_t lo = static_cast<std::uint64_t>(value);
    const std::uint64_t hi = static_cast<std::uint64_t>(value >> 64);
    return static_cast<long double>(hi) * 18446744073709551616.0L +
           static_cast<long double>(lo);
}

struct Dyadic {
    std::int64_t mantissa = 0;
    int exponent = 0;
};

Dyadic to_dyadic(double value) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument("root_fast binary64 value must be finite");
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const bool negative = (bits >> 63) != 0;
    const int biased = static_cast<int>((bits >> 52) & 0x7ffULL);
    const std::uint64_t fraction =
        bits & ((std::uint64_t{1} << 52) - 1);
    std::uint64_t magnitude = 0;
    int exponent = 0;
    if (biased == 0) {
        if (fraction == 0) {
            return Dyadic{};
        }
        magnitude = fraction;
        exponent = -1074;
    } else {
        magnitude = (std::uint64_t{1} << 52) | fraction;
        exponent = biased - 1023 - 52;
    }
    while (magnitude != 0 && (magnitude & 1ULL) == 0) {
        magnitude >>= 1;
        ++exponent;
    }
    std::int64_t mantissa = static_cast<std::int64_t>(magnitude);
    if (negative) {
        mantissa = -mantissa;
    }
    return Dyadic{mantissa, exponent};
}

Big scaled_binary_big(const Dyadic& dyadic, int common_denominator_exp) {
    if (dyadic.mantissa == 0) {
        return 0;
    }
    const int shift = dyadic.exponent + common_denominator_exp;
    if (shift < 0) {
        throw std::logic_error("root_fast binary denominator exponent error");
    }
    const bool negative = dyadic.mantissa < 0;
    Big magnitude =
        negative ? -Big(dyadic.mantissa) : Big(dyadic.mantissa);
    if (shift > 0) {
        magnitude <<= shift;
    }
    return negative ? -magnitude : magnitude;
}

__int128 scaled_binary_i128(const Dyadic& dyadic, int common_denominator_exp) {
    if (dyadic.mantissa == 0) {
        return 0;
    }
    const int shift = dyadic.exponent + common_denominator_exp;
    if (shift < 0 || shift > 126) {
        throw std::logic_error("root_fast fast binary scaling error");
    }
    const bool negative = dyadic.mantissa < 0;
    const std::uint64_t abs_mantissa = static_cast<std::uint64_t>(
        negative ? -dyadic.mantissa : dyadic.mantissa);
    unsigned __int128 magnitude =
        static_cast<unsigned __int128>(abs_mantissa);
    magnitude <<= shift;
    const __int128 signed_value = static_cast<__int128>(magnitude);
    return negative ? -signed_value : signed_value;
}

Big scaled_decimal(const exact::Decimal& value, int common_exp) {
    if (value.coefficient == 0) {
        return 0;
    }
    const int shift = value.exponent - common_exp;
    if (shift < 0) {
        throw std::logic_error("root_fast decimal scale exponent error");
    }
    Big result = value.coefficient;
    if (shift > 0) {
        result *= pow10_big(shift);
    }
    return result;
}

Rat dyadic_to_rational(const Dyadic& dyadic) {
    if (dyadic.mantissa == 0) {
        return Rat(0);
    }
    Rat result(dyadic.mantissa);
    if (dyadic.exponent >= 0) {
        Big scale = 1;
        scale <<= dyadic.exponent;
        result *= Rat(scale);
    } else {
        Big scale = 1;
        scale <<= -dyadic.exponent;
        result /= Rat(scale);
    }
    return result;
}

Rat double_to_rational(double value) {
    return dyadic_to_rational(to_dyadic(value));
}

Big rounded_ratio_big(
    const Big& numerator,
    const Big& denominator,
    std::uint64_t shares,
    fees::RoundingMode mode) {
    if (numerator == 0 || shares == 0) {
        return 0;
    }
    if (numerator < 0 || denominator <= 0) {
        throw std::logic_error("root_fast invalid fee ratio");
    }
    const Big scaled = numerator * Big(shares);
    switch (mode) {
        case fees::RoundingMode::HalfUp:
            return (Big(2) * scaled + denominator) /
                   (Big(2) * denominator);
        case fees::RoundingMode::Ceiling:
            return (scaled + denominator - 1) / denominator;
        case fees::RoundingMode::Floor:
            return scaled / denominator;
    }
    throw std::logic_error("root_fast unreachable fee rounding mode");
}

unsigned __int128 rounded_ratio_u128(
    std::uint64_t numerator,
    std::uint64_t denominator,
    std::uint64_t shares,
    fees::RoundingMode mode) {
    if (numerator == 0 || shares == 0) {
        return 0;
    }
    const unsigned __int128 scaled =
        static_cast<unsigned __int128>(numerator) * shares;
    const unsigned __int128 den = denominator;
    switch (mode) {
        case fees::RoundingMode::HalfUp:
            return (static_cast<unsigned __int128>(2) * scaled + den) /
                   (static_cast<unsigned __int128>(2) * den);
        case fees::RoundingMode::Ceiling:
            return (scaled + den - 1) / den;
        case fees::RoundingMode::Floor:
            return scaled / den;
    }
    throw std::logic_error("root_fast unreachable fee rounding mode");
}

bool fits_u64_nonneg(const Big& value, std::uint64_t& out) {
    if (value < 0 ||
        value > std::numeric_limits<std::uint64_t>::max()) {
        return false;
    }
    out = value.convert_to<std::uint64_t>();
    return true;
}

struct FeeKernel {
    fees::RoundingMode rounding = fees::RoundingMode::HalfUp;
    Big min_units_big = 0;
    bool min_units_fast = false;
    unsigned __int128 min_units_u128 = 0;
    bool unit_ld_ok = false;
    long double unit_ld = 0.0L;
};

struct RowFee {
    bool fast = false;
    std::uint64_t numerator[2][4] = {};
    std::uint64_t denominator[2][4] = {};
};

FeeKernel build_fee_kernel(const input::SolverInputV1& solver_input) {
    FeeKernel kernel;
    kernel.rounding = solver_input.fee_model.rounding;
    if (solver_input.fee_model.securities.empty()) {
        throw std::invalid_argument("fee model has no securities");
    }
    const fees::FeeModel::Security& first =
        solver_input.fee_model.securities.front();
    kernel.min_units_big = rounded_ratio_big(
        first.minimum_over_unit.numerator,
        first.minimum_over_unit.denominator,
        1,
        kernel.rounding);
    if (big_bit_length_abs(kernel.min_units_big) <= 126) {
        kernel.min_units_fast = true;
        kernel.min_units_u128 = big_to_u128_nonneg(kernel.min_units_big);
    }
    const exact::Decimal& unit = solver_input.fee_model.unit;
    if (unit.coefficient != 0) {
        const long double coeff = unit.coefficient.convert_to<long double>();
        const long double scale =
            std::pow(10.0L, static_cast<long double>(unit.exponent));
        const long double value = coeff * scale;
        if (std::isfinite(value) && value != 0.0L) {
            kernel.unit_ld_ok = true;
            kernel.unit_ld = value;
        }
    }
    return kernel;
}

RowFee build_row_fee(
    const input::SolverInputV1& solver_input,
    const FeeKernel& kernel,
    std::size_t row) {
    RowFee result;
    if (!kernel.min_units_fast) {
        return result;
    }
    const fees::FeeModel::Security& security =
        solver_input.fee_model.securities[row];
    for (int side = 0; side < 2; ++side) {
        for (int component = 0; component < 4; ++component) {
            const exact::Rational& ratio =
                security.over_unit[side][component];
            std::uint64_t numerator = 0;
            std::uint64_t denominator = 0;
            if (!fits_u64_nonneg(ratio.numerator, numerator) ||
                !fits_u64_nonneg(ratio.denominator, denominator) ||
                denominator == 0) {
                return RowFee{};
            }
            result.numerator[side][component] = numerator;
            result.denominator[side][component] = denominator;
        }
    }
    result.fast = true;
    return result;
}

double slow_component_value(
    const input::SolverInputV1& solver_input,
    const Big& units) {
    return exact::to_double(
        exact::multiply_by_integer(solver_input.fee_model.unit, units),
        "actual fee component");
}

struct PricedStateFee {
    double model_fee = 0.0;
    std::uint64_t compact_total = 0;
    std::optional<Big> spill_total;
};

PricedStateFee price_state_fee(
    const input::SolverInputV1& solver_input,
    const FeeKernel& kernel,
    const RowFee& row_fee,
    std::size_t row,
    std::int64_t target,
    std::int64_t prior) {
    PricedStateFee out;
    if (target == prior) {
        return out;
    }
    const int side = target > prior ? 0 : 1;
    const std::uint64_t shares = static_cast<std::uint64_t>(
        target > prior ? target - prior : prior - target);
    constexpr unsigned __int128 kU64Max =
        static_cast<unsigned __int128>(
            std::numeric_limits<std::uint64_t>::max());
    if (row_fee.fast) {
        // At most four uint64 components enter this subtotal. Accumulate
        // wider components separately so their sum cannot wrap uint128.
        unsigned __int128 narrow_total = 0;
        for (int component = 0; component < 4; ++component) {
            unsigned __int128 units = rounded_ratio_u128(
                row_fee.numerator[side][component],
                row_fee.denominator[side][component],
                shares,
                kernel.rounding);
            if (component == 0 && units < kernel.min_units_u128) {
                units = kernel.min_units_u128;
            }
            const bool fits_u64 = units <= kU64Max;
            const auto narrow_units = static_cast<std::uint64_t>(units);
            double value;
            if (kernel.unit_ld_ok) {
                const long double scaled = fits_u64
                    ? static_cast<long double>(narrow_units)
                    : u128_to_ld(units);
                value = static_cast<double>(kernel.unit_ld * scaled);
                if (!std::isfinite(value)) {
                    throw std::overflow_error(
                        "root_fast state grid produced non-finite model fee");
                }
            } else {
                value = slow_component_value(
                    solver_input,
                    fits_u64 ? Big(narrow_units) : big_from_u128(units));
            }
            out.model_fee = component == 0 ? value : out.model_fee + value;

            if (fits_u64) {
                narrow_total += narrow_units;
            } else {
                if (!out.spill_total) {
                    out.spill_total.emplace();
                }
                *out.spill_total += big_from_u128(units);
            }
        }
        if (out.spill_total) {
            *out.spill_total += big_from_u128(narrow_total);
        } else if (narrow_total <= kU64Max) {
            out.compact_total = static_cast<std::uint64_t>(narrow_total);
        } else {
            out.spill_total = big_from_u128(narrow_total);
        }
        return out;
    }
    const fees::FeeModel::Security& security =
        solver_input.fee_model.securities[row];
    Big total = 0;
    double model_fee = 0.0;
    for (int component = 0; component < 4; ++component) {
        const exact::Rational& ratio =
            security.over_unit[side][component];
        Big units = rounded_ratio_big(
            ratio.numerator,
            ratio.denominator,
            shares,
            kernel.rounding);
        if (component == 0 && units < kernel.min_units_big) {
            units = kernel.min_units_big;
        }
        const double value = slow_component_value(solver_input, units);
        model_fee = component == 0 ? value : model_fee + value;
        total += units;
    }
    out.model_fee = model_fee;
    std::uint64_t compact = 0;
    if (fits_u64_nonneg(total, compact)) {
        out.compact_total = compact;
    } else {
        out.spill_total = std::move(total);
    }
    return out;
}

struct GridBuildResult {
    FastGrid grid;
    bool complete = false;
    bool timed_out = false;
};

bool exact_hull_pop(
    std::int64_t a,
    std::int64_t b,
    std::int64_t c,
    const std::vector<double>& w,
    const std::vector<double>& y) {
    const Rat wa = double_to_rational(w[static_cast<std::size_t>(a)]);
    const Rat wb = double_to_rational(w[static_cast<std::size_t>(b)]);
    const Rat wc = double_to_rational(w[static_cast<std::size_t>(c)]);
    const Rat ya = double_to_rational(y[static_cast<std::size_t>(a)]);
    const Rat yb = double_to_rational(y[static_cast<std::size_t>(b)]);
    const Rat yc = double_to_rational(y[static_cast<std::size_t>(c)]);
    const Rat lhs = (yb - ya) * (wc - wb);
    const Rat rhs = (yc - yb) * (wb - wa);
    return lhs <= rhs;
}

GridBuildResult build_fast_grid(
    const input::SolverInputV1& solver_input,
    std::uint64_t max_states,
    const FeeKernel& kernel,
    const std::vector<RowFee>& row_fees,
    const Deadline& deadline) {
    const auto timeout_result = []() {
        GridBuildResult timeout;
        timeout.timed_out = true;
        return timeout;
    };
    if (deadline.expired()) {
        return timeout_result();
    }
    domain::DomainInput domain_input;
    domain_input.qprior = solver_input.qprior;
    domain_input.sellable = solver_input.sellable;
    domain_input.buy_upper = solver_input.buy_upper;
    domain_input.buy_allowed = solver_input.buy_allowed;
    domain_input.sell_allowed = solver_input.sell_allowed;
    domain_input.odd_lot_sell_allowed =
        solver_input.odd_lot_sell_allowed;
    domain_input.buy_increment = solver_input.buy_increment;
    domain_input.sell_increment = solver_input.sell_increment;
    domain_input.min_buy_shares = solver_input.min_buy_shares;
    domain_input.min_sell_shares = solver_input.min_sell_shares;
    domain_input.max_states = max_states;

    domain::DomainResult domain_result;
    try {
        domain_result = domain::enumerate_states(
            domain_input, [&deadline]() { return deadline.expired(); });
    } catch (const domain::Interrupted&) {
        return timeout_result();
    }
    if (deadline.expired()) {
        return timeout_result();
    }
    GridBuildResult result;
    FastGrid& grid = result.grid;
    grid.offsets = std::move(domain_result.offsets);
    grid.q_state = std::move(domain_result.q_state);
    const std::size_t n = solver_input.n;
    const std::size_t m = grid.q_state.size();
    grid.w.reserve(m);
    grid.y.reserve(m);
    grid.fee_units.reserve(m);
    grid.hull_offsets.reserve(n + 1);
    grid.hull_offsets.push_back(0);
    grid.hull_vertices.reserve(m);
    if (deadline.expired()) {
        return timeout_result();
    }

    const double notional = solver_input.planning_notional;
    for (std::size_t row = 0; row < n; ++row) {
        if (deadline.expired()) {
            return timeout_result();
        }
        const std::int64_t begin = grid.offsets[row];
        const std::int64_t end = grid.offsets[row + 1];
        const double price = solver_input.price[row];
        const double alpha = solver_input.alpha_eff[row];
        const double d_used = solver_input.d_used[row];
        const std::int64_t prior = solver_input.qprior[row];
        const double w0 = (price * static_cast<double>(prior)) / notional;
        const std::size_t hull_start = grid.hull_vertices.size();
        if (deadline.expired()) {
            return timeout_result();
        }
        std::size_t scanned = 0;
        std::size_t hull_pops = 0;
        for (std::int64_t state = begin; state < end; ++state) {
            ++scanned;
            if ((scanned & (kScanPollInterval - 1)) == 0 &&
                deadline.expired()) {
                return timeout_result();
            }
            const std::int64_t target =
                grid.q_state[static_cast<std::size_t>(state)];
            const double weight =
                (price * static_cast<double>(target)) / notional;
            PricedStateFee state_fee = price_state_fee(
                solver_input, kernel, row_fees[row], row, target, prior);
            if (state_fee.spill_total.has_value()) {
                FastGrid::FeeUnitOverflow entry;
                entry.state = static_cast<std::size_t>(state);
                entry.total = std::move(*state_fee.spill_total);
                grid.fee_units_overflow.push_back(std::move(entry));
                grid.fee_units.push_back(0);
            } else {
                grid.fee_units.push_back(state_fee.compact_total);
            }
            const double model_fee = state_fee.model_fee;
            const double linear =
                alpha * weight - model_fee / notional -
                solver_input.eta_turnover * std::fabs(weight - w0);
            const double idiosyncratic = d_used * (weight * weight);
            const double y_value =
                linear - solver_input.lambda_risk * idiosyncratic;
            if (!std::isfinite(weight) || !std::isfinite(model_fee) ||
                !std::isfinite(linear) || !std::isfinite(idiosyncratic) ||
                !std::isfinite(y_value)) {
                throw std::overflow_error(
                    "root_fast state grid produced a non-finite state");
            }
            grid.w.push_back(weight);
            grid.y.push_back(y_value);

            while (grid.hull_vertices.size() >= hull_start + 2) {
                ++hull_pops;
                if ((hull_pops & (kScanPollInterval - 1)) == 0 &&
                    deadline.expired()) {
                    return timeout_result();
                }
                const std::int64_t a =
                    grid.hull_vertices[grid.hull_vertices.size() - 2];
                const std::int64_t b =
                    grid.hull_vertices[grid.hull_vertices.size() - 1];
                const std::size_t ia = static_cast<std::size_t>(a);
                const std::size_t ib = static_cast<std::size_t>(b);
                const std::size_t ic = static_cast<std::size_t>(state);
                const long double wa =
                    static_cast<long double>(grid.w[ia]);
                const long double wb =
                    static_cast<long double>(grid.w[ib]);
                const long double wc =
                    static_cast<long double>(grid.w[ic]);
                const long double ya =
                    static_cast<long double>(grid.y[ia]);
                const long double yb =
                    static_cast<long double>(grid.y[ib]);
                const long double yc =
                    static_cast<long double>(grid.y[ic]);
                const long double lhs = (yb - ya) * (wc - wb);
                const long double rhs = (yc - yb) * (wb - wa);
                bool should_pop = lhs <= rhs;
                const long double diff = lhs - rhs;
                const long double scale = std::fabs(lhs) + std::fabs(rhs);
                if (diff != 0.0L && scale > 0.0L &&
                    std::fabs(diff) <=
                        256.0L * std::numeric_limits<long double>::epsilon() *
                            scale) {
                    grid.fragile = true;
                    should_pop = exact_hull_pop(a, b, state, grid.w, grid.y);
                }
                if (!should_pop) {
                    break;
                }
                grid.hull_vertices.pop_back();
            }
            grid.hull_vertices.push_back(state);
        }
        grid.hull_offsets.push_back(
            static_cast<std::int64_t>(grid.hull_vertices.size()));
    }
    if (deadline.expired()) {
        return timeout_result();
    }
    result.complete = true;
    return result;
}

struct ExactModel {
    std::size_t n = 0;
    std::size_t k = 0;
    int decimal_exp = 0;
    int binary_k = 0;

    Big A = 0;
    Big L = 0;
    Big U = 0;
    Big unit_scaled = 0;
    Big D = 1;
    Big D2 = 1;
    Big D3 = 1;
    Big D4 = 1;
    Big C_fee = 0;
    Big eta_coeff = 0;
    Big lambda_s = 0;
    Big cap_limit = 0;
    bool has_cap = false;

    bool fast_weights = false;
    bool fast_g = false;

    std::vector<Big> P_big;
    std::vector<__int128> P_fast;
    std::vector<Big> alpha_s;
    std::vector<Big> d_s;
    std::vector<Big> row_alpha_coeff;
    std::vector<Big> B_big;
    std::vector<__int128> B_fast;
    std::vector<Big> F_big;
};

void fill_decimal_scalings(
    const input::SolverInputV1& solver_input,
    ExactModel& model) {
    int min_exp = std::numeric_limits<int>::max();
    auto consider_exp = [&](const exact::Decimal& value) {
        min_exp = std::min(min_exp, value.exponent);
    };
    consider_exp(solver_input.planning_notional_decimal);
    consider_exp(solver_input.allowed_under_decimal);
    consider_exp(solver_input.allowed_over_decimal);
    consider_exp(solver_input.fee_model.unit);
    for (const exact::Decimal& price : solver_input.price_decimal) {
        consider_exp(price);
    }
    model.decimal_exp = min_exp;
    model.n = solver_input.n;
    model.k = solver_input.k;
    model.A = scaled_decimal(
        solver_input.planning_notional_decimal, min_exp);
    const Big under = scaled_decimal(
        solver_input.allowed_under_decimal, min_exp);
    const Big over = scaled_decimal(
        solver_input.allowed_over_decimal, min_exp);
    model.L = model.A - under;
    model.U = model.A + over;
    model.unit_scaled =
        scaled_decimal(solver_input.fee_model.unit, min_exp);
    model.P_big.resize(model.n);
    for (std::size_t i = 0; i < model.n; ++i) {
        model.P_big[i] =
            scaled_decimal(solver_input.price_decimal[i], min_exp);
    }
}

void build_exact_model(
    const input::SolverInputV1& solver_input,
    const FastGrid& grid,
    ExactModel& model) {
    fill_decimal_scalings(solver_input, model);
    const std::size_t n = model.n;
    const std::size_t k = model.k;

    int K = 0;
    auto scan_double = [&](double value) {
        const Dyadic dyadic = to_dyadic(value);
        if (dyadic.mantissa != 0 && dyadic.exponent < 0) {
            K = std::max(K, -dyadic.exponent);
        }
    };
    for (double value : solver_input.B) {
        scan_double(value);
    }
    for (double value : solver_input.F_used) {
        scan_double(value);
    }
    for (double value : solver_input.alpha_eff) {
        scan_double(value);
    }
    for (double value : solver_input.d_used) {
        scan_double(value);
    }
    scan_double(solver_input.lambda_risk);
    scan_double(solver_input.eta_turnover);
    if (solver_input.has_hard_variance_cap) {
        scan_double(solver_input.hard_variance_cap);
    }
    model.binary_k = K;

    model.D = Big(1);
    model.D <<= K;
    model.D2 = model.D * model.D;
    model.D3 = model.D2 * model.D;
    model.D4 = model.D2 * model.D2;

    int max_p_bits = 0;
    int max_w_bits = 0;
    for (std::size_t i = 0; i < n; ++i) {
        max_p_bits = std::max(max_p_bits, big_bit_length_abs(model.P_big[i]));
        const std::int64_t max_q =
            grid.q_state[static_cast<std::size_t>(
                grid.offsets[i + 1] - 1)];
        const Big max_w = model.P_big[i] * Big(max_q);
        max_w_bits = std::max(max_w_bits, big_bit_length_abs(max_w));
    }
    model.fast_weights =
        max_p_bits <= 120 && max_w_bits <= 120;

    int max_b_bits = 0;
    for (double value : solver_input.B) {
        const Dyadic dyadic = to_dyadic(value);
        if (dyadic.mantissa == 0) {
            continue;
        }
        const std::uint64_t magnitude = static_cast<std::uint64_t>(
            dyadic.mantissa < 0 ? -dyadic.mantissa : dyadic.mantissa);
        const int shift = dyadic.exponent + K;
        max_b_bits = std::max(
            max_b_bits, uint64_bit_length(magnitude) + shift);
    }
    const int n_bits = std::max(1, uint64_bit_length(static_cast<std::uint64_t>(n)));
    model.fast_g =
        model.fast_weights && max_b_bits <= 124 &&
        (max_b_bits + max_w_bits + n_bits + 4 <= 126);

    if (model.fast_weights) {
        model.P_fast.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            model.P_fast[i] = static_cast<__int128>(
                big_to_u128_nonneg(model.P_big[i]));
        }
    }
    if (model.fast_g) {
        model.B_fast.resize(n * k);
        for (std::size_t index = 0; index < n * k; ++index) {
            model.B_fast[index] =
                scaled_binary_i128(to_dyadic(solver_input.B[index]), K);
        }
    } else {
        model.B_big.resize(n * k);
        for (std::size_t index = 0; index < n * k; ++index) {
            model.B_big[index] =
                scaled_binary_big(to_dyadic(solver_input.B[index]), K);
        }
    }

    model.alpha_s.resize(n);
    model.d_s.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        model.alpha_s[i] =
            scaled_binary_big(to_dyadic(solver_input.alpha_eff[i]), K);
        model.d_s[i] =
            scaled_binary_big(to_dyadic(solver_input.d_used[i]), K);
    }
    model.lambda_s =
        scaled_binary_big(to_dyadic(solver_input.lambda_risk), K);
    const Big eta_s =
        scaled_binary_big(to_dyadic(solver_input.eta_turnover), K);
    model.F_big.resize(k * k);
    for (std::size_t index = 0; index < k * k; ++index) {
        model.F_big[index] =
            scaled_binary_big(to_dyadic(solver_input.F_used[index]), K);
    }

    const Big C_alpha = model.A * model.D3;
    model.C_fee = model.A * model.D4;
    model.eta_coeff = eta_s * model.A * model.D3;
    model.row_alpha_coeff.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        model.row_alpha_coeff[i] = model.alpha_s[i] * C_alpha;
    }
    if (solver_input.has_hard_variance_cap) {
        model.has_cap = true;
        const Big cap_s = scaled_binary_big(
            to_dyadic(solver_input.hard_variance_cap), K);
        model.cap_limit =
            cap_s * model.D2 * model.A * model.A;
    }
}

struct ExactWorkspace {
    std::vector<std::int64_t> idx;
    std::vector<Big> row_W;
    std::vector<Big> row_T;
    std::vector<Big> row_F;
    std::vector<__int128> row_W_fast;
    std::vector<__int128> row_T_fast;
    Big market = 0;
    Big sum_linear = 0;
    Big sum_idio = 0;
    Big V = 0;
    Big J = 0;
    std::vector<Big> G;
    std::vector<Big> FG;
    std::vector<Big> FtG;
    std::vector<Big> crossG;
};

struct CandidateMetrics {
    Big J = 0;
    Big V = 0;
    Big market = 0;
    bool budget_ok = false;
    bool cap_ok = true;
    bool feasible = false;
};

struct SingleRowContext {
    std::size_t row = 0;
    std::int64_t old_idx = 0;
    Big old_W = 0;
    Big old_T = 0;
    Big old_F = 0;
    Big cross_coeff = 0;
    Big phi = 0;
};

struct ExactContext {
    const input::SolverInputV1* solver_input = nullptr;
    const ExactModel* model = nullptr;
    const FastGrid* grid = nullptr;
    const FeeKernel* fee_kernel = nullptr;
    const std::vector<RowFee>* row_fees = nullptr;
    std::vector<Big> row_phi;
    std::vector<std::uint8_t> row_phi_ready;
};

Big fee_scaled_for_state(
    const ExactContext& exact,
    std::size_t state_idx) {
    const FastGrid& grid = *exact.grid;
    if (!grid.fee_units_overflow.empty()) {
        const auto it = std::lower_bound(
            grid.fee_units_overflow.begin(),
            grid.fee_units_overflow.end(),
            state_idx,
            [](const FastGrid::FeeUnitOverflow& entry, std::size_t state) {
                return entry.state < state;
            });
        if (it != grid.fee_units_overflow.end() &&
            it->state == state_idx) {
            return it->total * exact.model->unit_scaled;
        }
    }
    return Big(grid.fee_units[state_idx]) * exact.model->unit_scaled;
}

void compute_fg(const ExactModel& model, const std::vector<Big>& G,
                std::vector<Big>& FG, std::vector<Big>& FtG) {
    const std::size_t k = model.k;
    FG.assign(k, Big(0));
    FtG.assign(k, Big(0));
    if (k == 0) {
        return;
    }
    for (std::size_t row = 0; row < k; ++row) {
        Big sum = 0;
        for (std::size_t col = 0; col < k; ++col) {
            sum += model.F_big[row * k + col] * G[col];
        }
        FG[row] = sum;
    }
    for (std::size_t col = 0; col < k; ++col) {
        Big sum = 0;
        for (std::size_t row = 0; row < k; ++row) {
            sum += model.F_big[row * k + col] * G[row];
        }
        FtG[col] = sum;
    }
}

Big quadratic_form(const ExactModel& model, const std::vector<Big>& G) {
    const std::size_t k = model.k;
    if (k == 0) {
        return 0;
    }
    std::vector<Big> transformed(k, Big(0));
    for (std::size_t row = 0; row < k; ++row) {
        Big sum = 0;
        for (std::size_t col = 0; col < k; ++col) {
            sum += model.F_big[row * k + col] * G[col];
        }
        transformed[row] = sum;
    }
    Big total = 0;
    for (std::size_t i = 0; i < k; ++i) {
        total += G[i] * transformed[i];
    }
    return total;
}

void compute_row_values(
    const ExactContext& exact,
    std::size_t row,
    std::int64_t state_idx,
    Big& W,
    Big& T,
    Big& F,
    __int128* W_fast,
    __int128* T_fast) {
    const ExactModel& model = *exact.model;
    const std::int64_t q =
        exact.grid->q_state[static_cast<std::size_t>(state_idx)];
    const std::int64_t prior = exact.solver_input->qprior[row];
    if (model.fast_weights) {
        const __int128 wf =
            model.P_fast[row] * static_cast<__int128>(q);
        const std::int64_t delta =
            q >= prior ? q - prior : prior - q;
        const __int128 tf =
            model.P_fast[row] * static_cast<__int128>(delta);
        if (W_fast != nullptr) {
            *W_fast = wf;
        }
        if (T_fast != nullptr) {
            *T_fast = tf;
        }
        W = big_from_i128(wf);
        T = big_from_i128(tf);
    } else {
        W = model.P_big[row] * Big(q);
        const std::int64_t delta =
            q >= prior ? q - prior : prior - q;
        T = model.P_big[row] * Big(delta);
        if (W_fast != nullptr) {
            *W_fast = 0;
        }
        if (T_fast != nullptr) {
            *T_fast = 0;
        }
    }
    F = fee_scaled_for_state(
        exact, static_cast<std::size_t>(state_idx));
}

void refresh_workspace_products(
    const ExactModel& model,
    ExactWorkspace& ws) {
    compute_fg(model, ws.G, ws.FG, ws.FtG);
    ws.crossG.resize(model.k);
    for (std::size_t f = 0; f < model.k; ++f) {
        ws.crossG[f] = ws.FG[f] + ws.FtG[f];
    }
}

void init_workspace(
    const ExactContext& exact,
    const std::vector<std::int64_t>& idx,
    ExactWorkspace& ws) {
    const ExactModel& model = *exact.model;
    const std::size_t n = model.n;
    const std::size_t k = model.k;
    ws = ExactWorkspace{};
    ws.idx = idx;
    ws.row_W.resize(n);
    ws.row_T.resize(n);
    ws.row_F.resize(n);
    if (model.fast_weights) {
        ws.row_W_fast.resize(n);
        ws.row_T_fast.resize(n);
    }
    std::vector<__int128> G128;
    if (model.fast_g) {
        G128.assign(k, 0);
    } else {
        ws.G.assign(k, Big(0));
    }
    for (std::size_t row = 0; row < n; ++row) {
        Big W = 0;
        Big T = 0;
        Big F = 0;
        __int128 Wf = 0;
        __int128 Tf = 0;
        compute_row_values(
            exact, row, idx[row], W, T, F,
            model.fast_weights ? &Wf : nullptr,
            model.fast_weights ? &Tf : nullptr);
        ws.row_W[row] = W;
        ws.row_T[row] = T;
        ws.row_F[row] = F;
        if (model.fast_weights) {
            ws.row_W_fast[row] = Wf;
            ws.row_T_fast[row] = Tf;
        }
        ws.market += W;
        ws.sum_linear += W * model.row_alpha_coeff[row] -
                         F * model.C_fee - T * model.eta_coeff;
        ws.sum_idio += model.d_s[row] * W * W;
        if (k != 0) {
            if (model.fast_g) {
                for (std::size_t f = 0; f < k; ++f) {
                    G128[f] += model.B_fast[row * k + f] * Wf;
                }
            } else {
                for (std::size_t f = 0; f < k; ++f) {
                    ws.G[f] += model.B_big[row * k + f] * W;
                }
            }
        }
    }
    if (k != 0 && model.fast_g) {
        ws.G.resize(k);
        for (std::size_t f = 0; f < k; ++f) {
            ws.G[f] = big_from_i128(G128[f]);
        }
    }
    refresh_workspace_products(model, ws);
    const Big sys = quadratic_form(model, ws.G);
    ws.V = model.D2 * ws.sum_idio + sys;
    ws.J = ws.sum_linear - model.lambda_s * ws.V;
}

void compute_general_candidate(
    const ExactContext& exact,
    const std::vector<std::int64_t>& cand_idx,
    bool commit,
    ExactWorkspace& ws,
    CandidateMetrics& out) {
    const ExactModel& model = *exact.model;
    const std::size_t n = model.n;
    const std::size_t k = model.k;
    Big d_market = 0;
    Big d_linear = 0;
    Big d_idio = 0;
    std::vector<__int128> dG128;
    std::vector<Big> dG_big;
    if (k != 0) {
        if (model.fast_g) {
            dG128.assign(k, 0);
        } else {
            dG_big.assign(k, Big(0));
        }
    }
    std::size_t changed = 0;
    for (std::size_t row = 0; row < n; ++row) {
        const std::int64_t new_idx = cand_idx[row];
        const std::int64_t old_idx = ws.idx[row];
        if (new_idx == old_idx) {
            continue;
        }
        ++changed;
        Big W_new = 0;
        Big T_new = 0;
        Big F_new = 0;
        __int128 W_new_fast = 0;
        __int128 T_new_fast = 0;
        compute_row_values(
            exact, row, new_idx, W_new, T_new, F_new,
            model.fast_weights ? &W_new_fast : nullptr,
            model.fast_weights ? &T_new_fast : nullptr);
        const Big& W_old = ws.row_W[row];
        const Big& T_old = ws.row_T[row];
        const Big& F_old = ws.row_F[row];
        const Big dW = W_new - W_old;
        const Big dT = T_new - T_old;
        const Big dF = F_new - F_old;
        d_market += dW;
        d_linear += dW * model.row_alpha_coeff[row] -
                    dF * model.C_fee - dT * model.eta_coeff;
        d_idio += model.d_s[row] * (W_new * W_new - W_old * W_old);
        if (k != 0) {
            if (model.fast_g) {
                const __int128 dW_fast =
                    W_new_fast - ws.row_W_fast[row];
                for (std::size_t f = 0; f < k; ++f) {
                    dG128[f] += model.B_fast[row * k + f] * dW_fast;
                }
            } else {
                for (std::size_t f = 0; f < k; ++f) {
                    dG_big[f] += model.B_big[row * k + f] * dW;
                }
            }
        }
        if (commit) {
            ws.row_W[row] = W_new;
            ws.row_T[row] = T_new;
            ws.row_F[row] = F_new;
            if (model.fast_weights) {
                ws.row_W_fast[row] = W_new_fast;
                ws.row_T_fast[row] = T_new_fast;
            }
        }
    }
    if (changed == 0) {
        out.J = ws.J;
        out.V = ws.V;
        out.market = ws.market;
        out.budget_ok = out.market >= model.L && out.market <= model.U;
        out.cap_ok = !model.has_cap || out.V <= model.cap_limit;
        out.feasible = out.budget_ok && out.cap_ok;
        return;
    }
    std::vector<Big> dG;
    if (k != 0) {
        dG.resize(k);
        if (model.fast_g) {
            for (std::size_t f = 0; f < k; ++f) {
                dG[f] = big_from_i128(dG128[f]);
            }
        } else {
            dG = std::move(dG_big);
        }
    }
    Big sys_delta = 0;
    if (k != 0) {
        Big cross = 0;
        for (std::size_t f = 0; f < k; ++f) {
            cross += ws.crossG[f] * dG[f];
        }
        std::vector<Big> FdG(k, Big(0));
        for (std::size_t r = 0; r < k; ++r) {
            Big sum = 0;
            for (std::size_t c = 0; c < k; ++c) {
                sum += model.F_big[r * k + c] * dG[c];
            }
            FdG[r] = sum;
        }
        Big quad = 0;
        for (std::size_t f = 0; f < k; ++f) {
            quad += dG[f] * FdG[f];
        }
        sys_delta = cross + quad;
    }
    const Big dV = model.D2 * d_idio + sys_delta;
    out.market = ws.market + d_market;
    out.V = ws.V + dV;
    out.J = ws.J + d_linear - model.lambda_s * dV;
    out.budget_ok = out.market >= model.L && out.market <= model.U;
    out.cap_ok = !model.has_cap || out.V <= model.cap_limit;
    out.feasible = out.budget_ok && out.cap_ok;
    if (commit) {
        ws.idx = cand_idx;
        ws.market = out.market;
        ws.V = out.V;
        ws.J = out.J;
        ws.sum_linear += d_linear;
        ws.sum_idio += d_idio;
        if (k != 0) {
            for (std::size_t f = 0; f < k; ++f) {
                ws.G[f] += dG[f];
            }
            refresh_workspace_products(model, ws);
        }
    }
}

SingleRowContext make_single_context(
    const ExactContext& exact,
    const ExactWorkspace& ws,
    std::size_t row) {
    const ExactModel& model = *exact.model;
    const std::size_t k = model.k;
    SingleRowContext ctx;
    ctx.row = row;
    ctx.old_idx = ws.idx[row];
    ctx.old_W = ws.row_W[row];
    ctx.old_T = ws.row_T[row];
    ctx.old_F = ws.row_F[row];
    std::vector<Big> b_values(k);
    if (k != 0) {
        if (model.fast_g) {
            for (std::size_t f = 0; f < k; ++f) {
                b_values[f] =
                    big_from_i128(model.B_fast[row * k + f]);
            }
        } else {
            for (std::size_t f = 0; f < k; ++f) {
                b_values[f] = model.B_big[row * k + f];
            }
        }
        Big cross = 0;
        for (std::size_t f = 0; f < k; ++f) {
            cross += ws.crossG[f] * b_values[f];
        }
        ctx.cross_coeff = cross;
        if (exact.row_phi_ready[row] == 0) {
            std::vector<Big> Fb(k, Big(0));
            for (std::size_t r = 0; r < k; ++r) {
                Big sum = 0;
                for (std::size_t c = 0; c < k; ++c) {
                    sum += model.F_big[r * k + c] * b_values[c];
                }
                Fb[r] = sum;
            }
            Big phi = 0;
            for (std::size_t f = 0; f < k; ++f) {
                phi += b_values[f] * Fb[f];
            }
            const_cast<ExactContext&>(exact).row_phi[row] = phi;
            const_cast<ExactContext&>(exact).row_phi_ready[row] = 1;
        }
        ctx.phi = exact.row_phi[row];
    }
    return ctx;
}

void assess_single_row(
    const ExactContext& exact,
    const ExactWorkspace& ws,
    const SingleRowContext& ctx,
    std::int64_t new_idx,
    CandidateMetrics& out) {
    const ExactModel& model = *exact.model;
    if (new_idx == ctx.old_idx) {
        out.J = ws.J;
        out.V = ws.V;
        out.market = ws.market;
        out.budget_ok = out.market >= model.L && out.market <= model.U;
        out.cap_ok = !model.has_cap || out.V <= model.cap_limit;
        out.feasible = out.budget_ok && out.cap_ok;
        return;
    }
    Big W_new = 0;
    Big T_new = 0;
    Big F_new = 0;
    compute_row_values(exact, ctx.row, new_idx, W_new, T_new, F_new,
                       nullptr, nullptr);
    const Big dW = W_new - ctx.old_W;
    const Big dT = T_new - ctx.old_T;
    const Big dF = F_new - ctx.old_F;
    const Big d_linear =
        dW * model.row_alpha_coeff[ctx.row] - dF * model.C_fee -
        dT * model.eta_coeff;
    const Big d_idio =
        model.d_s[ctx.row] * (W_new * W_new - ctx.old_W * ctx.old_W);
    const Big sys_delta =
        ctx.cross_coeff * dW + ctx.phi * dW * dW;
    const Big dV = model.D2 * d_idio + sys_delta;
    out.market = ws.market + dW;
    out.V = ws.V + dV;
    out.J = ws.J + d_linear - model.lambda_s * dV;
    out.budget_ok = out.market >= model.L && out.market <= model.U;
    out.cap_ok = !model.has_cap || out.V <= model.cap_limit;
    out.feasible = out.budget_ok && out.cap_ok;
}

std::uint64_t mix_hash_value(std::uint64_t value) {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

std::uint64_t hash_state_indices(const std::vector<std::int64_t>& idx) {
    std::uint64_t h = 1469598103934665603ULL;
    for (std::size_t i = 0; i < idx.size(); ++i) {
        h ^= mix_hash_value(static_cast<std::uint64_t>(idx[i]) +
                            0x9e3779b97f4a7c15ULL * i);
        h *= 1099511628211ULL;
    }
    return h;
}

std::uint64_t hash_with_override(
    const std::vector<std::int64_t>& idx,
    std::size_t row,
    std::int64_t value) {
    std::uint64_t h = 1469598103934665603ULL;
    for (std::size_t i = 0; i < idx.size(); ++i) {
        const std::uint64_t v = static_cast<std::uint64_t>(
            i == row ? value : idx[i]);
        h ^= mix_hash_value(v + 0x9e3779b97f4a7c15ULL * i);
        h *= 1099511628211ULL;
    }
    return h;
}

struct IncumbentTracker {
    bool has_incumbent = false;
    std::vector<std::int64_t> idx;
    Big J = 0;
    bool first_seen = false;
    double first_seconds = 0.0;
    bool warm_used = false;
};

class RootSearch {
  public:
    RootSearch(
        const input::SolverInputV1& solver_input,
        const FastGrid& grid,
        const FeeKernel& fee_kernel,
        const std::vector<RowFee>& row_fees,
        const ExactModel& model,
        Deadline deadline)
        : solver_input_(solver_input),
          grid_(grid),
          fee_kernel_(fee_kernel),
          row_fees_(row_fees),
          model_(model),
          deadline_(deadline),
          started_(deadline.start) {
        exact_.solver_input = &solver_input_;
        exact_.model = &model_;
        exact_.grid = &grid_;
        exact_.fee_kernel = &fee_kernel_;
        exact_.row_fees = &row_fees_;
        exact_.row_phi.resize(solver_input_.n);
        exact_.row_phi_ready.assign(solver_input_.n, 0);
    }

    RootRunResult run(std::size_t max_iterations,
                      bool warm_start_old_holdings) {
        RootRunResult result;
        const Clock::time_point phase_start = Clock::now();
        result.states = static_cast<std::uint64_t>(grid_.q_state.size());
        result.timed_out = false;
        result.elapsed_seconds = 0.0;
        result.grid_seconds = 0.0;
        result.fw_seconds = 0.0;
        result.repair_seconds = 0.0;
        result.improve_seconds = 0.0;

        if (deadline_.expired()) {
            result.timed_out = true;
            result.elapsed_seconds = seconds_between(deadline_.start, Clock::now());
            return result;
        }

        std::vector<std::int64_t> base_idx(model_.n);
        for (std::size_t row = 0; row < model_.n; ++row) {
            base_idx[row] = grid_.offsets[row];
        }
        init_workspace(exact_, base_idx, ws_);

        bool aborted = false;
        if (!process_warm_seeds(warm_start_old_holdings)) {
            aborted = timed_out_;
        }
        if (!aborted) {
            run_fw(max_iterations);
            aborted = timed_out_;
        }
        const Clock::time_point fw_end = Clock::now();
        const double fw_wall_seconds = seconds_between(phase_start, fw_end);
        result.repair_seconds = repair_seconds_;
        result.fw_seconds =
            std::max(0.0, fw_wall_seconds - repair_seconds_);
        result.iterations = iterations_completed_;
        result.warm_start_used = incumbent_.warm_used;
        result.timed_out = timed_out_;

        if (!aborted && incumbent_.has_incumbent && has_best_tangent_) {
            if (deadline_.expired()) {
                timed_out_ = true;
                result.timed_out = true;
            } else {
                const Clock::time_point improve_start = Clock::now();
                run_improve(result);
                const Clock::time_point improve_end = Clock::now();
                result.improve_seconds =
                    seconds_between(improve_start, improve_end);
                result.timed_out = timed_out_;
            }
        }
        if (incumbent_.first_seen) {
            result.first_feasible_seconds = incumbent_.first_seconds;
        }
        result.has_incumbent = incumbent_.has_incumbent;
        if (incumbent_.has_incumbent) {
            std::vector<std::int64_t> q(model_.n);
            for (std::size_t row = 0; row < model_.n; ++row) {
                q[row] = grid_.q_state[
                    static_cast<std::size_t>(incumbent_.idx[row])];
            }
            evaluate::validate_shares(solver_input_, q);
            result.solution = std::move(q);
            // The linear terms scale by A^2 D^4. The variance scales by
            // A^2 D^3, and lambda contributes the fourth factor of D.
            const Big denominator = model_.A * model_.A * model_.D4;
            result.objective = Rat(incumbent_.J, denominator);
        }
        result.has_tangent = has_best_tangent_;
        result.tangent_v = best_tangent_v_;
        const double plus = has_best_tangent_
            ? (best_price_ > 0.0 ? best_price_ : 0.0)
            : 0.0;
        const double minus = has_best_tangent_
            ? (best_price_ < 0.0 ? -best_price_ : 0.0)
            : 0.0;
        result.mu_plus = nonnegative_double(plus, "mu_plus");
        result.mu_minus = nonnegative_double(minus, "mu_minus");
        result.repair_seconds = repair_seconds_;
        result.elapsed_seconds =
            seconds_between(deadline_.start, Clock::now());
        return result;
    }

  private:
    class RepairScope {
      public:
        explicit RepairScope(RootSearch& owner)
            : owner_(owner), start_(Clock::now()) {
            ++owner_.repair_depth_;
        }
        ~RepairScope() {
            if (--owner_.repair_depth_ == 0) {
                owner_.repair_seconds_ +=
                    seconds_between(start_, Clock::now());
            }
        }
        RepairScope(const RepairScope&) = delete;
        RepairScope& operator=(const RepairScope&) = delete;

      private:
        RootSearch& owner_;
        Clock::time_point start_;
    };
    bool find_row_state(
        std::size_t row,
        std::int64_t q,
        std::int64_t& state_out) const {
        const std::int64_t begin = grid_.offsets[row];
        const std::int64_t end = grid_.offsets[row + 1];
        std::int64_t low = begin;
        std::int64_t high = end;
        while (low < high) {
            const std::int64_t mid = low + (high - low) / 2;
            if (grid_.q_state[static_cast<std::size_t>(mid)] < q) {
                low = mid + 1;
            } else {
                high = mid;
            }
        }
        if (low >= end ||
            grid_.q_state[static_cast<std::size_t>(low)] != q) {
            return false;
        }
        state_out = low;
        return true;
    }

    bool map_q_to_indices(
        const std::vector<std::int64_t>& q,
        std::vector<std::int64_t>& idx) const {
        if (q.size() != model_.n) {
            return false;
        }
        idx.resize(model_.n);
        for (std::size_t row = 0; row < model_.n; ++row) {
            if (q[row] < 0 ||
                q[row] > domain::kMaxExactShareCount) {
                return false;
            }
            if (!find_row_state(row, q[row], idx[row])) {
                return false;
            }
        }
        return true;
    }

    bool candidate_better_than_incumbent(
        const std::vector<std::int64_t>& idx,
        const Big& J) const {
        if (!incumbent_.has_incumbent) {
            return true;
        }
        if (J > incumbent_.J) {
            return true;
        }
        if (J < incumbent_.J) {
            return false;
        }
        return std::lexicographical_compare(
            idx.begin(), idx.end(),
            incumbent_.idx.begin(), incumbent_.idx.end());
    }

    void consider_candidate(
        const std::vector<std::int64_t>& idx,
        const CandidateMetrics& metrics,
        bool warm_seed) {
        if (!metrics.feasible) {
            return;
        }
        if (warm_seed) {
            incumbent_.warm_used = true;
        }
        if (candidate_better_than_incumbent(idx, metrics.J)) {
            incumbent_.has_incumbent = true;
            incumbent_.idx = idx;
            incumbent_.J = metrics.J;
            if (!incumbent_.first_seen) {
                incumbent_.first_seen = true;
                incumbent_.first_seconds =
                    seconds_between(started_, Clock::now());
            }
        }
    }

    bool process_warm_seeds(bool use_old_holdings) {
        if (solver_input_.has_warm_start) {
            if (deadline_.expired()) {
                timed_out_ = true;
                return false;
            }
            std::vector<std::int64_t> idx;
            if (map_q_to_indices(solver_input_.warm_start_q, idx)) {
                CandidateMetrics metrics;
                compute_general_candidate(
                    exact_, idx, true, ws_, metrics);
                consider_candidate(idx, metrics, true);
            }
        }
        if (use_old_holdings) {
            if (deadline_.expired()) {
                timed_out_ = true;
                return false;
            }
            std::vector<std::int64_t> idx;
            if (map_q_to_indices(solver_input_.qprior, idx)) {
                CandidateMetrics metrics;
                compute_general_candidate(
                    exact_, idx, true, ws_, metrics);
                consider_candidate(idx, metrics, true);
            }
        }
        return true;
    }

    bool init_fw(std::vector<double>& v, double& Y,
                 double ell, double u) {
        const std::size_t n = model_.n;
        const std::size_t k = model_.k;
        std::vector<long double> v_ld(k, 0.0L);
        long double total = 0.0L;
        long double y_sum = 0.0L;
        long double min_total = 0.0L;
        long double max_total = 0.0L;
        for (std::size_t row = 0; row < n; ++row) {
            const std::size_t first =
                static_cast<std::size_t>(grid_.offsets[row]);
            const std::size_t last =
                static_cast<std::size_t>(grid_.offsets[row + 1] - 1);
            const double w = grid_.w[first];
            total += static_cast<long double>(w);
            min_total += static_cast<long double>(w);
            max_total += static_cast<long double>(grid_.w[last]);
            y_sum += static_cast<long double>(grid_.y[first]);
            if (k != 0) {
                for (std::size_t f = 0; f < k; ++f) {
                    v_ld[f] += static_cast<long double>(
                                   solver_input_.B[row * k + f]) *
                               static_cast<long double>(w);
                }
            }
        }
        const long double eps_double =
            static_cast<long double>(std::numeric_limits<double>::epsilon());
        const long double scale = std::max(
            static_cast<long double>(1.0L),
            std::fabs(static_cast<long double>(ell)) +
                std::fabs(static_cast<long double>(u)) +
                std::fabs(min_total) + std::fabs(max_total));
        const long double tol = 8.0L * eps_double * scale;
        if (static_cast<long double>(ell) > max_total + tol ||
            static_cast<long double>(u) < min_total - tol) {
            return false;
        }
        if (total < static_cast<long double>(ell)) {
            long double needed = static_cast<long double>(ell) - total;
            for (std::size_t row = 0; row < n && needed > 0.0L; ++row) {
                const std::size_t first =
                    static_cast<std::size_t>(grid_.offsets[row]);
                const std::size_t last =
                    static_cast<std::size_t>(grid_.offsets[row + 1] - 1);
                const long double w_min =
                    static_cast<long double>(grid_.w[first]);
                const long double w_max =
                    static_cast<long double>(grid_.w[last]);
                const long double span = w_max - w_min;
                if (!(span > 0.0L)) {
                    continue;
                }
                const long double take = std::min(needed, span);
                const long double t = take / span;
                y_sum += t * (static_cast<long double>(grid_.y[last]) -
                              static_cast<long double>(grid_.y[first]));
                if (k != 0) {
                    for (std::size_t f = 0; f < k; ++f) {
                        v_ld[f] += static_cast<long double>(
                                       solver_input_.B[row * k + f]) *
                                   take;
                    }
                }
                total += take;
                needed -= take;
            }
            if (needed > tol) {
                return false;
            }
        }
        v.resize(k);
        for (std::size_t f = 0; f < k; ++f) {
            v[f] = static_cast<double>(v_ld[f]);
            if (!std::isfinite(v[f])) {
                throw std::overflow_error(
                    "root_fast FW initial exposure is non-finite");
            }
        }
        Y = static_cast<double>(y_sum);
        if (!std::isfinite(Y)) {
            throw std::overflow_error(
                "root_fast FW initial linear value is non-finite");
        }
        return true;
    }

    void compute_linear_values(
        const LinearResult& linear,
        std::vector<double>& v_s,
        double& Y_s) const {
        const std::size_t n = model_.n;
        const std::size_t k = model_.k;
        std::vector<long double> v_ld(k, 0.0L);
        long double y_sum = 0.0L;
        for (std::size_t row = 0; row < n; ++row) {
            const std::int64_t left = linear.left[row];
            const std::int64_t right = linear.right[row];
            const double f = linear.fraction[row];
            double w_row = 0.0;
            double y_row = 0.0;
            if (left == right || f <= 0.0) {
                w_row = grid_.w[static_cast<std::size_t>(left)];
                y_row = grid_.y[static_cast<std::size_t>(left)];
            } else if (f >= 1.0) {
                w_row = grid_.w[static_cast<std::size_t>(right)];
                y_row = grid_.y[static_cast<std::size_t>(right)];
            } else {
                w_row = (1.0 - f) * grid_.w[static_cast<std::size_t>(left)] +
                        f * grid_.w[static_cast<std::size_t>(right)];
                y_row = (1.0 - f) * grid_.y[static_cast<std::size_t>(left)] +
                        f * grid_.y[static_cast<std::size_t>(right)];
            }
            y_sum += static_cast<long double>(y_row);
            if (k != 0) {
                for (std::size_t factor = 0; factor < k; ++factor) {
                    v_ld[factor] += static_cast<long double>(
                                        solver_input_.B[row * k + factor]) *
                                    static_cast<long double>(w_row);
                }
            }
        }
        v_s.resize(k);
        for (std::size_t factor = 0; factor < k; ++factor) {
            v_s[factor] = static_cast<double>(v_ld[factor]);
            if (!std::isfinite(v_s[factor])) {
                throw std::overflow_error(
                    "root_fast FW linear exposure is non-finite");
            }
        }
        Y_s = static_cast<double>(y_sum);
        if (!std::isfinite(Y_s)) {
            throw std::overflow_error(
                "root_fast FW linear value is non-finite");
        }
    }

    void compute_sym_fv(
        const std::vector<double>& x,
        std::vector<double>& out) const {
        const std::size_t k = model_.k;
        out.assign(k, 0.0);
        if (k == 0) {
            return;
        }
        std::vector<double> Fsym(k * k);
        for (std::size_t r = 0; r < k; ++r) {
            for (std::size_t c = 0; c < k; ++c) {
                const double forward =
                    solver_input_.F_used[r * k + c];
                const double backward =
                    solver_input_.F_used[c * k + r];
                Fsym[r * k + c] = std::midpoint(forward, backward);
            }
        }
        for (std::size_t r = 0; r < k; ++r) {
            long double sum = 0.0L;
            for (std::size_t c = 0; c < k; ++c) {
                sum += static_cast<long double>(Fsym[r * k + c]) *
                       static_cast<long double>(x[c]);
            }
            out[r] = static_cast<double>(sum);
        }
    }

    double dot_double(
        const std::vector<double>& a,
        const std::vector<double>& b) const {
        long double sum = 0.0L;
        for (std::size_t i = 0; i < a.size(); ++i) {
            sum += static_cast<long double>(a[i]) *
                   static_cast<long double>(b[i]);
        }
        return static_cast<double>(sum);
    }

    void run_fw(std::size_t max_iterations) {
        const double lambda = solver_input_.lambda_risk;
        const double notional = solver_input_.planning_notional;
        const double ell =
            (notional - solver_input_.allowed_under) / notional;
        const double u =
            (notional + solver_input_.allowed_over) / notional;
        if (!std::isfinite(ell) || !std::isfinite(u)) {
            throw std::overflow_error(
                "root_fast budget bounds are non-finite");
        }
        std::vector<double> v;
        double Y = 0.0;
        if (!init_fw(v, Y, ell, u)) {
            return;
        }
        if (max_iterations == 0) {
            return;
        }
        std::vector<double> cost(model_.n, 0.0);
        std::vector<double> Fv;
        std::vector<double> v_s;
        std::vector<double> d_v;
        std::vector<double> Fdv;
        std::vector<double> Fvs;
        while (iterations_completed_ < max_iterations) {
            if (deadline_.expired()) {
                timed_out_ = true;
                return;
            }
            if (model_.k != 0) {
                compute_sym_fv(v, Fv);
                for (std::size_t row = 0; row < model_.n; ++row) {
                    long double dot = 0.0L;
                    for (std::size_t f = 0; f < model_.k; ++f) {
                        dot += static_cast<long double>(
                                   solver_input_.B[row * model_.k + f]) *
                               static_cast<long double>(Fv[f]);
                    }
                    cost[row] =
                        risk_gradient(lambda, static_cast<double>(dot));
                    if (!std::isfinite(cost[row])) {
                        throw std::overflow_error(
                            "root_fast FW risk price is non-finite");
                    }
                }
            } else {
                for (std::size_t row = 0; row < model_.n; ++row) {
                    cost[row] = 0.0;
                }
                Fv.clear();
            }
            LinearResult linear =
                solve_linear(grid_, cost, ell, u, &deadline_);
            if (linear.timed_out) {
                timed_out_ = true;
                return;
            }
            if (!linear.feasible) {
                break;
            }
            // Preserve the completed LP witness (pre-update tangent, matching
            // price and rank) before any repair can consume the deadline.
            compute_linear_values(linear, v_s, Y_s_);
            d_v.resize(model_.k);
            for (std::size_t f = 0; f < model_.k; ++f) {
                d_v[f] = v_s[f] - v[f];
            }
            double linear_gain = 0.0;
            double curvature = 0.0;
            double estimate = 0.0;
            if (model_.k != 0) {
                compute_sym_fv(d_v, Fdv);
                compute_sym_fv(v_s, Fvs);
                const double vFdv = dot_double(v, Fdv);
                const double dvFdv = dot_double(d_v, Fdv);
                const double vFvs = dot_double(v, Fvs);
                const double vFv = dot_double(v, Fv);
                linear_gain = (Y_s_ - Y) - risk_gradient(lambda, vFdv);
                curvature = lambda * dvFdv;
                estimate =
                    Y_s_ - risk_gradient(lambda, vFvs) + lambda * vFv;
            } else {
                linear_gain = Y_s_ - Y;
                curvature = 0.0;
                estimate = Y_s_;
            }
            if (!std::isfinite(linear_gain) ||
                !std::isfinite(curvature) ||
                !std::isfinite(estimate)) {
                throw std::overflow_error(
                    "root_fast FW line search is non-finite");
            }
            if (!has_best_tangent_ || estimate < best_estimate_) {
                has_best_tangent_ = true;
                best_estimate_ = estimate;
                best_tangent_v_ = v;
                best_price_ = linear.price;
            }
            if (deadline_.expired()) {
                timed_out_ = true;
                return;
            }
            if (!process_linear_candidates(linear)) {
                timed_out_ = true;
                return;
            }
            if (deadline_.expired()) {
                timed_out_ = true;
                return;
            }
            double step = 0.0;
            if (linear_gain > 0.0) {
                if (curvature > 0.0) {
                    const double ratio =
                        (linear_gain / 2.0) / curvature;
                    if (!std::isfinite(ratio)) {
                        throw std::overflow_error(
                            "root_fast FW line step is non-finite");
                    }
                    if (ratio >= 1.0) {
                        step = 1.0;
                    } else if (ratio > 0.0) {
                        step = ratio;
                    }
                } else {
                    step = 1.0;
                }
            }
            if (step > 0.0) {
                for (std::size_t f = 0; f < model_.k; ++f) {
                    v[f] += step * d_v[f];
                    if (!std::isfinite(v[f])) {
                        throw std::overflow_error(
                            "root_fast FW exposure became non-finite");
                    }
                }
                Y += step * (Y_s_ - Y);
                if (!std::isfinite(Y)) {
                    throw std::overflow_error(
                        "root_fast FW linear value became non-finite");
                }
            }
            ++iterations_completed_;
            if (step <= 0.0 || linear_gain <= 0.0) {
                break;
            }
        }
    }

    bool find_row_budget_interval(
        std::size_t row,
        const Big& target_low,
        const Big& target_high,
        std::int64_t& lo_out,
        std::int64_t& hi_out) const {
        const std::int64_t begin = grid_.offsets[row];
        const std::int64_t end = grid_.offsets[row + 1];
        const Big& price = model_.P_big[row];
        std::int64_t low = begin;
        std::int64_t high = end;
        while (low < high) {
            const std::int64_t mid = low + (high - low) / 2;
            const Big amount =
                price * Big(grid_.q_state[static_cast<std::size_t>(mid)]);
            if (amount < target_low) {
                low = mid + 1;
            } else {
                high = mid;
            }
        }
        lo_out = low;
        std::int64_t high2 = end;
        std::int64_t low2 = begin;
        while (low2 < high2) {
            const std::int64_t mid = low2 + (high2 - low2) / 2;
            const Big amount =
                price * Big(grid_.q_state[static_cast<std::size_t>(mid)]);
            if (amount <= target_high) {
                low2 = mid + 1;
            } else {
                high2 = mid;
            }
        }
        hi_out = low2;
        return lo_out < hi_out;
    }

    bool scan_fixed_row(
        const std::vector<std::int64_t>& base_idx,
        std::size_t row,
        bool stop_on_first,
        bool& found_feasible) {
        const Big fixed_other = ws_.market - ws_.row_W[row];
        const Big target_low = model_.L - fixed_other;
        const Big target_high = model_.U - fixed_other;
        std::int64_t lo = 0;
        std::int64_t hi = 0;
        if (!find_row_budget_interval(
                row, target_low, target_high, lo, hi)) {
            return true;
        }
        const SingleRowContext ctx = make_single_context(exact_, ws_, row);
        std::size_t scanned = 0;
        for (std::int64_t state = lo; state < hi; ++state) {
            ++scanned;
            if (scanned % kScanPollInterval == 0 && deadline_.expired()) {
                timed_out_ = true;
                return false;
            }
            const std::uint64_t hash = hash_with_override(base_idx, row, state);
            if (seen_hashes_.find(hash) != seen_hashes_.end()) {
                continue;
            }
            seen_hashes_.insert(hash);
            CandidateMetrics metrics;
            assess_single_row(exact_, ws_, ctx, state, metrics);
            if (metrics.feasible) {
                found_feasible = true;
                std::vector<std::int64_t> cand_idx = base_idx;
                cand_idx[row] = state;
                consider_candidate(cand_idx, metrics, false);
                if (stop_on_first) {
                    return true;
                }
            }
        }
        return true;
    }

    bool pair_repair(
        const std::vector<std::int64_t>& base_idx,
        std::size_t anchor_row,
        bool& found_feasible) {
        const std::int64_t begin = grid_.offsets[anchor_row];
        const std::int64_t end = grid_.offsets[anchor_row + 1];
        const std::int64_t length = end - begin;
        std::vector<std::int64_t> anchor_states;
        if (length <= 64) {
            anchor_states.reserve(static_cast<std::size_t>(length));
            for (std::int64_t s = begin; s < end; ++s) {
                anchor_states.push_back(s);
            }
        } else {
            const Big market_other =
                ws_.market - ws_.row_W[anchor_row];
            const Big target = (model_.L + model_.U) / 2 - market_other;
            const Big& price = model_.P_big[anchor_row];
            std::int64_t low = begin;
            std::int64_t high = end;
            while (low < high) {
                const std::int64_t mid = low + (high - low) / 2;
                const Big amount =
                    price * Big(grid_.q_state[static_cast<std::size_t>(mid)]);
                if (amount < target) {
                    low = mid + 1;
                } else {
                    high = mid;
                }
            }
            const std::int64_t center = low;
            const std::int64_t start =
                std::max(begin, center - 16);
            const std::int64_t stop =
                std::min(end, center + 17);
            for (std::int64_t s = start; s < stop; ++s) {
                anchor_states.push_back(s);
            }
            anchor_states.push_back(begin);
            anchor_states.push_back(end - 1);
            std::sort(anchor_states.begin(), anchor_states.end());
            anchor_states.erase(
                std::unique(anchor_states.begin(), anchor_states.end()),
                anchor_states.end());
        }
        std::size_t searches = 0;
        std::size_t assessments = 0;
        for (std::int64_t anchor_state : anchor_states) {
            if (deadline_.expired()) {
                timed_out_ = true;
                return false;
            }
            const std::int64_t anchor_q =
                grid_.q_state[static_cast<std::size_t>(anchor_state)];
            const Big W_anchor =
                model_.P_big[anchor_row] * Big(anchor_q);
            const Big base_without_anchor =
                ws_.market - ws_.row_W[anchor_row];
            for (std::size_t other = 0; other < model_.n; ++other) {
                if (other == anchor_row) {
                    continue;
                }
                ++searches;
                if (searches > kPairSearchLimit) {
                    return true;
                }
                if (searches % kScanPollInterval == 0 &&
                    deadline_.expired()) {
                    timed_out_ = true;
                    return false;
                }
                const Big fixed =
                    base_without_anchor - ws_.row_W[other];
                const Big target_low =
                    model_.L - fixed - W_anchor;
                const Big target_high =
                    model_.U - fixed - W_anchor;
                std::int64_t lo = 0;
                std::int64_t hi = 0;
                if (!find_row_budget_interval(
                        other, target_low, target_high, lo, hi)) {
                    continue;
                }
                for (std::int64_t other_state = lo;
                     other_state < hi; ++other_state) {
                    if (other_state == base_idx[other] &&
                        anchor_state == base_idx[anchor_row]) {
                        continue;
                    }
                    ++assessments;
                    if (assessments > kPairAssessLimit) {
                        return true;
                    }
                    if (assessments % 64 == 0 && deadline_.expired()) {
                        timed_out_ = true;
                        return false;
                    }
                    const std::uint64_t hash =
                        hash_with_override(base_idx, anchor_row, anchor_state);
                    const std::uint64_t hash2 =
                        hash_with_override(base_idx, other, other_state);
                    const std::uint64_t combined =
                        mix_hash_value(hash ^ (hash2 * 0x9e3779b97f4a7c15ULL));
                    if (seen_hashes_.find(combined) != seen_hashes_.end()) {
                        continue;
                    }
                    seen_hashes_.insert(combined);
                    std::vector<std::int64_t> cand_idx = base_idx;
                    cand_idx[anchor_row] = anchor_state;
                    cand_idx[other] = other_state;
                    CandidateMetrics metrics;
                    compute_general_candidate(
                        exact_, cand_idx, false, ws_, metrics);
                    if (metrics.feasible) {
                        found_feasible = true;
                        consider_candidate(cand_idx, metrics, false);
                        return true;
                    }
                }
            }
        }
        return true;
    }

    bool repair_no_mix(const std::vector<std::int64_t>& base_idx) {
        bool found = false;
        for (std::size_t row = 0; row < model_.n; ++row) {
            if (deadline_.expired()) {
                timed_out_ = true;
                return false;
            }
            bool row_found = false;
            if (!scan_fixed_row(base_idx, row, true, row_found)) {
                return false;
            }
            if (row_found) {
                found = true;
                break;
            }
        }
        if (found) {
            return true;
        }
        if (model_.n <= 64) {
            for (std::size_t anchor = 0; anchor < model_.n; ++anchor) {
                if (deadline_.expired()) {
                    timed_out_ = true;
                    return false;
                }
                bool pair_found = false;
                if (!pair_repair(base_idx, anchor, pair_found)) {
                    return false;
                }
                if (pair_found) {
                    return true;
                }
            }
        } else {
            for (std::size_t anchor = 0; anchor < 64; ++anchor) {
                if (deadline_.expired()) {
                    timed_out_ = true;
                    return false;
                }
                bool pair_found = false;
                if (!pair_repair(base_idx, anchor, pair_found)) {
                    return false;
                }
                if (pair_found) {
                    return true;
                }
            }
        }
        return true;
    }

    bool process_linear_candidates(const LinearResult& linear) {
        std::size_t mixed_row = model_.n;
        for (std::size_t row = 0; row < model_.n; ++row) {
            if (linear.left[row] != linear.right[row] &&
                linear.fraction[row] > 0.0 &&
                linear.fraction[row] < 1.0) {
                mixed_row = row;
                break;
            }
        }
        std::vector<std::int64_t> idx(model_.n);
        for (std::size_t row = 0; row < model_.n; ++row) {
            if (linear.left[row] == linear.right[row] ||
                linear.fraction[row] <= 0.0) {
                idx[row] = linear.left[row];
            } else if (linear.fraction[row] >= 1.0) {
                idx[row] = linear.right[row];
            } else {
                idx[row] = linear.left[row];
            }
        }
        if (mixed_row == model_.n) {
            if (deadline_.expired()) {
                timed_out_ = true;
                return false;
            }
            const std::uint64_t hash = hash_state_indices(idx);
            if (seen_hashes_.find(hash) == seen_hashes_.end()) {
                seen_hashes_.insert(hash);
                CandidateMetrics metrics;
                compute_general_candidate(
                    exact_, idx, true, ws_, metrics);
                consider_candidate(idx, metrics, false);
                if (!metrics.feasible) {
                    RepairScope repair_scope(*this);
                    if (!repair_no_mix(idx)) {
                        return false;
                    }
                }
            } else {
                CandidateMetrics metrics;
                compute_general_candidate(
                    exact_, idx, true, ws_, metrics);
                consider_candidate(idx, metrics, false);
            }
            return true;
        }
        if (deadline_.expired()) {
            timed_out_ = true;
            return false;
        }
        CandidateMetrics base_metrics;
        compute_general_candidate(
            exact_, idx, true, ws_, base_metrics);
        bool found_feasible = false;
        {
            RepairScope repair_scope(*this);
            if (!scan_fixed_row(idx, mixed_row, false, found_feasible)) {
                return false;
            }
            if (!found_feasible) {
                if (!pair_repair(idx, mixed_row, found_feasible)) {
                    return false;
                }
            }
        }
        if (!found_feasible && !incumbent_.has_incumbent &&
            model_.n <= 64) {
            RepairScope repair_scope(*this);
            const std::int64_t begin = grid_.offsets[mixed_row];
            const std::int64_t end = grid_.offsets[mixed_row + 1];
            std::vector<std::int64_t> states;
            const std::int64_t length = end - begin;
            if (length <= 64) {
                for (std::int64_t state = begin; state < end; ++state) {
                    states.push_back(state);
                }
            } else {
                const Big market_other =
                    ws_.market - ws_.row_W[mixed_row];
                const Big target =
                    (model_.L + model_.U) / 2 - market_other;
                const Big& price = model_.P_big[mixed_row];
                std::int64_t low = begin;
                std::int64_t high = end;
                while (low < high) {
                    const std::int64_t mid =
                        low + (high - low) / 2;
                    const Big amount =
                        price * Big(grid_.q_state[
                            static_cast<std::size_t>(mid)]);
                    if (amount < target) {
                        low = mid + 1;
                    } else {
                        high = mid;
                    }
                }
                const std::int64_t start =
                    std::max(begin, low - 16);
                const std::int64_t stop = std::min(end, low + 17);
                for (std::int64_t state = start; state < stop; ++state) {
                    states.push_back(state);
                }
                states.push_back(begin);
                states.push_back(end - 1);
                std::sort(states.begin(), states.end());
                states.erase(
                    std::unique(states.begin(), states.end()),
                    states.end());
            }
            for (std::int64_t mixed_state : states) {
                if (deadline_.expired()) {
                    timed_out_ = true;
                    return false;
                }
                std::vector<std::int64_t> alt_idx = idx;
                alt_idx[mixed_row] = mixed_state;
                CandidateMetrics alt_metrics;
                compute_general_candidate(
                    exact_, alt_idx, true, ws_, alt_metrics);
                for (std::size_t anchor = 0;
                     anchor < model_.n; ++anchor) {
                    if (anchor == mixed_row) {
                        continue;
                    }
                    if (deadline_.expired()) {
                        timed_out_ = true;
                        return false;
                    }
                    bool pair_found = false;
                    if (!pair_repair(alt_idx, anchor, pair_found)) {
                        return false;
                    }
                    if (pair_found) {
                        found_feasible = true;
                        break;
                    }
                }
                if (found_feasible) {
                    break;
                }
            }
        }
        return true;
    }

    void run_improve(RootRunResult& result) {
        const std::size_t n = model_.n;
        const std::size_t k = model_.k;
        (void)result;
        if (!incumbent_.has_incumbent || !has_best_tangent_) {
            return;
        }
        CandidateMetrics current_metrics;
        compute_general_candidate(
            exact_, incumbent_.idx, true, ws_, current_metrics);
        const double lambda = solver_input_.lambda_risk;
        const double notional = solver_input_.planning_notional;
        const double lower_budget =
            notional - solver_input_.allowed_under;
        const double upper_budget =
            notional + solver_input_.allowed_over;
        const double budget_margin =
            1e-7 * std::max(1.0, std::fabs(notional));

        std::vector<double> row_cost(n, 0.0);
        if (k != 0) {
            std::vector<double> Fv_best;
            compute_sym_fv(best_tangent_v_, Fv_best);
            for (std::size_t row = 0; row < n; ++row) {
                long double dot = 0.0L;
                for (std::size_t f = 0; f < k; ++f) {
                    dot += static_cast<long double>(
                               solver_input_.B[row * k + f]) *
                           static_cast<long double>(Fv_best[f]);
                }
                const double mu_plus =
                    best_price_ > 0.0 ? best_price_ : 0.0;
                const double mu_minus =
                    best_price_ < 0.0 ? -best_price_ : 0.0;
                row_cost[row] =
                    risk_gradient(lambda, static_cast<double>(dot)) +
                    mu_plus - mu_minus;
            }
        } else {
            const double mu_plus = best_price_ > 0.0 ? best_price_ : 0.0;
            const double mu_minus = best_price_ < 0.0 ? -best_price_ : 0.0;
            for (std::size_t row = 0; row < n; ++row) {
                row_cost[row] = mu_plus - mu_minus;
            }
        }
        std::vector<double> row_max(n, -std::numeric_limits<double>::infinity());
        for (std::size_t row = 0; row < n; ++row) {
            if ((row & 255) == 0 && deadline_.expired()) {
                timed_out_ = true;
                return;
            }
            const std::int64_t begin = grid_.offsets[row];
            const std::int64_t end = grid_.offsets[row + 1];
            double best = -std::numeric_limits<double>::infinity();
            std::size_t state_polls = 0;
            for (std::int64_t state = begin; state < end; ++state) {
                ++state_polls;
                if ((state_polls & (kScanPollInterval - 1)) == 0 &&
                    deadline_.expired()) {
                    timed_out_ = true;
                    return;
                }
                const std::size_t s = static_cast<std::size_t>(state);
                const double score =
                    grid_.y[s] - row_cost[row] * grid_.w[s];
                if (score > best) {
                    best = score;
                }
            }
            if (!std::isfinite(best)) {
                throw std::overflow_error(
                    "root_fast improvement dual score is non-finite");
            }
            row_max[row] = best;
        }
        struct AltEntry {
            double loss = 0.0;
            std::int64_t state = 0;
            std::size_t row = 0;
        };
        struct AltHeapCmp {
            bool operator()(const AltEntry& a, const AltEntry& b) const {
                if (a.loss != b.loss) {
                    return a.loss < b.loss;
                }
                if (a.state != b.state) {
                    return a.state < b.state;
                }
                return a.row < b.row;
            }
        };
        const std::size_t m = grid_.q_state.size();
        const std::size_t keep =
            std::min<std::size_t>(m, n + kImproveAlternatives);
        std::priority_queue<AltEntry, std::vector<AltEntry>, AltHeapCmp> heap;
        for (std::size_t row = 0; row < n; ++row) {
            if ((row & 255) == 0 && deadline_.expired()) {
                timed_out_ = true;
                return;
            }
            const std::int64_t begin = grid_.offsets[row];
            const std::int64_t end = grid_.offsets[row + 1];
            std::size_t state_polls = 0;
            for (std::int64_t state = begin; state < end; ++state) {
                ++state_polls;
                if ((state_polls & (kScanPollInterval - 1)) == 0 &&
                    deadline_.expired()) {
                    timed_out_ = true;
                    return;
                }
                const std::size_t s = static_cast<std::size_t>(state);
                const double score =
                    grid_.y[s] - row_cost[row] * grid_.w[s];
                const double loss = row_max[row] - score;
                if (!std::isfinite(loss)) {
                    throw std::overflow_error(
                        "root_fast improvement loss is non-finite");
                }
                const AltEntry entry{loss, state, row};
                if (heap.size() < keep) {
                    heap.push(entry);
                } else if (heap.top().loss > loss ||
                           (heap.top().loss == loss &&
                            entry.state < heap.top().state)) {
                    heap.pop();
                    heap.push(entry);
                }
            }
        }
        std::vector<AltEntry> pool;
        pool.reserve(heap.size());
        while (!heap.empty()) {
            pool.push_back(heap.top());
            heap.pop();
        }
        std::sort(
            pool.begin(), pool.end(),
            [](const AltEntry& a, const AltEntry& b) {
                if (a.loss != b.loss) {
                    return a.loss < b.loss;
                }
                if (a.state != b.state) {
                    return a.state < b.state;
                }
                return a.row < b.row;
            });

        for (std::size_t round = 0; round < kImproveRounds; ++round) {
            if (deadline_.expired()) {
                timed_out_ = true;
                return;
            }
            std::vector<std::int64_t> current_idx = incumbent_.idx;
            std::vector<double> current_g(k, 0.0);
            std::vector<double> current_Fg;
            std::vector<double> Bcur;
            double current_market = 0.0;
            for (std::size_t row = 0; row < n; ++row) {
                const std::int64_t state = current_idx[row];
                const std::size_t s = static_cast<std::size_t>(state);
                const double w = grid_.w[s];
                current_market +=
                    solver_input_.price[row] *
                    static_cast<double>(grid_.q_state[s]);
                if (k != 0) {
                    for (std::size_t factor = 0; factor < k; ++factor) {
                        current_g[factor] +=
                            solver_input_.B[row * k + factor] * w;
                    }
                }
            }
            if (k != 0) {
                compute_sym_fv(current_g, current_Fg);
            }
            struct ScoredAlt {
                std::size_t row = 0;
                std::int64_t state = 0;
                double gain = 0.0;
                double delta_market = 0.0;
                bool single_budget = false;
            };
            std::vector<ScoredAlt> alts;
            std::vector<double> alt_dg;
            std::vector<double> alt_Fdg;
            alts.reserve(kImproveAlternatives);
            alt_dg.reserve(kImproveAlternatives * k);
            alt_Fdg.reserve(kImproveAlternatives * k);
            for (const AltEntry& entry : pool) {
                if (alts.size() >= kImproveAlternatives) {
                    break;
                }
                if (entry.state == current_idx[entry.row]) {
                    continue;
                }
                const std::size_t row = entry.row;
                const std::int64_t target_state = entry.state;
                const std::int64_t cur_state = current_idx[row];
                const std::size_t ts = static_cast<std::size_t>(target_state);
                const std::size_t cs = static_cast<std::size_t>(cur_state);
                const double dw = grid_.w[ts] - grid_.w[cs];
                const double dy = grid_.y[ts] - grid_.y[cs];
                const double dq = static_cast<double>(
                    grid_.q_state[ts] - grid_.q_state[cs]);
                const double delta_market = solver_input_.price[row] * dq;
                std::vector<double> dg(k, 0.0);
                if (k != 0) {
                    for (std::size_t factor = 0; factor < k; ++factor) {
                        dg[factor] =
                            solver_input_.B[row * k + factor] * dw;
                    }
                }
                std::vector<double> Fdg(k, 0.0);
                if (k != 0) {
                    for (std::size_t r = 0; r < k; ++r) {
                        long double sum = 0.0L;
                        for (std::size_t c = 0; c < k; ++c) {
                            const double forward =
                                solver_input_.F_used[r * k + c];
                            const double backward =
                                solver_input_.F_used[c * k + r];
                            const double fsym =
                                std::midpoint(forward, backward);
                            sum += static_cast<long double>(fsym) *
                                   static_cast<long double>(dg[c]);
                        }
                        Fdg[r] = static_cast<double>(sum);
                    }
                }
                const double cross1 =
                    k != 0 ? static_cast<double>(
                        [&]() {
                            long double sum = 0.0L;
                            for (std::size_t f = 0; f < k; ++f) {
                                sum += static_cast<long double>(dg[f]) *
                                       static_cast<long double>(current_Fg[f]);
                            }
                            return sum;
                        }())
                            : 0.0;
                const double quad =
                    k != 0 ? static_cast<double>(
                        [&]() {
                            long double sum = 0.0L;
                            for (std::size_t f = 0; f < k; ++f) {
                                sum += static_cast<long double>(dg[f]) *
                                       static_cast<long double>(Fdg[f]);
                            }
                            return sum;
                        }())
                            : 0.0;
                const double gain =
                    dy - risk_gradient(lambda, cross1) - lambda * quad;
                if (!std::isfinite(gain)) {
                    continue;
                }
                const double market_after = current_market + delta_market;
                const bool single_budget =
                    market_after >= lower_budget - budget_margin &&
                    market_after <= upper_budget + budget_margin;
                alts.push_back(ScoredAlt{
                    row, target_state, gain, delta_market, single_budget});
                for (std::size_t f = 0; f < k; ++f) {
                    alt_dg.push_back(dg[f]);
                }
                for (std::size_t f = 0; f < k; ++f) {
                    alt_Fdg.push_back(Fdg[f]);
                }
            }
            if (alts.empty()) {
                break;
            }
            struct ImproveCand {
                double gain = 0.0;
                int kind = 0;  // 0 single, 1 pair
                std::size_t first = 0;
                std::size_t second = 0;
            };
            std::vector<ImproveCand> top;
            const auto add_top = [&](const ImproveCand& cand) {
                top.push_back(cand);
                std::sort(
                    top.begin(), top.end(),
                    [](const ImproveCand& a, const ImproveCand& b) {
                        if (a.gain != b.gain) {
                            return a.gain > b.gain;
                        }
                        if (a.kind != b.kind) {
                            return a.kind < b.kind;
                        }
                        if (a.first != b.first) {
                            return a.first < b.first;
                        }
                        return a.second < b.second;
                    });
                if (top.size() > 16) {
                    top.pop_back();
                }
            };
            const std::size_t alt_count = alts.size();
            for (std::size_t a = 0; a < alt_count; ++a) {
                if (alts[a].single_budget && alts[a].gain > 1e-16) {
                    add_top(ImproveCand{
                        alts[a].gain, 0, a, 0});
                }
            }
            std::size_t pair_counter = 0;
            for (std::size_t a = 0; a < alt_count; ++a) {
                for (std::size_t b = a + 1; b < alt_count; ++b) {
                    ++pair_counter;
                    if (pair_counter % 4096 == 0 && deadline_.expired()) {
                        timed_out_ = true;
                        return;
                    }
                    if (alts[a].row == alts[b].row) {
                        continue;
                    }
                    long double cross = 0.0L;
                    if (k != 0) {
                        for (std::size_t f = 0; f < k; ++f) {
                            cross += static_cast<long double>(
                                         alt_dg[a * k + f]) *
                                     static_cast<long double>(
                                         alt_Fdg[b * k + f]);
                        }
                    }
                    const double pair_gain =
                        alts[a].gain + alts[b].gain -
                        risk_gradient(lambda, static_cast<double>(cross));
                    if (!std::isfinite(pair_gain) ||
                        pair_gain <= 1e-16) {
                        continue;
                    }
                    const double market_after =
                        current_market + alts[a].delta_market +
                        alts[b].delta_market;
                    if (market_after < lower_budget - budget_margin ||
                        market_after > upper_budget + budget_margin) {
                        continue;
                    }
                    add_top(ImproveCand{
                        pair_gain, 1, a, b});
                }
            }
            if (top.empty()) {
                break;
            }
            bool accepted = false;
            for (const ImproveCand& cand : top) {
                if (deadline_.expired()) {
                    timed_out_ = true;
                    return;
                }
                std::vector<std::int64_t> cand_idx = incumbent_.idx;
                CandidateMetrics metrics;
                if (cand.kind == 0) {
                    const ScoredAlt& alt = alts[cand.first];
                    cand_idx[alt.row] = alt.state;
                    const SingleRowContext ctx = make_single_context(
                        exact_, ws_, alt.row);
                    assess_single_row(
                        exact_, ws_, ctx, alt.state, metrics);
                } else {
                    const ScoredAlt& a = alts[cand.first];
                    const ScoredAlt& b = alts[cand.second];
                    cand_idx[a.row] = a.state;
                    cand_idx[b.row] = b.state;
                    compute_general_candidate(
                        exact_, cand_idx, false, ws_, metrics);
                }
                if (!metrics.feasible) {
                    continue;
                }
                if (!(metrics.J > incumbent_.J)) {
                    continue;
                }
                compute_general_candidate(
                    exact_, cand_idx, true, ws_, metrics);
                consider_candidate(cand_idx, metrics, false);
                accepted = true;
                break;
            }
            if (!accepted) {
                break;
            }
        }
    }

    const input::SolverInputV1& solver_input_;
    const FastGrid& grid_;
    const FeeKernel& fee_kernel_;
    const std::vector<RowFee>& row_fees_;
    const ExactModel& model_;
    Deadline deadline_;
    Clock::time_point started_;
    ExactContext exact_;
    ExactWorkspace ws_;
    IncumbentTracker incumbent_;
    std::unordered_set<std::uint64_t> seen_hashes_;
    bool timed_out_ = false;
    std::size_t iterations_completed_ = 0;
    double repair_seconds_ = 0.0;
    std::size_t repair_depth_ = 0;
    bool has_best_tangent_ = false;
    double best_estimate_ = std::numeric_limits<double>::infinity();
    std::vector<double> best_tangent_v_;
    double best_price_ = 0.0;
    double Y_s_ = 0.0;
};


}  // namespace

RootRunResult run_root(
    const input::SolverInputV1& validated, std::uint64_t max_states,
    std::size_t max_iterations, bool warm_start_old_holdings,
    Clock::time_point started, double time_limit_seconds) {
    if (validated.fee_mode != fees::FeeMode::Exact ||
        !validated.fee_model.unit_positive) {
        throw std::invalid_argument("root search requires a positive exact fee unit");
    }

    const Deadline deadline{started, time_limit_seconds};
    const auto grid_start = Clock::now();
    RootRunResult result;
    if (!deadline.expired()) {
        const FeeKernel fee_kernel = build_fee_kernel(validated);
        std::vector<RowFee> row_fees(validated.n);
        for (std::size_t row = 0; row < validated.n; ++row) {
            if (deadline.expired()) {
                break;
            }
            row_fees[row] = build_row_fee(validated, fee_kernel, row);
        }
        if (!deadline.expired()) {
            auto grid = build_fast_grid(
                validated, max_states, fee_kernel, row_fees, deadline);
            const double grid_seconds = seconds_between(grid_start, Clock::now());
            if (grid.complete && !grid.timed_out) {
                result.states = static_cast<std::uint64_t>(grid.grid.q_state.size());
                if (!deadline.expired()) {
                    ExactModel model;
                    build_exact_model(validated, grid.grid, model);
                    if (!deadline.expired()) {
                        RootSearch search(validated, grid.grid, fee_kernel,
                                          row_fees, model, deadline);
                        result = search.run(std::min(max_iterations, kMaxFwIterations),
                                            warm_start_old_holdings);
                        result.grid_seconds = grid_seconds;
                        return result;
                    }
                }
            }
        }
    }
    result.timed_out = true;
    result.grid_seconds = seconds_between(grid_start, Clock::now());
    result.elapsed_seconds = seconds_between(started, Clock::now());
    return result;
}

}  // namespace lotsolve::root_fast
