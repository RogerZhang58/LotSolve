#include <lotsolve/lotsolve.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "proof_point.hpp"
#include "proof_psd.hpp"
#include "root_cert.hpp"
#include "root_fast.hpp"

namespace lotsolve {
namespace {

using Clock = std::chrono::steady_clock;
using proof::cpp_rational;

std::string decimal_text(double value, const char* field) {
    const auto decimal = exact::decimal_from_double_canonical(value, field);
    return decimal.coefficient.str() + "e" + std::to_string(decimal.exponent);
}

const char* rounding_name(Rounding rounding) {
    switch (rounding) {
        case Rounding::HalfUp: return "ROUND_HALF_UP";
        case Rounding::Ceiling: return "ROUND_CEILING";
        case Rounding::Floor: return "ROUND_FLOOR";
    }
    throw std::invalid_argument("unknown fee rounding mode");
}

input::SolverInputV1 prepare(const Problem& problem) {
    input::RawSolverInputV1 raw;
    raw.schema_version = 1;
    raw.proof_model_id = "ashare-decimal-fp64-v1";
    raw.factor_count = problem.assets.front().factor_loadings.size();
    raw.F_used = problem.factor_covariance;
    raw.planning_notional_cny = problem.planning_notional;
    raw.allowed_under_cny = problem.allowed_under;
    raw.allowed_over_cny = problem.allowed_over;
    raw.planning_notional_cny_decimal =
        decimal_text(problem.planning_notional, "planning_notional");
    raw.allowed_under_cny_decimal = decimal_text(problem.allowed_under, "allowed_under");
    raw.allowed_over_cny_decimal = decimal_text(problem.allowed_over, "allowed_over");
    raw.lambda_risk = problem.risk_penalty;
    raw.eta_turnover = problem.turnover_penalty;
    raw.has_hard_variance_cap = problem.variance_cap.has_value();
    raw.hard_variance_cap = problem.variance_cap.value_or(0);
    raw.fee_mode = "exact";
    const auto& fee = problem.fees;
    raw.fee_spec = {"per_trade", rounding_name(fee.rounding),
                    fee.rounding_unit, fee.minimum_commission, fee.commission_rate,
                    fee.sell_tax_rate, fee.buy_other_rate, fee.sell_other_rate,
                    fee.buy_slippage_rate, fee.sell_slippage_rate};

    for (const auto& asset : problem.assets) {
        if (asset.factor_loadings.size() != raw.factor_count) {
            throw std::invalid_argument("assets must have the same factor loading length");
        }
        raw.B.insert(raw.B.end(), asset.factor_loadings.begin(), asset.factor_loadings.end());
        raw.alpha_eff.push_back(asset.effective_alpha);
        raw.alpha_omitted.push_back(false);
        raw.d_used.push_back(asset.specific_variance);
        raw.price.push_back(asset.price);
        raw.price_decimal.push_back(decimal_text(asset.price, "price"));
        raw.qprior.push_back(asset.current_shares);
        raw.sellable.push_back(asset.sellable_shares);
        raw.buy_upper.push_back(asset.max_net_buy);
        raw.buy_increment.push_back(asset.buy_increment);
        raw.sell_increment.push_back(asset.sell_increment);
        raw.min_buy_shares.push_back(asset.min_buy_shares);
        raw.min_sell_shares.push_back(asset.min_sell_shares);
        raw.buy_allowed.push_back(asset.buy_allowed);
        raw.sell_allowed.push_back(asset.sell_allowed);
        raw.odd_lot_sell_allowed.push_back(asset.odd_lot_sell);
    }
    return input::build_solver_input(raw);
}

Fraction fraction(const cpp_rational& value) {
    return {numerator(value).str(), denominator(value).str()};
}

proof::PointEvaluation audit(const input::SolverInputV1& input,
                             const std::vector<std::int64_t>& q,
                             const cpp_rational& expected,
                             const std::optional<cpp_rational>& upper) {
    auto point = proof::evaluate_point(input, q);
    if (!point.feasible || point.objective_model != expected ||
        (upper && *upper < point.objective_model)) {
        throw std::logic_error("independent portfolio audit disagrees with search or certificate");
    }
    return point;
}

}  // namespace

Result solve(const Problem& problem, const Options& options) {
    const auto start = Clock::now();
    const auto elapsed = [&] {
        return std::chrono::duration<double>(Clock::now() - start).count();
    };
    const auto remaining = [&] { return options.time_limit_seconds - elapsed(); };
    if (!std::isfinite(options.time_limit_seconds) || options.time_limit_seconds < 0 ||
        options.max_states == 0) {
        throw std::invalid_argument("time limit must be finite and non-negative and max_states positive");
    }
    if (problem.assets.empty()) {
        throw std::invalid_argument("at least one asset is required");
    }
    Result result;
    const auto finish = [&] {
        const bool proved = result.has_solution &&
                            result.exact_objective == result.exact_upper_bound;
        result.elapsed_seconds = elapsed();
        result.timed_out = result.elapsed_seconds >= options.time_limit_seconds;
        result.optimal = proved && !result.timed_out;
        return std::move(result);
    };
    if (remaining() <= 0) {
        return finish();
    }

    const auto input = prepare(problem);
    if (remaining() <= 0) {
        return finish();
    }
    if (!proof::is_psd_exact(input.k, input.F_used)) {
        throw std::invalid_argument("factor covariance must be positive semidefinite");
    }

    const auto search_start = Clock::now();
    const double search_offset = std::chrono::duration<double>(search_start - start).count();
    const double search_budget = options.time_limit_seconds - search_offset;
    if (search_budget <= 0) {
        return finish();
    }
    const double reserve = std::min(3.0, 0.25 * search_budget);
    auto search = root_fast::run_root(input, options.max_states, options.iterations,
                                     options.warm_start_old_holdings, search_start,
                                     search_budget - reserve);
    result.search_seconds = search.elapsed_seconds;
    result.search_states = search.states;
    result.search_timed_out = search.timed_out;
    result.warm_start_used = search.warm_start_used;
    result.iterations = search.iterations;
    if (search.first_feasible_seconds) {
        result.first_feasible_seconds = search_offset + *search.first_feasible_seconds;
    }

    root_cert::CertifyRequest request;
    request.has_q = search.solution.has_value();
    if (request.has_q) {
        request.q = std::move(search.solution->q);
    }
    request.has_witness = search.has_tangent;
    request.tangent_v = std::move(search.tangent_v);
    request.mu_plus = search.mu_plus;
    request.mu_minus = search.mu_minus;
    request.max_states = options.max_states;
    request.try_strict = true;
    request.start = Clock::now();
    const double certificate_budget = remaining();
    if (certificate_budget <= 0) {
        return finish();
    }
    const double audit_reserve = std::min(0.120, 0.30 * certificate_budget);
    request.time_limit_seconds = certificate_budget - audit_reserve;
    const auto cert = root_cert::certify_root(input, request);
    result.certificate_seconds = cert.elapsed_seconds;
    result.proof_states = cert.states;
    result.certificate_timed_out = cert.timed_out;
    std::optional<cpp_rational> upper;
    if (cert.has_upper) {
        upper = cpp_rational(cert.upper_num, cert.upper_den);
        result.exact_upper_bound = fraction(*upper);
        result.upper_bound = upper->convert_to<double>();
        result.proof_method = cert.stats.method;
    }

    if (request.has_q && remaining() > 0) {
        if (cert.point_completed &&
            (!cert.feasible || cpp_rational(cert.objective_num, cert.objective_den) != search.objective)) {
            throw std::logic_error("exact search and certificate objectives disagree");
        }
        auto point = audit(input, request.q, search.objective, upper);
        result.shares = std::move(request.q);
        if (cert.has_upper && !cert.stats.better_q.empty() && remaining() > 0) {
            const cpp_rational better = cpp_rational(cert.better_objective, cert.upper_den);
            if (better <= point.objective_model) {
                throw std::logic_error("certificate challenger did not improve objective");
            }
            point = audit(input, cert.stats.better_q, better, upper);
            result.shares = cert.stats.better_q;
            result.promoted = true;
        }
        result.has_solution = true;
        result.market_value = point.market_value_cny.convert_to<double>();
        result.fee = point.model_fee_cny.convert_to<double>();
        result.objective = point.objective_model.convert_to<double>();
        result.exact_market_value = fraction(point.market_value_cny);
        result.exact_fee = fraction(point.model_fee_cny);
        result.exact_objective = fraction(point.objective_model);
        if (upper) {
            const cpp_rational gap = *upper - point.objective_model;
            result.gap = gap.convert_to<double>();
            result.exact_gap = fraction(gap);
        }
    }
    return finish();
}

}  // namespace lotsolve
