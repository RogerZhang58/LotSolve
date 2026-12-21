#include "evaluate.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "domain.hpp"

namespace lotsolve::evaluate {
namespace {

bool is_legal_buy(
    const input::SolverInputV1& solver_input,
    std::size_t index,
    std::int64_t buy_shares) {
    if (buy_shares == 0) {
        return true;
    }
    if (buy_shares < 0 || solver_input.buy_allowed[index] == 0) {
        return false;
    }
    const std::int64_t increment = solver_input.buy_increment[index];
    if (buy_shares % increment != 0) {
        return false;
    }
    const std::int64_t minimum = solver_input.min_buy_shares[index] > 0
                                     ? solver_input.min_buy_shares[index]
                                     : increment;
    return buy_shares >= minimum;
}

bool is_legal_sell(
    const input::SolverInputV1& solver_input,
    std::size_t index,
    std::int64_t sell_shares,
    std::int64_t prior_shares,
    std::int64_t sellable_shares) {
    if (sell_shares == 0) {
        return true;
    }
    if (solver_input.sell_allowed[index] == 0 || sell_shares < 0) {
        return false;
    }
    if (sell_shares > sellable_shares || sell_shares > prior_shares) {
        return false;
    }
    const std::int64_t increment = solver_input.sell_increment[index];
    const std::int64_t configured_minimum = solver_input.min_sell_shares[index];
    const std::int64_t minimum =
        configured_minimum > 0 ? configured_minimum : increment;
    if (sell_shares % increment == 0 && sell_shares >= minimum) {
        return true;
    }
    const std::int64_t small_balance =
        (configured_minimum > 0 && prior_shares > 0 &&
         prior_shares < configured_minimum && sellable_shares >= prior_shares)
            ? prior_shares
            : 0;
    if (small_balance > 0 && sell_shares == small_balance) {
        return true;
    }
    std::int64_t odd_remainder = 0;
    if (solver_input.odd_lot_sell_allowed[index] != 0 && prior_shares > 0 &&
        sellable_shares > 0) {
        const std::int64_t remainder = prior_shares % increment;
        if (remainder > 0 && remainder <= sellable_shares) {
            odd_remainder = remainder;
        }
    }
    if (odd_remainder <= 0 || sell_shares % increment != odd_remainder) {
        return false;
    }
    const std::int64_t lot_part = sell_shares - odd_remainder;
    return lot_part == 0 || lot_part >= minimum;
}

void require_finite_result(double value, const char* name) {
    if (!std::isfinite(value)) {
        throw std::overflow_error(
            std::string("evaluation produced non-finite ") + name);
    }
}

}  // namespace

void validate_shares(
    const input::SolverInputV1& solver_input,
    const std::vector<std::int64_t>& target_q) {
    const std::size_t n = solver_input.n;
    if (n == 0 || target_q.size() != n) {
        throw std::invalid_argument("q must have one holding per asset");
    }

    // Validate the whole target share vector and direction/rule bounds before
    // evaluating any objective term.
    for (std::size_t index = 0; index < n; ++index) {
        const std::int64_t target = target_q[index];
        if (target < 0) {
            throw std::invalid_argument("q must be non-negative");
        }
        if (target > domain::kMaxExactShareCount) {
            throw std::invalid_argument(
                "q exceeds the exact integer share limit 2**53-1");
        }
        const std::int64_t prior = solver_input.qprior[index];
        if (target >= prior) {
            const std::int64_t leg = target - prior;
            if (leg > solver_input.buy_upper[index] ||
                !is_legal_buy(solver_input, index, leg)) {
                throw std::invalid_argument(
                    "q implies an illegal buy for asset " + std::to_string(index));
            }
        } else {
            const std::int64_t leg = prior - target;
            if (leg > solver_input.sellable[index] ||
                !is_legal_sell(
                    solver_input,
                    index,
                    leg,
                    prior,
                    solver_input.sellable[index])) {
                throw std::invalid_argument(
                    "q implies an illegal sell for asset " + std::to_string(index));
            }
        }
    }
}

EvaluationResult evaluate(
    const input::SolverInputV1& solver_input,
    const std::vector<std::int64_t>& target_q) {
    validate_shares(solver_input, target_q);
    const std::size_t n = solver_input.n;
    std::vector<std::int64_t> buy(n, 0);
    std::vector<std::int64_t> sell(n, 0);
    for (std::size_t index = 0; index < n; ++index) {
        const auto delta = target_q[index] - solver_input.qprior[index];
        if (delta >= 0) {
            buy[index] = delta;
        } else {
            sell[index] = -delta;
        }
    }

    EvaluationResult result;
    result.schema_version = solver_input.schema_version;
    result.proof_model_id = solver_input.proof_model_id;
    result.fee_mode = solver_input.fee_mode == fees::FeeMode::Exact
                          ? "exact"
                          : "conservative_upper_bound";
    result.q = target_q;
    result.buy = buy;
    result.sell = sell;
    result.w.assign(n, 0.0);
    result.g.assign(solver_input.k, 0.0);

    const double notional = solver_input.planning_notional;
    for (std::size_t index = 0; index < n; ++index) {
        result.w[index] =
            (solver_input.price[index] * static_cast<double>(target_q[index])) /
            notional;
        require_finite_result(result.w[index], "weight");
    }

    for (std::size_t factor = 0; factor < solver_input.k; ++factor) {
        double sum = 0.0;
        for (std::size_t index = 0; index < n; ++index) {
            sum += solver_input.B[index * solver_input.k + factor] *
                   result.w[index];
        }
        result.g[factor] = sum;
        require_finite_result(result.g[factor], "factor exposure");
    }

    double alpha_exposure = 0.0;
    for (std::size_t index = 0; index < n; ++index) {
        alpha_exposure +=
            solver_input.alpha_eff[index] * result.w[index];
    }

    double systematic = 0.0;
    if (solver_input.k > 0) {
        std::vector<double> transformed(solver_input.k, 0.0);
        for (std::size_t column = 0; column < solver_input.k; ++column) {
            double sum = 0.0;
            for (std::size_t row = 0; row < solver_input.k; ++row) {
                sum += result.g[row] *
                       solver_input.F_used[row * solver_input.k + column];
            }
            transformed[column] = sum;
        }
        for (std::size_t column = 0; column < solver_input.k; ++column) {
            systematic += transformed[column] * result.g[column];
        }
    }

    double idiosyncratic = 0.0;
    for (std::size_t index = 0; index < n; ++index) {
        idiosyncratic +=
            solver_input.d_used[index] * (result.w[index] * result.w[index]);
    }
    const double risk = systematic + idiosyncratic;

    fees::FeeEvaluation fee_evaluation =
        fees::evaluate_fees(solver_input.fee_model, buy, sell);
    result.has_exact_units = fee_evaluation.has_units;
    result.exact_fee_units = std::move(fee_evaluation.exact_units);
    result.actual_fee_breakdown =
        std::move(fee_evaluation.actual_components);
    const double actual_fee = fee_evaluation.actual_total;
    const double model_fee = fee_evaluation.model_total;

    double gross_buy = 0.0;
    double gross_sell = 0.0;
    double market_value = 0.0;
    for (std::size_t index = 0; index < n; ++index) {
        const double price = solver_input.price[index];
        gross_buy += price * static_cast<double>(buy[index]);
        gross_sell += price * static_cast<double>(sell[index]);
        market_value += price * static_cast<double>(target_q[index]);
    }
    const double gross_traded = gross_buy + gross_sell;
    const double turnover = gross_traded / notional;
    const double net_cash = gross_buy - gross_sell + actual_fee;

    const double objective_model =
        alpha_exposure -
        solver_input.lambda_risk * risk -
        model_fee / notional -
        solver_input.eta_turnover * turnover;
    const double objective_exact =
        alpha_exposure -
        solver_input.lambda_risk * risk -
        actual_fee / notional -
        solver_input.eta_turnover * turnover;

    require_finite_result(alpha_exposure, "alpha_exposure");
    require_finite_result(systematic, "systematic_variance");
    require_finite_result(idiosyncratic, "idiosyncratic_variance");
    require_finite_result(risk, "risk_variance");
    require_finite_result(model_fee, "model_fee_total");
    require_finite_result(actual_fee, "actual_fee_total");
    require_finite_result(gross_buy, "gross_buy_notional");
    require_finite_result(gross_sell, "gross_sell_notional");
    require_finite_result(gross_traded, "gross_traded_notional");
    require_finite_result(turnover, "turnover");
    require_finite_result(net_cash, "net_cash_required");
    require_finite_result(market_value, "market_value");
    require_finite_result(objective_model, "objective_model");
    require_finite_result(objective_exact, "objective_exact_fees");

    result.alpha_exposure = alpha_exposure;
    result.systematic_variance = systematic;
    result.idiosyncratic_variance = idiosyncratic;
    result.risk_variance = risk;
    result.model_fee_total = model_fee;
    result.actual_fee_total = actual_fee;
    result.gross_buy_notional = gross_buy;
    result.gross_sell_notional = gross_sell;
    result.gross_traded_notional = gross_traded;
    result.turnover = turnover;
    result.net_cash_required = net_cash;
    result.market_value = market_value;
    result.objective_model = objective_model;
    result.objective_exact_fees = objective_exact;
    result.native_objective = objective_model;
    return result;
}

}  // namespace lotsolve::evaluate
