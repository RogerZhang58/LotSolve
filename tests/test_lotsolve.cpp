#include <lotsolve/lotsolve.hpp>

#include <stdexcept>
#include <vector>

int main() {
    lotsolve::Problem problem;
    problem.planning_notional = 6;
    lotsolve::Asset buy;
    buy.price = 1.1;
    buy.effective_alpha = 1;
    buy.max_net_buy = 4;
    buy.buy_increment = 2;
    buy.min_buy_shares = 2;
    buy.factor_loadings = {1, 0};
    lotsolve::Asset sell;
    sell.price = 1.1;
    sell.effective_alpha = -1;
    sell.current_shares = sell.sellable_shares = 3;
    sell.sell_increment = 2;
    sell.odd_lot_sell = true;
    sell.factor_loadings = {0, 1};
    lotsolve::Asset frozen;
    frozen.price = 1.6;
    frozen.current_shares = frozen.sellable_shares = 1;
    frozen.sell_allowed = false;
    frozen.factor_loadings = {1, 1};
    problem.assets = {buy, sell, frozen};
    problem.factor_covariance = {0.25, 0.125, 0.125, 0.25};
    problem.risk_penalty = 0.5;
    problem.fees.minimum_commission = "0.1";

    const auto result = lotsolve::solve(problem);
    // The buy and sell target sets are {0,2,4} and {0,1,2,3}.
    // The exact budget permits (4,0,1) and (2,2,1). The latter has
    // zero alpha exposure and negative objective after fees and risk.
    // The winner has exposure (1,4/15) and pays two minimum commissions.
    if (!result.optimal || result.shares != std::vector<std::int64_t>{4, 0, 1} ||
        result.exact_fee != lotsolve::Fraction{"1", "5"} ||
        result.exact_market_value != lotsolve::Fraction{"6", "1"} ||
        result.exact_objective != lotsolve::Fraction{"959", "1800"} ||
        result.exact_objective != result.exact_upper_bound || result.proof_states != 8 ||
        result.warm_start_used || !result.first_feasible_seconds ||
        *result.first_feasible_seconds < 0 ||
        *result.first_feasible_seconds > result.elapsed_seconds) {
        throw std::runtime_error("unexpected exact solution or proof");
    }

    lotsolve::Options expired;
    expired.time_limit_seconds = 0;
    const auto late = lotsolve::solve(problem, expired);
    if (!late.timed_out || late.has_solution || late.optimal) {
        throw std::runtime_error("zero deadline returned a solution");
    }

    problem.variance_cap = 0;
    const auto capped = lotsolve::solve(problem);
    if (capped.has_solution || capped.optimal) {
        throw std::runtime_error("zero variance cap allowed a positive-risk solution");
    }
    problem.variance_cap.reset();

    const auto require_invalid = [](const lotsolve::Problem& invalid) {
        try {
            (void)lotsolve::solve(invalid);
        } catch (const std::invalid_argument&) {
            return;
        }
        throw std::runtime_error("malformed portfolio accepted");
    };
    problem.factor_covariance = {1, 2, 2, 1};
    require_invalid(problem);
    problem.factor_covariance = {1, 0.25, 0.125, 1};
    require_invalid(problem);
    problem.factor_covariance = {1};
    require_invalid(problem);
    problem.factor_covariance = {1, 0, 0, 1};
    problem.assets[0].factor_loadings.clear();
    require_invalid(problem);
}
