#include <lotsolve/lotsolve.hpp>

#include <iostream>
#include <vector>

int main() {
    lotsolve::Problem problem;
    problem.planning_notional = 20;
    problem.fees.minimum_commission = "0.10";
    lotsolve::Asset asset;
    asset.name = "Example";
    asset.price = 2;
    asset.effective_alpha = 0.1;
    asset.buy_increment = 5;
    asset.max_net_buy = 10;
    problem.assets.push_back(asset);

    const auto result = lotsolve::solve(problem);
    if (!result.has_solution || !result.optimal ||
        result.shares != std::vector<std::int64_t>{10} ||
        result.exact_fee != lotsolve::Fraction{"1", "10"}) {
        std::cerr << "Expected a certified 10-share portfolio\n";
        return 1;
    }
    std::cout << asset.name << ": " << result.shares.front() << " shares, "
              << "market value " << result.market_value << ", fee " << result.fee
              << ", objective " << result.exact_objective.numerator << '/'
              << result.exact_objective.denominator << '\n';
}
