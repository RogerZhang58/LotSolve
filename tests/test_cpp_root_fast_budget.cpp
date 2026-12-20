// Standalone comparison harness for the cached-hull linear budget oracle.
// Build separately, e.g.:
//   g++ -O2 -std=c++20 -Icpp tests/test_cpp_root_fast_budget.cpp cpp/budget.cpp
#include "root_fast_linear.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

using lotsolve::root_fast::FastGrid;
using lotsolve::root_fast::LinearResult;
using lotsolve::root_fast::solve_linear;

namespace {

double mixture_weight(
    const FastGrid& grid,
    const std::vector<std::int64_t>& left,
    const std::vector<std::int64_t>& right,
    const std::vector<double>& fraction,
    std::size_t row) {
    const std::size_t l = static_cast<std::size_t>(left[row]);
    const std::size_t r = static_cast<std::size_t>(right[row]);
    const double f = fraction[row];
    return (1.0 - f) * grid.w[l] + f * grid.w[r];
}

}  // namespace

int main() {
    std::mt19937_64 rng(20261220ULL);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const int cases = 300;
    for (int trial = 0; trial < cases; ++trial) {
        FastGrid grid;
        const std::size_t n =
            static_cast<std::size_t>(1 + (rng() % 7));
        grid.offsets.push_back(0);
        grid.hull_offsets.push_back(0);
        for (std::size_t row = 0; row < n; ++row) {
            const std::size_t states =
                static_cast<std::size_t>(1 + (rng() % 9));
            double w = 0.05 + unit(rng) * 0.4;
            double y = (unit(rng) - 0.5) * 0.01;
            double slope = (unit(rng) - 0.2) * 0.05;
            for (std::size_t j = 0; j < states; ++j) {
                if (j > 0) {
                    const double dw = 0.002 + unit(rng) * 0.05;
                    slope -= (0.0005 + unit(rng) * 0.01) * dw;
                    w += dw;
                    y += slope * dw;
                }
                grid.w.push_back(w);
                grid.y.push_back(y);
                const std::int64_t idx =
                    static_cast<std::int64_t>(grid.w.size() - 1);
                grid.q_state.push_back(static_cast<std::int64_t>(j));
                grid.hull_vertices.push_back(idx);
            }
            grid.offsets.push_back(
                static_cast<std::int64_t>(grid.w.size()));
            grid.hull_offsets.push_back(
                static_cast<std::int64_t>(grid.hull_vertices.size()));
        }
        const std::size_t m = grid.w.size();
        std::vector<double> cost(n);
        for (std::size_t row = 0; row < n; ++row) {
            cost[row] = (unit(rng) - 0.5) * 0.08;
        }
        double min_total = 0.0;
        double max_total = 0.0;
        for (std::size_t row = 0; row < n; ++row) {
            const std::size_t first =
                static_cast<std::size_t>(grid.offsets[row]);
            const std::size_t last =
                static_cast<std::size_t>(grid.offsets[row + 1] - 1);
            min_total += grid.w[first];
            max_total += grid.w[last];
        }
        double ell = 0.0;
        double u = 0.0;
        if (min_total <= max_total) {
            ell = min_total + (max_total - min_total) * unit(rng);
            u = ell + (max_total - ell) * unit(rng);
        } else {
            ell = max_total + (min_total - max_total) * unit(rng);
            u = ell + (min_total - ell) * unit(rng);
        }
        if ((trial % 11) == 0) {
            // Exercise an infeasible/disjoint budget interval too.
            ell = max_total + 0.5;
            u = ell + 1.0;
        }

        std::vector<double> shifted(m);
        for (std::size_t row = 0; row < n; ++row) {
            for (std::int64_t j = grid.offsets[row];
                 j < grid.offsets[row + 1]; ++j) {
                const std::size_t idx = static_cast<std::size_t>(j);
                shifted[idx] = grid.y[idx] - cost[row] * grid.w[idx];
            }
        }
        const lotsolve::budget::BudgetSolution ref =
            lotsolve::budget::solve_linear_budget(
                grid.offsets, grid.w, shifted, ell, u);
        LinearResult fast = solve_linear(grid, cost, ell, u, nullptr);
        if (ref.feasible != fast.feasible) {
            std::cerr << "trial " << trial << " feasibility mismatch\n";
            return 1;
        }
        if (!ref.feasible) {
            continue;
        }
        double fast_total = 0.0;
        double fast_obj = 0.0;
        double max_mix_diff = 0.0;
        for (std::size_t row = 0; row < n; ++row) {
            const double fast_mix = mixture_weight(
                grid, fast.left, fast.right, fast.fraction, row);
            const double ref_mix = (1.0 - ref.right_fraction[row]) *
                                       grid.w[static_cast<std::size_t>(ref.left[row])] +
                                   ref.right_fraction[row] *
                                       grid.w[static_cast<std::size_t>(ref.right[row])];
            max_mix_diff = std::max(max_mix_diff, std::fabs(fast_mix - ref_mix));
            fast_total += fast_mix;
            const std::size_t fl =
                static_cast<std::size_t>(fast.left[row]);
            const std::size_t fr =
                static_cast<std::size_t>(fast.right[row]);
            const double f = fast.fraction[row];
            fast_obj += (1.0 - f) * (grid.y[fl] - cost[row] * grid.w[fl]) +
                        f * (grid.y[fr] - cost[row] * grid.w[fr]);
        }
        const double price_diff = std::fabs(fast.price - ref.price);
        const double weight_diff = std::fabs(fast_total - ref.total_weight);
        const double obj_diff = std::fabs(fast_obj - ref.objective);
        const double tol = 1e-9;
        if (max_mix_diff > tol || price_diff > tol ||
            weight_diff > tol || obj_diff > tol) {
            std::cerr << "trial " << trial
                      << " mismatch mix=" << max_mix_diff
                      << " price=" << price_diff
                      << " weight=" << weight_diff
                      << " obj=" << obj_diff << "\n";
            return 2;
        }
    }
    std::cout << "root_fast cached-hull LP matches legacy budget oracle on "
              << cases << " small cases\n";
    return 0;
}
