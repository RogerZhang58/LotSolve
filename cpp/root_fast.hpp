#pragma once

#include <chrono>
#include <optional>

#include "evaluate.hpp"

namespace lotsolve::root_fast {

struct RootRunResult {
    bool has_incumbent = false;
    std::optional<evaluate::EvaluationResult> solution;
    boost::multiprecision::cpp_rational objective;
    bool has_tangent = false;
    std::vector<double> tangent_v;
    double mu_plus = 0.0;
    double mu_minus = 0.0;
    std::uint64_t states = 0;
    std::size_t iterations = 0;
    std::optional<double> first_feasible_seconds;
    double elapsed_seconds = 0.0;
    double grid_seconds = 0.0;
    double fw_seconds = 0.0;
    double repair_seconds = 0.0;
    double improve_seconds = 0.0;
    bool timed_out = false;
    bool warm_start_used = false;
};

RootRunResult run_root(
    const input::SolverInputV1& validated, std::uint64_t max_states,
    std::size_t max_iterations, bool warm_start_old_holdings,
    std::chrono::steady_clock::time_point started, double time_limit_seconds);

}  // namespace lotsolve::root_fast
