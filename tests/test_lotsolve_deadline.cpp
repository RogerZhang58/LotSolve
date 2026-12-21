#include <lotsolve/lotsolve.hpp>

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "proof_point.hpp"
#include "proof_psd.hpp"
#include "root_cert.hpp"
#include "root_fast.hpp"

namespace {
using RealClock = std::chrono::steady_clock;
RealClock::time_point current_time;
bool expire_in_search;
bool warm_start_used;
int search_calls;
int certificate_calls;
}

// Substitute only the adapter clock in this test translation unit.
#define now() time_point(::current_time)
#include "../src/lotsolve.cpp"
#undef now

namespace lotsolve::root_fast {
RootRunResult run_root(const input::SolverInputV1&, std::uint64_t,
                       std::size_t, bool warm_start_old_holdings,
                       RealClock::time_point, double time_limit_seconds) {
    assert(time_limit_seconds > 0);
    ++search_calls;
    warm_start_used = warm_start_old_holdings;
    if (expire_in_search) {
        current_time += std::chrono::seconds(1);
    }
    RootRunResult result;
    result.has_tangent = true;
    result.first_feasible_seconds = 0.125;
    result.iterations = 3;
    return result;
}
}

namespace lotsolve::root_cert {
CertifyResult certify_root(const input::SolverInputV1&, const CertifyRequest& request) {
    ++certificate_calls;
    assert(request.time_limit_seconds > 0 && "certifier called after deadline");
    assert(request.has_witness && request.try_strict);
    return {};
}
}

int main() {
    lotsolve::Problem problem;
    problem.planning_notional = 1;
    lotsolve::Asset asset;
    asset.price = 1;
    problem.assets.push_back(asset);
    lotsolve::Options options;
    options.time_limit_seconds = 1;

    expire_in_search = true;
    const auto expired = lotsolve::solve(problem, options);
    assert(search_calls == 1 && certificate_calls == 0);
    assert(expired.timed_out && !expired.has_solution && !expired.optimal);
    assert(warm_start_used);
    assert(!expired.warm_start_used && !expired.promoted);
    assert(expired.first_feasible_seconds == 0.125 && expired.iterations == 3);

    expire_in_search = false;
    const auto on_time = lotsolve::solve(problem, options);
    assert(search_calls == 2 && certificate_calls == 1);
    assert(!on_time.timed_out && warm_start_used);

    options.warm_start_old_holdings = false;
    const auto cold = lotsolve::solve(problem, options);
    assert(search_calls == 3 && certificate_calls == 2);
    assert(!cold.timed_out && !warm_start_used && !cold.warm_start_used);
}
