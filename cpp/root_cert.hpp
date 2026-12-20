#pragma once

#include <chrono>
#include <cstdint>
#include <string>
#include <vector>

#include <boost/multiprecision/cpp_int.hpp>

#include "input.hpp"
#include "root_strict.hpp"

namespace lotsolve::root_cert {

using boost::multiprecision::cpp_int;

// Untrusted request fields for the independent exact root point/bound
// certificate. The validated SolverInputV1 describes the full domain. No
// heuristic search state, score, fee estimate or pruned domain is accepted.
struct CertifyRequest {
    bool has_q = false;
    std::vector<std::int64_t> q;

    bool has_witness = false;
    std::vector<double> tangent_v;
    double mu_plus = 0.0;
    double mu_minus = 0.0;

    std::uint64_t max_states = 0;
    double time_limit_seconds = 0.0;
    std::chrono::steady_clock::time_point start;
    bool try_strict = false;
};

struct CertifyResult {
    bool point_completed = false;
    bool feasible = false;
    cpp_int objective_num = 0;
    cpp_int objective_den = 1;

    bool has_upper = false;
    cpp_int upper_num = 0;
    cpp_int upper_den = 1;
    std::uint64_t states = 0;

    bool timed_out = false;
    double point_seconds = 0.0;
    double bound_seconds = 0.0;
    double elapsed_seconds = 0.0;
    cpp_int raw_upper_num = 0;
    cpp_int better_objective = 0;
    strict::Stats stats;
};

// Point is evaluated first with strict legality, exact decimal market/fees,
// exact binary64 risk and hard cap; a completed feasible point is retained on
// a later bound timeout.  The global upper bound is emitted only after a
// complete exact scan of the independent full per-asset legal domain.
CertifyResult certify_root(
    const input::SolverInputV1& solver_input,
    const CertifyRequest& request);

}  // namespace lotsolve::root_cert
