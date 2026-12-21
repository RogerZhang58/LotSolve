// Dedicated deterministic deadline/cancellation regression harness for
// root_fast.  It uses poll-count cancellation and an injectable test clock
// (no sleeps) so positive-timeout behavior is independent of host speed.
//
#include "root_fast.cpp"

#include <chrono>
#include <cstdint>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace lotsolve::root_fast {
namespace {

struct CheckFailure {
    std::string message;
};

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw CheckFailure{message};
    }
}

struct FakeClock {
    Clock::time_point base{};
    long long calls = 0;
    long long expire_after = -1;
};

FakeClock* g_fake_clock = nullptr;

Clock::time_point fake_now() {
    FakeClock& clock = *g_fake_clock;
    ++clock.calls;
    if (clock.expire_after >= 0 && clock.calls >= clock.expire_after) {
        return clock.base + std::chrono::seconds(1000);
    }
    return clock.base;
}

void test_large_single_row_enumeration_stops_in_sort() {
    // One huge row: fill pushes 50000 states, then std::sort performs many
    // comparisons.  Stopping after 250 predicate polls lands inside the sort
    // comparator well before enumeration could finish.
    domain::DomainInput input;
    const std::int64_t states = 50000;
    input.qprior = {0};
    input.sellable = {0};
    input.buy_upper = {states - 1};
    input.buy_allowed = {1};
    input.sell_allowed = {0};
    input.odd_lot_sell_allowed = {0};
    input.buy_increment = {1};
    input.sell_increment = {1};
    input.min_buy_shares = {0};
    input.min_sell_shares = {0};
    input.max_states = static_cast<std::uint64_t>(states + 10);

    int polls = 0;
    const auto should_stop = [&polls]() {
        ++polls;
        return polls >= 250;
    };
    bool interrupted = false;
    try {
        (void)domain::enumerate_states(input, should_stop);
    } catch (const domain::Interrupted&) {
        interrupted = true;
    }
    require(interrupted, "large single-row enumeration did not interrupt");
    require(
        polls == 250,
        "enumeration stopped after unexpected poll count " +
            std::to_string(polls));

    // Default API remains intact and completes a small row.
    input.buy_upper = {8};
    input.max_states = 32;
    const domain::DomainResult result = domain::enumerate_states(input);
    require(
        result.q_state.size() == 9 && result.offsets.size() == 2,
        "default enumerate_states behavior changed");
}

void test_budget_oracle_and_legacy_fallback_interrupt() {
    // Large concave single-row segment set exercises hull + segment sort in
    // the standalone budget oracle with deterministic poll cancellation.
    const std::size_t states = 20000;
    std::vector<std::int64_t> offsets{0, static_cast<std::int64_t>(states)};
    std::vector<double> w(states);
    std::vector<double> score(states);
    for (std::size_t i = 0; i < states; ++i) {
        w[i] = static_cast<double>(i) * 0.001;
        score[i] = -w[i] * w[i];
    }
    int budget_polls = 0;
    bool budget_interrupted = false;
    try {
        (void)budget::solve_linear_budget(
            offsets,
            w,
            score,
            0.5,
            1.5,
            [&budget_polls]() {
                ++budget_polls;
                return budget_polls >= 500;
            });
    } catch (const budget::Interrupted&) {
        budget_interrupted = true;
    }
    require(budget_interrupted, "budget oracle fallback did not interrupt");
    require(
        budget_polls == 500,
        "budget oracle stopped after unexpected poll count " +
            std::to_string(budget_polls));

    // Fragile grid forces solve_linear through shifted-score rebuild + legacy
    // budget oracle.  The fake clock expires inside the budget validation
    // batch, so no partial LinearResult may be reported.
    const std::size_t m = 50000;
    FastGrid grid;
    grid.fragile = true;
    grid.offsets = {0, static_cast<std::int64_t>(m)};
    grid.q_state.resize(m);
    grid.w.resize(m);
    grid.y.resize(m);
    for (std::size_t i = 0; i < m; ++i) {
        grid.q_state[i] = static_cast<std::int64_t>(i);
        grid.w[i] = static_cast<double>(i) * 0.00001;
        grid.y[i] = -grid.w[i] * grid.w[i];
    }
    FakeClock clock;
    clock.base = Clock::now();
    g_fake_clock = &clock;
    Deadline deadline;
    deadline.start = clock.base;
    deadline.limit_seconds = 10.0;
    deadline.now_fn = &fake_now;
    clock.calls = 0;
    clock.expire_after = 200;
    const std::vector<double> cost{0.0};
    const LinearResult linear =
        solve_linear(grid, cost, 0.2, 0.8, &deadline);
    require(linear.timed_out, "legacy fallback did not mark timed_out");
    require(!linear.feasible, "timed-out fallback reported feasible");
    require(linear.left.empty(), "timed-out fallback returned partial work");
    require(
        clock.calls >= 200,
        "legacy fallback did not poll the injected clock");
}

input::SolverInputV1 make_witness_input() {
    input::SolverInputV1 input;
    input.schema_version = 1;
    input.proof_model_id = "deadline-test";
    input.n = 1;
    input.k = 0;
    input.alpha_eff = {0.03};
    input.B.clear();
    input.F_used.clear();
    input.d_used = {0.01};
    input.price = {99.0};
    input.price_decimal = {exact::Decimal{exact::cpp_int(99), 0}};
    input.qprior = {1000};
    input.sellable = {1000};
    input.buy_upper = {1000};
    input.buy_increment = {1};
    input.sell_increment = {1};
    input.min_buy_shares = {0};
    input.min_sell_shares = {0};
    input.buy_allowed = {1};
    input.sell_allowed = {1};
    input.odd_lot_sell_allowed = {0};
    constexpr std::int64_t notional = 99999;
    constexpr std::int64_t under = 60001;
    input.planning_notional = notional;
    input.allowed_under = under;
    input.allowed_over = 0.0;
    input.lambda_risk = 1.0;
    input.eta_turnover = 0.0;
    input.planning_notional_decimal =
        exact::Decimal{exact::cpp_int(notional), 0};
    input.allowed_under_decimal =
        exact::Decimal{exact::cpp_int(under), 0};
    input.allowed_over_decimal =
        exact::Decimal{exact::cpp_int(0), 0};
    input.has_hard_variance_cap = false;
    input.hard_variance_cap = 0.0;
    input.fee_mode = fees::FeeMode::Exact;
    input.fee_model.mode = fees::FeeMode::Exact;
    input.fee_model.rounding = fees::RoundingMode::HalfUp;
    input.fee_model.unit_positive = true;
    input.fee_model.unit = exact::Decimal{exact::cpp_int(1), 0};
    input.fee_model.unit_double = 1.0;
    input.fee_model.minimum_commission =
        exact::Decimal{exact::cpp_int(0), 0};
    fees::FeeModel::Security security;
    for (int side = 0; side < 2; ++side) {
        for (int component = 0; component < 4; ++component) {
            security.rate_price[side][component] =
                exact::Decimal{exact::cpp_int(0), 0};
            security.over_unit[side][component] =
                exact::Rational{exact::cpp_int(0), exact::cpp_int(1)};
        }
        security.active_components[side] = 0;
    }
    security.minimum_over_unit =
        exact::Rational{exact::cpp_int(0), exact::cpp_int(1)};
    input.fee_model.securities = {security};
    input.has_warm_start = false;
    input.warm_start_q.clear();
    return input;
}

std::size_t synthetic_state_for_target(
    const FastGrid& grid,
    std::int64_t target) {
    for (std::size_t i = 0; i < grid.q_state.size(); ++i) {
        if (grid.q_state[i] == target) {
            return i;
        }
    }
    throw CheckFailure{"synthetic state target was not enumerated"};
}

input::SolverInputV1 make_state_fee_input(
    std::int64_t buy_upper,
    std::initializer_list<exact::Rational> buy_ratios) {
    input::SolverInputV1 input = make_witness_input();
    input.qprior = {0};
    input.sellable = {0};
    input.buy_upper = {buy_upper};
    input.sell_allowed = {0};
    input.price = {100.0};
    input.alpha_eff = {0.0};
    input.d_used = {0.0};
    input.lambda_risk = 0.0;
    std::copy(
        buy_ratios.begin(), buy_ratios.end(),
        input.fee_model.securities[0].over_unit[0]);
    return input;
}

FastGrid build_synthetic_fee_grid(
    const input::SolverInputV1& input,
    FeeKernel& kernel,
    std::vector<RowFee>& row_fees) {
    kernel = build_fee_kernel(input);
    row_fees.resize(1);
    row_fees[0] = build_row_fee(input, kernel, 0);
    Deadline deadline;
    deadline.start = Clock::now();
    deadline.limit_seconds = 100.0;
    GridBuildResult grid_result = build_fast_grid(
        input, 64, kernel, row_fees, deadline);
    require(
        grid_result.complete && !grid_result.timed_out,
        "synthetic fee grid build failed");
    return std::move(grid_result.grid);
}

void require_state_fee(
    const ExactContext& exact,
    std::int64_t target,
    const Big& units,
    const std::string& message) {
    const std::size_t state = synthetic_state_for_target(*exact.grid, target);
    const Big expected = units * exact.model->unit_scaled;
    require(fee_scaled_for_state(exact, state) == expected, message);
}

void test_state_fee_cache_compact_storage() {
    using CompactFee = decltype(FastGrid{}.fee_units)::value_type;
    require(
        sizeof(CompactFee) <= 8,
        "fee cache per-state entry exceeds 8 bytes: " +
            std::to_string(sizeof(CompactFee)));
}

void test_state_fee_mixed_compact_spill_and_multiprecision_total() {
    // Each share is (2^63 - 1) / 4, so per-component half-up rounding
    // differs from rounding the aggregate only.
    const Big component = (Big(1) << 63) - 1;
    const exact::Rational ratio{component, Big(4)};
    const input::SolverInputV1 input = make_state_fee_input(
        2, {ratio, ratio, ratio, ratio});
    FeeKernel kernel;
    std::vector<RowFee> row_fees;
    FastGrid grid = build_synthetic_fee_grid(input, kernel, row_fees);
    require(
        grid.fee_units_overflow.size() == 1,
        "rounded components fitting uint64 must spill only when "
        "their total exceeds uint64");
    ExactModel model;
    model.unit_scaled = (Big(1) << 80) + 12345;
    ExactContext exact;
    exact.model = &model;
    exact.grid = &grid;
    require_state_fee(
        exact, 0, Big(0),
        "state fee total mismatch for target 0");
    require_state_fee(
        exact, 1, Big(1) << 63,
        "state fee total mismatch for target 1");
    require_state_fee(
        exact, 2, Big(1) << 64,
        "state fee total mismatch for target 2");
}

void test_state_fee_uint64_boundary_and_wide_component_total() {
    const Big max_u64 = std::numeric_limits<std::uint64_t>::max();
    const input::SolverInputV1 input = make_state_fee_input(
        2, {{max_u64, Big(1)}});
    FeeKernel kernel;
    std::vector<RowFee> row_fees;
    FastGrid grid = build_synthetic_fee_grid(input, kernel, row_fees);
    require(
        grid.fee_units_overflow.size() == 1,
        "uint64 max total must stay compact and only wider "
        "components may spill");
    ExactModel model;
    model.unit_scaled = Big("123456789012345678901234567890");
    ExactContext exact;
    exact.model = &model;
    exact.grid = &grid;
    require_state_fee(
        exact, 0, Big(0),
        "boundary state fee total mismatch for target 0");
    require_state_fee(
        exact, 1, max_u64,
        "boundary state fee total mismatch for target 1");
    require_state_fee(
        exact, 2, max_u64 * 2,
        "boundary state fee total mismatch for target 2");

    const PricedStateFee zero = price_state_fee(
        input, kernel, row_fees[0], 0, 0, 0);
    require(zero.model_fee == 0.0, "zero trade must have zero model fee");
    const PricedStateFee boundary = price_state_fee(
        input, kernel, row_fees[0], 0, 1, 0);
    const double expected_boundary = static_cast<double>(
        kernel.unit_ld *
        static_cast<long double>(std::numeric_limits<std::uint64_t>::max()));
    require(
        boundary.model_fee == expected_boundary,
        "fast uint64 boundary model fee changed");
    const unsigned __int128 wide =
        static_cast<unsigned __int128>(std::numeric_limits<std::uint64_t>::max()) *
        2;
    const PricedStateFee wide_fee = price_state_fee(
        input, kernel, row_fees[0], 0, 2, 0);
    const double expected_wide = static_cast<double>(
        kernel.unit_ld * u128_to_ld(wide));
    require(
        wide_fee.model_fee == expected_wide,
        "wide component model fee changed");
}

void test_state_fee_slow_row_total_uses_single_mp_total() {
    const input::SolverInputV1 input = make_state_fee_input(
        1, {{Big(1) << 70, Big(1)}});
    FeeKernel kernel;
    std::vector<RowFee> row_fees;
    FastGrid grid = build_synthetic_fee_grid(input, kernel, row_fees);
    require(!grid.fragile, "slow fee grid unexpectedly fragile");
    require(
        row_fees[0].fast == false,
        "wide ratio unexpectedly used compact row path");
    require(
        grid.fee_units_overflow.size() == 1,
        "slow row wide total was not spilled");
    ExactModel model;
    model.unit_scaled = Big("98765432109876543210987654321");
    ExactContext exact;
    exact.model = &model;
    exact.grid = &grid;
    require_state_fee(
        exact, 1, Big(1) << 70,
        "slow row multiprecision total mismatch");
}

void test_completed_witness_and_incumbent_survive_repair_deadline() {
    const input::SolverInputV1 input = make_witness_input();
    FakeClock setup_clock;
    setup_clock.base = Clock::now();
    g_fake_clock = &setup_clock;
    Deadline setup_deadline;
    setup_deadline.start = setup_clock.base;
    setup_deadline.limit_seconds = 100.0;
    setup_deadline.now_fn = &fake_now;
    setup_clock.expire_after = -1;

    const FeeKernel kernel = build_fee_kernel(input);
    std::vector<RowFee> row_fees(input.n);
    for (std::size_t row = 0; row < input.n; ++row) {
        row_fees[row] = build_row_fee(input, kernel, row);
    }
    GridBuildResult grid_result =
        build_fast_grid(input, 10000, kernel, row_fees, setup_deadline);
    require(
        grid_result.complete && !grid_result.timed_out,
        "witness test grid build failed");

    ExactModel model;
    build_exact_model(input, grid_result.grid, model);

    FakeClock clock;
    clock.base = setup_clock.base;
    g_fake_clock = &clock;
    Deadline deadline;
    deadline.start = clock.base;
    deadline.limit_seconds = 10.0;
    deadline.now_fn = &fake_now;
    clock.calls = 0;
    // Expires at the second scan batch inside the mixed-row repair, after the
    // completed LP witness and warm incumbent have been recorded.
    clock.expire_after = 10;

    RootSearch search(
        input,
        grid_result.grid,
        kernel,
        row_fees,
        model,
        deadline);
    const RootRunResult result = search.run(8, true);
    require(result.timed_out, "repair deadline did not time out");
    require(
        result.iterations == 0,
        "repair deadline did not interrupt the first FW repair");
    require(
        result.has_tangent && result.mu_plus > 0.0,
        "completed LP tangent/price witness was discarded by repair deadline");
    require(
        result.repair_seconds > 0.0,
        "repair_seconds did not record interrupted repair work");
    require(
        result.fw_seconds >= 0.0,
        "fw_seconds is negative after excluding repair time");
    require(
        result.solution.has_value(),
        "previously admitted incumbent was discarded by repair deadline");
    require(
        result.solution->size() == 1 &&
            (*result.solution)[0] == 1000,
        "warm feasible incumbent changed despite interrupted repair");
}

int run_tests() {
    try {
        test_state_fee_cache_compact_storage();
        test_state_fee_mixed_compact_spill_and_multiprecision_total();
        test_state_fee_uint64_boundary_and_wide_component_total();
        test_state_fee_slow_row_total_uses_single_mp_total();
        test_large_single_row_enumeration_stops_in_sort();
        test_budget_oracle_and_legacy_fallback_interrupt();
        test_completed_witness_and_incumbent_survive_repair_deadline();
        std::cout << "root_fast deadline/cancellation checks passed\n";
        return 0;
    } catch (const CheckFailure& failure) {
        std::cerr << "FAIL: " << failure.message << "\n";
        return 1;
    } catch (const std::exception& error) {
        std::cerr << "FAIL: unexpected exception: " << error.what() << "\n";
        return 1;
    }
}

}  // namespace
}  // namespace lotsolve::root_fast

int main() {
    return lotsolve::root_fast::run_tests();
}
