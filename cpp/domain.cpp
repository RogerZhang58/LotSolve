#include "domain.hpp"

#include <algorithm>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace lotsolve::domain {
namespace {

using u64 = std::uint64_t;
using StopFn = std::function<bool()>;

constexpr std::size_t kInterruptPollInterval = 256;

void poll_interrupt(const StopFn* should_stop, std::size_t& counter) {
    if (should_stop == nullptr) {
        return;
    }
    ++counter;
    if ((counter & (kInterruptPollInterval - 1)) == 0 && (*should_stop)()) {
        throw Interrupted();
    }
}

struct RowPlan {
    u64 buy_j_min = 0;
    u64 buy_j_max = 0;
    u64 sell_j_min = 0;
    u64 sell_j_max = 0;
    u64 odd_j_max = 0;
    std::int64_t prior = 0;
    std::int64_t sell_inc = 1;
    std::int64_t r0 = 0;
    bool buy_allowed = false;
    bool small_balance = false;
    bool odd_active = false;
    u64 buy_positive = 0;
    u64 sell_positive = 0;
    u64 row_states = 1;
};

constexpr std::size_t row_count(const RowPlan& plan) {
    return static_cast<std::size_t>(plan.row_states);
}

void require_same_size(std::size_t actual, std::size_t expected, const char* name) {
    if (actual != expected) {
        throw std::invalid_argument(std::string(name) + " must have the same length as qprior");
    }
}

std::int64_t checked_add(std::int64_t lhs, std::int64_t rhs) {
    if (lhs < 0 || rhs < 0) {
        throw std::invalid_argument("share counts must be non-negative");
    }
    if (lhs > std::numeric_limits<std::int64_t>::max() - rhs) {
        throw std::overflow_error("share count addition overflows int64");
    }
    return lhs + rhs;
}

std::int64_t require_nonnegative_exact(std::int64_t value, const char* name) {
    if (value < 0) {
        throw std::invalid_argument(std::string(name) + " must be non-negative");
    }
    if (value > kMaxExactShareCount) {
        throw std::invalid_argument(
            std::string(name) + " exceeds the exact integer share limit 2**53-1");
    }
    return value;
}

std::int64_t require_positive_exact(std::int64_t value, const char* name) {
    if (value <= 0) {
        throw std::invalid_argument(std::string(name) + " must be positive");
    }
    if (value > kMaxExactShareCount) {
        throw std::invalid_argument(
            std::string(name) + " exceeds the exact integer share limit 2**53-1");
    }
    return value;
}

void require_flag(std::uint8_t value, const char* name) {
    if (value > 1) {
        throw std::invalid_argument(std::string(name) + " must be 0 or 1");
    }
}

RowPlan build_plan(
    std::int64_t prior,
    std::int64_t sellable,
    std::int64_t buy_upper,
    std::uint8_t buy_allowed_flag,
    std::uint8_t sell_allowed_flag,
    std::uint8_t odd_lot_allowed_flag,
    std::int64_t buy_inc,
    std::int64_t sell_inc,
    std::int64_t min_buy,
    std::int64_t min_sell) {
    RowPlan plan;
    plan.prior = prior;
    plan.sell_inc = sell_inc;
    plan.buy_allowed = buy_allowed_flag != 0;
    const bool sell_allowed = sell_allowed_flag != 0;
    const bool odd_lot_allowed = odd_lot_allowed_flag != 0;

    if (plan.buy_allowed) {
        const std::int64_t buy_minimum = min_buy > 0 ? min_buy : buy_inc;
        plan.buy_j_min = static_cast<u64>(buy_minimum / buy_inc);
        plan.buy_j_max = static_cast<u64>(buy_upper / buy_inc);
        if (plan.buy_j_max >= plan.buy_j_min) {
            plan.buy_positive = plan.buy_j_max - plan.buy_j_min + 1;
            const std::int64_t max_legal_buy =
                static_cast<std::int64_t>(plan.buy_j_max) * buy_inc;
            const std::int64_t max_target = checked_add(prior, max_legal_buy);
            if (max_target > kMaxExactShareCount) {
                throw std::invalid_argument(
                    "qprior plus legal buy exceeds the exact integer share limit 2**53-1");
            }
        }
    }

    const std::int64_t sell_upper = prior < sellable ? prior : sellable;
    if (sell_allowed) {
        const std::int64_t sell_minimum = min_sell > 0 ? min_sell : sell_inc;
        plan.sell_j_min = static_cast<u64>(sell_minimum / sell_inc);
        plan.sell_j_max = static_cast<u64>(sell_upper / sell_inc);
        u64 regular_count = 0;
        if (plan.sell_j_max >= plan.sell_j_min) {
            regular_count = plan.sell_j_max - plan.sell_j_min + 1;
        }

        plan.small_balance = min_sell > 0 && prior > 0 && prior < min_sell &&
                             sellable >= prior;

        plan.r0 = prior % sell_inc;
        plan.odd_active = odd_lot_allowed && prior > 0 && sellable > 0 && plan.r0 > 0 &&
                          plan.r0 <= sellable;

        u64 odd_x_count = 0;
        if (plan.odd_active) {
            const u64 odd_limit = static_cast<u64>(sell_upper - plan.r0);
            plan.odd_j_max = odd_limit / static_cast<u64>(sell_inc);
            if (plan.odd_j_max >= plan.sell_j_min) {
                odd_x_count = plan.odd_j_max - plan.sell_j_min + 1;
            }
        }
        const u64 odd_count = plan.odd_active ? 1 + odd_x_count : 0;
        const u64 overlap =
            (plan.small_balance && plan.odd_active && plan.r0 == prior) ? 1 : 0;
        plan.sell_positive =
            regular_count + (plan.small_balance ? 1 : 0) + odd_count - overlap;
    }

    plan.row_states = 1 + plan.buy_positive + plan.sell_positive;
    return plan;
}

void fill_row(
    const RowPlan& plan,
    const std::int64_t buy_inc,
    std::vector<std::int64_t>& row,
    const StopFn* should_stop) {
    std::size_t polls = 0;
    row.clear();
    row.reserve(row_count(plan) + 1);
    row.push_back(plan.prior);

    if (plan.sell_inc > 0 && plan.sell_positive > 0) {
        for (u64 j = plan.sell_j_min; j <= plan.sell_j_max; ++j) {
            poll_interrupt(should_stop, polls);
            const u64 sell = j * static_cast<u64>(plan.sell_inc);
            row.push_back(static_cast<std::int64_t>(static_cast<u64>(plan.prior) - sell));
        }
        if (plan.small_balance) {
            row.push_back(0);
        }
        if (plan.odd_active) {
            row.push_back(plan.prior - plan.r0);
            for (u64 j = plan.sell_j_min; j <= plan.odd_j_max; ++j) {
                poll_interrupt(should_stop, polls);
                const u64 lot = j * static_cast<u64>(plan.sell_inc);
                const u64 sell = static_cast<u64>(plan.r0) + lot;
                row.push_back(static_cast<std::int64_t>(static_cast<u64>(plan.prior) - sell));
            }
        }
    }

    if (plan.buy_allowed) {
        for (u64 j = plan.buy_j_min; j <= plan.buy_j_max; ++j) {
            poll_interrupt(should_stop, polls);
            const u64 buy = j * static_cast<u64>(buy_inc);
            row.push_back(checked_add(plan.prior, static_cast<std::int64_t>(buy)));
        }
    }

    if (should_stop == nullptr) {
        std::sort(row.begin(), row.end());
    } else {
        std::size_t sort_polls = 0;
        std::sort(
            row.begin(),
            row.end(),
            [should_stop, &sort_polls](std::int64_t left, std::int64_t right) {
                if (((++sort_polls) & (kInterruptPollInterval - 1)) == 0 &&
                    (*should_stop)()) {
                    throw Interrupted();
                }
                return left < right;
            });
    }
    std::size_t unique_polls = 0;
    std::size_t write = 0;
    for (std::size_t read = 0; read < row.size(); ++read) {
        poll_interrupt(should_stop, unique_polls);
        if (write == 0 || row[read] != row[write - 1]) {
            row[write++] = row[read];
        }
    }
    row.resize(write);
    if (row.size() != row_count(plan)) {
        throw std::runtime_error("internal state-count invariant failed");
    }
}

}  // namespace

namespace {

DomainResult enumerate_states_impl(
    const DomainInput& input,
    const StopFn* should_stop) {
    const std::size_t n = input.qprior.size();
    if (n == 0) {
        throw std::invalid_argument("qprior must be non-empty");
    }
    require_same_size(input.sellable.size(), n, "sellable");
    require_same_size(input.buy_upper.size(), n, "buy_upper");
    require_same_size(input.buy_allowed.size(), n, "buy_allowed");
    require_same_size(input.sell_allowed.size(), n, "sell_allowed");
    require_same_size(input.odd_lot_sell_allowed.size(), n, "odd_lot_sell_allowed");
    require_same_size(input.buy_increment.size(), n, "buy_increment");
    require_same_size(input.sell_increment.size(), n, "sell_increment");
    require_same_size(input.min_buy_shares.size(), n, "min_buy_shares");
    require_same_size(input.min_sell_shares.size(), n, "min_sell_shares");

    if (input.max_states == 0) {
        throw std::invalid_argument("max_states must be positive");
    }

    std::vector<RowPlan> plans;
    plans.reserve(n);
    std::size_t polls = 0;

    // Validate every row and compute its exact state count before allocating
    // or iterating any state.
    for (std::size_t i = 0; i < n; ++i) {
        poll_interrupt(should_stop, polls);
        const std::int64_t prior =
            require_nonnegative_exact(input.qprior[i], "qprior");
        const std::int64_t sellable =
            require_nonnegative_exact(input.sellable[i], "sellable");
        const std::int64_t buy_upper =
            require_nonnegative_exact(input.buy_upper[i], "buy_upper");
        const std::int64_t buy_inc =
            require_positive_exact(input.buy_increment[i], "buy_increment");
        const std::int64_t sell_inc =
            require_positive_exact(input.sell_increment[i], "sell_increment");
        const std::int64_t min_buy =
            require_nonnegative_exact(input.min_buy_shares[i], "min_buy_shares");
        const std::int64_t min_sell =
            require_nonnegative_exact(input.min_sell_shares[i], "min_sell_shares");

        require_flag(input.buy_allowed[i], "buy_allowed");
        require_flag(input.sell_allowed[i], "sell_allowed");
        require_flag(input.odd_lot_sell_allowed[i], "odd_lot_sell_allowed");

        if (sellable > prior) {
            throw std::invalid_argument("sellable must not exceed qprior");
        }
        if (min_buy > 0 && min_buy % buy_inc != 0) {
            throw std::invalid_argument("min_buy_shares must be a multiple of buy_increment");
        }
        if (min_sell > 0 && min_sell % sell_inc != 0) {
            throw std::invalid_argument("min_sell_shares must be a multiple of sell_increment");
        }
        if (input.buy_allowed[i] == 0 && buy_upper != 0) {
            throw std::invalid_argument("buy_upper must be zero when buy is forbidden");
        }

        plans.push_back(build_plan(
            prior,
            sellable,
            buy_upper,
            input.buy_allowed[i],
            input.sell_allowed[i],
            input.odd_lot_sell_allowed[i],
            buy_inc,
            sell_inc,
            min_buy,
            min_sell));
    }

    u64 total = 0;
    for (const RowPlan& plan : plans) {
        poll_interrupt(should_stop, polls);
        const u64 count = plan.row_states;
        if (input.max_states != kNoEffectiveCap) {
            if (count > input.max_states - total) {
                throw StateCapacityExceeded(
                    "complete state domain exceeds max_states capacity");
            }
        }
        if (count > std::numeric_limits<u64>::max() - total) {
            throw std::overflow_error("total state count overflows uint64");
        }
        total += count;
        if (total > static_cast<u64>(std::numeric_limits<std::int64_t>::max())) {
            throw std::overflow_error("total state count exceeds int64 offset range");
        }
    }

    DomainResult result;
    result.offsets.resize(n + 1);
    if (total > result.q_state.max_size()) {
        throw std::length_error("state domain allocation exceeds container limit");
    }
    poll_interrupt(should_stop, polls);
    result.q_state.reserve(static_cast<std::size_t>(total));
    poll_interrupt(should_stop, polls);

    std::vector<std::int64_t> row;
    u64 cursor = 0;
    result.offsets[0] = 0;
    for (std::size_t i = 0; i < n; ++i) {
        poll_interrupt(should_stop, polls);
        const RowPlan& plan = plans[i];
        fill_row(plan, input.buy_increment[i], row, should_stop);
        if (cursor > total || row.size() > total - cursor) {
            throw std::runtime_error("internal flat state offset invariant failed");
        }
        std::size_t copy_polls = 0;
        for (std::size_t j = 0; j < row.size(); ++j) {
            poll_interrupt(should_stop, copy_polls);
            result.q_state.push_back(row[j]);
        }
        cursor += static_cast<u64>(row.size());
        result.offsets[i + 1] = static_cast<std::int64_t>(cursor);
    }
    if (cursor != total) {
        throw std::runtime_error("internal total state count invariant failed");
    }
    return result;
}

}  // namespace

DomainResult enumerate_states(const DomainInput& input) {
    return enumerate_states_impl(input, nullptr);
}

DomainResult enumerate_states(
    const DomainInput& input,
    const std::function<bool()>& should_stop) {
    return enumerate_states_impl(input, &should_stop);
}

}  // namespace lotsolve::domain
