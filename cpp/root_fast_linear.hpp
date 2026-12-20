#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

#include <boost/multiprecision/cpp_int.hpp>

#include "budget.hpp"

namespace lotsolve::root_fast {

using Clock = std::chrono::steady_clock;

inline double seconds_between(Clock::time_point start, Clock::time_point end) {
    const double seconds =
        std::chrono::duration<double>(end - start).count();
    if (!std::isfinite(seconds) || seconds < 0.0) {
        return 0.0;
    }
    return seconds;
}

struct Deadline {
    Clock::time_point start;
    double limit_seconds = 0.0;
    // Optional injectable clock for deterministic C++ tests; production uses
    // steady_clock when this is null.
    Clock::time_point (*now_fn)() = nullptr;

    Clock::time_point now() const {
        return now_fn != nullptr ? now_fn() : Clock::now();
    }

    bool expired() const {
        if (limit_seconds <= 0.0) {
            return true;
        }
        return seconds_between(start, now()) >= limit_seconds;
    }
};

struct FastGrid {
    struct FeeUnitOverflow {
        std::size_t state = 0;
        boost::multiprecision::cpp_int total = 0;
    };

    std::vector<std::int64_t> offsets;
    std::vector<std::int64_t> q_state;
    std::vector<double> w;
    std::vector<double> y;
    std::vector<std::int64_t> hull_offsets;
    std::vector<std::int64_t> hull_vertices;
    // Exact total fee units after component rounding, cached once during grid
    // construction. Ordinary totals stay in uint64; rare wider totals spill
    // to a single-multiprecision side table keyed by sorted state index.
    std::vector<std::uint64_t> fee_units;
    std::deque<FeeUnitOverflow> fee_units_overflow;
    bool fragile = false;
};

struct LinearResult {
    bool feasible = false;
    bool timed_out = false;
    std::vector<std::int64_t> left;
    std::vector<std::int64_t> right;
    std::vector<double> fraction;
    double price = 0.0;
};

struct HeapLine {
    long double slope = 0.0L;
    std::size_t row = 0;
    std::int64_t segment = 0;
};

struct HeapLineCmp {
    bool operator()(const HeapLine& a, const HeapLine& b) const {
        if (a.slope != b.slope) {
            return a.slope < b.slope;
        }
        if (a.row != b.row) {
            return a.row > b.row;
        }
        return a.segment > b.segment;
    }
};

inline long double segment_slope(
    const FastGrid& grid,
    std::size_t row,
    std::int64_t left_state,
    std::int64_t right_state,
    double cost) {
    const long double wl =
        static_cast<long double>(grid.w[static_cast<std::size_t>(left_state)]);
    const long double wr =
        static_cast<long double>(grid.w[static_cast<std::size_t>(right_state)]);
    const long double yl =
        static_cast<long double>(grid.y[static_cast<std::size_t>(left_state)]);
    const long double yr =
        static_cast<long double>(grid.y[static_cast<std::size_t>(right_state)]);
    const long double width = wr - wl;
    if (!(width > 0.0L)) {
        throw std::overflow_error(
            "root_fast linear hull has non-increasing weights");
    }
    (void)row;
    return (yr - yl) / width - static_cast<long double>(cost);
}

inline LinearResult legacy_linear_budget(
    const FastGrid& grid,
    const std::vector<double>& cost,
    double ell,
    double u,
    const Deadline* deadline) {
    LinearResult result;
    if (deadline != nullptr && deadline->expired()) {
        result.timed_out = true;
        return result;
    }
    const std::size_t n = grid.offsets.size() - 1;
    const std::size_t m = grid.w.size();
    std::vector<double> shifted;
    shifted.reserve(m);
    std::size_t scanned = 0;
    for (std::size_t row = 0; row < n; ++row) {
        const std::int64_t begin = grid.offsets[row];
        const std::int64_t end = grid.offsets[row + 1];
        for (std::int64_t j = begin; j < end; ++j) {
            ++scanned;
            if ((scanned & 255u) == 0 && deadline != nullptr &&
                deadline->expired()) {
                result.timed_out = true;
                return result;
            }
            const std::size_t index = static_cast<std::size_t>(j);
            shifted.push_back(grid.y[index] - cost[row] * grid.w[index]);
        }
    }
    try {
        budget::BudgetSolution solution;
        if (deadline != nullptr) {
            solution = budget::solve_linear_budget(
                grid.offsets,
                grid.w,
                shifted,
                ell,
                u,
                [deadline]() { return deadline->expired(); });
        } else {
            solution = budget::solve_linear_budget(
                grid.offsets, grid.w, shifted, ell, u);
        }
        if (deadline != nullptr && deadline->expired()) {
            LinearResult timeout_result;
            timeout_result.timed_out = true;
            return timeout_result;
        }
        if (!solution.feasible) {
            return result;
        }
        result.feasible = true;
        result.left = std::move(solution.left);
        result.right = std::move(solution.right);
        result.fraction = std::move(solution.right_fraction);
        result.price = solution.price;
        return result;
    } catch (const budget::Interrupted&) {
        LinearResult timeout_result;
        timeout_result.timed_out = true;
        return timeout_result;
    }
}

inline LinearResult solve_linear(
    const FastGrid& grid,
    const std::vector<double>& cost,
    double ell,
    double u,
    const Deadline* deadline = nullptr) {
    if (deadline != nullptr && deadline->expired()) {
        LinearResult out;
        out.timed_out = true;
        return out;
    }
    if (grid.fragile) {
        LinearResult out = legacy_linear_budget(grid, cost, ell, u, deadline);
        if (!out.timed_out && deadline != nullptr && deadline->expired()) {
            LinearResult timeout_out;
            timeout_out.timed_out = true;
            return timeout_out;
        }
        return out;
    }
    const std::size_t n = grid.offsets.size() - 1;
    const long double low = static_cast<long double>(ell);
    const long double high = static_cast<long double>(u);
    long double min_total = 0.0L;
    long double max_total = 0.0L;
    for (std::size_t row = 0; row < n; ++row) {
        if ((row & 255u) == 0 && deadline != nullptr &&
            deadline->expired()) {
            LinearResult timeout_out;
            timeout_out.timed_out = true;
            return timeout_out;
        }
        const std::size_t first =
            static_cast<std::size_t>(grid.offsets[row]);
        const std::size_t last =
            static_cast<std::size_t>(grid.offsets[row + 1] - 1);
        min_total += static_cast<long double>(grid.w[first]);
        max_total += static_cast<long double>(grid.w[last]);
    }
    const long double eps_double =
        static_cast<long double>(std::numeric_limits<double>::epsilon());
    const long double min_scale = std::max(
        static_cast<long double>(std::numeric_limits<double>::min()),
        std::fabs(low) + std::fabs(min_total) + std::fabs(max_total));
    const long double overlap_tol = 8.0L * eps_double * min_scale;
    if (low > max_total + overlap_tol || high < min_total - overlap_tol) {
        return LinearResult{};
    }

    LinearResult out;
    out.left.resize(n);
    out.right.resize(n);
    out.fraction.assign(n, 0.0);
    for (std::size_t row = 0; row < n; ++row) {
        out.left[row] = grid.offsets[row];
        out.right[row] = grid.offsets[row];
    }
    std::vector<HeapLine> storage;
    storage.reserve(n + 16);
    std::priority_queue<HeapLine, std::vector<HeapLine>, HeapLineCmp> heap(
        HeapLineCmp{}, std::move(storage));
    for (std::size_t row = 0; row < n; ++row) {
        if ((row & 255u) == 0 && deadline != nullptr &&
            deadline->expired()) {
            LinearResult timeout_out;
            timeout_out.timed_out = true;
            return timeout_out;
        }
        const std::int64_t hbegin = grid.hull_offsets[row];
        const std::int64_t hend = grid.hull_offsets[row + 1];
        if (hend - hbegin < 2) {
            continue;
        }
        const std::int64_t left =
            grid.hull_vertices[static_cast<std::size_t>(hbegin)];
        const std::int64_t right =
            grid.hull_vertices[static_cast<std::size_t>(hbegin + 1)];
        const long double slope =
            segment_slope(grid, row, left, right, cost[row]);
        if (!std::isfinite(slope)) {
            return legacy_linear_budget(grid, cost, ell, u, deadline);
        }
        heap.push(HeapLine{slope, row, 0});
    }
    long double total = min_total;
    long double price = 0.0L;
    bool stopped = false;
    bool uncertain = false;
    std::size_t heap_pops = 0;
    while (!heap.empty()) {
        ++heap_pops;
        if ((heap_pops & 1023) == 0 && deadline != nullptr &&
            deadline->expired()) {
            LinearResult timeout_out;
            timeout_out.timed_out = true;
            return timeout_out;
        }
        HeapLine item = heap.top();
        heap.pop();
        const long double p = item.slope;
        if (!heap.empty()) {
            const long double next = heap.top().slope;
            const long double scale =
                std::max(std::fabs(p), std::fabs(next));
            if (p != next && scale > 0.0L &&
                std::fabs(p - next) <=
                    128.0L * std::numeric_limits<long double>::epsilon() *
                        scale) {
                uncertain = true;
                break;
            }
        }
        if (total >= high) {
            price = p > 0.0L ? p : 0.0L;
            stopped = true;
            break;
        }
        if (p <= 0.0L && total >= low) {
            price = 0.0L;
            stopped = true;
            break;
        }
        const std::size_t row = item.row;
        const std::int64_t hbegin = grid.hull_offsets[row];
        const std::int64_t hend = grid.hull_offsets[row + 1];
        const std::int64_t left = grid.hull_vertices[
            static_cast<std::size_t>(hbegin + item.segment)];
        const std::int64_t right = grid.hull_vertices[
            static_cast<std::size_t>(hbegin + item.segment + 1)];
        const std::size_t il = static_cast<std::size_t>(left);
        const std::size_t ir = static_cast<std::size_t>(right);
        const long double width =
            static_cast<long double>(grid.w[ir]) -
            static_cast<long double>(grid.w[il]);
        if (!(width > 0.0L)) {
            uncertain = true;
            break;
        }
        const long double cap =
            (p > 0.0L ? high : low) - total;
        if (width > cap) {
            long double fraction = cap / width;
            if (!std::isfinite(fraction)) {
                uncertain = true;
                break;
            }
            if (fraction < 0.0L) {
                fraction = 0.0L;
            } else if (fraction > 1.0L) {
                fraction = 1.0L;
            }
            out.left[row] = left;
            out.right[row] = right;
            out.fraction[row] = static_cast<double>(fraction);
            total += width * fraction;
            price = p;
            stopped = true;
            break;
        }
        out.left[row] = right;
        out.right[row] = right;
        out.fraction[row] = 0.0;
        total += width;
        if (total == low && p <= 0.0L) {
            price = p;
            stopped = true;
            break;
        }
        if (item.segment + 1 < hend - hbegin - 1) {
            const std::int64_t next_left = right;
            const std::int64_t next_right = grid.hull_vertices[
                static_cast<std::size_t>(hbegin + item.segment + 2)];
            const long double slope = segment_slope(
                grid, row, next_left, next_right, cost[row]);
            if (!std::isfinite(slope)) {
                uncertain = true;
                break;
            }
            heap.push(HeapLine{slope, row, item.segment + 1});
        }
    }
    if (uncertain || !stopped) {
        if (deadline != nullptr && deadline->expired()) {
            LinearResult timeout_out;
            timeout_out.timed_out = true;
            return timeout_out;
        }
        LinearResult out = legacy_linear_budget(grid, cost, ell, u, deadline);
        if (!out.timed_out && deadline != nullptr && deadline->expired()) {
            LinearResult timeout_out;
            timeout_out.timed_out = true;
            return timeout_out;
        }
        return out;
    }
    const long double tol =
        16.0L * eps_double *
        std::max({static_cast<long double>(1.0L), std::fabs(total),
                  std::fabs(low), std::fabs(high)});
    if (total < low - tol || total > high + tol) {
        if (deadline != nullptr && deadline->expired()) {
            LinearResult timeout_out;
            timeout_out.timed_out = true;
            return timeout_out;
        }
        LinearResult result = legacy_linear_budget(grid, cost, ell, u, deadline);
        if (!result.timed_out && deadline != nullptr &&
            deadline->expired()) {
            LinearResult timeout_out;
            timeout_out.timed_out = true;
            return timeout_out;
        }
        return result;
    }
    const double price_double = static_cast<double>(price);
    if (!std::isfinite(price_double)) {
        throw std::overflow_error(
            "root_fast linear budget price is not representable");
    }
    out.price = price_double;
    out.feasible = true;
    return out;
}


}  // namespace lotsolve::root_fast
