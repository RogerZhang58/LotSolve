#include "budget.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace lotsolve::budget {
namespace {

using Wide = long double;

struct Segment {
    std::size_t row = 0;
    std::int64_t left = 0;
    std::int64_t right = 0;
    Wide slope = 0.0L;
    Wide width = 0.0L;
};

[[noreturn]] void invalid_input(const char* message) {
    throw std::invalid_argument(message);
}

double require_finite_double(Wide value, const char* name) {
    if (!std::isfinite(value)) {
        throw std::overflow_error(
            std::string("budget oracle: ") + name +
            " is not finite in extended precision");
    }
    const double converted = static_cast<double>(value);
    if (!std::isfinite(converted)) {
        throw std::overflow_error(
            std::string("budget oracle: ") + name +
            " is not representable as a finite double");
    }
    return converted;
}

Wide clamp_wide(Wide value, Wide low, Wide high) {
    if (value < low) {
        return low;
    }
    if (value > high) {
        return high;
    }
    return value;
}

// Small non-overlapping floating expansion (fsum-style grow).  Each added
// scalar is folded through the existing partials with general TwoSum so small
// components survive later cancellation; partials are kept in increasing
// magnitude order and zero components are dropped.  There is no truncation:
// the expansion is collapsed only after every contribution has been added.
// Accuracy remains bounded by the extended-precision format itself (64-bit
// significand on x86), not arbitrary precision.
struct FloatingExpansion {
    std::vector<Wide> partials;

    void add(Wide value) {
        if (value == 0.0L) {
            return;
        }
        std::vector<Wide> next;
        next.reserve(partials.size() + 1);
        Wide carry = value;
        for (const Wide partial : partials) {
            const Wide sum = carry + partial;
            const Wide virtual_part = sum - carry;
            const Wide error =
                (carry - (sum - virtual_part)) + (partial - virtual_part);
            carry = sum;
            if (error != 0.0L) {
                next.push_back(error);
            }
        }
        if (carry != 0.0L) {
            next.push_back(carry);
        }
        partials.swap(next);
    }

    Wide value() const {
        Wide total = 0.0L;
        for (auto it = partials.rbegin(); it != partials.rend(); ++it) {
            total += *it;
        }
        return total;
    }
};

void add_product(
    FloatingExpansion& expansion,
    Wide factor,
    Wide value) {
    const Wide product = factor * value;
    const Wide residual = std::fma(factor, value, -product);
    expansion.add(product);
    expansion.add(residual);
}

using StopFn = std::function<bool()>;
constexpr std::size_t kInterruptPollInterval = 256;

struct StopPoller {
    const StopFn* should_stop = nullptr;
    std::size_t counter = 0;

    void poll() {
        if (should_stop == nullptr) {
            return;
        }
        ++counter;
        if ((counter & (kInterruptPollInterval - 1)) == 0 &&
            (*should_stop)()) {
            throw Interrupted();
        }
    }
};

}  // namespace

namespace {

BudgetSolution solve_linear_budget_impl(
    const std::vector<std::int64_t>& offsets,
    const std::vector<double>& w,
    const std::vector<double>& score,
    double lower,
    double upper,
    const StopFn* should_stop) {
    StopPoller poller{should_stop};
    if (offsets.empty()) {
        invalid_input("budget oracle: offsets must contain at least one entry");
    }
    if (w.size() != score.size()) {
        invalid_input("budget oracle: w and score must have equal length");
    }
    if (offsets.front() != 0) {
        invalid_input("budget oracle: offsets[0] must be 0");
    }
    if (!std::isfinite(lower) || !std::isfinite(upper)) {
        invalid_input("budget oracle: lower and upper must be finite");
    }
    if (lower > upper) {
        invalid_input("budget oracle: lower must not exceed upper");
    }

    const std::size_t state_count = w.size();
    if (offsets.back() < 0 ||
        static_cast<std::size_t>(offsets.back()) != state_count) {
        invalid_input("budget oracle: offsets.back() must equal w.size()");
    }
    const std::size_t row_count = offsets.size() - 1;

    // Validate every offset before any state array is indexed.
    std::int64_t previous = offsets.front();
    for (std::size_t row = 0; row < row_count; ++row) {
        poller.poll();
        const std::int64_t next = offsets[row + 1];
        if (next < 0 || next <= previous) {
            invalid_input(
                "budget oracle: offsets must be nonnegative and strictly "
                "increasing (nonempty rows)");
        }
        if (static_cast<std::size_t>(next) > state_count) {
            invalid_input("budget oracle: offset exceeds state count");
        }
        previous = next;
    }

    for (std::size_t index = 0; index < state_count; ++index) {
        poller.poll();
        if (!std::isfinite(w[index])) {
            invalid_input("budget oracle: weights must be finite");
        }
        if (w[index] < 0.0) {
            invalid_input("budget oracle: weights must be nonnegative");
        }
        if (!std::isfinite(score[index])) {
            invalid_input("budget oracle: scores must be finite");
        }
    }
    for (std::size_t row = 0; row < row_count; ++row) {
        poller.poll();
        const std::size_t begin = static_cast<std::size_t>(offsets[row]);
        const std::size_t end = static_cast<std::size_t>(offsets[row + 1]);
        for (std::size_t index = begin + 1; index < end; ++index) {
            poller.poll();
            if (!(w[index] > w[index - 1])) {
                invalid_input(
                    "budget oracle: row weights must be strictly increasing");
            }
        }
    }

    // Build each row's upper concave hull over original global indices.
    std::vector<std::vector<std::size_t>> hulls(row_count);
    std::size_t total_segments = 0;
    for (std::size_t row = 0; row < row_count; ++row) {
        poller.poll();
        const std::size_t begin = static_cast<std::size_t>(offsets[row]);
        const std::size_t end = static_cast<std::size_t>(offsets[row + 1]);
        auto& hull = hulls[row];
        hull.reserve(end - begin);
        for (std::size_t current = begin; current < end; ++current) {
            poller.poll();
            while (hull.size() >= 2) {
                poller.poll();
                const std::size_t a = hull[hull.size() - 2];
                const std::size_t b = hull[hull.size() - 1];
                const Wide w_a = static_cast<Wide>(w[a]);
                const Wide w_b = static_cast<Wide>(w[b]);
                const Wide w_c = static_cast<Wide>(w[current]);
                const Wide s_a = static_cast<Wide>(score[a]);
                const Wide s_b = static_cast<Wide>(score[b]);
                const Wide s_c = static_cast<Wide>(score[current]);
                const Wide dw_ab = w_b - w_a;
                const Wide dw_bc = w_c - w_b;
                // Denominators are positive (strictly increasing weights).
                // Wide cross-products avoid dividing and overflow/rounding of
                // slope differences for ordinary doubles.
                const Wide lhs = (s_b - s_a) * dw_bc;
                const Wide rhs = (s_c - s_b) * dw_ab;
                if (lhs <= rhs) {
                    hull.pop_back();
                } else {
                    break;
                }
            }
            hull.push_back(current);
        }
        if (hull.size() > 1) {
            total_segments += hull.size() - 1;
        }
    }

    std::vector<Segment> segments;
    if (should_stop != nullptr) {
        segments.reserve(total_segments);
    }
    for (std::size_t row = 0; row < row_count; ++row) {
        poller.poll();
        const auto& hull = hulls[row];
        for (std::size_t p = 0; p + 1 < hull.size(); ++p) {
            poller.poll();
            const std::size_t left = hull[p];
            const std::size_t right = hull[p + 1];
            const Wide width =
                static_cast<Wide>(w[right]) - static_cast<Wide>(w[left]);
            const Wide delta_score =
                static_cast<Wide>(score[right]) - static_cast<Wide>(score[left]);
            const Wide slope = delta_score / width;
            if (!std::isfinite(width) || width <= 0.0L ||
                !std::isfinite(slope)) {
                throw std::overflow_error(
                    "budget oracle: non-finite hull segment slope");
            }
            segments.push_back(Segment{
                row,
                static_cast<std::int64_t>(left),
                static_cast<std::int64_t>(right),
                slope,
                width});
        }
    }
    std::sort(
        segments.begin(),
        segments.end(),
        [&poller](const Segment& a, const Segment& b) {
            poller.poll();
            if (a.slope != b.slope) {
                return a.slope > b.slope;
            }
            if (a.row != b.row) {
                return a.row < b.row;
            }
            if (a.left != b.left) {
                return a.left < b.left;
            }
            return a.right < b.right;
        });

    Wide t0 = 0.0L;
    Wide capacity = 0.0L;
    for (std::size_t row = 0; row < row_count; ++row) {
        poller.poll();
        const std::size_t min_index =
            static_cast<std::size_t>(offsets[row]);
        const std::size_t max_index =
            static_cast<std::size_t>(offsets[row + 1] - 1);
        const Wide min_weight = static_cast<Wide>(w[min_index]);
        const Wide max_weight = static_cast<Wide>(w[max_index]);
        t0 += min_weight;
        capacity += max_weight - min_weight;
    }
    if (!std::isfinite(t0) || !std::isfinite(capacity) || capacity < 0.0L) {
        throw std::overflow_error(
            "budget oracle: non-finite budget range in extended precision");
    }
    const Wide max_total = t0 + capacity;
    if (!std::isfinite(max_total)) {
        throw std::overflow_error(
            "budget oracle: non-finite maximum weight in extended precision");
    }

    // Boundary tolerance only for FP representability of decimal equalities.
    const Wide eps_double =
        static_cast<Wide>(std::numeric_limits<double>::epsilon());
    const Wide min_scale =
        static_cast<Wide>(std::numeric_limits<double>::min());
    const Wide lower_value = static_cast<Wide>(lower);
    const Wide upper_value = static_cast<Wide>(upper);
    const Wide lower_scale = std::max(
        min_scale, std::fabs(lower_value) + std::fabs(max_total));
    const Wide upper_scale = std::max(
        min_scale, std::fabs(upper_value) + std::fabs(t0));
    const Wide lower_tolerance = 8.0L * eps_double * lower_scale;
    const Wide upper_tolerance = 8.0L * eps_double * upper_scale;
    if (lower_value > max_total + lower_tolerance ||
        upper_value < t0 - upper_tolerance) {
        return BudgetSolution{};
    }

    const Wide s_low =
        clamp_wide(lower_value - t0, 0.0L, capacity);
    const Wide s_high =
        clamp_wide(upper_value - t0, 0.0L, capacity);
    if (s_low > s_high) {
        return BudgetSolution{};
    }

    Wide positive_capacity = 0.0L;
    for (const auto& segment : segments) {
        poller.poll();
        if (!(segment.slope > 0.0L)) {
            break;
        }
        positive_capacity += segment.width;
    }
    const Wide target = clamp_wide(positive_capacity, s_low, s_high);
    if (!std::isfinite(target)) {
        throw std::overflow_error(
            "budget oracle: non-finite target weight in extended precision");
    }
    const bool positive_unclamped =
        s_low <= positive_capacity && positive_capacity <= s_high;

    BudgetSolution result;
    result.feasible = true;
    result.left.resize(row_count);
    result.right.resize(row_count);
    result.right_fraction.assign(row_count, 0.0);
    for (std::size_t row = 0; row < row_count; ++row) {
        poller.poll();
        const std::int64_t minimum = offsets[row];
        result.left[row] = minimum;
        result.right[row] = minimum;
    }

    Wide remaining = target;
    if (remaining < 0.0L) {
        remaining = 0.0L;
    }
    const Wide infinity = std::numeric_limits<Wide>::infinity();
    Wide p_used = infinity;
    Wide p_free = -infinity;
    bool any_unused = false;

    if (positive_unclamped) {
        for (const auto& segment : segments) {
            poller.poll();
            if (segment.slope > 0.0L) {
                p_used = segment.slope;
                result.left[segment.row] = segment.right;
                result.right[segment.row] = segment.right;
                result.right_fraction[segment.row] = 0.0;
            } else if (!any_unused) {
                p_free = segment.slope;
                any_unused = true;
            }
        }
    } else {
        for (const auto& segment : segments) {
            poller.poll();
            if (!(remaining > 0.0L)) {
                if (!any_unused) {
                    p_free = segment.slope;
                    any_unused = true;
                }
                break;
            }
            if (remaining >= segment.width) {
                p_used = segment.slope;
                result.left[segment.row] = segment.right;
                result.right[segment.row] = segment.right;
                result.right_fraction[segment.row] = 0.0;
                remaining -= segment.width;
            } else {
                Wide fraction = remaining / segment.width;
                fraction = clamp_wide(fraction, 0.0L, 1.0L);
                const double stored_fraction =
                    static_cast<double>(fraction);
                result.left[segment.row] = segment.left;
                result.right[segment.row] = segment.right;
                result.right_fraction[segment.row] = stored_fraction;
                p_used = segment.slope;
                if (!any_unused) {
                    p_free = segment.slope;
                    any_unused = true;
                }
                remaining = 0.0L;
                break;
            }
        }
    }

    FloatingExpansion total_expansion;
    FloatingExpansion objective_expansion;
    for (std::size_t row = 0; row < row_count; ++row) {
        poller.poll();
        const std::size_t left =
            static_cast<std::size_t>(result.left[row]);
        const std::size_t right =
            static_cast<std::size_t>(result.right[row]);
        const Wide fraction =
            static_cast<Wide>(result.right_fraction[row]);
        const Wide left_w = static_cast<Wide>(w[left]);
        const Wide right_w = static_cast<Wide>(w[right]);
        const Wide left_score = static_cast<Wide>(score[left]);
        const Wide right_score = static_cast<Wide>(score[right]);
        if (left == right || fraction == 0.0L) {
            total_expansion.add(left_w);
            objective_expansion.add(left_score);
        } else if (fraction == 1.0L) {
            total_expansion.add(right_w);
            objective_expansion.add(right_score);
        } else {
            // Reconstruct the stored mixture as left - f*left + f*right
            // directly from the stored double fraction.  The rounded
            // extended-precision products and their fma residuals enter the
            // same expansion as the fixed terms, so tiny fractions and low
            // product bits survive cancellation across rows.
            objective_expansion.add(left_score);
            add_product(objective_expansion, -fraction, left_score);
            add_product(objective_expansion, fraction, right_score);
            total_expansion.add(left_w);
            add_product(total_expansion, -fraction, left_w);
            add_product(total_expansion, fraction, right_w);
        }
    }
    const Wide total_weight = total_expansion.value();
    const Wide objective = objective_expansion.value();

    if (!std::isfinite(total_weight)) {
        throw std::overflow_error(
            "budget oracle: non-finite reconstructed total weight");
    }
    const Wide returned_lower_scale = std::max(
        min_scale,
        std::fabs(total_weight) + std::fabs(lower_value));
    const Wide returned_upper_scale = std::max(
        min_scale,
        std::fabs(total_weight) + std::fabs(upper_value));
    const Wide returned_lower_tolerance =
        8.0L * eps_double * returned_lower_scale;
    const Wide returned_upper_tolerance =
        8.0L * eps_double * returned_upper_scale;
    if (total_weight < lower_value - returned_lower_tolerance ||
        total_weight > upper_value + returned_upper_tolerance) {
        throw std::overflow_error(
            "budget oracle: returned mixture weight is not representable "
            "within the requested budget bounds");
    }

    Wide price = 0.0L;
    if (0.0L < p_free) {
        price = p_free;
    } else if (0.0L > p_used) {
        price = p_used;
    }

    result.total_weight = require_finite_double(total_weight, "total_weight");
    result.objective = require_finite_double(objective, "objective");
    result.price = require_finite_double(price, "price");
    return result;
}

}  // namespace

BudgetSolution solve_linear_budget(
    const std::vector<std::int64_t>& offsets,
    const std::vector<double>& w,
    const std::vector<double>& score,
    double lower,
    double upper) {
    return solve_linear_budget_impl(offsets, w, score, lower, upper, nullptr);
}

BudgetSolution solve_linear_budget(
    const std::vector<std::int64_t>& offsets,
    const std::vector<double>& w,
    const std::vector<double>& score,
    double lower,
    double upper,
    const std::function<bool()>& should_stop) {
    return solve_linear_budget_impl(
        offsets, w, score, lower, upper, &should_stop);
}

}  // namespace lotsolve::budget
