#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace lotsolve {

enum class Rounding { HalfUp, Ceiling, Floor };

// Each component is rounded separately per net order. Values are decimal
// literals in the portfolio currency (rates are fractions, e.g. "0.001").
struct Fees {
    Rounding rounding = Rounding::HalfUp;
    std::string rounding_unit = "0.01";
    std::string minimum_commission = "0";
    std::string commission_rate = "0";
    std::string sell_tax_rate = "0";
    std::string buy_other_rate = "0";
    std::string sell_other_rate = "0";
    std::string buy_slippage_rate = "0";
    std::string sell_slippage_rate = "0";
};

struct Asset {
    std::string name;  // Optional label. Results follow input order.
    double price = 0;
    double effective_alpha = 0;
    double specific_variance = 0;
    std::int64_t current_shares = 0;
    std::int64_t sellable_shares = 0;
    std::int64_t max_net_buy = 0;
    bool buy_allowed = true;
    bool sell_allowed = true;
    std::int64_t buy_increment = 1;
    std::int64_t sell_increment = 1;
    // Zero uses the corresponding increment. Other minima are lot multiples.
    std::int64_t min_buy_shares = 0;
    std::int64_t min_sell_shares = 0;
    // Enables disposal of the share remainder, alone or with regular lots.
    bool odd_lot_sell = false;
    std::vector<double> factor_loadings;
};

struct Problem {
    std::vector<Asset> assets;
    // Row-major symmetric PSD matrix. Its dimension is the loading length.
    std::vector<double> factor_covariance;
    double risk_penalty = 0;
    std::optional<double> variance_cap;
    // Set a positive planning notional A. Price and budget doubles use their
    // canonical round-trip decimal values. Risk and alpha use exact binary64.
    double planning_notional = 0;
    double allowed_under = 0;
    double allowed_over = 0;
    double turnover_penalty = 0;
    Fees fees;
};

struct Options {
    double time_limit_seconds = 2;
    std::size_t iterations = 80;  // Clamped to the native maximum of 80.
    std::uint64_t max_states = 5'000'000;
    bool warm_start_old_holdings = true;
};

struct Fraction {
    std::string numerator = "0";
    std::string denominator = "1";
    bool operator==(const Fraction&) const = default;
};

struct Result {
    bool has_solution = false;
    bool optimal = false;
    bool timed_out = false;  // Overall deadline reached.
    bool search_timed_out = false;
    bool certificate_timed_out = false;
    std::vector<std::int64_t> shares;
    // Display values. Fractions carry the authoritative comparisons.
    double market_value = 0;
    double fee = 0;
    double objective = 0;
    std::optional<double> upper_bound;
    std::optional<double> gap;  // Absolute objective gap.
    Fraction exact_market_value;
    Fraction exact_fee;
    Fraction exact_objective;
    std::optional<Fraction> exact_upper_bound;
    std::optional<Fraction> exact_gap;
    double elapsed_seconds = 0;
    double search_seconds = 0;
    double certificate_seconds = 0;
    std::uint64_t search_states = 0;
    std::uint64_t proof_states = 0;
    std::string proof_method;
    bool warm_start_used = false;
    std::optional<double> first_feasible_seconds;
    std::size_t iterations = 0;
    bool promoted = false;
};

// Maximizes alpha-weight exposure minus fees/A, risk_penalty times variance,
// and turnover_penalty times absolute weight changes. The budget interval
// applies to market value. The discrete domain supports long-only positions
// and counts up to 2^53-1. Malformed input or a domain above max_states can
// throw std::invalid_argument. Numeric range errors may propagate.
// The cooperative limit includes validation and the final independent audit.
// An empty result expresses absence of a verified incumbent. Bounds, when
// present, cover the full domain. Optimality requires on-time exact equality.
[[nodiscard]] Result solve(const Problem& problem, const Options& options = {});

}  // namespace lotsolve
