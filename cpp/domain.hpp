#pragma once

#include <cstdint>
#include <exception>
#include <functional>
#include <limits>
#include <stdexcept>
#include <vector>

namespace lotsolve::domain {

// Explicit preallocation state-count capacity failure from enumerate_states.
// Subtypes std::invalid_argument so existing base catches remain compatible.
class StateCapacityExceeded : public std::invalid_argument {
  public:
    using std::invalid_argument::invalid_argument;
};

// Cooperative cancellation raised by the optional interruptible overloads.
// Legacy enumerate_states callers continue to use the non-throwing overload.
class Interrupted : public std::exception {
  public:
    const char* what() const noexcept override {
        return "domain enumeration interrupted";
    }
};

// Supported share counts must round-trip through binary64.
inline constexpr std::int64_t kMaxExactShareCount = (std::int64_t{1} << 53) - 1;

// Sentinel for an effectively unbounded max_states.
// Since the returned offsets are int64, such a cap imposes no extra limit.
inline constexpr std::uint64_t kNoEffectiveCap =
    std::numeric_limits<std::uint64_t>::max();

struct DomainInput {
    std::vector<std::int64_t> qprior;
    std::vector<std::int64_t> sellable;
    std::vector<std::int64_t> buy_upper;
    std::vector<std::uint8_t> buy_allowed;
    std::vector<std::uint8_t> sell_allowed;
    std::vector<std::uint8_t> odd_lot_sell_allowed;
    std::vector<std::int64_t> buy_increment;
    std::vector<std::int64_t> sell_increment;
    std::vector<std::int64_t> min_buy_shares;
    std::vector<std::int64_t> min_sell_shares;
    std::uint64_t max_states = 0;
};

struct DomainResult {
    std::vector<std::int64_t> offsets;
    std::vector<std::int64_t> q_state;
};

// Validates the share-rule inputs, rejects an oversized domain before any
// state allocation or iteration, then enumerates every legal target holding
// per asset in strictly increasing order.
DomainResult enumerate_states(const DomainInput& input);

// Same enumeration with bounded batched polling of should_stop.  Throws
// Interrupted without returning partial work when should_stop reports true.
DomainResult enumerate_states(
    const DomainInput& input,
    const std::function<bool()>& should_stop);

}  // namespace lotsolve::domain
