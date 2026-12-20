#pragma once
// Bounded integer interval filter for outside-row corrections in the full-gap
// risk lift.  The exact correction for a cut (pd>0, pn) and choice (loss,delta)
// is
//   extra = (MMI-MPI)*C*pd + pn + 2*LI*pd*dot(B_i,cutVec)
//   corr  = loss*pd + delta*extra.
//
// Choose shifts b,v >= 0 so that the truncated magnitudes
//   Bh = trunc(B_i / 2^b),  Ch = trunc(cutVec / 2^v)
// are at most 2^24 in absolute value, restoring signs after truncation.  Write
// Q=2^(b+v), D=sum_j Bh_j*Ch_j (exact int64) and E=k*(2*2^24+1).  Each
// normalized component differs from its integer truncation by less than one,
// so dot(B_i,cutVec)/Q lies in [D-E,D+E].
//
// For nonzero delta, sign s=sign(delta), absD=|delta|, and T=2*LI*Q > 0:
//   corr/(pd*absD*T)
//     = (loss/absD + s*budget_delta + s*pn/pd)/T + s*dot/Q
//     >= floor((loss/absD + s*budget_delta)/T)
//        + floor(s*pn/(pd*T)) + s*D - E.
// The first floor uses the minimum exact loss/absD over choices of that sign.
// If every sign present on the row has a nonnegative lower bound, every
// correction on the row is nonnegative; absent signs are vacuous and a
// delta=0 choice with nonnegative loss contributes loss*pd >= 0.  Only then
// may the row be skipped (bestCorr is exactly zero).  Every failed condition,
// unsupported number, unsupported/overflowing shift, out-of-range slope or
// price, or negative loss makes the filter decline so the caller runs the
// original exact multiprecision path for that row.
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>

namespace detail {

constexpr unsigned kLiftScreenNarrowBits = 24;
constexpr std::int64_t kLiftScreenNarrowMax =
    std::int64_t(1) << kLiftScreenNarrowBits;
constexpr unsigned kLiftScreenMaxShift = 4096;
constexpr unsigned kLiftScreenMaxTotalShift = 2 * kLiftScreenMaxShift;
constexpr unsigned kLiftScreenMaxBits =
    kLiftScreenMaxShift + kLiftScreenNarrowBits;
constexpr std::int64_t kLiftScreenGuard = std::int64_t(1) << 60;
constexpr std::size_t kLiftScreenMaxK = 128;
constexpr std::size_t kLiftScreenMaxEntries = std::size_t(1) << 20;
constexpr std::size_t kLiftScreenMaxCachedShifts = 32;
constexpr std::size_t kLiftScreenMinOutside = 64;
constexpr std::size_t kLiftScreenMinCuts = 4;

template<class N>
inline constexpr bool lift_screen_supported_number_v =
    std::numeric_limits<N>::is_specialized &&
    std::numeric_limits<N>::is_integer &&
    std::numeric_limits<N>::is_signed &&
    !std::numeric_limits<N>::is_bounded &&
    requires(const N& x) { msb(x); };

template<class N>
bool lift_screen_eligible(bool risk_active, const N& LI, std::size_t k,
                          std::size_t outside_count,
                          std::size_t support_cut_count) {
    if constexpr (!lift_screen_supported_number_v<N>) {
        (void)risk_active;
        (void)LI;
        (void)k;
        (void)outside_count;
        (void)support_cut_count;
        return false;
    } else {
        return risk_active && (LI > 0) &&
            k >= 1 && k <= kLiftScreenMaxK &&
            outside_count >= kLiftScreenMinOutside &&
            outside_count <= kLiftScreenMaxEntries / k &&
            support_cut_count >= kLiftScreenMinCuts;
    }
}

template<class N> struct LiftScreenRow {
    bool hasPos = false, hasNeg = false;
    N posNum = 0, posDen = 1;
    N negNum = 0, negDen = 1;
    bool lossesOk = true;
};

template<class N>
void lift_screen_add_choice(LiftScreenRow<N>& row, const N& loss,
                            const N& delta) {
    if (loss < 0) row.lossesOk = false;
    if (delta == 0) return;
    const bool pos = delta > 0;
    const N absD = pos ? delta : -delta;
    if (pos) {
        if (!row.hasPos || loss * row.posDen < row.posNum * absD) {
            row.posNum = loss;
            row.posDen = absD;
        }
        row.hasPos = true;
    } else {
        if (!row.hasNeg || loss * row.negDen < row.negNum * absD) {
            row.negNum = loss;
            row.negDen = absD;
        }
        row.hasNeg = true;
    }
}

template<class N>
N lift_screen_floor_div(const N& a, const N& b) {
    // b > 0: exact floor division for signed arbitrary-precision integers.
    if (a >= 0) return a / b;
    return -((-a + b - N(1)) / b);
}

template<class N>
bool lift_screen_magnitude_bits(const N& a, unsigned& bits) {
    if constexpr (requires(const N& x) { msb(x); }) {
        if (a == 0) {
            bits = 0;
            return true;
        }
        const N mag = a < 0 ? -a : a;
        const auto top = msb(mag);
        if (static_cast<unsigned long long>(top) >= kLiftScreenMaxBits)
            return false;
        bits = static_cast<unsigned>(top) + 1;
        return true;
    } else if constexpr (std::is_integral_v<N>) {
        using U = std::make_unsigned_t<N>;
        U mag = 0;
        if (a < 0) mag = U(0) - static_cast<U>(a);
        else mag = static_cast<U>(a);
        unsigned count = 0;
        while (mag != 0) {
            ++count;
            mag >>= 1;
        }
        if (count > kLiftScreenMaxBits) return false;
        bits = count;
        return true;
    } else {
        (void)a;
        (void)bits;
        return false;
    }
}

inline bool lift_screen_choose_shift(unsigned max_bits, unsigned& shift) {
    if (max_bits > kLiftScreenMaxBits) return false;
    shift = max_bits > kLiftScreenNarrowBits
        ? max_bits - kLiftScreenNarrowBits : 0;
    return shift <= kLiftScreenMaxShift;
}

template<class N>
bool lift_screen_narrow(const N& a, unsigned shift, std::int64_t& out) {
    if (shift > kLiftScreenMaxShift) return false;
    const bool neg = a < 0;
    const N mag = neg ? -a : a;
    const N q = shift == 0 ? mag : (mag >> shift);
    if (q > N(kLiftScreenNarrowMax)) return false;
    std::int64_t value = 0;
    if constexpr (requires(const N& x) { x.get_si(); }) {
        value = static_cast<std::int64_t>(q.get_si());
    } else {
        value = static_cast<std::int64_t>(q);
    }
    out = neg ? -value : value;
    return true;
}

template<class N>
bool lift_screen_guard_i64(const N& a, std::int64_t& out) {
    if (a < N(-kLiftScreenGuard) || a > N(kLiftScreenGuard))
        return false;
    if constexpr (requires(const N& x) { x.get_si(); }) {
        out = static_cast<std::int64_t>(a.get_si());
    } else {
        out = static_cast<std::int64_t>(a);
    }
    return true;
}

template<class N>
bool lift_screen_make_scale(const N& LI, unsigned shift, N& T) {
    if (!(LI > 0) || shift > kLiftScreenMaxTotalShift) return false;
    const N pow = N(1) << shift;
    T = N(2) * LI * pow;
    return T > 0;
}

struct LiftScreenSlopes {
    std::int64_t pos = 0, neg = 0;
    bool posOk = true, negOk = true;
};

template<class N>
LiftScreenSlopes lift_screen_row_slopes(const LiftScreenRow<N>& row,
                                        const N& budget_delta, const N& T) {
    LiftScreenSlopes out;
    if (!row.lossesOk || !(T > 0)) {
        out.posOk = false;
        out.negOk = false;
        return out;
    }
    if (row.hasPos) {
        if (!(row.posDen > 0)) {
            out.posOk = false;
        } else {
            const N num = row.posNum + budget_delta * row.posDen;
            const N den = row.posDen * T;
            const N slope = lift_screen_floor_div(num, den);
            out.posOk = lift_screen_guard_i64(slope, out.pos);
        }
    }
    if (row.hasNeg) {
        if (!(row.negDen > 0)) {
            out.negOk = false;
        } else {
            const N num = row.negNum - budget_delta * row.negDen;
            const N den = row.negDen * T;
            const N slope = lift_screen_floor_div(num, den);
            out.negOk = lift_screen_guard_i64(slope, out.neg);
        }
    }
    return out;
}

struct LiftScreenPrices {
    std::int64_t pos = 0, neg = 0;
    bool posOk = true, negOk = true;
};

template<class N>
LiftScreenPrices lift_screen_cut_prices(const N& pn, const N& pd,
                                        const N& T) {
    LiftScreenPrices out;
    if (!(pd > 0) || !(T > 0)) {
        out.posOk = false;
        out.negOk = false;
        return out;
    }
    const N den = pd * T;
    if (!(den > 0)) {
        out.posOk = false;
        out.negOk = false;
        return out;
    }
    const N posPrice = lift_screen_floor_div(pn, den);
    out.posOk = lift_screen_guard_i64(posPrice, out.pos);
    const N negPn = -pn;
    const N negPrice = lift_screen_floor_div(negPn, den);
    out.negOk = lift_screen_guard_i64(negPrice, out.neg);
    return out;
}

inline bool lift_screen_term_nonnegative(std::int64_t slope,
                                         std::int64_t price,
                                         std::int64_t D, std::int64_t E,
                                         int sign) {
    const __int128 signedD = sign > 0
        ? static_cast<__int128>(D) : -static_cast<__int128>(D);
    const __int128 value = static_cast<__int128>(slope)
        + static_cast<__int128>(price) + signedD
        - static_cast<__int128>(E);
    return value >= 0;
}

template<class N>
bool lift_screen_can_skip(const LiftScreenRow<N>& row,
                          const LiftScreenSlopes& slopes,
                          const LiftScreenPrices& prices,
                          std::int64_t D, std::int64_t E) {
    if (!row.lossesOk || E < 0) return false;
    if (row.hasPos) {
        if (!slopes.posOk || !prices.posOk) return false;
        if (!lift_screen_term_nonnegative(
                slopes.pos, prices.pos, D, E, 1))
            return false;
    }
    if (row.hasNeg) {
        if (!slopes.negOk || !prices.negOk) return false;
        if (!lift_screen_term_nonnegative(
                slopes.neg, prices.neg, D, E, -1))
            return false;
    }
    return true;
}

} // namespace detail
