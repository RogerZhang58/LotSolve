// Direct one-sided correctness tests for the bounded integer interval screen
// used by the full-gap risk lift.  Synthetic inputs only; no real market data.
#include "root_strict.hpp"
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#if defined(STRICT_BOOST)
#include <boost/multiprecision/cpp_int.hpp>
using N = boost::multiprecision::cpp_int;
#elif defined(STRICT_GMP)
#include <gmpxx.h>
using N = mpz_class;
#else
using N = std::int64_t;
#endif
namespace st = lotsolve::root_cert::strict;
namespace sd = lotsolve::root_cert::strict::detail;

void check(bool ok) {
    if (!ok) throw std::runtime_error("strict screen check failed");
}

struct ChoiceSpec {
    N loss, delta;
};

N exact_best_corr(const std::vector<N>& B, const std::vector<N>& cutVec,
                  const N& budgetDelta, const N& LI, const N& pn,
                  const N& pd, const std::vector<ChoiceSpec>& choices) {
    N dot = 0;
    for (std::size_t j = 0; j < B.size(); ++j) dot += B[j] * cutVec[j];
    N extra = budgetDelta * pd + pn + N(2) * LI * pd * dot;
    N best = 0;
    for (const auto& c : choices) {
        N corr = c.loss * pd + c.delta * extra;
        if (corr < best) best = std::move(corr);
    }
    return best;
}

struct Prepared {
    bool supported = false;
    unsigned bShift = 0, vShift = 0;
    std::vector<std::int64_t> bNarrow, cNarrow;
    N T = 0;
    sd::LiftScreenPrices prices;
};

template<class Rows>
Prepared prepare(const Rows& B, std::size_t k,
                 const std::vector<N>& cutVec, const N& LI,
                 const N& budgetDelta, const N& pn, const N& pd) {
    (void)budgetDelta;
    Prepared out;
    const std::size_t rows = B.size();
    if (k == 0 || k > sd::kLiftScreenMaxK || rows == 0 ||
        rows > sd::kLiftScreenMaxEntries / k || !(LI > 0) || !(pd > 0))
        return out;
    unsigned maxBits = 0;
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t j = 0; j < k; ++j) {
            unsigned bits = 0;
            if (!sd::lift_screen_magnitude_bits(B[r][j], bits))
                return out;
            if (bits > maxBits) maxBits = bits;
        }
    }
    if (!sd::lift_screen_choose_shift(maxBits, out.bShift)) return out;
    if (out.bShift > sd::kLiftScreenMaxShift) return out;
    out.bNarrow.assign(rows * k, 0);
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t j = 0; j < k; ++j) {
            if (!sd::lift_screen_narrow(
                    B[r][j], out.bShift, out.bNarrow[r * k + j]))
                return out;
        }
    }
    maxBits = 0;
    for (std::size_t j = 0; j < k; ++j) {
        unsigned bits = 0;
        if (!sd::lift_screen_magnitude_bits(cutVec[j], bits))
            return out;
        if (bits > maxBits) maxBits = bits;
    }
    if (!sd::lift_screen_choose_shift(maxBits, out.vShift)) return out;
    if (out.bShift > sd::kLiftScreenMaxTotalShift ||
        out.vShift > sd::kLiftScreenMaxTotalShift - out.bShift)
        return out;
    const unsigned totalShift = out.bShift + out.vShift;
    out.cNarrow.assign(k, 0);
    for (std::size_t j = 0; j < k; ++j) {
        if (!sd::lift_screen_narrow(
                cutVec[j], out.vShift, out.cNarrow[j]))
            return out;
    }
    if (!sd::lift_screen_make_scale(LI, totalShift, out.T)) return out;
    out.prices = sd::lift_screen_cut_prices(pn, pd, out.T);
    out.supported = true;
    return out;
}

template<class Rows>
bool filter_row(const Prepared& prep, const Rows& B, std::size_t row,
                std::size_t k, const N& budgetDelta,
                const std::vector<ChoiceSpec>& choices, bool& skip) {
    skip = false;
    if (!prep.supported) return false;
    sd::LiftScreenRow<N> info;
    for (const auto& c : choices)
        sd::lift_screen_add_choice(info, c.loss, c.delta);
    const sd::LiftScreenSlopes slopes =
        sd::lift_screen_row_slopes(info, budgetDelta, prep.T);
    std::int64_t D = 0;
    for (std::size_t j = 0; j < k; ++j)
        D += prep.bNarrow[row * k + j] * prep.cNarrow[j];
    const std::int64_t E = static_cast<std::int64_t>(k) *
        (std::int64_t(2) * sd::kLiftScreenNarrowMax + 1);
    skip = sd::lift_screen_can_skip(info, slopes, prep.prices, D, E);
    (void)B;
    return true;
}

N random_unsigned(std::mt19937_64& rng, unsigned bits) {
    N value = 0;
    unsigned left = bits;
    while (left > 0) {
        const unsigned take = std::min<unsigned>(64, left);
        std::uint64_t w = rng();
        if (take < 64) w &= (std::uint64_t(1) << take) - 1;
        value <<= take;
        value += N(w);
        left -= take;
    }
    return value;
}

N random_signed(std::mt19937_64& rng, unsigned bits) {
    N value = random_unsigned(rng, bits);
    if (rng() & 1U) value = -value;
    return value;
}

void test_eligibility() {
    // Outside-row minimum: tiny cases must keep the exact fallback.
    check(!sd::lift_screen_eligible<N>(true, N(1), 1, 0, 4));
    check(!sd::lift_screen_eligible<N>(true, N(1), 1, 1, 4));
    check(!sd::lift_screen_eligible<N>(true, N(1), 1, 63, 4));
    check(sd::lift_screen_eligible<N>(true, N(1), 1, 64, 4));

    // Support-cut minimum is independent of cash records.
    check(!sd::lift_screen_eligible<N>(true, N(1), 1, 64, 0));
    check(!sd::lift_screen_eligible<N>(true, N(1), 1, 64, 1));
    check(!sd::lift_screen_eligible<N>(true, N(1), 1, 64, 3));
    check(sd::lift_screen_eligible<N>(true, N(1), 1, 64, 4));

    // Dimension, scale, risk, and entry-cap bounds.
    check(!sd::lift_screen_eligible<N>(true, N(1), 0, 64, 4));
    check(!sd::lift_screen_eligible<N>(
        true, N(1), sd::kLiftScreenMaxK + 1, 64, 4));
    check(sd::lift_screen_eligible<N>(
        true, N(1), sd::kLiftScreenMaxK, 64, 4));
    check(!sd::lift_screen_eligible<N>(true, N(0), 1, 64, 4));
    check(!sd::lift_screen_eligible<N>(true, N(-1), 1, 64, 4));
    check(!sd::lift_screen_eligible<N>(false, N(1), 1, 64, 4));
    check(!sd::lift_screen_eligible<N>(
        true, N(1), 2, sd::kLiftScreenMaxEntries / 2 + 1, 4));
    check(sd::lift_screen_eligible<N>(
        true, N(1), 2, sd::kLiftScreenMaxEntries / 2, 4));

    // Bounded integers are unsupported by the screen.
    check(!sd::lift_screen_eligible<std::int64_t>(
        true, std::int64_t(1), 1, 64, 4));
}

void test_shift_and_guard_edges() {
    // Signed floor division, exact truncation with restored sign, and bounds.
    check(sd::lift_screen_floor_div(N(-1), N(2)) == N(-1));
    check(sd::lift_screen_floor_div(N(-3), N(2)) == N(-2));
    check(sd::lift_screen_floor_div(N(3), N(2)) == N(1));
    std::int64_t v = 0;
    check(sd::lift_screen_narrow(N(-123456789), 4, v) &&
          v == -(std::int64_t(123456789) >> 4));
    check(!sd::lift_screen_narrow(N(1) << 30, 0, v));
    check(sd::lift_screen_narrow(N(1) << 30, 6, v) &&
          v == (std::int64_t(1) << 24));

    // Unsupported huge values and invalid scales decline instead of casting.
    unsigned bits = 0;
    const N huge = N(1) << (sd::kLiftScreenMaxBits + 10);
    check(!sd::lift_screen_magnitude_bits(huge, bits));
    N T = 0;
    check(!sd::lift_screen_make_scale(N(0), 0, T));
    check(!sd::lift_screen_make_scale(N(-1), 0, T));
    check(sd::lift_screen_make_scale(N(1), 0, T) && T == N(2));
    sd::LiftScreenPrices prices = sd::lift_screen_cut_prices(
        N(0), N(0), N(2));
    check(!prices.posOk && !prices.negOk);
    prices = sd::lift_screen_cut_prices(N(1), N(1), N(0));
    check(!prices.posOk && !prices.negOk);

    // A price beyond the int64 guard must force exact fallback even though the
    // exact correction is nonnegative.
    const N bigP = N(1) << 62;
    Prepared prep;
    prep.supported = true;
    prep.T = N(2);
    prep.bNarrow = {0};
    prep.cNarrow = {0};
    prep.prices = sd::lift_screen_cut_prices(bigP, N(1), prep.T);
    check(!prep.prices.posOk);
    std::vector<std::vector<N>> B = {{N(0)}};
    std::vector<N> cut = {N(0)};
    std::vector<ChoiceSpec> choices = {{N(4), N(1)}};
    bool skip = false;
    check(filter_row(prep, B, 0, 1, N(0), choices, skip));
    check(!skip);
    check(exact_best_corr(B[0], cut, N(0), N(1), bigP, N(1), choices) >= 0);
}

void test_targeted_signs_and_near_equality() {
    const std::int64_t E = std::int64_t(2) * sd::kLiftScreenNarrowMax + 1;
    std::vector<std::vector<N>> B = {{N(0)}};
    std::vector<N> cut = {N(0)};
    Prepared prep = prepare(B, 1, cut, N(1), N(0), N(0), N(1));
    check(prep.supported);

    // Exact lower-bound equality skips only when every correction is >= 0.
    std::vector<ChoiceSpec> cPosEq = {{N(2) * N(E), N(1)}};
    std::vector<ChoiceSpec> cPosBelow = {{N(2) * N(E) - 1, N(1)}};
    std::vector<ChoiceSpec> cNegEq = {{N(2) * N(E), N(-1)}};
    std::vector<ChoiceSpec> cNegBelow = {{N(2) * N(E) - 1, N(-1)}};
    bool skip = false;
    filter_row(prep, B, 0, 1, N(0), cPosEq, skip);
    check(skip);
    check(exact_best_corr(B[0], cut, N(0), N(1), N(0), N(1), cPosEq) == 0);
    filter_row(prep, B, 0, 1, N(0), cPosBelow, skip);
    check(!skip);
    check(exact_best_corr(B[0], cut, N(0), N(1), N(0), N(1), cPosBelow) >= 0);
    filter_row(prep, B, 0, 1, N(0), cNegEq, skip);
    check(skip);
    filter_row(prep, B, 0, 1, N(0), cNegBelow, skip);
    check(!skip);

    // Multi-choice mixed signs: one near-boundary negative sign blocks the row.
    std::vector<ChoiceSpec> mixed = {
        {N(2) * N(E), N(1)}, {N(2) * N(E) - 1, N(-1)}, {N(0), N(0)}};
    filter_row(prep, B, 0, 1, N(0), mixed, skip);
    check(!skip);
    check(exact_best_corr(B[0], cut, N(0), N(1), N(0), N(1), mixed) >= 0);

    // A truly negative correction must never be skipped.
    Prepared negPrep = prepare(B, 1, cut, N(1), N(0), N(-1), N(1));
    check(negPrep.supported);
    std::vector<ChoiceSpec> negCorr = {{N(0), N(1)}};
    filter_row(negPrep, B, 0, 1, N(0), negCorr, skip);
    check(!skip);
    check(exact_best_corr(B[0], cut, N(0), N(1), N(-1), N(1),
                          negCorr) < 0);

    // Delta == 0 is harmless only with nonnegative loss.
    std::vector<ChoiceSpec> zeroSafe = {{N(5), N(0)}, {N(2) * N(E), N(1)}};
    filter_row(prep, B, 0, 1, N(0), zeroSafe, skip);
    check(skip);
    std::vector<ChoiceSpec> zeroBad = {{N(-1), N(0)}, {N(2) * N(E), N(1)}};
    filter_row(prep, B, 0, 1, N(0), zeroBad, skip);
    check(!skip);
    check(exact_best_corr(B[0], cut, N(0), N(1), N(0), N(1), zeroBad) < 0);

    // Absent signs are vacuous even if the other sign's price is unusable.
    sd::LiftScreenRow<N> onlyPos;
    sd::lift_screen_add_choice(onlyPos, N(2) * N(E), N(1));
    const sd::LiftScreenSlopes slopes =
        sd::lift_screen_row_slopes(onlyPos, N(0), prep.T);
    sd::LiftScreenPrices badNeg;
    badNeg.pos = 0;
    badNeg.posOk = true;
    badNeg.neg = 0;
    badNeg.negOk = false;
    check(sd::lift_screen_can_skip(
        onlyPos, slopes, badNeg, 0, E));
    sd::LiftScreenRow<N> onlyNeg;
    sd::lift_screen_add_choice(onlyNeg, N(2) * N(E), N(-1));
    const sd::LiftScreenSlopes negSlopes =
        sd::lift_screen_row_slopes(onlyNeg, N(0), prep.T);
    sd::LiftScreenPrices badPos;
    badPos.pos = 0;
    badPos.posOk = false;
    badPos.neg = 0;
    badPos.negOk = true;
    check(sd::lift_screen_can_skip(
        onlyNeg, negSlopes, badPos, 0, E));
}

void test_exponent_large_price_and_cancellation() {
    // Large exponent shifts exercise truncation error bounds with nonzero
    // remainder bits on both sides.
    std::vector<std::vector<N>> B = {
        {(N(3) << 90) + N(12345), (N(-5) << 95) - N(77)}};
    std::vector<N> cut = {(N(7) << 100) + N(9), (N(11) << 93) + N(3)};
    Prepared prep = prepare(B, 2, cut, N(3), N(2), N(-7), N(5));
    check(prep.supported);
    check(prep.bShift > 0 && prep.vShift > 0);
    for (std::size_t j = 0; j < 2; ++j) {
        check(prep.bNarrow[j] >= -sd::kLiftScreenNarrowMax &&
              prep.bNarrow[j] <= sd::kLiftScreenNarrowMax);
        check(prep.cNarrow[j] >= -sd::kLiftScreenNarrowMax &&
              prep.cNarrow[j] <= sd::kLiftScreenNarrowMax);
    }
    std::vector<ChoiceSpec> safe = {
        {N(1) << 218, N(13)},
        {N(1) << 219, N(-11)}};
    bool skip = false;
    filter_row(prep, B, 0, 2, N(2), safe, skip);
    check(skip);
    check(exact_best_corr(B[0], cut, N(2), N(3), N(-7), N(5), safe) >= 0);

    // Large but in-range rational price.
    std::vector<std::vector<N>> Z = {{N(0)}};
    std::vector<N> zcut = {N(0)};
    const N pn = N(1) << 50, pd = N(1) << 10;
    Prepared pricePrep = prepare(Z, 1, zcut, N(1), N(0), pn, pd);
    check(pricePrep.supported && pricePrep.prices.posOk);
    const std::int64_t LE = std::int64_t(2) * sd::kLiftScreenNarrowMax + 1;
    std::vector<ChoiceSpec> priceSafe = {{N(2) * N(LE), N(1)}};
    filter_row(pricePrep, Z, 0, 1, N(0), priceSafe, skip);
    check(skip);
    check(exact_best_corr(Z[0], zcut, N(0), N(1), pn, pd,
                          priceSafe) >= 0);

    // Cancellation in the narrowed integer dot product: interval must stay
    // conservative and never skip a row with a negative exact correction.
    std::vector<std::vector<N>> C = {
        {N(1) << 30, -(N(1) << 30)},
        {(N(1) << 30) + N(1), -(N(1) << 30)}};
    std::vector<N> ccut = {N(1) << 30, N(1) << 30};
    Prepared cancelPrep = prepare(C, 2, ccut, N(1), N(0), N(0), N(1));
    check(cancelPrep.supported);
    const std::int64_t CE = std::int64_t(2) *
        (std::int64_t(2) * sd::kLiftScreenNarrowMax + 1);
    // Row 0 exact dot cancels to zero; row 1 has a tiny nonzero dot.
    std::vector<ChoiceSpec> cancNeg = {{N(0), N(1)}};
    Prepared exactZero = cancelPrep;
    std::int64_t D0 = 0;
    for (std::size_t j = 0; j < 2; ++j)
        D0 += exactZero.bNarrow[j] * exactZero.cNarrow[j];
    check(D0 == 0);
    filter_row(cancelPrep, C, 0, 2, N(0), cancNeg, skip);
    // Exact correction for row 0 is zero; interval E>0 may decline it, but it
    // must never be skipped when the exact value is negative below.
    check(exact_best_corr(C[0], ccut, N(0), N(1), N(0), N(1),
                          cancNeg) == 0);
    std::vector<N> negCut = {N(-1), N(0)};
    Prepared cancelNeg = prepare(
        std::vector<std::vector<N>>{{C[0][0], C[0][1]}},
        2, negCut, N(1), N(0), N(1), N(1));
    check(cancelNeg.supported);
    filter_row(cancelNeg, C, 0, 2, N(0), cancNeg, skip);
    check(!skip);
    check(exact_best_corr(C[0], negCut, N(0), N(1), N(1), N(1),
                          cancNeg) < 0);
    (void)CE;
}

void test_random_one_sided() {
    std::mt19937_64 rng(0x5eed5c2e11ULL);
    std::size_t skips = 0, nonSkips = 0, exactNeg = 0, ambiguous = 0;
    for (int iter = 0; iter < 320; ++iter) {
        const std::size_t k = 1 + (rng() % 5);
        const std::size_t rows = 1 + (rng() % 4);
        const N LI = N(1 + (rng() % 7));
        const N budgetDelta = N(static_cast<std::int64_t>(
            static_cast<int>(rng() % 9) - 4));
        const N pd = N(1 + (rng() % 19));
        const unsigned pnBits = static_cast<unsigned>(rng() % 80);
        const N pn = pnBits == 0 ? N(0) : random_signed(rng, pnBits);
        std::vector<std::vector<N>> B(rows, std::vector<N>(k));
        for (std::size_t r = 0; r < rows; ++r) {
            for (std::size_t j = 0; j < k; ++j) {
                const unsigned bits = static_cast<unsigned>(rng() % 112);
                if (bits == 0 || (rng() % 11) == 0)
                    B[r][j] = N(0);
                else {
                    B[r][j] = random_signed(rng, bits);
                    if ((rng() % 7) == 0)
                        B[r][j] <<= (rng() % 50);
                }
            }
        }
        std::vector<N> cut(k);
        for (std::size_t j = 0; j < k; ++j) {
            const unsigned bits = static_cast<unsigned>(rng() % 112);
            if (bits == 0 || (rng() % 13) == 0)
                cut[j] = N(0);
            else {
                cut[j] = random_signed(rng, bits);
                if ((rng() % 7) == 0)
                    cut[j] <<= (rng() % 50);
            }
        }
        Prepared prep = prepare(B, k, cut, LI, budgetDelta, pn, pd);
        const std::int64_t E = static_cast<std::int64_t>(k) *
            (std::int64_t(2) * sd::kLiftScreenNarrowMax + 1);
        // Choose loss widths around the scale so rows land on both sides of
        // the boundary, and include large/small/cancelling mixed choices.
        unsigned Tbits = 80;
        if (prep.supported)
            Tbits = boost::multiprecision::msb(prep.T) + 1;
        for (std::size_t r = 0; r < rows; ++r) {
            const std::size_t nchoices = 1 + (rng() % 5);
            std::vector<ChoiceSpec> choices;
            choices.reserve(nchoices);
            for (std::size_t c = 0; c < nchoices; ++c) {
                const int mode = static_cast<int>(rng() % 5);
                N loss = N(0);
                if (mode == 0) {
                    loss = N(0);
                } else if (mode == 1) {
                    const unsigned b = static_cast<unsigned>(
                        Tbits + 25 + (rng() % 20));
                    loss = random_unsigned(rng, b);
                } else if (mode == 2) {
                    const unsigned b = Tbits > 12
                        ? static_cast<unsigned>(Tbits - 12 + (rng() % 25))
                        : static_cast<unsigned>(rng() % 25);
                    loss = random_unsigned(rng, b == 0 ? 1 : b);
                } else if (mode == 3) {
                    loss = random_unsigned(
                        rng, static_cast<unsigned>(rng() % 140));
                } else {
                    loss = N(static_cast<unsigned>(rng() % 50));
                }
                N delta = N(0);
                if ((rng() % 9) == 0) {
                    delta = N(0);
                } else {
                    const unsigned db = static_cast<unsigned>(
                        1 + (rng() % ((rng() & 3) == 0 ? 30 : 7)));
                    delta = random_signed(rng, db);
                    if (delta == 0) delta = N(1);
                }
                choices.push_back({std::move(loss), std::move(delta)});
            }
            const N exact = exact_best_corr(
                B[r], cut, budgetDelta, LI, pn, pd, choices);
            bool skip = false;
            const bool supported = filter_row(
                prep, B, r, k, budgetDelta, choices, skip);
            if (!supported) skip = false;
            if (exact < 0) ++exactNeg;
            if (skip) {
                ++skips;
                // One-sided contract: every skipped row must be exactly
                // nonnegative for all choices.
                check(exact == 0);
            } else {
                ++nonSkips;
                if (exact == 0) ++ambiguous;
            }
        }
    }
    // Require real skips and real conservative non-skips (including both
    // genuinely negative rows and ambiguous positive rows).
    check(skips > 0);
    check(nonSkips > 0);
    check(exactNeg > 0);
    check(ambiguous > 0);
}

int main() {
#if defined(STRICT_BOOST)
    test_eligibility();
    test_shift_and_guard_edges();
    test_targeted_signs_and_near_equality();
    test_exponent_large_price_and_cancellation();
    test_random_one_sided();
    std::cout << "strict_screen_checks=5\n";
#else
    std::cout << "strict_screen_checks=0\n";
#endif
}
