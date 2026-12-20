// Full-gap lifted cutting-plane verification for large strict residuals.
// Synthetic fixtures only; no real/date/symbol inputs.
#include "root_strict.hpp"
#include <algorithm>
#include <iostream>
#include <limits>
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
using I = std::int64_t;
namespace st = lotsolve::root_cert::strict;

struct Plan {
    I prior = 0, buy_inc = 1, sell_inc = 1, reg_first = 0, small_amount = 0,
      odd_amount = 0, odd_first_lot = 0, buy_first = 0;
    std::uint64_t reg_count = 0, odd_lots_count = 0, buy_count = 0,
                  row_count = 0;
};
struct Scale {
    N A = 1, C = 1, LI = 0, MPI = 0, MMI = 0, U = 1, etaCoef = 0, lo = 0, hi = 0;
    std::vector<N> VI, BI, FI, price;
};
void check(bool ok) {
    if (!ok) throw std::runtime_error("full-gap lift proof mismatch");
}

struct Fixture {
    Scale s;
    std::vector<Plan> plans;
    std::vector<std::vector<I>> domains;
    std::vector<N> lin, quad;
    std::vector<I> q;
    N raw = 0, opt = 0, J = 0, gap = 0;
};

Plan multi_plan() {
    Plan p;
    p.prior = 4;
    p.reg_first = 1;
    p.sell_inc = 1;
    p.reg_count = 4;       // 3,2,1,0
    p.buy_first = 1;
    p.buy_inc = 1;
    p.buy_count = 4;       // 5,6,7,8
    p.row_count = 9;
    return p;
}
Plan mid_plan() {
    Plan p;
    p.prior = 3;
    p.reg_first = 1;
    p.sell_inc = 1;
    p.reg_count = 3;       // 2,1,0
    p.buy_first = 1;
    p.buy_inc = 1;
    p.buy_count = 2;       // 4,5
    p.row_count = 6;
    return p;
}
Plan special_plan() {
    Plan p;
    p.prior = 0;
    p.buy_first = 6;
    p.buy_inc = 1;
    p.buy_count = 1;
    p.row_count = 2;
    return p;
}
Plan buy_plan() {
    Plan p;
    p.prior = 0;
    p.buy_first = 1;
    p.buy_inc = 1;
    p.buy_count = 1;
    p.row_count = 2;
    return p;
}

N raw_from_rows(const Fixture& f) {
    N raw = 0;
    for (std::size_t i = 0; i < f.domains.size(); ++i) {
        bool seen = false;
        N best = 0;
        for (I t : f.domains[i]) {
            N m = f.s.price[i] * t;
            N score = f.lin[i] * m - f.quad[i] * m * m;
            if (!seen || score > best) { seen = true; best = score; }
        }
        check(seen);
        raw += best;
    }
    return raw;
}

// Independent exact DP over total cash and the single factor exposure.
// Objective matches raw-loss = sum(row scores) - budget - LI*(g - VI*A)^2.
N dp_opt(const Fixture& f) {
    const int n = int(f.domains.size());
    const I lo = 0;  // fixture lo/hi are small int64 values
    const I hi = static_cast<I>(f.s.hi);
    (void)lo;
    std::vector<I> bi(n, 0);
    for (int i = 0; i < n; ++i) bi[i] = static_cast<I>(f.s.BI[i]);
    I gmin = 0, gmax = 0;
    for (int i = 0; i < n; ++i) {
        I rmin = 0, rmax = 0;
        bool first = true;
        for (I t : f.domains[i]) {
            I m = static_cast<I>(f.s.price[i]) * t;
            I v = bi[i] * m;
            if (first || v < rmin) rmin = v;
            if (first || v > rmax) rmax = v;
            first = false;
        }
        gmin += rmin;
        gmax += rmax;
    }
    const int E = int(gmax - gmin + 1);
    check(E > 0);
    const N BAD = N(std::numeric_limits<std::int64_t>::min());
    std::vector<N> dp(std::size_t(hi + 1) * E, BAD),
                  ndp(std::size_t(hi + 1) * E, BAD);
    dp[0u * E + std::size_t(-gmin)] = 0;
    for (int i = 0; i < n; ++i) {
        std::fill(ndp.begin(), ndp.end(), BAD);
        for (I w = 0; w <= hi; ++w) {
            for (I g = gmin; g <= gmax; ++g) {
                const std::size_t idx = std::size_t(w) * E + std::size_t(g - gmin);
                if (dp[idx] == BAD) continue;
                for (I t : f.domains[i]) {
                    I m = static_cast<I>(f.s.price[i]) * t;
                    I nw = w + m;
                    if (nw > hi) continue;
                    I ng = g + bi[i] * m;
                    if (ng < gmin || ng > gmax) continue;
                    N score = f.lin[i] * N(m) - f.quad[i] * N(m) * N(m);
                    N cand = dp[idx] + score;
                    const std::size_t nidx =
                        std::size_t(nw) * E + std::size_t(ng - gmin);
                    if (ndp[nidx] == BAD || cand > ndp[nidx])
                        ndp[nidx] = cand;
                }
            }
        }
        dp.swap(ndp);
    }
    bool ok = false;
    N opt = 0;
    for (I w = 0; w <= hi; ++w) {
        if (N(w) < f.s.lo || N(w) > f.s.hi) continue;
        for (I g = gmin; g <= gmax; ++g) {
            const std::size_t idx = std::size_t(w) * E + std::size_t(g - gmin);
            if (dp[idx] == BAD) continue;
            N budget = (f.s.MPI * (f.s.hi - N(w)) +
                        f.s.MMI * (N(w) - f.s.lo)) * f.s.C;
            N z = N(g) - f.s.VI[0] * f.s.A;
            N obj = dp[idx] - budget - f.s.LI * z * z;
            if (!ok || obj > opt) { ok = true; opt = obj; }
        }
    }
    check(ok);
    return opt;
}

Fixture make_main_fixture() {
    const int ncore = 5, nnon = 100, n = ncore + nnon;
    Fixture f;
    auto& s = f.s;
    s.A = 1; s.C = 1; s.LI = 0; s.MPI = 1; s.MMI = 1; s.U = 1; s.etaCoef = 0;
    s.lo = 0; s.hi = 40;
    s.VI = {N(0)}; s.FI = {N(1)};
    s.BI.assign(n, N(0));
    s.price.assign(n, N(1));
    f.plans.resize(n);
    f.domains.resize(n);
    f.lin.resize(n); f.quad.resize(n);
    for (int i = 0; i < n; ++i) {
        if (i < ncore) {
            f.plans[i] = multi_plan();
            f.domains[i] = {0,1,2,3,4,5,6,7,8};
            f.lin[i] = N(8); f.quad[i] = N(1);
        } else {
            f.plans[i] = buy_plan();
            f.domains[i] = {0,1};
            f.lin[i] = N(-10); f.quad[i] = N(0);
        }
    }
    f.q.assign(n, 0);
    for (int i = 0; i < ncore; ++i) f.q[i] = 4;
    f.raw = raw_from_rows(f);
    f.gap = N(40);
    f.J = f.raw - f.gap;
    f.opt = dp_opt(f);
    check(f.raw == N(80));
    check(f.opt == f.J);
    return f;
}

Fixture make_multi_outside_fixture() {
    const int ncore = 4, nnon = 100, nspecial = 2;
    const int n = ncore + nnon + nspecial;
    Fixture f;
    auto& s = f.s;
    s.A = 1; s.C = 1; s.LI = 1; s.MPI = 1; s.MMI = 1; s.U = 1; s.etaCoef = 0;
    s.lo = 0; s.hi = 24;
    s.VI = {N(12)}; s.FI = {N(1)};
    s.BI.assign(n, N(0));
    s.price.assign(n, N(1));
    f.plans.resize(n);
    f.domains.resize(n);
    f.lin.resize(n); f.quad.resize(n);
    for (int i = 0; i < n; ++i) {
        if (i < ncore) {
            f.plans[i] = mid_plan();
            f.domains[i] = {0,1,2,3,4,5};
            f.lin[i] = N(6); f.quad[i] = N(1);
        } else if (i < ncore + nnon) {
            f.plans[i] = buy_plan();
            f.domains[i] = {0,1};
            f.lin[i] = N(-10); f.quad[i] = N(0);
        } else {
            f.plans[i] = special_plan();
            f.domains[i] = {0,6};
            f.lin[i] = N(-2); f.quad[i] = N(0);
            s.BI[i] = N(1);
        }
    }
    f.q.assign(n, 0);
    for (int i = 0; i < ncore; ++i) f.q[i] = 3;
    f.raw = raw_from_rows(f);
    f.gap = N(168);
    f.J = f.raw - f.gap;
    f.opt = dp_opt(f);
    check(f.raw == N(36));
    check(f.opt == N(-12));
    check(f.opt > f.J);
    return f;
}

Fixture make_floor_publication_fixture() {
    Fixture f = make_multi_outside_fixture();
    const std::size_t n = f.domains.size();
    check(n >= 2);
    for (std::size_t i = n - 2; i < n; ++i) f.lin[i] = N(-16);
    f.raw = raw_from_rows(f);
    f.opt = dp_opt(f);
    check(f.raw == N(36));
    check(f.opt == N(-120));
    check(f.J < f.opt);
    return f;
}

N objective_of(const Fixture& f, const std::vector<I>& y) {
    check(y.size() == f.domains.size());
    N score = 0;
    N g = 0;
    N money = 0;
    for (std::size_t i = 0; i < y.size(); ++i) {
        I t = y[i];
        check(std::find(f.domains[i].begin(), f.domains[i].end(), t) !=
              f.domains[i].end());
        N m = f.s.price[i] * t;
        money += m;
        score += f.lin[i] * m - f.quad[i] * m * m;
        g += f.s.BI[i] * m;
    }
    check(money >= f.s.lo && money <= f.s.hi);
    N budget = (f.s.MPI * (f.s.hi - money) +
                f.s.MMI * (money - f.s.lo)) * f.s.C;
    N z = g - f.s.VI[0] * f.s.A;
    return score - budget - f.s.LI * z * z;
}

void verify_result(const Fixture& f, const st::Stats& stats, const N& raw,
                   const N& upper, const N& J) {
    check(raw == f.raw);
    check(f.opt <= upper && upper <= f.raw);
    check(upper >= J);
    if (std::string(stats.method) == "residual")
        check(upper == f.opt);
    if (!stats.better_q.empty()) {
        N obj = objective_of(f, stats.better_q);
        I t = 0;
        for (I v : stats.better_q) t += v;
        (void)t;
        check(obj > J && obj <= f.opt);
    }
}

void test_full_gap_lift_margin() {
    Fixture f = make_main_fixture();
    auto fee = [](std::size_t, int, I) -> N { return N(0); };
    constexpr bool pilot = std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    N raw = 0, upper = 0;
    st::Stats stats;
    const int lim = 2048;
    bool done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad, f.J, fee,
        [] { return false; }, raw, upper, stats, lim, true);
    check(done);
    if constexpr (pilot) {
        check(raw == N(80));
        check(upper == f.opt && upper == f.J);
        check(std::string(stats.method) == "residual");
        check(stats.better_q.empty());
        check(stats.nodes >= 1 && stats.nodes <= std::uint64_t(lim));
    } else {
        // Fixed-width integers keep the earlier safe fallback bound.
        check(raw == N(80));
        check(f.opt <= upper && upper <= f.raw);
        check(std::string(stats.method) != "residual");
        check(stats.nodes <= std::uint64_t(lim));
    }

    // Tiny explicit node limit: never overrun or claim a restricted completion.
    N raw_t = 0, upper_t = 0;
    st::Stats st_t;
    done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad, f.J, fee,
        [] { return false; }, raw_t, upper_t, st_t, 1, true);
    check(done && raw_t == N(80));
    check(f.opt <= upper_t && upper_t <= f.raw);
    check(st_t.nodes <= 1);
    check(std::string(st_t.method) != "residual");

    // Cancellation during the full-D scan / dense lift keeps the prior bound,
    // discards partial orderings and never promotes an unverified challenger.
    for (int budget : {0, 1, 5, 25, 100, 300}) {
        int ticks = 0;
        N rawc = 0, upperc = 0;
        st::Stats sc;
        done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad, f.J, fee,
            [&] { return ++ticks > budget; }, rawc, upperc, sc, lim, true);
        if (done) {
            check(rawc == N(80));
            check(f.opt <= upperc && upperc <= f.raw);
            if (std::string(sc.method) == "residual")
                check(upperc == f.opt);
            check(!sc.better_q.empty() ||
                  std::string(sc.method) != "residual" || upperc == f.J);
        }
    }
    // Cancel specifically after the initial maxima pass, inside the lift work.
    {
        N rawc = 0, upperc = 0;
        st::Stats sc;
        bool expired = false;
        auto stop_after_scan = [&]() {
            if (sc.priced >= 260) expired = true;
            return expired;
        };
        done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad, f.J, fee,
            stop_after_scan, rawc, upperc, sc, lim, true);
        check(done && rawc == N(80));
        check(f.opt <= upperc && upperc <= f.raw);
        check(std::string(sc.method) != "residual");
        check(sc.nodes <= std::uint64_t(lim));
    }
}

void test_full_gap_multi_outside_control() {
    Fixture f = make_multi_outside_fixture();
    auto fee = [](std::size_t, int, I) -> N { return N(0); };
    constexpr bool pilot = std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    N raw = 0, upper = 0;
    st::Stats stats;
    const int lim = 65536;
    bool done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad, f.J, fee,
        [] { return false; }, raw, upper, stats, lim, true);
    check(done);
    if constexpr (pilot) {
        check(raw == N(36));
        // Profitable simultaneous outside moves must not be clamped away or
        // certified as the larger single-deviation margin.
        check(f.opt <= upper && upper <= f.raw);
        check(upper == f.opt && upper == N(-12));
        check(std::string(stats.method) == "residual");
        check(!stats.better_q.empty());
        N obj = objective_of(f, stats.better_q);
        check(obj == f.opt && obj == upper);
        check(stats.nodes >= 1 && stats.nodes <= std::uint64_t(lim));
    } else {
        check(raw == N(36));
        check(f.opt <= upper && upper <= f.raw);
        check(std::string(stats.method) != "residual");
    }
    // Tiny node limit on the control also stays globally safe.
    N raw_t = 0, upper_t = 0;
    st::Stats st_t;
    done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad, f.J, fee,
        [] { return false; }, raw_t, upper_t, st_t, 1, true);
    check(done && raw_t == N(36));
    check(f.opt <= upper_t && upper_t <= f.raw);
    check(st_t.nodes <= 1);
    check(std::string(st_t.method) != "residual");
    for (int budget : {0, 1, 5, 25, 100}) {
        int ticks = 0;
        N rawc = 0, upperc = 0;
        st::Stats sc;
        done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad, f.J, fee,
            [&] { return ++ticks > budget; }, rawc, upperc, sc, lim, true);
        if (done) {
            check(rawc == N(36));
            check(f.opt <= upperc && upperc <= f.raw);
            if (std::string(sc.method) == "residual")
                check(upperc == f.opt);
        }
    }
}

Plan three_plan() {
    Plan p;
    p.prior = 0;
    p.buy_first = 1;
    p.buy_inc = 1;
    p.buy_count = 2;
    p.row_count = 3;
    return p;
}

// Narrow interruption/work regression: a long inner lift choice range must
// poll the cancellation callback, not just dense-box steps or stats.priced.
void test_full_gap_lift_interruption_work_budget() {
    const int ncore = 16, nhuge = 1, n = ncore + nhuge;
    Fixture f;
    auto& s = f.s;
    s.A = 1; s.C = 1; s.LI = 0; s.MPI = 1; s.MMI = 1; s.U = 1; s.etaCoef = 0;
    s.lo = 0; s.hi = 60;
    s.VI = {N(0)}; s.FI = {N(1)};
    s.BI.assign(n, N(0));
    s.price.assign(n, N(1));
    f.plans.resize(n); f.domains.resize(n);
    f.lin.resize(n); f.quad.resize(n);
    for (int i = 0; i < n; ++i) {
        if (i < ncore) {
            f.plans[i] = three_plan();
            f.domains[i] = {0, 1, 2};
            f.lin[i] = N(-1); f.quad[i] = N(0);
        } else {
            Plan p;
            p.prior = 0; p.buy_first = 10; p.buy_inc = 1;
            p.buy_count = 10000; p.row_count = 10001;
            f.plans[i] = p;
            f.domains[i].reserve(10001);
            f.domains[i].push_back(0);
            for (int t = 10; t < 10010; ++t) f.domains[i].push_back(t);
            f.lin[i] = N(-1); f.quad[i] = N(0);
        }
    }
    f.q.assign(n, 0);
    f.raw = raw_from_rows(f);
    f.gap = N(10000);
    f.J = f.raw - f.gap;
    check(f.raw == N(0));
    constexpr bool pilot = std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    if constexpr (pilot) {
        std::vector<st::Maxima<N>> maxima(f.domains.size());
        for (std::size_t i = 0; i < f.domains.size(); ++i) {
            for (I t : f.domains[i]) {
                N m = f.s.price[i] * t;
                N score = f.lin[i] * m - f.quad[i] * m * m;
                maxima[i].add(t != f.q[i], score);
            }
        }
        std::vector<st::Active<N>> activeRows;
        for (std::size_t i = 0; i < f.plans.size(); ++i)
            activeRows.push_back({i, {}});
        auto fee = [](std::size_t, int, I) -> N { return N(0); };
        int calls = 0;
        bool expired = false;
        auto stop = [&]() {
            if (++calls > 1500) expired = true;
            return expired;
        };
        N upper = f.raw;
        st::Stats stats;
        std::uint64_t remaining = st::detail::kLargeRescanLimit;
        const bool ok = st::detail::large_full_gap_lift(
            f.s, f.q, f.plans, maxima, activeRows, f.lin, f.quad, f.raw,
            f.gap, fee, stop, upper, stats, 65536, remaining);
        check(expired);
        check(!ok);
        check(upper == f.raw);
        check(std::string(stats.method) != "residual");
        check(calls > 1500);
    }
}

// A completed exact pass certifies a global loss floor, but outside threats
// still require promotion. Publish that floor before cancellation can stop
// the following retry/promotion, without claiming an exact residual proof.
void test_full_gap_lift_floor_before_interruption() {
    Fixture f = make_floor_publication_fixture();
    auto fee = [](std::size_t, int, I) -> N { return N(0); };
    constexpr bool pilot = std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    N raw = 0, upper = f.raw;
    st::Stats stats;
    const int lim = 65536;
    const N margin_bound = f.raw - N(1);
    check(!(upper < margin_bound));
    bool fired = false;
    int callbacks = 0;
    auto stop = [&]() {
        ++callbacks;
        if (upper < margin_bound) fired = true;
        return fired;
    };
    const bool done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad,
        f.J, fee, stop, raw, upper, stats, lim, true);
    check(done && raw == N(36));
    if constexpr (pilot) {
        check(callbacks > 0);
        check(fired);
        check(upper == N(-36));
        check(f.opt <= upper && upper <= f.raw);
        check(upper != f.opt);
        check(std::string(stats.method) != "residual");
        check(std::string(stats.method) == "margin");
    } else {
        check(!fired);
        check(f.opt <= upper && upper <= f.raw);
        check(std::string(stats.method) != "residual");
    }
}

// Reachable core-cash-infeasible terminal whose restoring outside move is
// loss-dominated: the core loss alone already reaches the gap, so the box is
// proved by the exact disjunction floor instead of aborting the whole lift.
Fixture make_cash_loss_dominated_fixture() {
    const int ncore = 16, n = ncore + 2;
    Fixture f;
    auto& s = f.s;
    s.A = 1; s.C = 1; s.LI = 0; s.MPI = 1; s.MMI = 1; s.U = 1;
    s.etaCoef = 0; s.lo = 17; s.hi = 17;
    s.VI = {N(0)}; s.FI = {N(1)};
    s.BI.assign(n, N(0)); s.price.assign(n, N(1));
    f.plans.resize(n); f.domains.resize(n);
    f.lin.resize(n); f.quad.resize(n);
    Plan up4;
    up4.prior = 1;
    up4.buy_first = 1;
    up4.buy_inc = 1;
    up4.buy_count = 3;
    up4.row_count = 4;
    Plan jump2;
    jump2.prior = 0;
    jump2.buy_first = 2;
    jump2.buy_inc = 1;
    jump2.buy_count = 1;
    jump2.row_count = 2;
    Plan sell2;
    sell2.prior = 0;
    sell2.buy_first = 1;
    sell2.buy_inc = 1;
    sell2.buy_count = 1;
    sell2.row_count = 2;
    for (int i = 0; i < n; ++i) {
        if (i < ncore - 1) {
            f.plans[i] = up4;
            f.domains[i] = {1, 2, 3, 4};
            f.lin[i] = N(2); f.quad[i] = N(1);
        } else if (i == ncore - 1) {
            f.plans[i] = jump2;
            f.domains[i] = {0, 2};
            f.lin[i] = N(10); f.quad[i] = N(0);
        } else {
            f.plans[i] = sell2;
            f.domains[i] = {0, 1};
            f.lin[i] = N(12); f.quad[i] = N(0);
        }
    }
    f.q.assign(n, 0);
    for (int i = 0; i < ncore - 1; ++i) f.q[i] = 1;
    f.q[ncore] = 1;
    f.q[ncore + 1] = 1;
    f.raw = raw_from_rows(f);
    f.J = objective_of(f, f.q);
    f.gap = f.raw - f.J;
    f.opt = dp_opt(f);
    check(f.raw == N(59));
    check(f.gap == N(20));
    check(f.J == N(39));
    check(f.opt == N(39));
    return f;
}

// Control: the same reachable core-cash branch really is restored by selling
// the outside row once, improving the objective. Adaptive promotion must
// bring that row into the core and certify the exact improved optimum.
Fixture make_cash_rescue_control_fixture() {
    const int ncore = 16, n = ncore + 2;
    Fixture f;
    auto& s = f.s;
    s.A = 1; s.C = 1; s.LI = 0; s.MPI = 1; s.MMI = 1; s.U = 1;
    s.etaCoef = 0; s.lo = 17; s.hi = 17;
    s.VI = {N(0)}; s.FI = {N(1)};
    s.BI.assign(n, N(0)); s.price.assign(n, N(1));
    f.plans.resize(n); f.domains.resize(n);
    f.lin.resize(n); f.quad.resize(n);
    Plan up4;
    up4.prior = 1;
    up4.buy_first = 1;
    up4.buy_inc = 1;
    up4.buy_count = 3;
    up4.row_count = 4;
    Plan jump2;
    jump2.prior = 0;
    jump2.buy_first = 2;
    jump2.buy_inc = 1;
    jump2.buy_count = 1;
    jump2.row_count = 2;
    Plan sell2;
    sell2.prior = 0;
    sell2.buy_first = 1;
    sell2.buy_inc = 1;
    sell2.buy_count = 1;
    sell2.row_count = 2;
    for (int i = 0; i < n; ++i) {
        if (i < ncore - 1) {
            f.plans[i] = up4;
            f.domains[i] = {1, 2, 3, 4};
            f.lin[i] = N(2); f.quad[i] = N(1);
        } else if (i == ncore - 1) {
            f.plans[i] = jump2;
            f.domains[i] = {0, 2};
            f.lin[i] = N(10); f.quad[i] = N(0);
        } else {
            f.plans[i] = sell2;
            f.domains[i] = {0, 1};
            f.lin[i] = N(3); f.quad[i] = N(0);
        }
    }
    f.q.assign(n, 0);
    for (int i = 0; i < ncore - 1; ++i) f.q[i] = 1;
    f.q[ncore] = 1;
    f.q[ncore + 1] = 1;
    f.raw = raw_from_rows(f);
    f.J = objective_of(f, f.q);
    f.gap = f.raw - f.J;
    f.opt = dp_opt(f);
    check(f.raw == N(41));
    check(f.gap == N(20));
    check(f.J == N(21));
    check(f.opt == N(35));
    return f;
}

template<class Stop>
bool call_small_direct_lift(const Fixture& f, Stop stop, N& upper,
                            st::Stats& stats,
                            std::uint64_t node_limit = 65536,
                            N* fallback_loss = nullptr) {
    constexpr bool pilot = std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    if constexpr (!pilot) {
        (void)f; (void)stop; (void)upper; (void)stats; (void)node_limit;
        (void)fallback_loss;
        return false;
    } else {
        std::vector<st::Maxima<N>> maxima(f.domains.size());
        for (std::size_t i = 0; i < f.domains.size(); ++i) {
            for (I t : f.domains[i]) {
                N m = f.s.price[i] * t;
                N score = f.lin[i] * m - f.quad[i] * m * m;
                maxima[i].add(t != f.q[i], score);
            }
        }
        std::vector<st::Active<N>> activeRows;
        for (std::size_t i = 0; i < f.domains.size(); ++i)
            if (maxima[i].other) activeRows.push_back({i, {}});
        auto fee = [](std::size_t, int, I) -> N { return N(0); };
        upper = f.raw;
        std::uint64_t remaining = st::detail::kLargeRescanLimit;
        return st::detail::large_full_gap_lift(
            f.s, f.q, f.plans, maxima, activeRows, f.lin, f.quad, f.raw,
            f.gap, fee, stop, upper, stats, node_limit, remaining, nullptr,
            fallback_loss);
    }
}

void test_full_gap_cash_disjunction() {
    constexpr bool pilot = std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    for (int mode = 0; mode < 2; ++mode) {
        const Fixture f = mode == 0
            ? make_cash_loss_dominated_fixture()
            : make_cash_rescue_control_fixture();
        if constexpr (pilot) {
            N upper = 0;
            st::Stats stats;
            const bool ok = call_small_direct_lift(
                f, [] { return false; }, upper, stats);
            check(ok);
            check(upper == f.opt);
            check(std::string(stats.method) == "residual");
            if (!stats.better_q.empty()) {
                N obj = objective_of(f, stats.better_q);
                check(obj == f.opt);
            }
            for (int budget : {0, 1, 5, 25, 100, 300}) {
                int ticks = 0;
                N up = 0;
                st::Stats sc;
                const bool done = call_small_direct_lift(
                    f, [&] { return ++ticks > budget; }, up, sc);
                check(up >= f.opt && up <= f.raw);
                if (done) {
                    check(up == f.opt);
                    check(std::string(sc.method) == "residual");
                } else {
                    check(std::string(sc.method) != "residual");
                }
                if (!sc.better_q.empty())
                    check(objective_of(f, sc.better_q) <= f.opt);
            }
        }
    }
}

// Moderate full-gap lifts with unresolved outside aggregate cash must make
// one bounded all-active dense retry after publishing the partial-core floor.
Fixture make_moderate_cash_retry_fixture() {
    const int n = 100;
    Fixture f;
    auto& s = f.s;
    s.A = 1; s.C = 1; s.LI = 0; s.MPI = 1; s.MMI = 1; s.U = 1;
    s.etaCoef = 0; s.lo = 432; s.hi = 432;
    s.VI = {N(0)}; s.FI = {N(1)};
    s.BI.assign(n, N(0)); s.price.assign(n, N(1));
    f.plans.resize(n); f.domains.resize(n);
    f.lin.resize(n); f.quad.resize(n);
    Plan up4;
    up4.prior = 1;
    up4.buy_first = 1;
    up4.buy_inc = 1;
    up4.buy_count = 3;
    up4.row_count = 4;
    Plan jump2;
    jump2.prior = 0;
    jump2.buy_first = 2;
    jump2.buy_inc = 1;
    jump2.buy_count = 1;
    jump2.row_count = 2;
    Plan binary;
    binary.prior = 0;
    binary.buy_first = 1;
    binary.buy_inc = 1;
    binary.buy_count = 1;
    binary.row_count = 2;
    int idx = 0;
    for (int i = 0; i < 15; ++i, ++idx) {
        f.plans[idx] = up4;
        f.domains[idx] = {1, 2, 3, 4};
        f.lin[idx] = N(2); f.quad[idx] = N(1);
        s.price[idx] = N(1);
    }
    f.plans[idx] = jump2;
    f.domains[idx] = {0, 2};
    f.lin[idx] = N(10); f.quad[idx] = N(0);
    s.price[idx] = N(1);
    ++idx;
    for (int i = 0; i < 83; ++i, ++idx) {
        f.plans[idx] = binary;
        f.domains[idx] = {0, 1};
        f.lin[idx] = N(1); f.quad[idx] = N(0);
        s.price[idx] = N(5);
    }
    f.plans[idx] = binary;
    f.domains[idx] = {0, 1};
    f.lin[idx] = N(3); f.quad[idx] = N(0);
    s.price[idx] = N(2);
    f.q.assign(n, 0);
    for (int i = 0; i < 15; ++i) f.q[i] = 1;
    f.q[15] = 0;
    for (int i = 16; i < 99; ++i) f.q[i] = 1;
    f.q[99] = 1;
    f.raw = raw_from_rows(f);
    f.J = objective_of(f, f.q);
    f.gap = f.raw - f.J;
    f.opt = dp_opt(f);
    check(f.raw == N(456));
    check(f.J == N(436));
    check(f.gap == N(20));
    check(f.opt == N(450));
    return f;
}

void test_full_gap_moderate_cash_direct_retry() {
    Fixture f = make_moderate_cash_retry_fixture();
    constexpr bool pilot = std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    if constexpr (pilot) {
        N upper = 0;
        st::Stats stats;
        const bool ok = call_small_direct_lift(
            f, [] { return false; }, upper, stats);
        check(ok);
        check(upper == f.opt);
        check(std::string(stats.method) == "residual");
        check(!stats.better_q.empty());
        check(objective_of(f, stats.better_q) == f.opt);
        check(stats.nodes >= 1 && stats.nodes <= 65536);

        // Stop just after the direct retry starts: the completed partial floor
        // must remain an honest upper bound and no residual label may leak.
        N early_upper = 0, fallback = f.gap;
        std::uint64_t floor_nodes = 0;
        bool armed = false, stopped = false;
        N up = 0;
        st::Stats sc;
        auto stop = [&]() {
            if (!armed && up < f.raw) {
                armed = true;
                early_upper = up;
                floor_nodes = sc.nodes;
                return false;
            }
            if (armed && sc.nodes > floor_nodes) {
                stopped = true;
                return true;
            }
            return false;
        };
        const bool interrupted = call_small_direct_lift(
            f, stop, up, sc, 65536, &fallback);
        check(!interrupted);
        check(stopped);
        check(early_upper < f.raw);
        check(up == early_upper);
        check(up >= f.opt && up <= f.raw);
        check(std::string(sc.method) != "residual");
        if (!sc.better_q.empty())
            check(objective_of(f, sc.better_q) <= f.opt);
        check(fallback >= f.raw - f.opt && fallback <= f.gap);

        // Node-limited direct retry keeps the same earlier completed bound.
        N upn = 0;
        st::Stats sn;
        const bool node_done = call_small_direct_lift(
            f, [] { return false; }, upn, sn, floor_nodes + 1);
        check(!node_done);
        check(upn == early_upper);
        check(upn >= f.opt && upn <= f.raw);
        check(std::string(sn.method) != "residual");
        if (!sn.better_q.empty())
            check(objective_of(f, sn.better_q) <= f.opt);
    } else {
        N upper = f.raw;
        st::Stats stats;
        const bool ok = call_small_direct_lift(
            f, [] { return false; }, upper, stats);
        check(!ok);
        check(upper == f.raw);
        check(f.opt <= upper && upper <= f.raw);
        check(std::string(stats.method) != "residual");
    }
}

// The promotion selector must scan every ordinary threat row, replace weak
// early candidates with late stronger ones, break ties by row id, keep the
// restoring-cash prefix intact, and ignore duplicate/prefix rows.
void test_full_gap_lift_late_threat_ranking() {
    const std::size_t batch = st::detail::kLiftPromoteBatch;
    {
        std::vector<st::detail::LiftRow<N>> rows(12);
        for (std::size_t i = 0; i < rows.size(); ++i) rows[i].id = i;
        std::vector<N> threat(12, N(0));
        for (std::size_t i = 0; i < 8; ++i) threat[i] = N(2);
        threat[8] = threat[9] = N(5);
        threat[10] = threat[11] = N(9);
        std::vector<std::size_t> outside;
        for (std::size_t i = 0; i < 12; ++i) outside.push_back(i);
        std::vector<std::size_t> chosen;
        std::size_t ticks = 0;
        const bool ok = st::detail::lift_select_ordinary_threats(
            outside, threat, rows, chosen, batch,
            [&]() { ++ticks; return false; });
        check(ok);
        check(ticks > outside.size());
        const std::vector<std::size_t> expected = {10, 11, 8, 9, 0, 1, 2, 3};
        check(chosen == expected);
    }
    {
        std::vector<st::detail::LiftRow<N>> rows(12);
        for (std::size_t i = 0; i < rows.size(); ++i) rows[i].id = i;
        std::vector<N> threat(12, N(0));
        threat[3] = N(100); threat[5] = N(100);
        threat[0] = N(50); threat[1] = N(50); threat[2] = N(40);
        threat[4] = N(30); threat[6] = N(20); threat[7] = N(20);
        threat[8] = N(10); threat[9] = N(5);
        std::vector<std::size_t> outside =
            {3, 0, 5, 1, 2, 0, 4, 6, 7, 8, 9};
        std::vector<std::size_t> chosen = {3, 5};
        std::size_t ticks = 0;
        const bool ok = st::detail::lift_select_ordinary_threats(
            outside, threat, rows, chosen, batch,
            [&]() { ++ticks; return false; });
        check(ok);
        check(ticks > outside.size());
        const std::vector<std::size_t> expected =
            {3, 5, 0, 1, 2, 4, 6, 7};
        check(chosen == expected);
    }
}

// True large lift exercise whose dense split emits 252 terminal boxes in a
// complete binary tree (503 visited nodes), exceeding the old 128-record log
// capacity. The incumbent is the unique optimum, so certify must prove it
// with an exact residual certificate and no improving witness.
Fixture make_terminal_log_capacity_fixture() {
    const int n = 128;
    Fixture f;
    auto& s = f.s;
    s.A = 1; s.C = 1; s.LI = 100; s.MPI = 0; s.MMI = 0; s.U = 1;
    s.etaCoef = 0; s.lo = 0; s.hi = 200;
    s.VI = {N(9)}; s.FI = {N(1)};
    s.BI.assign(n, N(0)); s.price.assign(n, N(1));
    f.plans.resize(n); f.domains.resize(n);
    f.lin.resize(n); f.quad.resize(n);
    Plan signal;
    signal.prior = 0;
    signal.buy_first = 2;
    signal.buy_inc = 1;
    signal.buy_count = 1;
    signal.row_count = 2;
    Plan padding;
    padding.prior = 0;
    padding.buy_first = 1;
    padding.buy_inc = 1;
    padding.buy_count = 4;
    padding.row_count = 5;
    Plan outside;
    outside.prior = 0;
    outside.buy_first = 1;
    outside.buy_inc = 1;
    outside.buy_count = 1;
    outside.row_count = 2;
    for (int i = 0; i < n; ++i) {
        if (i < 9) {
            f.plans[i] = signal;
            f.domains[i] = {0, 2};
            s.BI[i] = N(1);
        } else if (i < 16) {
            f.plans[i] = padding;
            f.domains[i] = {0, 1, 2, 3, 4};
            f.lin[i] = N(-20);
        } else {
            f.plans[i] = outside;
            f.domains[i] = {0, 1};
            f.lin[i] = N(-30);
        }
    }
    f.q.assign(n, 0);
    for (int i = 0; i < 4; ++i) f.q[i] = 2;
    f.raw = raw_from_rows(f);
    f.J = objective_of(f, f.q);
    f.gap = f.raw - f.J;
    f.opt = dp_opt(f);
    check(f.raw == N(0));
    check(f.J == N(-100));
    check(f.gap == N(100));
    check(f.opt == N(-100));
    return f;
}

void test_full_gap_lift_terminal_log_capacity() {
    Fixture f = make_terminal_log_capacity_fixture();
    auto fee = [](std::size_t, int, I) -> N { return N(0); };
    constexpr bool pilot = std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    N raw = 0, upper = 0;
    st::Stats stats;
    const int lim = 65536;
    const bool done = st::certify(f.s, f.q, f.plans, N(0), f.lin, f.quad,
        f.J, fee, [] { return false; }, raw, upper, stats, lim, true);
    check(done);
    check(raw == f.raw && raw == N(0));
    if constexpr (pilot) {
        check(stats.nodes > 255);
        check(stats.nodes <= std::uint64_t(lim));
        check(stats.better_q.empty());
        check(upper == f.opt && upper == f.J);
        check(std::string(stats.method) == "residual");
    } else {
        check(f.opt <= upper && upper <= f.raw);
        check(stats.nodes <= std::uint64_t(lim));
        check(std::string(stats.method) != "residual");
    }
}

int main() {
    test_full_gap_lift_margin();
    test_full_gap_multi_outside_control();
    test_full_gap_lift_interruption_work_budget();
    test_full_gap_lift_floor_before_interruption();
    test_full_gap_cash_disjunction();
    test_full_gap_moderate_cash_direct_retry();
    test_full_gap_lift_late_threat_ranking();
    test_full_gap_lift_terminal_log_capacity();
    std::cout << "full_gap_lift_checks=8\n";
}
