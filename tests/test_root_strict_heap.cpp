// Synthetic equivalence test for the lazy exact row-hull allocation helper.
// Compares against a test-only copy of the original full-edge-sort oracle.
#include "root_strict_box.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

using N = boost::multiprecision::cpp_int;
namespace st = lotsolve::root_cert::strict;

struct Choice {
    N amount = 0;
    N loss = 0;
    int shares = 0;
};

using Point = st::DenseHullPoint<Choice>;
using Hull = std::vector<Point>;
using Deltas = std::vector<std::pair<N, N>>;

void check(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}

void build_hulls(const std::vector<Deltas>& row_deltas,
                 std::vector<std::vector<Choice>>& store,
                 std::vector<Hull>& hulls) {
    const int r = int(row_deltas.size());
    store.clear();
    store.resize(r);
    hulls.clear();
    hulls.resize(r);
    for (int u = 0; u < r; ++u) {
        std::vector<Choice> cand;
        N amount = 0, loss = 0;
        cand.push_back({amount, loss});
        for (const auto& d : row_deltas[u]) {
            check(d.first > 0, "positive edge length");
            amount += d.first;
            loss += d.second;
            cand.push_back({amount, loss});
        }
        std::vector<Choice> h;
        for (const auto& c : cand) {
            while (h.size() >= 2) {
                const Choice& a = h[h.size() - 2];
                const Choice& b = h[h.size() - 1];
                N left = (b.loss - a.loss) * (c.amount - b.amount);
                N right = (c.loss - b.loss) * (b.amount - a.amount);
                if (left >= right) h.pop_back();
                else break;
            }
            h.push_back(c);
        }
        store[u] = std::move(h);
        hulls[u].reserve(store[u].size());
        for (std::size_t i = 0; i < store[u].size(); ++i)
            hulls[u].push_back(Point{int(i), &store[u][i]});
    }
}

st::DenseAllocation<N> oracle_allocate(
    const std::vector<Hull>& hulls, const std::vector<N>& a,
    const N& Lbudget, const N& Ubudget) {
    const int r = int(hulls.size());
    struct Edge {
        int row = 0, left = 0, right = 0;
        N dm = 0, dd = 0, num = 0;
    };
    std::vector<Edge> edges;
    for (int u = 0; u < r; ++u) {
        for (int p = 0; p + 1 < int(hulls[u].size()); ++p) {
            Edge e;
            e.row = u;
            e.left = p;
            e.right = p + 1;
            e.dm = hulls[u][p + 1].c->amount - hulls[u][p].c->amount;
            e.dd = hulls[u][p + 1].c->loss - hulls[u][p].c->loss;
            e.num = a[u] * e.dm + e.dd;
            edges.push_back(std::move(e));
        }
    }
    std::sort(edges.begin(), edges.end(),
              [](const Edge& x, const Edge& y) {
                  N lhs = x.num * y.dm;
                  N rhs = y.num * x.dm;
                  if (lhs != rhs) return lhs < rhs;
                  if (x.row != y.row) return x.row < y.row;
                  return x.left < y.left;
              });
    N totalMin = 0;
    for (int u = 0; u < r; ++u)
        totalMin += hulls[u][0].c->amount;
    std::vector<int> pos(r, 0);
    N total = totalMin;
    for (const auto& e : edges) {
        if (!(e.num < 0)) break;
        total += e.dm;
        pos[e.row] = e.right;
    }
    st::DenseAllocation<N> al;
    al.z.assign(r, N(0));
    al.hp.assign(r, 0);
    al.frac_row = -1;
    al.frac_left = al.frac_right = 0;
    if (!(total < Lbudget) && !(Ubudget < total)) {
        al.pn = 0;
        al.pd = 1;
        al.hp = pos;
        for (int u = 0; u < r; ++u)
            al.z[u] = hulls[u][pos[u]].c->amount;
        return al;
    }
    const N target = (total < Lbudget) ? Lbudget : Ubudget;
    std::fill(pos.begin(), pos.end(), 0);
    total = totalMin;
    N pn = 0, pd = 1, frac_z = 0;
    int frac_row = -1, frac_left = 0, frac_right = 0;
    bool set_p = false;
    for (const auto& e : edges) {
        if (total + e.dm <= target) {
            total += e.dm;
            pos[e.row] = e.right;
            pn = -e.num;
            pd = e.dm;
            set_p = true;
            if (total == target) break;
        } else {
            N need = target - total;
            if (need > 0) {
                frac_row = e.row;
                frac_z = hulls[e.row][e.left].c->amount + need;
                frac_left = e.left;
                frac_right = e.right;
            }
            pn = -e.num;
            pd = e.dm;
            set_p = true;
            break;
        }
    }
    if (!set_p) {
        pn = 0;
        pd = 1;
    }
    al.pn = pn;
    al.pd = pd;
    al.frac_row = frac_row;
    al.frac_left = frac_left;
    al.frac_right = frac_right;
    al.hp = pos;
    al.z.assign(r, N(0));
    for (int u = 0; u < r; ++u)
        al.z[u] = (u == frac_row) ? frac_z : hulls[u][pos[u]].c->amount;
    return al;
}

bool equal_alloc(const st::DenseAllocation<N>& x,
                 const st::DenseAllocation<N>& y) {
    return x.z == y.z && x.hp == y.hp &&
           x.frac_row == y.frac_row &&
           x.frac_left == y.frac_left &&
           x.frac_right == y.frac_right &&
           x.pn == y.pn && x.pd == y.pd;
}

N oracle_support_sum(const std::vector<Hull>& hulls, const std::vector<N>& a,
                     const N& pn, const N& pd) {
    N sum = 0;
    for (std::size_t u = 0; u < hulls.size(); ++u) {
        const auto& hv = hulls[u];
        const N coef = a[u] * pd + pn;
        N best = hv[0].c->loss * pd + coef * hv[0].c->amount;
        for (std::size_t p = 1; p < hv.size(); ++p) {
            const N val = hv[p].c->loss * pd + coef * hv[p].c->amount;
            if (val < best) best = val;
        }
        sum += best;
    }
    return sum;
}

int checks = 0;

void expect_case(const std::vector<Hull>& hulls, const std::vector<N>& a,
                 const N& Lbudget, const N& Ubudget) {
    auto want = oracle_allocate(hulls, a, Lbudget, Ubudget);
    st::DenseAllocation<N> got;
    auto poll = []() { return false; };
    const bool ok =
        st::dense_allocate_hulls(hulls, a, Lbudget, Ubudget, got, poll);
    check(ok, "helper returned false without cancellation");
    check(equal_alloc(got, want), "helper differs from full-sort oracle");
    for (const auto* al : {&want, &got}) {
        N support = 0;
        check(st::dense_support_sum(hulls, a, al->pn, al->pd, al->hp,
                                    support, poll),
              "support sum helper failed without cancellation");
        check(support == oracle_support_sum(hulls, a, al->pn, al->pd),
              "support sum differs from full per-row scan");
    }
    ++checks;
}

void exercise_hulls(const std::vector<Hull>& hulls,
                    const std::vector<N>& a,
                    const std::vector<N>& extra_targets) {
    N lo = 0, hi = 0;
    for (const auto& h : hulls) {
        lo += h.front().c->amount;
        hi += h.back().c->amount;
    }
    // Unrestricted negative-prefix allocation.
    expect_case(hulls, a, lo - N(1000), hi + N(1000));
    // Outside-domain fallbacks, including the empty-edge singleton row case.
    expect_case(hulls, a, lo - N(5), lo - N(5));
    expect_case(hulls, a, hi + N(5), hi + N(5));
    expect_case(hulls, a, lo - N(5), lo - N(5) + N(2));

    auto one = [&](const N& t) {
        expect_case(hulls, a, t, t);
        expect_case(hulls, a, t - N(1), t + N(1));
    };
    const N range = hi - lo;
    if (range <= 28) {
        for (N t = lo; t <= hi; ++t) one(t);
    } else {
        one(lo);
        one(lo + 1);
        one(lo + range / 3);
        one(lo + range / 2);
        one(hi - 1);
        one(hi);
    }
    for (const auto& t : extra_targets) one(t);
}

void run_fixture(const std::vector<Deltas>& rows, const std::vector<N>& a,
                 const std::vector<N>& extra_targets = {}) {
    std::vector<std::vector<Choice>> store;
    std::vector<Hull> hulls;
    build_hulls(rows, store, hulls);
    exercise_hulls(hulls, a, extra_targets);
}

void test_explicit_mixed() {
    std::vector<Deltas> rows = {
        {{N(2), N(-4)}, {N(2), N(0)}, {N(2), N(6)}},
        {{N(1), N(-1)}, {N(3), N(0)}, {N(1), N(2)}},
        {},
        {{N(4), N(-8)}, {N(4), N(-4)}, {N(4), N(4)}},
        {{N(2), N(-3)}, {N(2), N(-1)}, {N(3), N(5)}},
        {{N(3), N(-5)}, {N(2), N(0)}, {N(4), N(7)}},
    };
    run_fixture(rows, {N(0), N(1), N(-3), N(2), N(-2), N(1)});
    run_fixture(rows, {N(-3), N(2), N(0), N(0), N(-1), N(2)});
    // All singleton rows (empty edge list): unrestricted and fallback paths.
    run_fixture({{}, {}, {}}, {N(-4), N(0), N(7)});
    run_fixture({{}}, {N(3)});
}

void test_equal_slopes_ties() {
    std::vector<Deltas> rows = {
        {{N(2), N(-2)}, {N(1), N(1)}, {N(2), N(8)}},   // slopes -1, 1, 4
        {{N(3), N(3)}, {N(1), N(2)}},                  // slopes 1, 2
        {{N(1), N(-2)}, {N(4), N(4)}, {N(1), N(3)}},   // slopes -2, 1, 3
        {},
    };
    // Equal slope 1 appears in rows 0 (left 1), 1 (left 0), 2 (left 1).
    run_fixture(rows, {N(0), N(0), N(0), N(0)});
    // Shift all rows equally: adjusted slopes still tie.
    run_fixture(rows, {N(-1), N(-1), N(-1), N(-1)});
    // Signed crossover across zero.
    run_fixture(rows, {N(-1), N(2), N(-2), N(1)});
}

void test_seeded_monotone() {
    std::mt19937_64 rng(0x51A7E5ULL);
    for (int it = 0; it < 16; ++it) {
        const int r = 1 + int(rng() % 4);
        std::vector<Deltas> rows(r);
        std::vector<N> a(r);
        for (int u = 0; u < r; ++u) {
            const int ne = int(rng() % 4);
            const long long den = 1 + (long long)(rng() % 5);
            long long num = -6 + (long long)(rng() % 5);
            rows[u].reserve(ne);
            for (int e = 0; e < ne; ++e) {
                num += 1 + (long long)(rng() % 3);
                rows[u].push_back({N(den), N(num)});
            }
            a[u] = N((long long)(rng() % 13) - 6);
        }
        run_fixture(rows, a);
    }
}

void test_big_near_equal_slopes() {
    const N base = N(1) << 200;
    std::vector<Deltas> rows = {
        {{base, N(2) * base + 1}, {base, N(2) * base + 3}},
        {{N(2) * base, N(4) * base + 2},
         {base, N(2) * base + 5}},
        {{base, N(2) * base + 2},
         {N(3) * base, N(6) * base + 9}},
    };
    std::vector<N> extra;
    for (int k = 0; k <= 10; ++k) {
        extra.push_back(N(k) * base);
        extra.push_back(N(k) * base + N(1));
    }
    run_fixture(rows, {-N(2), -N(2), -N(2)}, extra);
    run_fixture(rows, {-N(3), -N(2), -N(3)}, extra);
    run_fixture(rows, {-N(2), -N(3), N(1)}, extra);
}

struct CountingPoll {
    std::size_t limit = 0;
    std::size_t calls = 0;
    bool operator()() {
        const std::size_t at = calls++;
        return at >= limit;
    }
};

void test_cancellation() {
    std::vector<Deltas> rows = {
        {{N(2), N(-4)}, {N(2), N(0)}, {N(2), N(6)}},
        {{N(1), N(-1)}, {N(3), N(0)}, {N(1), N(2)}},
        {{N(4), N(-8)}, {N(4), N(-4)}, {N(4), N(4)}},
    };
    std::vector<std::vector<Choice>> store;
    std::vector<Hull> hulls;
    build_hulls(rows, store, hulls);
    std::vector<N> a = {N(-1), N(0), N(1)};
    const N lo = 0;
    const N hi = N(6) + N(5) + N(12);
    const N Lbudget = lo + N(7);
    const N Ubudget = lo + N(7);

    std::size_t total = 0;
    {
        CountingPoll p;
        p.limit = std::numeric_limits<std::size_t>::max();
        st::DenseAllocation<N> out;
        const bool ok =
            st::dense_allocate_hulls(hulls, a, Lbudget, Ubudget, out, p);
        check(ok, "baseline poll run failed");
        total = p.calls;
        check(total > 0, "helper did not poll");
    }
    const auto want = oracle_allocate(hulls, a, Lbudget, Ubudget);
    st::DenseAllocation<N> sentinel;
    sentinel.z = {N(777), N(778), N(779)};
    sentinel.hp = {9, 8, 7};
    sentinel.frac_row = 5;
    sentinel.frac_left = 6;
    sentinel.frac_right = 7;
    sentinel.pn = N(11);
    sentinel.pd = N(13);
    for (std::size_t lim = 0; lim <= total; ++lim) {
        CountingPoll p;
        p.limit = lim;
        st::DenseAllocation<N> got = sentinel;
        const bool ok =
            st::dense_allocate_hulls(hulls, a, Lbudget, Ubudget, got, p);
        if (lim < total) {
            check(!ok, "cancellation was not propagated");
            check(equal_alloc(got, sentinel),
                  "partial allocation written on cancellation");
        } else {
            check(ok, "non-cancelled poll run failed");
            check(equal_alloc(got, want),
                  "post-cancellation run differed from oracle");
        }
    }
    const N want_support = oracle_support_sum(hulls, a, want.pn, want.pd);
    std::size_t support_total = 0;
    {
        CountingPoll p;
        p.limit = std::numeric_limits<std::size_t>::max();
        N out = 0;
        check(st::dense_support_sum(hulls, a, want.pn, want.pd, want.hp,
                                    out, p),
              "baseline support poll run failed");
        support_total = p.calls;
        check(support_total > 0, "support helper did not poll");
        check(out == want_support, "support helper baseline mismatch");
    }
    for (std::size_t lim = 0; lim <= support_total; ++lim) {
        CountingPoll p;
        p.limit = lim;
        N out = want_support + N(12345);
        const bool ok = st::dense_support_sum(
            hulls, a, want.pn, want.pd, want.hp, out, p);
        if (lim < support_total) {
            check(!ok, "support cancellation was not propagated");
            check(out == want_support + N(12345),
                  "partial support sum written on cancellation");
        } else {
            check(ok, "non-cancelled support poll run failed");
            check(out == want_support,
                  "post-cancellation support sum differed from oracle");
        }
    }
    (void)hi;
}

void test_dense_core_signed_offdiag_oracle() {
    const int r = 8;
    const int a[8] = {1, 1, -1, 1, -1, 2, -2, 1};
    const N K = 2;
    struct Scale {
        N C = 1, LI = 3, MPI = 2, MMI = 1, lo = 3, hi = 6;
    } s;
    struct Row {
        std::size_t id = 0;
        std::vector<Choice> choices;
    };
    struct Stats {
        std::uint64_t nodes = 0;
        std::vector<int> better_q;
    };
    std::vector<Row> rows(r);
    for (int u = 0; u < r; ++u) {
        rows[u].id = std::size_t(u);
        Choice c0, c1;
        c0.amount = 0; c0.loss = u + 1; c0.shares = 0;
        c1.amount = 1; c1.loss = 0; c1.shares = 1;
        rows[u].choices.push_back(c0);
        rows[u].choices.push_back(c1);
    }
    std::vector<N> cross(r), gram(std::size_t(r * r), N(0));
    for (int u = 0; u < r; ++u) {
        cross[u] = -N(2) * K * N(a[u]);
        gram[std::size_t(u * r + u)] = N(a[u]) * N(a[u]);
        for (int v = 0; v < u; ++v)
            gram[std::size_t(u * r + v)] = N(2) * N(a[u]) * N(a[v]);
    }
    const N fixedRisk = K * K;
    auto eval = [&](const std::vector<int>& sel) -> N {
        N money = 0, loss = 0;
        for (int u = 0; u < r; ++u) {
            money += N(sel[u]);
            loss += rows[u].choices[std::size_t(sel[u])].loss;
        }
        if (money < s.lo || money > s.hi) return N(-1);
        N base = (s.MPI * (s.hi - money) + s.MMI * (money - s.lo)) * s.C;
        N risk = fixedRisk;
        for (int u = 0; u < r; ++u) {
            if (sel[u] == 0) continue;
            N term = cross[u] + gram[std::size_t(u * r + u)] * N(sel[u]);
            for (int v = 0; v < u; ++v)
                if (sel[v] != 0) term += gram[std::size_t(u * r + v)] * N(sel[v]);
            risk += N(sel[u]) * term;
        }
        check(risk >= 0, "signed off-diagonal risk lost PSD");
        return base + loss + s.LI * risk;
    };
    N oracle = -1;
    std::vector<int> sel(r, 0), incumbent(r, 0);
    for (int mask = 0; mask < (1 << r); ++mask) {
        for (int u = 0; u < r; ++u) sel[u] = (mask >> u) & 1;
        const N val = eval(sel);
        if (val >= 0 && (oracle < 0 || val < oracle)) oracle = val;
    }
    check(oracle > 0, "signed off-diagonal oracle missing optimum");
    Stats stats;
    auto stop = []() { return false; };
    auto res = st::dense_box_core<N>(
        s, incumbent, rows, N(0), fixedRisk, cross, gram, N(1000000),
        stats, 65536, stop);
    check(res.status == st::DenseBoxStatus::Exhausted,
          "signed off-diagonal dense core not exhausted");
    check(res.threshold == oracle,
          "signed off-diagonal dense core differs from exact oracle");
    check(stats.better_q.size() == std::size_t(r), "missing dense core witness");
    check(eval(stats.better_q) == oracle, "dense core witness not optimal");
}

void test_dense_gram_cancellation() {
    const std::vector<N> x(4, N(0));
    const std::vector<N> gram(16, N(0));
    std::vector<N> out(4);
    CountingPoll poll;
    poll.limit = 5; // Four row polls alone cannot reach the stop.
    check(!st::dense_gram_twice(gram, x, out, poll),
          "zero Gram entries bypassed cancellation");
    check(poll.calls == 6, "Gram product continued polling after stop");
}

int main() {
    test_explicit_mixed();
    test_equal_slopes_ties();
    test_seeded_monotone();
    test_big_near_equal_slopes();
    test_cancellation();
    test_dense_core_signed_offdiag_oracle();
    test_dense_gram_cancellation();
    std::cout << "root_strict_heap ok cases=" << checks << '\n';
    return 0;
}
