#pragma once
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <type_traits>
#include <limits>
#include <vector>
#include "root_strict_box.hpp"

namespace lotsolve::root_cert::strict {

// All N values are arbitrary precision signed integers with the same score
// denominator as compute_point. Amounts use scaled.A's decimal unit.
struct Stats {
    bool timed_out = false;
    std::uint64_t priced = 0, active = 0, nodes = 0;
    const char* method = "root";
    std::vector<std::int64_t> better_q;
};

// Invoke visit(target, amount, score). With a monotone fee schedule, a
// decreasing uncharged polynomial guarantees the entire rest of that leg
// cannot beat this non-incumbent state. Never merge different directions.
template<class N, class Plan, class Fee, class Visitor, class Stop>
bool scan_row(const Plan& p, std::int64_t q, const N& price, const N& linear,
              const N& quad, const N& eta, const N& fee_scale, Fee fee,
              bool tail, Visitor visit, Stop stop, Stats& stats) {
    if (price <= 0 || quad < 0 || eta < 0 || fee_scale <= 0)
        throw std::logic_error("bad exact scan coefficient");
    std::uint64_t covered = 0;
    const N prior = price * p.prior;
    auto run = [&](int sign, std::int64_t first, std::int64_t inc,
                   std::uint64_t count) {
        if (!count) return true;
        std::int64_t trade = first;
        const N h = price * (sign * inc);
        N m = prior + price * (sign * first);
        N poly = linear*m - quad*m*m - eta*price*first;
        // P(m+h)-P(m), then the constant second difference, on this leg.
        N step = 0, second = 0;
        if (count > 1) {
            step = (linear-quad*(2*m+h))*h - eta*price*inc;
            second = -2*quad*h*h;
        }
        for (std::uint64_t j=0; j<count; ++j) {
            if ((stats.priced & 255U)==0 && stop()) return false;
            const std::int64_t target = p.prior + sign*trade;
            N score = poly;
            if (trade > 0) score -= fee(sign>0 ? 0 : 1,trade)*fee_scale;
            ++stats.priced;
            ++covered;
            if (!visit(target,m,score)) return false;
            if (j+1==count) break;
            if (tail && target!=q && step<=0) {
                covered += count-j-1;
                break;
            }
            m += h;
            poly += step;
            step += second;
            trade += inc;
        }
        return true;
    };
    if (!run(1,0,0,1) ||
        !run(-1,p.reg_first,p.sell_inc,p.reg_count) ||
        !run(-1,p.small_amount,0,p.small_amount!=0) ||
        !run(-1,p.odd_amount,0,p.odd_amount!=0 && p.odd_amount!=p.small_amount) ||
        !run(-1,p.odd_first_lot,p.sell_inc,p.odd_lots_count) ||
        !run(1,p.buy_first,p.buy_inc,p.buy_count)) return false;
    if (covered!=p.row_count) throw std::logic_error("strict row count mismatch");
    return true;
}

template<class N> struct Maxima {
    bool any=false, other=false;
    N best=0, alt=0;
    void add(bool different, const N& score) {
        if (!any || score>best) { best=score; any=true; }
        if (different && (!other || score>alt)) { alt=score; other=true; }
    }
};

using Small = std::int64_t;
template<class N> Small narrow(const N& a) {
    // Called only for values checked to fit. GMP used only by the local test.
    if constexpr (requires { a.get_si(); }) {
        static_assert(sizeof(decltype(a.get_si()))>=sizeof(Small));
        return a.get_si();
    } else return static_cast<Small>(a);
}
template<class N> struct Choice {
    N amount, loss;
    Small shares, cash=0, cost=0;
};
template<class N> struct Active {
    std::size_t id;
    std::vector<Choice<N>> choices;
};

namespace detail {

constexpr std::size_t kLargeRank = 16;
constexpr std::uint64_t kLargeRescanLimit = 2000000;
constexpr std::size_t kLargeChoiceLimit = 100000;
constexpr std::size_t kLargeDeviationLimit = 500000;
constexpr std::uint64_t kLargeNodeCap = 65536;
constexpr std::size_t kLargeSortRun = 32;

// Bounded bottom-up merge sort: short sorted runs, then incremental merges
// buffering only the smaller run. Cancellation leaves the vector unordered,
// so callers must return immediately and never use partial ordering.
template<class T, class Less, class Stop>
bool cancellable_sort(std::vector<T>& v, Less less, Stop stop) {
    const std::size_t n = v.size();
    if (n > std::numeric_limits<std::size_t>::max() / 2) return false;
    std::uint64_t ops = 0;
    auto poll = [&]() -> bool {
        if ((ops++ & 63U) == 0 && stop()) return false;
        return true;
    };
    if (!poll()) return false;
    if (n <= 1) return true;
    const std::size_t max_buffer = n / 2;
    std::vector<T> buf;
    if (max_buffer > buf.max_size()) return false;
    buf.reserve(max_buffer);
    for (std::size_t start = 0; start < n; start += kLargeSortRun) {
        const std::size_t end =
            start + std::min(kLargeSortRun, n - start);
        for (std::size_t i = start + 1; i < end; ++i) {
            if (!poll()) return false;
            if (!less(v[i], v[i - 1])) continue;
            T cur = std::move(v[i]);
            std::size_t j = i;
            while (j > start) {
                if (!poll()) return false;
                if (!less(cur, v[j - 1])) break;
                v[j] = std::move(v[j - 1]);
                --j;
            }
            v[j] = std::move(cur);
        }
    }
    for (std::size_t width = kLargeSortRun; width < n; ) {
        for (std::size_t base = 0; base < n; base += 2 * width) {
            if (!poll()) return false;
            const std::size_t mid = std::min(base + width, n);
            const std::size_t end = std::min(mid + width, n);
            if (mid >= end) continue;
            const std::size_t left_len = mid - base;
            const std::size_t right_len = end - mid;
            if (left_len <= right_len) {
                for (std::size_t i = 0; i < left_len; ++i) {
                    if (!poll()) return false;
                    if (i == buf.size())
                        buf.emplace_back(std::move(v[base + i]));
                    else
                        buf[i] = std::move(v[base + i]);
                }
                std::size_t i = 0, j = mid, k = base;
                while (i < left_len && j < end) {
                    if (!poll()) return false;
                    if (less(v[j], buf[i])) {
                        if (k != j) v[k] = std::move(v[j]);
                        ++j;
                        ++k;
                    } else {
                        v[k] = std::move(buf[i]);
                        ++i;
                        ++k;
                    }
                }
                while (i < left_len) {
                    if (!poll()) return false;
                    v[k] = std::move(buf[i]);
                    ++i;
                    ++k;
                }
            } else {
                for (std::size_t r = 0; r < right_len; ++r) {
                    if (!poll()) return false;
                    if (r == buf.size())
                        buf.emplace_back(std::move(v[mid + r]));
                    else
                        buf[r] = std::move(v[mid + r]);
                }
                std::size_t i = mid, j = right_len, k = end;
                while (i > base && j > 0) {
                    if (!poll()) return false;
                    if (less(buf[j - 1], v[i - 1])) {
                        --i;
                        --k;
                        if (k != i) v[k] = std::move(v[i]);
                    } else {
                        --j;
                        --k;
                        v[k] = std::move(buf[j]);
                    }
                }
                while (j > 0) {
                    if (!poll()) return false;
                    --j;
                    --k;
                    v[k] = std::move(buf[j]);
                }
            }
        }
        if (width > n / 2) break;
        width *= 2;
    }
    return true;
}

template<class N> struct LargeChoice {
    N amount, loss;
    std::int64_t shares;
};
template<class N> struct LargeCoreRow {
    std::size_t id;
    std::vector<LargeChoice<N>> choices;
};
template<class N> struct Deviation {
    N delta, loss;
    std::int64_t shares;
    std::size_t row;
};

// Stream a legal row while proving all remaining states on a leg are at or
// above the loss limit. Unlike the maxima tail shortcut this is budget-cut.
template<class N, class Plan, class Fee, class Visitor, class Stop>
bool scan_row_budget(const Plan& p, std::int64_t q, const N& price,
                     const N& linear, const N& quad, const N& eta,
                     const N& fee_scale, Fee fee, const N& best,
                     const N& limit, bool include_q, Visitor visit,
                     Stop stop, Stats& stats, std::uint64_t& remaining) {
    if (price <= 0 || quad < 0 || eta < 0 || fee_scale <= 0 || limit <= 0)
        throw std::logic_error("bad exact budget scan coefficient");
    const N prior = price * p.prior;
    auto run = [&](int sign, std::int64_t first, std::int64_t inc,
                   std::uint64_t count) -> bool {
        if (!count) return true;
        std::int64_t trade = first;
        N h = price * (sign * inc);
        N m = prior + price * (sign * first);
        N poly = linear*m - quad*m*m - eta*price*first;
        N step = 0, second = 0;
        if (count > 1) {
            N two_m_plus_h = m + m + h;
            N qterm = quad * two_m_plus_h;
            N lin_minus = linear - qterm;
            N prod = lin_minus * h;
            N eta_price = eta * price;
            N eta_inc = eta_price * inc;
            step = prod - eta_inc;
            N hh = h * h;
            N qhh = quad * hh;
            N q2 = qhh + qhh;
            second = -q2;
        }
        for (std::uint64_t j = 0; j < count; ++j) {
            if ((stats.priced & 255U) == 0 && stop()) return false;
            if (remaining == 0) return false;
            --remaining;
            const std::int64_t target = p.prior + sign * trade;
            N score = poly;
            if (trade > 0) {
                N f = fee(sign > 0 ? 0 : 1, trade);
                N fs = f * fee_scale;
                score -= fs;
            }
            ++stats.priced;
            N loss = best - score;
            if (loss < 0) throw std::logic_error("inconsistent exact budget scan");
            if (loss < limit && (include_q || target != q)) {
                if (!visit(target, m, loss)) return false;
            }
            if (j + 1 == count) break;
            if (step <= 0 && loss >= limit) break;
            m += h;
            poly += step;
            step += second;
            trade += inc;
        }
        return true;
    };
    if (!run(1, 0, 0, 1) ||
        !run(-1, p.reg_first, p.sell_inc, p.reg_count) ||
        !run(-1, p.small_amount, 0, p.small_amount != 0) ||
        !run(-1, p.odd_amount, 0,
             p.odd_amount != 0 && p.odd_amount != p.small_amount) ||
        !run(-1, p.odd_first_lot, p.sell_inc, p.odd_lots_count) ||
        !run(1, p.buy_first, p.buy_inc, p.buy_count)) return false;
    return true;
}

template<class N, class Scale, class Q, class Plans, class Fee, class Stop>
bool large_full_gap_lift(const Scale& s, const Q& q, const Plans& plans,
                         const std::vector<Maxima<N>>& maxima,
                         const std::vector<Active<N>>& activeRows,
                         const std::vector<N>& lin,
                         const std::vector<N>& quad, const N& raw,
                         const N& gap, Fee fee, Stop stop, N& upper,
                         Stats& stats, std::uint64_t node_limit,
                         std::uint64_t& remaining,
                         std::uint64_t* shared_attempts = nullptr,
                         N* fallback_loss = nullptr);

template<class N, class Scale, class Q, class Plans, class Fee, class Stop>
void large_residual_search(const Scale& s, const Q& q, const Plans& plans,
                           const std::vector<Maxima<N>>& maxima,
                           const std::vector<Active<N>>& activeRows,
                           const std::vector<N>& lin,
                           const std::vector<N>& quad, const N& raw,
                           const N& gap, Fee fee, Stop stop, N& upper,
                           Stats& stats, std::uint64_t node_limit) {
    const std::size_t n = plans.size(), k = s.VI.size();
    const std::uint64_t effective_node_limit =
        std::min(node_limit, kLargeNodeCap);
    if (stop()) return;
    std::vector<N> low;
    low.reserve(kLargeRank + 1);
    std::uint64_t poll = 0;
    for (const auto& row : activeRows) {
        if ((++poll & 255U) == 0 && stop()) return;
        const auto& x = maxima[row.id];
        if (!x.other) continue;
        N d = x.best - x.alt;
        if (low.size() < kLargeRank + 1 || d < low.back()) {
            auto it = low.begin();
            while (it != low.end() && !(d < *it)) ++it;
            low.insert(it, std::move(d));
            if (low.size() > kLargeRank + 1) low.pop_back();
        }
    }
    if (low.size() <= kLargeRank) return;
    N lr = low[kLargeRank];
    if (lr <= 0) return;
    N T;
    if (gap > lr) {
        N gapm1 = gap - 1;
        N half = gapm1 / 2;
        if (lr <= half) T = lr + lr;
        else T = gap;
    } else {
        T = gap;
    }
    if (T <= 0) return;
    N coreMax = (T - 1) / 2;

    std::vector<unsigned char> isCore(n, 0);
    std::vector<LargeCoreRow<N>> core;
    std::vector<Deviation<N>> devs;
    core.reserve(kLargeRank);
    std::size_t coreChoices = 0;
    std::uint64_t remaining = kLargeRescanLimit;
    std::uint64_t dense_work = 0;
    N lift_witness_loss = gap;
    for (const auto& row : activeRows) {
        if (stop()) return;
        const std::size_t i = row.id;
        const auto& x = maxima[i];
        if (!x.other) continue;
        N diff = x.best - x.alt;
        bool coreRow = !(coreMax < diff);
        if (!coreRow && !(diff < T)) continue;
        if (coreRow) {
            isCore[i] = 1;
            core.push_back({i, {}});
        }
        const N& price = s.price[i];
        N qAmount = price * q[i];
        auto record = [&](std::int64_t target, const N& amount,
                          const N& loss) -> bool {
            if (coreRow) {
                if (coreChoices >= kLargeChoiceLimit) return false;
                ++coreChoices;
                LargeChoice<N> c;
                c.amount = amount;
                c.loss = loss;
                c.shares = target;
                core.back().choices.push_back(std::move(c));
            } else if (target != q[i]) {
                if (devs.size() >= kLargeDeviationLimit) return false;
                Deviation<N> d;
                N dm = amount - qAmount;
                d.delta = dm;
                d.loss = loss;
                d.shares = target;
                d.row = i;
                devs.push_back(std::move(d));
            }
            return true;
        };
        auto price_fee = [&](int side, std::int64_t amount) -> N {
            return fee(i, side, amount);
        };
        if (!scan_row_budget(plans[i], q[i], s.price[i], lin[i], quad[i],
                             s.etaCoef, s.U, price_fee, x.best, T, coreRow,
                             record, stop, stats, remaining)) return;
        if (coreRow && core.back().choices.empty())
            throw std::logic_error("missing large core choice");
    }
    if (stop()) return;

    bool deferred_lift = false;
    if constexpr (box_pilot_number_v<N>) {
        const bool dense_eligible =
            core.size() >= 8 && core.size() <= 16 &&
            coreChoices >= 256 && coreChoices <= 1024;
        const bool lift_gate = (T < gap) &&
            ((activeRows.size() >= 128) ||
             (core.size() >= 4 && !dense_eligible));
        // For large non-dense shapes the narrow-T DFS is much cheaper than
        // the full-gap lift rescan. Run the narrow proof first and defer the
        // speculative full-D pass until it has not already found a winner.
        const bool defer_lift = lift_gate && !dense_eligible &&
            activeRows.size() >= 256;
        if (lift_gate && !defer_lift) {
            if (large_full_gap_lift(s, q, plans, maxima, activeRows, lin, quad,
                                    raw, gap, fee, stop, upper, stats,
                                    node_limit, remaining, &dense_work,
                                    &lift_witness_loss))
                return;
            if (stop()) return;
        } else if (defer_lift) {
            deferred_lift = true;
        }
    }

    for (auto& cr : core) {
        if (stop()) return;
        if (!cancellable_sort(cr.choices,
                              [](const auto& a, const auto& b) {
            if (a.loss != b.loss) return a.loss < b.loss;
            if (a.amount != b.amount) return a.amount < b.amount;
            return a.shares < b.shares;
        }, stop)) return;
    }
    if (stop()) return;
    if (!cancellable_sort(core, [](const auto& a, const auto& b) {
        const bool a2 = a.choices.size() > 1, b2 = b.choices.size() > 1;
        if (a2 && b2 && a.choices[1].loss != b.choices[1].loss)
            return a.choices[1].loss > b.choices[1].loss;
        if (a.choices.size() != b.choices.size())
            return a.choices.size() > b.choices.size();
        return a.id < b.id;
    }, stop)) return;
    if (stop()) return;
    if (devs.size() > 1) {
        if (!cancellable_sort(devs, [](const auto& a, const auto& b) {
            if (a.delta != b.delta) return a.delta < b.delta;
            if (a.row != b.row) return a.row < b.row;
            return a.shares < b.shares;
        }, stop)) return;
    }
    if (stop()) return;

    const std::size_t rc = core.size();
    N fixed = 0;
    std::vector<N> z(k, N(0));
    for (std::size_t j = 0; j < k; ++j) {
        N viA = s.VI[j] * s.A;
        z[j] = -viA;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if ((i & 255U) == 0 && stop()) return;
        if (isCore[i] || q[i] == 0) continue;
        N m = s.price[i] * q[i];
        fixed += m;
        for (std::size_t j = 0; j < k; ++j) {
            N term = s.BI[i * k + j] * m;
            z[j] += term;
        }
    }
    if (stop()) return;

    std::vector<N> suffixMin(rc + 1, N(0)), suffixMax(rc + 1, N(0));
    for (std::size_t u = rc; u > 0; --u) {
        if (stop()) return;
        const auto& ch = core[u - 1].choices;
        if (ch.empty()) throw std::logic_error("missing large core choice");
        N addMin = ch[0].amount, addMax = ch[0].amount;
        for (std::size_t c = 1; c < ch.size(); ++c) {
            if ((c & 255U) == 0 && stop()) return;
            const N& a = ch[c].amount;
            if (a < addMin) addMin = a;
            if (addMax < a) addMax = a;
        }
        suffixMin[u - 1] = suffixMin[u] + addMin;
        suffixMax[u - 1] = suffixMax[u] + addMax;
    }
    N dmin = 0, dmax = 0;
    if (!devs.empty()) {
        if (devs.front().delta < 0) dmin = devs.front().delta;
        if (devs.back().delta > 0) dmax = devs.back().delta;
    }

    const bool risk_active = (s.LI != 0 && k != 0);
    std::vector<N> fz0(k, N(0)), cross(rc, N(0)),
        gram(rc * rc, N(0)), fbCore(rc * k, N(0));
    N fixed_risk = 0;
    if (risk_active) {
        for (std::size_t j = 0; j < k; ++j) {
            if ((j & 15U) == 0 && stop()) return;
            N sum = 0;
            for (std::size_t l = 0; l < k; ++l) {
                N term = s.FI[j * k + l] * z[l];
                sum += term;
            }
            fz0[j] = sum;
        }
        for (std::size_t j = 0; j < k; ++j) {
            N term = z[j] * fz0[j];
            fixed_risk += term;
        }
        for (std::size_t u = 0; u < rc; ++u) {
            if (stop()) return;
            const std::size_t id = core[u].id;
            for (std::size_t j = 0; j < k; ++j) {
                if ((j & 15U) == 0 && stop()) return;
                N sum = 0;
                for (std::size_t l = 0; l < k; ++l) {
                    N term = s.FI[j * k + l] * s.BI[id * k + l];
                    sum += term;
                }
                fbCore[u * k + j] = sum;
            }
            N cval = 0;
            for (std::size_t j = 0; j < k; ++j) {
                N term = s.BI[id * k + j] * fz0[j];
                cval += term;
            }
            cross[u] = cval + cval;
            for (std::size_t v = 0; v <= u; ++v) {
                if (stop()) return;
                N g = 0;
                const std::size_t vid = core[v].id;
                for (std::size_t j = 0; j < k; ++j) {
                    N term = s.BI[vid * k + j] * fbCore[u * k + j];
                    g += term;
                }
                if (v < u) g = g + g;
                gram[u * rc + v] = g;
            }
        }
    }
    if (stop()) return;

    // Dense large-core pre-pass. It reuses the prepared core and risk
    // geometry, searches only no-deviation core portfolios, and certifies
    // globally against the outside floor B=min(T, smallest deviation loss).
    if constexpr (box_pilot_number_v<N>) {
        if (rc >= 8 && rc <= 16 && coreChoices >= 256 &&
            coreChoices <= 1024) {
            N min_dev = T;
            for (std::size_t i = 0; i < devs.size(); ++i) {
                if ((i & 255U) == 0 && stop()) return;
                if (devs[i].loss < min_dev) min_dev = devs[i].loss;
            }
            if (stop()) return;
            N local_threshold = T;
            if (lift_witness_loss < local_threshold)
                local_threshold = lift_witness_loss;
            std::vector<Active<N>> denseRows;
            denseRows.reserve(rc);
            for (const auto& cr : core) {
                Active<N> ar;
                ar.id = cr.id;
                ar.choices.reserve(cr.choices.size());
                for (const auto& c : cr.choices) {
                    Choice<N> ch;
                    ch.amount = c.amount;
                    ch.loss = c.loss;
                    ch.shares = c.shares;
                    ar.choices.push_back(std::move(ch));
                }
                denseRows.push_back(std::move(ar));
            }
            DenseCutLog<N> cut_log;
            const bool want_cuts = (T == gap && !devs.empty());
            auto res = dense_box_core<N>(
                s, q, denseRows, fixed, fixed_risk, cross, gram,
                local_threshold, stats, node_limit, stop,
                want_cuts ? &cut_log : nullptr, &dense_work);
            if (res.status != DenseBoxStatus::Exhausted) return;
            const N d = res.threshold;
            N B = T;
            if (min_dev < B) B = min_dev;
            const N L = d < B ? d : B;
            bool has_winner = d < T;
            N winner_loss = has_winner ? d : N(0);
            const N cand_upper = raw - L;
            const N old_upper = upper;
            const N new_upper = cand_upper < old_upper
                ? cand_upper : old_upper;
            const bool winner_match =
                (d < T && new_upper == raw - d) ||
                (new_upper == raw - gap);
            if (new_upper < old_upper) {
                upper = new_upper;
                stats.method = winner_match ? "residual" : "margin";
            } else if (new_upper == old_upper && winner_match) {
                stats.method = "residual";
            }

            // T==gap dense path: reuse the no-deviation terminal partition
            // as an exact screening certificate for one outside deviation,
            // then conditionally solve the remaining low-loss survivors.
            if (T == gap && !devs.empty() && L < T && min_dev < d) {
                if (stop()) return;
                std::vector<unsigned char> rowSeen(n, 0);
                std::size_t dev_rows = 0;
                for (std::size_t i = 0; i < devs.size(); ++i) {
                    if ((i & 255U) == 0 && stop()) return;
                    const std::size_t row = devs[i].row;
                    if (!rowSeen[row]) {
                        rowSeen[row] = 1;
                        ++dev_rows;
                    }
                }
                const bool risk_on = (s.LI != 0 && k != 0);
                const N budget_delta = (s.MMI - s.MPI) * s.C;
                const std::vector<DenseCutRecord<N>>& cuts =
                    cut_log.cuts;
                const std::vector<DenseCashRecord<N>>& cash =
                    cut_log.cash;
                const bool cuts_valid = want_cuts && !cut_log.overflow &&
                    (!cuts.empty() || !cash.empty());

                std::vector<N> cutVec;
                std::vector<std::vector<N>> cutDot;
                std::vector<std::vector<unsigned char>> cutDotReady;
                bool use_dot_cache = false;
                if (cuts_valid && risk_on) {
                    const std::size_t nc = cuts.size();
                    cutVec.assign(nc * k, N(0));
                    for (std::size_t ci = 0; ci < nc; ++ci) {
                        if (stop()) return;
                        const auto& anchor = cuts[ci].anchor;
                        if (anchor.size() != rc) {
                            // Incomplete metadata: do not screen with it.
                            cutVec.clear();
                            break;
                        }
                        for (std::size_t j = 0; j < k; ++j) {
                            if ((j & 15U) == 0 && stop()) return;
                            N sum = fz0[j];
                            for (std::size_t u = 0; u < rc; ++u) {
                                N term = anchor[u] * fbCore[u * k + j];
                                sum += term;
                            }
                            cutVec[ci * k + j] = std::move(sum);
                        }
                    }
                    if (nc > 0 && cutVec.size() == nc * k &&
                        nc <= 128 && n <= 200000 / nc) {
                        use_dot_cache = true;
                        cutDot.assign(nc, std::vector<N>(n, N(0)));
                        cutDotReady.assign(
                            nc, std::vector<unsigned char>(n, 0));
                    } else {
                        cutVec.clear();
                    }
                }

                bool aborted = false;
                std::uint64_t screen_polls = 0;
                auto screen_dev = [&](const Deviation<N>& dv,
                                      const N& target) -> bool {
                    if (!cuts_valid) return false;
                    const N& h = dv.delta;
                    for (std::size_t ci = 0; ci < cash.size(); ++ci) {
                        if ((screen_polls++ & 255U) == 0 && stop()) {
                            aborted = true;
                            return false;
                        }
                        const N mn = cash[ci].minMoney + h;
                        const N mx = cash[ci].maxMoney + h;
                        if (!(mx < s.lo || mn > s.hi)) return false;
                    }
                    for (std::size_t ci = 0; ci < cuts.size(); ++ci) {
                        if ((screen_polls++ & 255U) == 0 && stop()) {
                            aborted = true;
                            return false;
                        }
                        const auto& cut = cuts[ci];
                        const N mn = cut.minMoney + h;
                        const N mx = cut.maxMoney + h;
                        if (mx < s.lo || mn > s.hi) continue;
                        N dot = 0;
                        if (risk_on) {
                            if (use_dot_cache) {
                                if (!cutDotReady[ci][dv.row]) {
                                    if (stop()) {
                                        aborted = true;
                                        return false;
                                    }
                                    N sum = 0;
                                    for (std::size_t j = 0; j < k; ++j) {
                                        N term = s.BI[dv.row * k + j] *
                                            cutVec[ci * k + j];
                                        sum += term;
                                    }
                                    cutDot[ci][dv.row] = std::move(sum);
                                    cutDotReady[ci][dv.row] = 1;
                                }
                                dot = cutDot[ci][dv.row];
                            } else if (cutVec.size() ==
                                       cuts.size() * k) {
                                for (std::size_t j = 0; j < k; ++j) {
                                    N term = s.BI[dv.row * k + j] *
                                        cutVec[ci * k + j];
                                    dot += term;
                                }
                            } else {
                                // Missing precomputation: unresolved.
                                return false;
                            }
                        }
                        N extra = budget_delta * cut.pd + cut.pn;
                        if (risk_on) {
                            N two = N(2) * s.LI * cut.pd * dot;
                            extra += two;
                        }
                        N num = cut.lbn + dv.loss * cut.pd + h * extra;
                        const N floor_num = dv.loss * cut.pd;
                        if (num < floor_num) num = floor_num;
                        if (num < target * cut.pd) return false;
                    }
                    return true;
                };

                std::vector<N> rowDot0(risk_on ? n : 0, N(0));
                std::vector<N> rowSelf(risk_on ? n : 0, N(0));
                std::vector<unsigned char> rowRiskReady(
                    risk_on ? n : 0, 0);
                std::vector<N> crossShift(rc, N(0));
                auto get_row_risk = [&](std::size_t row, N& dot0,
                                        N& selfv) -> bool {
                    if (rowRiskReady[row]) {
                        dot0 = rowDot0[row];
                        selfv = rowSelf[row];
                        return true;
                    }
                    if (stop()) return false;
                    N d0 = 0;
                    for (std::size_t j = 0; j < k; ++j) {
                        if ((j & 15U) == 0 && stop()) return false;
                        N term = s.BI[row * k + j] * fz0[j];
                        d0 += term;
                    }
                    N self = 0;
                    for (std::size_t j = 0; j < k; ++j) {
                        if ((j & 15U) == 0 && stop()) return false;
                        N fb = 0;
                        for (std::size_t l = 0; l < k; ++l) {
                            if ((l & 15U) == 0 && stop()) return false;
                            N term = s.FI[j * k + l] *
                                s.BI[row * k + l];
                            fb += term;
                        }
                        N term = s.BI[row * k + j] * fb;
                        self += term;
                    }
                    rowDot0[row] = d0;
                    rowSelf[row] = self;
                    rowRiskReady[row] = 1;
                    dot0 = d0;
                    selfv = self;
                    return true;
                };
                auto apply_multi = [&](N v) -> N {
                    if (dev_rows >= 2) {
                        N two = min_dev + min_dev;
                        if (two < v) v = two;
                    }
                    return v;
                };

                N best = d;
                N certified_floor = apply_multi(L);
                bool complete = true;
                std::vector<std::size_t> order;
                order.reserve(devs.size());
                for (std::size_t i = 0; i < devs.size(); ++i) {
                    if ((i & 255U) == 0 && stop()) {
                        aborted = true;
                        break;
                    }
                    if (!(devs[i].loss < best)) continue;
                    if (screen_dev(devs[i], best)) {
                        if (aborted) break;
                        continue;
                    }
                    if (aborted) break;
                    order.push_back(i);
                }
                if (aborted) complete = false;
                if (complete && order.size() > 1) {
                    if (!cancellable_sort(order,
                            [&](std::size_t a, std::size_t b) {
                        if (devs[a].loss != devs[b].loss)
                            return devs[a].loss < devs[b].loss;
                        if (devs[a].delta != devs[b].delta)
                            return devs[a].delta < devs[b].delta;
                        if (devs[a].row != devs[b].row)
                            return devs[a].row < devs[b].row;
                        return devs[a].shares < devs[b].shares;
                    }, stop)) {
                        complete = false;
                        order.clear();
                    }
                }
                if (complete)
                for (std::size_t pos = 0; pos < order.size(); ++pos) {
                    if (stop()) {
                        complete = false;
                        break;
                    }
                    const auto& dv = devs[order[pos]];
                    N cur_floor = best < dv.loss ? best : dv.loss;
                    cur_floor = apply_multi(cur_floor);
                    if (cur_floor > certified_floor)
                        certified_floor = cur_floor;
                    if (!(dv.loss < best)) break;
                    if (screen_dev(dv, best)) {
                        if (aborted) {
                            complete = false;
                            break;
                        }
                        continue;
                    }
                    if (aborted) {
                        complete = false;
                        break;
                    }
                    N thr = best - dv.loss;
                    if (!(thr > 0)) break;
                    const std::size_t row = dv.row;
                    N fixed_shift = fixed + dv.delta;
                    N risk_shift = fixed_risk;
                    const std::vector<N>* cross_ptr = &cross;
                    if (risk_on && dv.delta != 0) {
                        N d0 = 0, selfv = 0;
                        if (!get_row_risk(row, d0, selfv)) {
                            aborted = true;
                            complete = false;
                            break;
                        }
                        risk_shift = fixed_risk +
                            N(2) * dv.delta * d0 +
                            dv.delta * dv.delta * selfv;
                        bool row_ok = true;
                        for (std::size_t u = 0; u < rc; ++u) {
                            if (stop()) {
                                row_ok = false;
                                break;
                            }
                            N dbu = 0;
                            for (std::size_t j = 0; j < k; ++j) {
                                N term = s.BI[row * k + j] *
                                    fbCore[u * k + j];
                                dbu += term;
                            }
                            crossShift[u] = cross[u] +
                                N(2) * dv.delta * dbu;
                        }
                        if (!row_ok) {
                            aborted = true;
                            complete = false;
                            break;
                        }
                        cross_ptr = &crossShift;
                    }
                    auto res2 = dense_box_core<N>(
                        s, q, denseRows, fixed_shift, risk_shift,
                        *cross_ptr, gram, thr, stats, node_limit, stop,
                        nullptr, &dense_work);
                    const bool improved = res2.threshold < thr;
                    if (improved) {
                        N newbest = dv.loss + res2.threshold;
                        if (newbest < best) best = newbest;
                        has_winner = true;
                        winner_loss = best;
                        if (!stats.better_q.empty())
                            stats.better_q[dv.row] = dv.shares;
                    }
                    if (res2.status != DenseBoxStatus::Exhausted ||
                        stop()) {
                        complete = false;
                        break;
                    }
                }
                if (complete) {
                    N full = apply_multi(best);
                    if (full > certified_floor)
                        certified_floor = full;
                }
                if (certified_floor > L) {
                    const N cand = raw - certified_floor;
                    const bool wmatch = complete &&
                        ((certified_floor == gap) ||
                         (has_winner &&
                          winner_loss == certified_floor));
                    if (cand < upper) {
                        upper = cand;
                        stats.method = wmatch ? "residual" : "margin";
                    } else if (cand == upper && wmatch) {
                        stats.method = "residual";
                    }
                }
            }
            return;
        }
    }

    const std::uint32_t kNoIndex =
        std::numeric_limits<std::uint32_t>::max();
    std::size_t base = 0;
    std::vector<std::uint32_t> seg;
    if (!devs.empty()) {
        if (devs.size() >= std::size_t(kNoIndex)) return;
        base = 1;
        while (base < devs.size()) {
            if (base > std::numeric_limits<std::size_t>::max() / 2) return;
            base <<= 1;
        }
        if (base > std::numeric_limits<std::size_t>::max() / 2) return;
        seg.assign(2 * base, kNoIndex);
        for (std::size_t i = 0; i < devs.size(); ++i) {
            if ((i & 4095U) == 0 && stop()) return;
            seg[base + i] = static_cast<std::uint32_t>(i);
        }
        for (std::size_t node = base; node-- > 1;) {
            if ((node & 4095U) == 0 && stop()) return;
            std::uint32_t l = seg[node * 2], r = seg[node * 2 + 1];
            if (l == kNoIndex) seg[node] = r;
            else if (r == kNoIndex) seg[node] = l;
            else seg[node] = devs[r].loss < devs[l].loss ? r : l;
        }
    }
    if (stop()) return;

    auto budget_cost = [&](const N& money) -> N {
        N hi_m = s.hi - money;
        N w_lo = money - s.lo;
        N a = s.MPI * hi_m;
        N b = s.MMI * w_lo;
        N sum = a + b;
        N res = sum * s.C;
        return res;
    };
    std::vector<N> selectedAmount(rc, N(0));
    std::vector<std::int64_t> selectedShares(rc, 0);
    std::vector<N> fcore(k, N(0));
    bool fcore_ready = false;
    std::vector<N> selfCache(risk_active ? n : 0, N(0));
    std::vector<unsigned char> selfReady(risk_active ? n : 0, 0);
    auto get_self = [&](std::size_t id, N& out) -> bool {
        if (selfReady[id]) {
            out = selfCache[id];
            return true;
        }
        if (stop()) return false;
        N sum = 0;
        for (std::size_t j = 0; j < k; ++j) {
            if ((j & 7U) == 0 && stop()) return false;
            N fb = 0;
            for (std::size_t l = 0; l < k; ++l) {
                N term = s.FI[j * k + l] * s.BI[id * k + l];
                fb += term;
            }
            N term = s.BI[id * k + j] * fb;
            sum += term;
        }
        selfCache[id] = sum;
        selfReady[id] = 1;
        out = sum;
        return true;
    };

    N threshold = T;
    if (lift_witness_loss < threshold)
        threshold = lift_witness_loss;
    auto consume_try = [&]() -> bool {
        if (dense_work >= 1000000) return false;
        ++dense_work;
        if ((dense_work & 255U) == 0 && stop()) return false;
        return true;
    };
    if (dense_work >= 1000000) return;
    const std::size_t npos = std::numeric_limits<std::size_t>::max();
    auto promote = [&](const N& total, std::size_t devIndex) {
        threshold = total;
        stats.better_q.assign(q.begin(), q.end());
        for (std::size_t u = 0; u < rc; ++u)
            stats.better_q[core[u].id] = selectedShares[u];
        if (devIndex != npos) {
            const auto& d = devs[devIndex];
            stats.better_q[d.row] = d.shares;
        }
    };

    auto close = [&](auto&& self, std::size_t depth, const N& money_core,
                     const N& loss_core, const N& risk_acc) -> bool {
        if (stats.nodes >= effective_node_limit ||
            ((stats.nodes & 255U) == 0 && stop())) return false;
        ++stats.nodes;
        if (!(loss_core < threshold)) return true;
        N cur_min = fixed + money_core + suffixMin[depth] + dmin;
        N cur_max = fixed + money_core + suffixMax[depth] + dmax;
        if (cur_max < s.lo || cur_min > s.hi) return true;
        if (depth == rc) {
            N W0 = fixed + money_core;
            N coreRisk = risk_active ? (fixed_risk + risk_acc) : N(0);
            if (W0 >= s.lo && W0 <= s.hi) {
                N bcost = budget_cost(W0);
                N money_base = loss_core + bcost;
                if (money_base < threshold) {
                    N total = money_base;
                    if (risk_active) {
                        if (coreRisk < 0)
                            throw std::logic_error("negative PSD remainder");
                        N rt = s.LI * coreRisk;
                        total = money_base + rt;
                    }
                    if (total < threshold) promote(total, npos);
                }
            }
            if (!devs.empty()) {
                N dlo = s.lo - W0;
                N dhi = s.hi - W0;
                if (dlo <= dhi) {
                    auto lb = std::lower_bound(devs.begin(), devs.end(), dlo,
                        [](const Deviation<N>& d, const N& v) {
                            return d.delta < v;
                        });
                    auto ub = std::upper_bound(devs.begin(), devs.end(), dhi,
                        [](const N& v, const Deviation<N>& d) {
                            return v < d.delta;
                        });
                    std::size_t l = static_cast<std::size_t>(lb - devs.begin());
                    std::size_t r = static_cast<std::size_t>(ub - devs.begin());
                    if (l < r) {
                        fcore_ready = false;
                        std::uint32_t nodes[128];
                        int nn = 0;
                        std::size_t L = l + base, R = r + base;
                        bool overflow = false;
                        while (L < R) {
                            if (L & 1) {
                                if (nn >= 128) { overflow = true; break; }
                                nodes[nn++] = static_cast<std::uint32_t>(L++);
                            }
                            if (R & 1) {
                                if (nn >= 128) { overflow = true; break; }
                                nodes[nn++] = static_cast<std::uint32_t>(--R);
                            }
                            L >>= 1;
                            R >>= 1;
                        }
                        if (overflow) return false;
                        for (int a = 1; a < nn; ++a) {
                            std::uint32_t cur = nodes[a];
                            std::uint32_t ci = seg[cur];
                            int b = a - 1;
                            while (b >= 0) {
                                std::uint32_t bi = seg[nodes[b]];
                                if (bi == kNoIndex ||
                                    (ci != kNoIndex &&
                                     devs[ci].loss < devs[bi].loss)) {
                                    nodes[b + 1] = nodes[b];
                                    --b;
                                } else break;
                            }
                            nodes[b + 1] = cur;
                        }
                        auto walk = [&](auto&& wself,
                                        std::uint32_t node) -> bool {
                            if ((dense_work & 255U) == 0 && stop())
                                return false;
                            std::uint32_t mi = seg[node];
                            if (mi == kNoIndex) return true;
                            N rem_loss = threshold - loss_core;
                            if (rem_loss <= 0) return true;
                            if (!(devs[mi].loss < rem_loss)) return true;
                            if (node >= base) {
                                if (!consume_try()) return false;
                                const std::size_t idx =
                                    static_cast<std::size_t>(mi);
                                const auto& d = devs[idx];
                                N W = W0 + d.delta;
                                if (W < s.lo || W > s.hi) return true;
                                N bcost = budget_cost(W);
                                N loss_both = loss_core + d.loss;
                                N money_base = loss_both + bcost;
                                if (!(money_base < threshold)) return true;
                                N risk = coreRisk;
                                if (risk_active) {
                                    if (!fcore_ready) {
                                        if (stop()) return false;
                                        for (std::size_t j = 0; j < k; ++j)
                                            fcore[j] = fz0[j];
                                        for (std::size_t u = 0; u < rc; ++u) {
                                            N m = selectedAmount[u];
                                            if (m == 0) continue;
                                            for (std::size_t j = 0; j < k; ++j) {
                                                N term =
                                                    fbCore[u * k + j] * m;
                                                fcore[j] += term;
                                            }
                                        }
                                        fcore_ready = true;
                                    }
                                    N dot = 0;
                                    for (std::size_t j = 0; j < k; ++j) {
                                        N term =
                                            s.BI[d.row * k + j] * fcore[j];
                                        dot += term;
                                    }
                                    N selfv = 0;
                                    if (!get_self(d.row, selfv)) return false;
                                    N two_dot = dot + dot;
                                    N dm_self = d.delta * selfv;
                                    N bracket = two_dot + dm_self;
                                    N drisk = d.delta * bracket;
                                    N nr = coreRisk + drisk;
                                    if (nr < 0)
                                        throw std::logic_error(
                                            "negative PSD remainder");
                                    risk = nr;
                                }
                                N total = money_base;
                                if (risk_active) {
                                    N rt = s.LI * risk;
                                    total = money_base + rt;
                                }
                                if (total < threshold) promote(total, idx);
                                return true;
                            }
                            std::uint32_t lc = node * 2;
                            std::uint32_t rcNode = lc + 1;
                            std::uint32_t li = seg[lc], ri = seg[rcNode];
                            bool left_first = true;
                            if (li == kNoIndex) left_first = false;
                            else if (ri != kNoIndex &&
                                     devs[ri].loss < devs[li].loss)
                                left_first = false;
                            if (left_first) {
                                if (!wself(wself, lc)) return false;
                                if (!wself(wself, rcNode)) return false;
                            } else {
                                if (!wself(wself, rcNode)) return false;
                                if (!wself(wself, lc)) return false;
                            }
                            return true;
                        };
                        for (int i = 0; i < nn; ++i) {
                            if (!walk(walk, nodes[i])) return false;
                        }
                    }
                }
            }
            return true;
        }
        const auto& cr = core[depth];
        for (const auto& c : cr.choices) {
            if (!consume_try()) return false;
            N next_loss = loss_core + c.loss;
            if (!(next_loss < threshold)) break;
            N next_money = money_core + c.amount;
            N next_risk = risk_acc;
            if (risk_active) {
                N term = cross[depth] + gram[depth * rc + depth] * c.amount;
                for (std::size_t v = 0; v < depth; ++v) {
                    N p = gram[depth * rc + v] * selectedAmount[v];
                    term += p;
                }
                N add = c.amount * term;
                next_risk = risk_acc + add;
            }
            selectedAmount[depth] = c.amount;
            selectedShares[depth] = c.shares;
            if (!self(self, depth + 1, next_money, next_loss, next_risk))
                return false;
        }
        return true;
    };

    bool finished = close(close, 0, N(0), N(0), N(0));
    if (finished && !stop()) {
        if (threshold != T) {
            N nu = raw - threshold;
            upper = nu;
            stats.method = "residual";
            return;
        } else if (T == gap) {
            N nu = raw - threshold;
            upper = nu;
            stats.method = "residual";
            return;
        } else if (deferred_lift) {
            // A complete narrow-T search with no promoted loss has no
            // residual witness. Apply the deferred full-gap lift with the
            // original gap/upper and all cumulative work counters, and never
            // publish threshold==T as an exact certificate.
            if (!stop() &&
                large_full_gap_lift(s, q, plans, maxima, activeRows, lin,
                                    quad, raw, gap, fee, stop, upper, stats,
                                    node_limit, remaining, &dense_work,
                                    &lift_witness_loss))
                return;
        }
    }
}

} // namespace detail

#include "root_strict_lift.hpp"

// Inputs are from the independent certificate path, never from the heuristic.
// A true return means the raw root bound was completed. A limited DFS keeps
// the already proven bound, regardless of any partial search. It never
// edits the input. A challenger may be used only after independent point
// evaluation. With a hard cap keep improve=false and relax the cap for proof.
template<class N, class Scale, class Q, class Rows, class Fee, class Stop>
bool certify(const Scale& s, const Q& q, const Rows& plans, const N& constant,
             const std::vector<N>& lin, const std::vector<N>& quad, const N& J,
             Fee fee, Stop stop, N& raw, N& upper, Stats& stats,
             std::uint64_t node_limit=65536, bool improve=false) {
    stats = {};
    auto expired = [&]() {
        if (stop()) stats.timed_out = true;
        return stats.timed_out;
    };
    const std::size_t n=plans.size(), k=s.VI.size();
    if (!n || q.size()!=n || lin.size()!=n || quad.size()!=n ||
        s.price.size()!=n || s.BI.size()!=n*k || s.FI.size()!=k*k ||
        s.MPI<0 || s.MMI<0 || s.LI<0 || s.C<=0 || s.lo>s.hi)
        throw std::logic_error("strict proof dimensions or signs");
    std::vector<Maxima<N>> maxima(n);
    raw=constant;
    bool any_alt=false;
    N margin=0;
    for (std::size_t i=0;i<n;++i) {
        if (expired()) return false;
        auto& x=maxima[i];
        auto price_fee=[&](int side,std::int64_t a) -> N {return fee(i,side,a);};
        auto record=[&](std::int64_t t,const N&,const N& val) {
            x.add(t!=q[i],val);
            return true;
        };
        if (!scan_row(plans[i],q[i],s.price[i],lin[i],quad[i],s.etaCoef,s.U,
                      price_fee,true,record,expired,stats)) return false;
        if (!x.any) throw std::logic_error("empty exact row");
        raw+=x.best;
        if (x.other && (!any_alt || x.best-x.alt<margin)) {
            any_alt=true;
            margin=x.best-x.alt;
        }
    }
    if (expired()) return false;
    if (raw<J) throw std::logic_error("exact root below point");
    upper=raw;
    const N gap=raw-J;
    if (gap==0) return true;
    if (!any_alt || margin>=gap) {
        upper=J;
        stats.method="exclusion";
        return true;
    }
    upper=raw-margin;
    stats.method=margin>0 ? "margin" : "root";
    std::vector<Active<N>> rows;
    for (std::size_t i=0;i<n;++i) {
        const auto& x=maxima[i];
        if (x.other && x.best-x.alt<gap) rows.push_back({i,{}});
    }
    stats.active=rows.size();
    // These are work limits, never a reason to assert exhaustion.
    if (rows.empty() || k>128 || node_limit==0) return true;
    if (rows.size()>96) {
        if (improve)
            detail::large_residual_search(s, q, plans, maxima, rows, lin, quad,
                                          raw, gap, fee, expired, upper, stats,
                                          node_limit);
        return true;
    }
    std::uint64_t rescan=0;
    for (auto& row: rows) {
        const auto i=row.id;
        if (expired() || plans[i].row_count>32768-rescan) return true;
        rescan+=plans[i].row_count;
        auto price_fee=[&](int side,std::int64_t a) -> N {return fee(i,side,a);};
        auto record=[&](std::int64_t t,const N& m,const N& val) {
            N d=maxima[i].best-val;
            if (d<0) throw std::logic_error("inconsistent exact tail");
            if (d<gap) row.choices.push_back({m,std::move(d),t});
            return true;
        };
        // Unlike the maxima pass, every surviving state must be emitted.
        if (!scan_row(plans[i],q[i],s.price[i],lin[i],quad[i],s.etaCoef,s.U,
                      price_fee,false,record,expired,stats)) return true;
        if (row.choices.empty()) throw std::logic_error("missing row maximizer");
        std::sort(row.choices.begin(),row.choices.end(),[](const auto& a,const auto& b){
            return a.loss!=b.loss ? a.loss<b.loss : a.amount<b.amount;
        });
    }
    std::sort(rows.begin(),rows.end(),[](const auto& a,const auto& b){
        if (a.choices.size()>1 && b.choices.size()>1 &&
            a.choices[1].loss!=b.choices[1].loss)
            return a.choices[1].loss>b.choices[1].loss;
        return a.choices.size()!=b.choices.size() ?
            a.choices.size()>b.choices.size() : a.id<b.id;
    });
    const std::size_t r=rows.size();
    std::vector<N> low(r+1,0), high(r+1,0);
    for (std::size_t j=r;j>0;--j) {
        const auto& ch=rows[j-1].choices;
        const auto [a,b]=std::minmax_element(ch.begin(),ch.end(),
            [](const auto& x,const auto& y){return x.amount<y.amount;});
        low[j-1]=low[j]+a->amount;
        high[j-1]=high[j]+b->amount;
    }
    // Inactive rows have the incumbent as their sole admissible state,
    // necessarily with zero loss. z=(g-v)*A*D, so LI*z'FI*z is in score units.
    N fixed=0;
    std::vector<N> z(k,0);
    for (std::size_t j=0;j<k;++j) z[j]=-s.VI[j]*s.A;
    for (std::size_t i=0;i<n;++i) {
        if ((i&255U)==0 && expired()) return true;
        if (q[i]==0 || (maxima[i].other && maxima[i].best-maxima[i].alt<gap))
            continue;
        N m=s.price[i]*q[i];
        fixed+=m;
        for (std::size_t j=0;j<k;++j) z[j]+=s.BI[i*k+j]*m;
    }
    // Precompute the exact factor quadratic on active rows. For each leaf,
    // only nonzero amounts contribute. No dense factor multiplication per leaf.
    std::vector<N> gram(r*r,0), cross(r,0), fz(k,0), fb(k,0);
    N fixed_risk=0;
    if (s.LI!=0) {
        for (std::size_t j=0;j<k;++j) {
            for (std::size_t l=0;l<k;++l) fz[j]+=s.FI[j*k+l]*z[l];
            fixed_risk+=z[j]*fz[j];
        }
        for (std::size_t u=0;u<r;++u) {
            if (expired()) return true;
            const auto i=rows[u].id;
            for (std::size_t j=0;j<k;++j) {
                fb[j]=0;
                for (std::size_t l=0;l<k;++l)
                    fb[j]+=s.FI[j*k+l]*s.BI[i*k+l];
                cross[u]+=2*s.BI[i*k+j]*fz[j];
            }
            for (std::size_t v=0;v<=u;++v) {
                for (std::size_t j=0;j<k;++j)
                    gram[u*r+v]+=s.BI[rows[v].id*k+j]*fb[j];
                if (v<u) gram[u*r+v]*=2;
            }
        }
    }
    std::vector<const Choice<N>*> selected(r);
    std::vector<std::size_t> nz;
    nz.reserve(r);
    // Lower bounds only. All exact losses are nonnegative. Floor each cost
    // in units of gap/S, ceil the threshold, and re-evaluate leaves exactly.
    // An out-of-range decimal amount disables this optional search.
    const N money_max=std::numeric_limits<Small>::max()/4;
    if (fixed<0 || fixed+high[0]>money_max || s.lo < -money_max ||
        s.hi>money_max) return true;
    constexpr Small S = Small(1) << (std::is_integral_v<N>?16:44);
    const Small lo=narrow(s.lo), hi=narrow(s.hi);
    std::vector<Small> mn(r+1),mx(r+1);
    for (std::size_t j=0;j<r;++j) {
        if (expired()) return true;
        mn[j]=narrow(low[j]); mx[j]=narrow(high[j]);
        for (auto& c:rows[j].choices) {
            c.cash=narrow(c.amount);
            c.cost=narrow(N(c.loss*S/gap));
        }
    }
    const bool plus=s.MPI>=s.MMI;
    // The smaller multiplier's constant slack is nonnegative and omitted.
    N slope=plus ? N(s.MPI-s.MMI) : N(s.MMI-s.MPI);
    slope*=s.C;
    const Small per_unit=slope>=gap ? S : narrow(N(slope*S/gap));
    N threshold=gap;
    Small ceiling=S;
    std::uint64_t tries=0;
    if (box_pilot(s, q, rows, fixed, fixed_risk, cross, gram,
                  raw, upper, threshold, stats, node_limit,
                  improve, expired))
        return true;
    auto close=[&](auto&& self,std::size_t depth,Small money,Small loss)->bool {
        if (stats.nodes>=node_limit || ((stats.nodes&255U)==0 && expired())) return false;
        ++stats.nodes;
        Small a=money+mn[depth], b=money+mx[depth];
        if (b<lo || a>hi || loss>=ceiling) return true;
        const Small slack=plus ? hi-b : a-lo;
        if (per_unit>0 && slack>0 && slack>(ceiling-1-loss)/per_unit) return true;
        if (depth==r) {
            if (expired()) return false;
            N base=(s.MPI*(s.hi-money)+s.MMI*(money-s.lo))*s.C;
            for (const auto* x:selected) base+=x->loss;
            if (base>=threshold) return true;
            N risk=fixed_risk;
            if (s.LI!=0) for (auto u:nz) {
                N term=cross[u]+gram[u*r+u]*selected[u]->amount;
                for (auto v:nz) {
                    if (v>=u) break;
                    term+=gram[u*r+v]*selected[v]->amount;
                }
                risk+=selected[u]->amount*term;
            }
            if (risk<0) throw std::logic_error("negative PSD remainder");
            N total=base+s.LI*risk;
            if (total<threshold) {
                if (!improve) return false;
                threshold=total;
                ceiling=narrow(N((threshold*S+gap-1)/gap));
                stats.better_q.assign(q.begin(),q.end());
                for (std::size_t j=0;j<r;++j)
                    stats.better_q[rows[j].id]=selected[j]->shares;
            }
            return true;
        }
        const auto& row=rows[depth];
        for (const auto& c: row.choices) {
            if (++tries>1000000 || ((tries&255U)==0 && expired())) return false;
            Small next=loss+c.cost;
            if (next>=ceiling) break;
            Small cash=money+c.cash;
            if (cash+mn[depth+1]>hi || cash+mx[depth+1]<lo) continue;
            selected[depth]=&c;
            if (c.cash!=0) nz.push_back(depth);
            if (!self(self,depth+1,cash,next)) return false;
            if (c.cash!=0) nz.pop_back();
        }
        return true;
    };
    if (close(close,0,narrow(fixed),0) && !expired()) {
        upper=raw-threshold;
        stats.method="residual";
    }
    return true;
}
} // namespace lotsolve::root_cert::strict
