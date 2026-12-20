#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace lotsolve::root_cert::strict {

template<class N>
inline constexpr bool box_pilot_number_v =
    std::numeric_limits<N>::is_specialized &&
    std::numeric_limits<N>::is_integer &&
    std::numeric_limits<N>::is_signed &&
    !std::numeric_limits<N>::is_bounded;

template<class N>
inline bool box_to_ld(const N& value, long double& out) {
    if constexpr (requires { value.template convert_to<long double>(); }) {
        out = value.template convert_to<long double>();
    } else if constexpr (requires { value.get_d(); }) {
        out = value.get_d();
    } else {
        out = static_cast<long double>(value);
    }
    return std::isfinite(out);
}

enum class DenseBoxStatus { Exhausted, Cutoff };
template<class N> struct DenseBoxResult {
    DenseBoxStatus status = DenseBoxStatus::Cutoff;
    N threshold = 0;
};
template<class N> struct DenseCutRecord {
    N lbn = 0, pn = 0, pd = 1;
    N minMoney = 0, maxMoney = 0;
    std::vector<N> anchor;
};
template<class N> struct DenseCashRecord {
    N minMoney = 0, maxMoney = 0, minCoreLoss = 0;
};
template<class N> struct DenseCutLog {
    std::vector<DenseCutRecord<N>> cuts;
    std::vector<DenseCashRecord<N>> cash;
    std::size_t cap = 128, used = 0;
    bool overflow = false;
};
template<class Choice> struct DenseHullPoint {
    int pos = 0;
    const Choice* c = nullptr;
};
template<class N> struct DenseAllocation {
    std::vector<N> z;
    std::vector<int> hp;
    int frac_row = -1, frac_left = 0, frac_right = 0;
    N pn = 0, pd = 1;
};

// Exact budget allocation over per-row lower convex hulls. Hull amounts
// strictly increase and adjusted slopes a[row] + dd/dm are nondecreasing
// within each row, so a lazy min-heap merge reproduces the original global
// edge order without materializing or sorting all edges.
template<class N, class PointT, class Poll>
bool dense_allocate_hulls(
    const std::vector<std::vector<PointT>>& hulls,
    const std::vector<N>& a, const N& Lbudget, const N& Ubudget,
    DenseAllocation<N>& al, Poll& poll) {
    const int r = int(hulls.size());
    N totalMin = N(0);
    for (int u = 0; u < r; ++u) {
        if (poll()) return false;
        totalMin += hulls[u][0].c->amount;
    }

    // Sum the strictly negative adjusted-slope prefix of every row by binary
    // search over its monotone hull edges.
    std::vector<int> pos(std::size_t(r), 0);
    N total = totalMin;
    for (int u = 0; u < r; ++u) {
        const auto& hv = hulls[u];
        const int ne = int(hv.size()) - 1;
        int lo = 0, hi = ne;
        while (lo < hi) {
            if (poll()) return false;
            const int mid = lo + (hi - lo) / 2;
            const N dm = hv[mid + 1].c->amount - hv[mid].c->amount;
            const N dd = hv[mid + 1].c->loss - hv[mid].c->loss;
            const N num = a[u] * dm + dd;
            if (num < 0) lo = mid + 1;
            else hi = mid;
        }
        if (lo > 0) {
            pos[u] = lo;
            total += hv[lo].c->amount - hv[0].c->amount;
        }
    }
    if (poll()) return false;
    if (!(total < Lbudget) && !(Ubudget < total)) {
        al.z.assign(std::size_t(r), N(0));
        al.hp = pos;
        al.frac_row = -1;
        al.frac_left = al.frac_right = 0;
        al.pn = 0;
        al.pd = 1;
        for (int u = 0; u < r; ++u)
            al.z[u] = hulls[u][pos[u]].c->amount;
        return true;
    }

    const N target = (total < Lbudget) ? Lbudget : Ubudget;
    std::fill(pos.begin(), pos.end(), 0);
    total = totalMin;
    N pn = 0, pd = 1;
    N frac_z = 0;
    int frac_row = -1, frac_left = 0, frac_right = 0;
    bool set_p = false;
    struct HeapEdge {
        int row = 0, left = 0, right = 0;
        N num = 0, dm = 0;
    };
    std::vector<HeapEdge> heap;
    heap.reserve(std::size_t(r));
    auto after = [](const HeapEdge& x, const HeapEdge& y) {
        N lhs = x.num * y.dm;
        N rhs = y.num * x.dm;
        if (lhs != rhs) return lhs > rhs;
        if (x.row != y.row) return x.row > y.row;
        return x.left > y.left;
    };
    for (int u = 0; u < r; ++u) {
        if (poll()) return false;
        const auto& hv = hulls[u];
        if (hv.size() <= 1) continue;
        const N dm = hv[1].c->amount - hv[0].c->amount;
        const N dd = hv[1].c->loss - hv[0].c->loss;
        const N num = a[u] * dm + dd;
        heap.push_back({u, 0, 1, num, dm});
        std::push_heap(heap.begin(), heap.end(), after);
    }
    while (!heap.empty()) {
        if (poll()) return false;
        std::pop_heap(heap.begin(), heap.end(), after);
        HeapEdge e = std::move(heap.back());
        heap.pop_back();
        if (total + e.dm <= target) {
            total += e.dm;
            pos[e.row] = e.right;
            pn = -e.num;
            pd = e.dm;
            set_p = true;
            if (total == target) break;
            const auto& hv = hulls[e.row];
            const int next_left = e.right;
            if (next_left + 1 < int(hv.size())) {
                const N dm = hv[next_left + 1].c->amount
                           - hv[next_left].c->amount;
                const N dd = hv[next_left + 1].c->loss
                           - hv[next_left].c->loss;
                const N num = a[e.row] * dm + dd;
                heap.push_back({e.row, next_left, next_left + 1, num, dm});
                std::push_heap(heap.begin(), heap.end(), after);
            }
        } else {
            const N need = target - total;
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
    if (poll()) return false;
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
    al.z.assign(std::size_t(r), N(0));
    for (int u = 0; u < r; ++u) {
        al.z[u] = (u == frac_row)
            ? frac_z : hulls[u][pos[u]].c->amount;
    }
    return true;
}

// Exact shifted row-support sum using the allocation's minimizer vertex in
// each dense lower hull. The caller guarantees valid convex hull geometry.
template<class N, class PointT, class Poll>
bool dense_support_sum(
    const std::vector<std::vector<PointT>>& hulls,
    const std::vector<N>& a, const N& pn, const N& pd,
    const std::vector<int>& hp, N& out, Poll& poll) {
    const int r = int(hulls.size());
    if (int(a.size()) != r || int(hp.size()) != r || !(pd > N(0))) return false;
    N sum = N(0);
    for (int u = 0; u < r; ++u) {
        if (poll()) return false;
        const auto& hv = hulls[u];
        const int idx = hp[u];
        if (idx < 0 || idx >= int(hv.size()) || !hv[idx].c) return false;
        const auto* c = hv[idx].c;
        sum += c->loss * pd + (a[u] * pd + pn) * c->amount;
    }
    out = sum;
    return true;
}

// The stored off-diagonal coefficients are already doubled.
template<class N, class Poll>
bool dense_gram_twice(const std::vector<N>& gram, const std::vector<N>& x,
                      std::vector<N>& out, Poll& poll) {
    const std::size_t r = x.size();
    std::fill(out.begin(), out.end(), N(0));
    for (std::size_t u = 0; u < r; ++u) {
        if (poll()) return false;
        const N& xu = x[u], &d = gram[u * r + u];
        if (xu != 0 && d != 0) out[u] += N(2) * d * xu;
        for (std::size_t v = 0; v < u; ++v) {
            if (poll()) return false;
            const N& g = gram[u * r + v];
            if (g == 0) continue;
            if (x[v] != 0) out[u] += g * x[v];
            if (xu != 0) out[v] += g * xu;
        }
    }
    return true;
}

// Shared dense-core certificate kernel. It keeps the exact convex loss
// envelope and exact PSD tangent supporting planes; long double is used only
// to steer a pairwise coordinate anchor before the exact tangent and exact
// rational budget-price comparison are recomputed. All pruning and witness
// admission use exact N arithmetic.
template<class N, class Q, class Scale, class RowT, class StatsT, class Stop>
DenseBoxResult<N> dense_box_core(
    const Scale& s, const Q& incumbent_q,
    const std::vector<RowT>& rows, const N& fixed, const N& fixed_risk,
    const std::vector<N>& cross, const std::vector<N>& gram,
    N threshold, StatsT& stats, std::uint64_t node_limit, Stop& stop,
    DenseCutLog<N>* cut_log = nullptr,
    std::uint64_t* shared_attempts = nullptr) {
    constexpr bool unbounded = box_pilot_number_v<N>;
    if constexpr (!unbounded) {
        return {DenseBoxStatus::Cutoff, threshold};
    } else {
    const std::size_t r = rows.size();
    if (r == 0) throw std::logic_error("empty dense core");
    using Choice = std::remove_cv_t<
        std::remove_reference_t<decltype(rows[0].choices[0])>>;
    using Point = DenseHullPoint<Choice>;
    using Alloc = DenseAllocation<N>;

    const N zero = N(0);
    const N delta = (s.MMI - s.MPI) * s.C;
    const N budget_const =
        (s.MPI * (s.hi - fixed) + s.MMI * (fixed - s.lo)) * s.C;
    const N Lbudget = s.lo - fixed;
    const N Ubudget = s.hi - fixed;
    const N slackMax = s.hi - s.lo;
    const std::uint64_t node_cap =
        std::min<std::uint64_t>(node_limit, 65536);
    if (node_cap == 0 || stop())
        return {DenseBoxStatus::Cutoff, threshold};

    std::uint64_t local_attempts = 0, polls = 0;
    std::uint64_t& attempts =
        shared_attempts ? *shared_attempts : local_attempts;
    bool cutoff = false;
    auto consume_attempt = [&]() -> bool {
        if (attempts >= 1000000) { cutoff = true; return false; }
        ++attempts;
        return true;
    };
    auto poll = [&]() -> bool {
        if ((polls++ & 63U) == 0 && stop()) { cutoff = true; return true; }
        return false;
    };
    auto begin_cut = [&]() -> bool {
        if (!cut_log || cut_log->overflow) return false;
        if (cut_log->used >= cut_log->cap) {
            cut_log->overflow = true;
            return false;
        }
        return true;
    };
    auto note_cut = [&](const N& lbn, const N& pn, const N& pd,
                        const N& minMoney, const N& maxMoney,
                        const std::vector<N>& anchor) {
        if (!begin_cut()) return;
        DenseCutRecord<N> rec;
        rec.lbn = lbn;
        rec.pn = pn;
        rec.pd = pd;
        rec.minMoney = minMoney;
        rec.maxMoney = maxMoney;
        rec.anchor = anchor;
        cut_log->cuts.push_back(std::move(rec));
        ++cut_log->used;
    };
    auto note_cash = [&](const N& minMoney, const N& maxMoney,
                         const N& minCoreLoss) {
        if (!begin_cut()) return;
        DenseCashRecord<N> rec;
        rec.minMoney = minMoney;
        rec.maxMoney = maxMoney;
        rec.minCoreLoss = minCoreLoss;
        cut_log->cash.push_back(std::move(rec));
        ++cut_log->used;
    };

    std::vector<std::uint16_t> curL(r), curH(r);
    std::vector<std::vector<Point>> hulls(r);
    std::vector<int> sel(r), vidx(r, 0), nearSel(r);
    std::vector<N> scaledCross(r), a0(r), a(r), twoHc(r);
    std::vector<N> cand(r);
    std::vector<std::vector<long double>> hlen(r), hslope(r), H;
    std::vector<long double> rg(r, 0.0L), tfrac(r, 0.0L);
    Alloc al0, al;
    bool geom_ready = false, geom_ok = false, exhausted = true;
    long double delta_ld = 0.0L, slackMax_ld = 0.0L;

    auto allocate = [&](const std::vector<N>& a, Alloc& al) -> bool {
        return dense_allocate_hulls(hulls, a, Lbudget, Ubudget, al, poll);
    };
    auto ensure_geometry = [&](bool& ok) -> bool {
        if (geom_ready) { ok = geom_ok; return true; }
        ok = box_to_ld(delta, delta_ld) && box_to_ld(slackMax, slackMax_ld);
        if (ok) {
            H.assign(r, std::vector<long double>(r, 0.0L));
            for (std::size_t u = 0; u < r && ok; ++u)
                for (std::size_t v = 0; v <= u; ++v) {
                    if (poll()) return false;
                    const N& g = gram[u * r + v];
                    N hvN = (s.LI != 0 && g != 0)
                        ? ((u == v) ? s.LI * g * N(2) : s.LI * g) : zero;
                    if (!box_to_ld(hvN, H[u][v]) ||
                        !std::isfinite(H[u][v])) {
                        ok = false;
                        break;
                    }
                    H[v][u] = H[u][v];
                }
        }
        geom_ok = ok;
        geom_ready = true;
        return true;
    };
    std::vector<std::vector<const Choice*>> sorted(r);
    std::uint64_t total_choices = 0;
    for (std::size_t u = 0; u < r; ++u) {
        if (poll()) return {DenseBoxStatus::Cutoff, threshold};
        scaledCross[u] = (s.LI != 0 && cross[u] != 0)
            ? s.LI * cross[u] : zero;
        a0[u] = scaledCross[u] + delta;
        const auto& ch = rows[u].choices;
        if (ch.empty()) throw std::logic_error("empty dense row domain");
        total_choices += ch.size();
        if (total_choices > 65535)
            throw std::logic_error("dense row domain too large");
        auto& out = sorted[u];
        out.reserve(ch.size());
        for (const auto& c : ch) {
            out.push_back(&c);
            if (poll()) return {DenseBoxStatus::Cutoff, threshold};
        }
        std::sort(out.begin(), out.end(),
                  [](const Choice* a, const Choice* b) {
                      if (a->amount != b->amount) return a->amount < b->amount;
                      if (a->loss != b->loss) return a->loss < b->loss;
                      return a->shares < b->shares;
                  });
        if (poll()) return {DenseBoxStatus::Cutoff, threshold};
    }

    auto evaluate = [&](const std::vector<int>& sel,
                        N* out_total = nullptr) -> bool {
        if (!consume_attempt()) return false;
        if (poll()) return false;
        N money = fixed;
        for (std::size_t u = 0; u < r; ++u)
            money += sorted[u][sel[u]]->amount;
        if (money < s.lo || money > s.hi) return true;
        N base = (s.MPI * (s.hi - money) + s.MMI * (money - s.lo)) * s.C;
        for (std::size_t u = 0; u < r; ++u)
            base += sorted[u][sel[u]]->loss;
        if (!out_total && base >= threshold) return true;
        N risk = fixed_risk;
        if (s.LI != 0) {
            for (std::size_t u = 0; u < r; ++u) {
                const N& mu = sorted[u][sel[u]]->amount;
                if (mu == 0) continue;
                N term = cross[u] + gram[u * r + u] * mu;
                for (std::size_t v = 0; v < u; ++v) {
                    const N& mv = sorted[v][sel[v]]->amount;
                    if (mv != 0) term += gram[u * r + v] * mv;
                    if (poll()) return false;
                }
                risk += mu * term;
            }
        }
        if (risk < 0) throw std::logic_error("negative PSD remainder");
        N total = base + s.LI * risk;
        if (out_total) *out_total = total;
        if (total < threshold) {
            threshold = total;
            stats.better_q.assign(incumbent_q.begin(), incumbent_q.end());
            for (std::size_t u = 0; u < r; ++u)
                stats.better_q[rows[u].id] = sorted[u][sel[u]]->shares;
        }
        return true;
    };

    // Bounded explicit DFS stack. Each frame stores [L0..Lr-1,H0..Hr-1].
    const std::size_t stride = 2 * r;
    const std::uint64_t max_frames = total_choices - r + 2;
    std::vector<std::uint16_t> stack;
    stack.reserve(static_cast<std::size_t>(max_frames) * stride);
    stack.resize(stride);
    for (std::size_t u = 0; u < r; ++u) {
        stack[u] = 0;
        stack[r + u] = static_cast<std::uint16_t>(sorted[u].size() - 1);
    }

    while (!stack.empty()) {
        if (cutoff) { exhausted = false; break; }
        if (stats.nodes >= node_cap) { exhausted = false; break; }
        if (stop()) { cutoff = true; exhausted = false; break; }
        const std::size_t base = stack.size() - stride;
        for (std::size_t u = 0; u < r; ++u) {
            curL[u] = stack[base + u];
            curH[u] = stack[base + r + u];
        }
        stack.resize(base);
        ++stats.nodes;
        if (!consume_attempt()) { exhausted = false; break; }

        // Exact cash-interval feasibility.
        N minMoney = fixed, maxMoney = fixed;
        bool leaf = true;
        for (std::size_t u = 0; u < r; ++u) {
            minMoney += sorted[u][curL[u]]->amount;
            maxMoney += sorted[u][curH[u]]->amount;
            if (curL[u] != curH[u]) leaf = false;
        }
        if (maxMoney < s.lo || minMoney > s.hi) {
            if (cut_log) {
                N minCoreLoss = zero;
                if (!cut_log->overflow && cut_log->used < cut_log->cap) {
                    for (std::size_t u = 0; u < r; ++u) {
                        if (poll()) { cutoff = true; exhausted = false; break; }
                        N bestLoss = sorted[u][curL[u]]->loss;
                        for (int p = int(curL[u]) + 1;
                             p <= int(curH[u]); ++p) {
                            if (poll()) {
                                cutoff = true;
                                exhausted = false;
                                break;
                            }
                            if (sorted[u][p]->loss < bestLoss)
                                bestLoss = sorted[u][p]->loss;
                        }
                        if (cutoff) break;
                        minCoreLoss += bestLoss;
                    }
                }
                if (cutoff) break;
                note_cash(minMoney, maxMoney, minCoreLoss);
            }
            continue;
        }
        if (leaf) {
            for (std::size_t u = 0; u < r; ++u) sel[u] = curL[u];
            if (!cut_log) {
                if (!evaluate(sel)) { exhausted = false; break; }
                if (cutoff) { exhausted = false; break; }
                continue;
            }
            if (!cut_log->overflow && cut_log->used < cut_log->cap) {
                N leaf_total = zero;
                if (!evaluate(sel, &leaf_total)) {
                    exhausted = false;
                    break;
                }
                if (cutoff) { exhausted = false; break; }
                std::vector<N> anchor(r);
                for (std::size_t u = 0; u < r; ++u)
                    anchor[u] = sorted[u][sel[u]]->amount;
                note_cut(leaf_total, zero, N(1), minMoney, maxMoney,
                         anchor);
            } else {
                if (!cut_log->overflow) cut_log->overflow = true;
                if (!evaluate(sel)) { exhausted = false; break; }
                if (cutoff) { exhausted = false; break; }
            }
            continue;
        }

        // Lower convex hull of (amount, loss) on each current interval.
        bool aborted = false, all_single = true;
        for (std::size_t u = 0; u < r && !aborted; ++u) {
            auto& hv = hulls[u];
            hv.clear();
            for (int p = int(curL[u]); p <= int(curH[u]); ++p) {
                if (poll()) { aborted = true; break; }
                const Choice* c = sorted[u][p];
                bool skip = false;
                while (!hv.empty() && hv.back().c->amount == c->amount) {
                    if (!(c->loss < hv.back().c->loss)) { skip = true; break; }
                    hv.pop_back();
                }
                if (skip) continue;
                while (hv.size() >= 2) {
                    const Choice* a = hv[hv.size() - 2].c;
                    const Choice* b = hv[hv.size() - 1].c;
                    N left = (b->loss - a->loss) * (c->amount - b->amount);
                    N right = (c->loss - b->loss) * (b->amount - a->amount);
                    if (left >= right) hv.pop_back();
                    else break;
                }
                hv.push_back({p, c});
            }
            all_single = all_single && hv.size() == 1;
        }
        if (aborted) { exhausted = false; break; }

        // Start from a budget-feasible hull allocation using the linear
        // tangent at zero; the pairwise pass below then optimizes the anchor.
        if (!allocate(a0, al0)) { exhausted = false; break; }
        if (cutoff) { exhausted = false; break; }
        auto& c_anchor = al0.z;
        bool gram_ready = false;

        // Pairwise coordinate optimization on the convex row envelopes plus
        // a zero-loss slack row [0, hi-lo] with sum m_i + slack = hi-fixed.
        if (!all_single) {
            bool ld_ok = true;
            if (!ensure_geometry(ld_ok)) { exhausted = false; break; }
            long double slack_ld = 0.0L;
            if (ld_ok) {
                N slackN = Ubudget;
                for (const N& z : c_anchor) {
                    if (poll()) break;
                    slackN -= z;
                }
                if (cutoff) { exhausted = false; break; }
                ld_ok = !(slackN < zero || slackMax < slackN) &&
                        box_to_ld(slackN, slack_ld);
            }
            if (ld_ok) {
                for (std::size_t u = 0; u < r && ld_ok; ++u) {
                    const auto& hv = hulls[u];
                    const std::size_t nv = hv.size();
                    hlen[u].resize(nv - 1);
                    hslope[u].resize(nv - 1);
                    for (std::size_t e = 0; e + 1 < nv; ++e) {
                        N dm = hv[e + 1].c->amount - hv[e].c->amount;
                        N dd = hv[e + 1].c->loss - hv[e].c->loss;
                        long double dml = 0, ddl = 0;
                        if (!box_to_ld(dm, dml) || !box_to_ld(dd, ddl) ||
                            !(dml > 0.0L) || !std::isfinite(dml) ||
                            !std::isfinite(ddl)) {
                            ld_ok = false;
                            break;
                        }
                        hlen[u][e] = dml;
                        hslope[u][e] = ddl / dml;
                        if (!std::isfinite(hslope[u][e])) {
                            ld_ok = false;
                            break;
                        }
                    }
                    vidx[u] = al0.hp[u];
                    tfrac[u] = 0.0L;
                    if (ld_ok && int(u) == al0.frac_row) {
                        const int e = al0.frac_left;
                        long double num = 0;
                        const N offset = c_anchor[u] - hv[e].c->amount;
                        ld_ok = box_to_ld(offset, num) && std::isfinite(num);
                        tfrac[u] = num / hlen[u][e];
                        ld_ok = ld_ok && tfrac[u] > 0.0L && tfrac[u] < 1.0L;
                    }
                }
            }

            if (ld_ok && s.LI != 0) {
                if (!dense_gram_twice(gram, c_anchor, twoHc, poll)) {
                    exhausted = false;
                    break;
                }
                gram_ready = true;
                for (std::size_t u = 0; u < r && ld_ok; ++u) {
                    if (poll()) { ld_ok = false; break; }
                    N val = scaledCross[u];
                    if (twoHc[u] != 0) val += s.LI * twoHc[u];
                    if (!box_to_ld(val, rg[u]) || !std::isfinite(rg[u])) {
                        ld_ok = false; break;
                    }
                }
            } else if (ld_ok) {
                std::fill(rg.begin(), rg.end(), 0.0L);
            }

            auto dec_state = [&](std::size_t u, long double d) {
                const int nv = int(hulls[u].size());
                while (d > 0.0L) {
                    if (vidx[u] >= nv - 1) {
                        if (nv <= 1) break;
                        vidx[u] = nv - 2;
                        tfrac[u] = 1.0L;
                    }
                    if (tfrac[u] > 0.0L) {
                        const long double len = hlen[u][vidx[u]];
                        const long double avail = tfrac[u] * len;
                        const long double tol =
                            1e-18L * std::max(avail, 1.0L);
                        if (d >= avail - tol) {
                            d -= avail;
                            tfrac[u] = 0.0L;
                            if (d <= tol) { d = 0.0L; break; }
                        } else {
                            tfrac[u] -= d / len;
                            if (tfrac[u] < 0.0L) tfrac[u] = 0.0L;
                            d = 0.0L;
                            break;
                        }
                    } else {
                        if (vidx[u] <= 0) break;
                        --vidx[u];
                        tfrac[u] = 1.0L;
                    }
                }
            };
            auto inc_state = [&](std::size_t u, long double d) {
                const int nv = int(hulls[u].size());
                while (d > 0.0L) {
                    if (vidx[u] >= nv - 1) break;
                    if (tfrac[u] > 0.0L) {
                        const long double len = hlen[u][vidx[u]];
                        const long double avail = (1.0L - tfrac[u]) * len;
                        const long double tol =
                            1e-18L * std::max(avail, 1.0L);
                        if (d >= avail - tol) {
                            d -= avail;
                            tfrac[u] = 0.0L;
                            ++vidx[u];
                            if (vidx[u] >= nv - 1) {
                                vidx[u] = nv - 1;
                                tfrac[u] = 0.0L;
                            }
                            if (d <= tol) { d = 0.0L; break; }
                        } else {
                            tfrac[u] += d / len;
                            if (tfrac[u] >= 1.0L) {
                                tfrac[u] = 0.0L;
                                ++vidx[u];
                                if (vidx[u] >= nv - 1) vidx[u] = nv - 1;
                            }
                            d = 0.0L;
                            break;
                        }
                    } else {
                        const long double len = hlen[u][vidx[u]];
                        const long double tol =
                            1e-18L * std::max(len, 1.0L);
                        if (d >= len - tol) {
                            d -= len;
                            ++vidx[u];
                            if (vidx[u] >= nv - 1) {
                                vidx[u] = nv - 1;
                                tfrac[u] = 0.0L;
                            }
                            if (d <= tol) { d = 0.0L; break; }
                        } else {
                            tfrac[u] = d / len;
                            if (tfrac[u] >= 1.0L) {
                                tfrac[u] = 0.0L;
                                ++vidx[u];
                                if (vidx[u] >= nv - 1) vidx[u] = nv - 1;
                            }
                            d = 0.0L;
                            break;
                        }
                    }
                }
            };

            constexpr int kPairIters = 48;
            for (int it = 0; it < kPairIters && ld_ok; ++it) {
                if (!consume_attempt()) { exhausted = false; break; }
                if (poll()) { exhausted = false; break; }
                int src = -1, dst = -1;
                bool have_src = false, have_dst = false;
                long double src_val = 0.0L, dst_val = 0.0L;
                long double src_len = 0.0L, dst_len = 0.0L;
                for (std::size_t u = 0; u < r; ++u) {
                    const int nv = int(hulls[u].size());
                    long double ll = 0.0L, rr = 0.0L;
                    long double ls = 0.0L, rs = 0.0L;
                    if (nv > 1) {
                        const int v = vidx[u];
                        const long double t = tfrac[u];
                        if (v >= nv - 1) {
                            ll = hlen[u][nv - 2];
                            ls = hslope[u][nv - 2];
                        } else if (t > 0.0L) {
                            ll = t * hlen[u][v];
                            rr = (1.0L - t) * hlen[u][v];
                            ls = rs = hslope[u][v];
                        } else {
                            if (v > 0) {
                                ll = hlen[u][v - 1];
                                ls = hslope[u][v - 1];
                            }
                            rr = hlen[u][v];
                            rs = hslope[u][v];
                        }
                    }
                    const long double g = rg[u] + delta_ld;
                    if (ll > 0.0L) {
                        const long double val = ls + g;
                        if (!have_src || val > src_val) {
                            have_src = true;
                            src = int(u);
                            src_val = val;
                            src_len = ll;
                        }
                    }
                    if (rr > 0.0L) {
                        const long double val = rs + g;
                        if (!have_dst || val < dst_val) {
                            have_dst = true;
                            dst = int(u);
                            dst_val = val;
                            dst_len = rr;
                        }
                    }
                }
                if (slack_ld > 0.0L && (!have_src || 0.0L > src_val)) {
                    have_src = true;
                    src = int(r);
                    src_val = 0.0L;
                    src_len = slack_ld;
                }
                const long double srem = slackMax_ld - slack_ld;
                if (srem > 0.0L && (!have_dst || 0.0L < dst_val)) {
                    have_dst = true;
                    dst = int(r);
                    dst_val = 0.0L;
                    dst_len = srem;
                }
                if (!have_src || !have_dst || src == dst) break;
                const long double diff = src_val - dst_val;
                const long double scale =
                    std::max({1.0L, std::fabs(src_val),
                              std::fabs(dst_val)});
                if (!(diff > 1e-18L * scale)) break;
                long double Qcurv = 0.0L;
                if (src < int(r) && dst < int(r))
                    Qcurv = H[src][src] + H[dst][dst]
                          - 2.0L * H[src][dst];
                else if (src < int(r))
                    Qcurv = H[src][src];
                else
                    Qcurv = H[dst][dst];
                if (!std::isfinite(Qcurv)) { ld_ok = false; break; }
                if (Qcurv < 0.0L) Qcurv = 0.0L;
                const long double maxmove = std::min(src_len, dst_len);
                long double move = maxmove;
                if (Qcurv > 0.0L) {
                    const long double opt = diff / Qcurv;
                    if (std::isfinite(opt) && opt > 0.0L)
                        move = std::min(opt, maxmove);
                }
                if (!(move > 0.0L) || !std::isfinite(move)) break;
                if (src < int(r)) dec_state(std::size_t(src), move);
                else {
                    slack_ld -= move;
                    if (slack_ld < 0.0L) slack_ld = 0.0L;
                }
                if (dst < int(r)) inc_state(std::size_t(dst), move);
                else {
                    slack_ld += move;
                    if (slack_ld > slackMax_ld) slack_ld = slackMax_ld;
                }
                for (std::size_t u = 0; u < r; ++u) {
                    long double du = 0.0L;
                    if (src < int(r)) du -= H[u][src] * move;
                    if (dst < int(r)) du += H[u][dst] * move;
                    rg[u] += du;
                    if (!std::isfinite(rg[u])) { ld_ok = false; break; }
                }
            }
            if (cutoff) { exhausted = false; break; }
            if (ld_ok) {
                for (std::size_t u = 0; u < r; ++u) {
                    const auto& hv = hulls[u];
                    const int nv = int(hv.size());
                    int v = vidx[u];
                    if (v < 0) v = 0;
                    if (v >= nv) v = nv - 1;
                    const long double t = tfrac[u];
                    if (nv <= 1 || !(t >= 1e-12L) || v >= nv - 1) {
                        cand[u] = hv[v].c->amount;
                    } else if (t > 1.0L - 1e-12L) {
                        cand[u] = hv[v + 1].c->amount;
                    } else {
                        const std::int64_t qden = std::int64_t(1) << 30;
                        const std::int64_t qi = std::llround(t * qden);
                        if (qi <= 0) cand[u] = hv[v].c->amount;
                        else if (qi >= qden) cand[u] = hv[v + 1].c->amount;
                        else {
                            const N& loam = hv[v].c->amount;
                            const N& hiam = hv[v + 1].c->amount;
                            cand[u] = loam
                                + (hiam - loam) * N(qi) / N(qden);
                        }
                    }
                    if (gram_ready && cand[u] != c_anchor[u]) gram_ready = false;
                    if (poll()) { exhausted = false; break; }
                }
                if (cutoff) { exhausted = false; break; }
                c_anchor.swap(cand);
            }
        }

        // EXACT tangent and rational budget-price lower bound at c_anchor.
        if (s.LI != 0 && !gram_ready &&
            !dense_gram_twice(gram, c_anchor, twoHc, poll)) {
            exhausted = false;
            break;
        }
        // Euler's identity gives twice the exact quadratic at the anchor.
        N qdot = zero;
        bool node_cut = false;
        for (std::size_t u = 0; u < r; ++u) {
            a[u] = a0[u];
            if (s.LI != 0 && twoHc[u] != 0) {
                if (c_anchor[u] != 0) qdot += c_anchor[u] * twoHc[u];
                a[u] += s.LI * twoHc[u];
            }
            if (poll()) { node_cut = true; break; }
        }
        if (node_cut) { exhausted = false; break; }
        N Qc = qdot / N(2);
        if (!allocate(a, al)) { exhausted = false; break; }
        if (cutoff) { exhausted = false; break; }

        const N pd = al.pd;
        const N pn = al.pn;
        N sumMin = zero;
        if (!dense_support_sum(hulls, a, pn, pd, al.hp, sumMin, poll)) {
            exhausted = false;
            break;
        }
        N base_lb = (s.LI * (fixed_risk - Qc) + budget_const) * pd;
        N pL = pn * Lbudget, pU = pn * Ubudget;
        N pmax = pL > pU ? pL : pU;
        N lbn = base_lb + sumMin - pmax;
        if (lbn >= threshold * pd) {
            if (cut_log) note_cut(lbn, pn, pd, minMoney, maxMoney, c_anchor);
            continue;
        }

        // Seed exact feasible challengers near the converged center: nearest
        // legal rounding and, if budget needs repair, one balancing leg.
        N baseMoney = fixed;
        for (std::size_t u = 0; u < r; ++u) {
            const int l = int(curL[u]), h = int(curH[u]);
            int lo = l, hi = h + 1;
            while (lo < hi) {
                int mid = (lo + hi) / 2;
                if (sorted[u][mid]->amount < c_anchor[u]) lo = mid + 1;
                else hi = mid;
            }
            int idx;
            if (lo <= l) idx = l;
            else if (lo > h) idx = h;
            else {
                const N dl = c_anchor[u] - sorted[u][lo - 1]->amount;
                const N dr = sorted[u][lo]->amount - c_anchor[u];
                idx = (dl <= dr) ? (lo - 1) : lo;
            }
            nearSel[u] = idx;
            baseMoney += sorted[u][idx]->amount;
            if (poll()) { exhausted = false; break; }
        }
        if (cutoff) { exhausted = false; break; }
        if (!evaluate(nearSel)) { exhausted = false; break; }
        if (cutoff) { exhausted = false; break; }
        if (baseMoney < s.lo || baseMoney > s.hi) {
            const bool need_inc = baseMoney < s.lo;
            const int step = need_inc ? 1 : -1;
            int tried = 0;
            for (std::size_t u = 0; u < r; ++u) {
                const int p = nearSel[u];
                int np = p + step;
                const int l = int(curL[u]), h = int(curH[u]);
                while (np >= l && np <= h &&
                       sorted[u][np]->amount == sorted[u][p]->amount)
                    np += step;
                if (np < l || np > h) continue;
                const N nm = baseMoney - sorted[u][p]->amount
                           + sorted[u][np]->amount;
                if (nm < s.lo || nm > s.hi) continue;
                sel = nearSel;
                sel[u] = np;
                if (!evaluate(sel)) { exhausted = false; break; }
                if (cutoff) { exhausted = false; break; }
                if (++tried >= 4) break;
            }
            if (cutoff) { exhausted = false; break; }
        }
        if (lbn >= threshold * pd) {
            if (cut_log) note_cut(lbn, pn, pd, minMoney, maxMoney, c_anchor);
            continue;
        }

        // Branch around the most fractional coordinate of the converged
        // center, keeping both nonempty parts of the full discrete domain.
        int row = -1, split = -1;
        bool leftFirst = true;
        long double bestScore = -1.0L;
        int fbRow = -1, fbSplit = -1;
        bool fbLeftFirst = true;
        long double fbWidth = -1.0L;
        for (std::size_t u = 0; u < r; ++u) {
            const int l = int(curL[u]), h = int(curH[u]);
            if (l == h) continue;
            int lo = l, hi = h + 1;
            while (lo < hi) {
                int mid = (lo + hi) / 2;
                if (sorted[u][mid]->amount < c_anchor[u]) lo = mid + 1;
                else hi = mid;
            }
            const int pos = lo;
            if (pos > l && pos <= h) {
                const N aL = sorted[u][pos - 1]->amount;
                const N aR = sorted[u][pos]->amount;
                if (aL < c_anchor[u] && c_anchor[u] < aR) {
                    long double numl = 0.0L, denl = 0.0L;
                    if (box_to_ld(c_anchor[u] - aL, numl) &&
                        box_to_ld(aR - aL, denl) &&
                        denl > 0.0L && std::isfinite(numl) &&
                        std::isfinite(denl)) {
                        const long double f = numl / denl;
                        if (f > 0.0L && f < 1.0L && std::isfinite(f)) {
                            const long double score = std::min(f, 1.0L - f);
                            if (row < 0 || score > bestScore) {
                                row = int(u);
                                split = pos - 1;
                                leftFirst = (f <= 0.5L);
                                bestScore = score;
                            }
                        }
                    }
                }
            }
            long double width = 0.0L;
            long double hiw = 0.0L, low = 0.0L;
            if (box_to_ld(sorted[u][h]->amount, hiw) &&
                box_to_ld(sorted[u][l]->amount, low))
                width = hiw - low;
            else width = static_cast<long double>(h - l);
            if (fbRow < 0 || width > fbWidth) {
                fbWidth = width;
                fbRow = int(u);
                int k;
                if (pos <= l) k = l;
                else if (pos > h) k = h - 1;
                else k = pos - 1;
                if (k < l) k = l;
                if (k >= h) k = h - 1;
                fbSplit = k;
                fbLeftFirst = (pos <= h);
            }
        }
        if (row < 0) {
            row = fbRow;
            split = fbSplit;
            leftFirst = fbLeftFirst;
        }
        if (row < 0 || split < int(curL[row]) || split >= int(curH[row]))
            throw std::logic_error("invalid dense branch split");
        if (stack.size() / stride + 2 > max_frames)
            throw std::logic_error("dense stack bound exceeded");
        auto push_child = [&](bool leftChild) {
            const std::size_t old = stack.size();
            stack.resize(old + stride);
            for (std::size_t u = 0; u < r; ++u) {
                stack[old + u] = curL[u];
                stack[old + r + u] = curH[u];
            }
            if (leftChild)
                stack[old + r + row] =
                    static_cast<std::uint16_t>(split);
            else
                stack[old + row] =
                    static_cast<std::uint16_t>(split + 1);
        };
        if (leftFirst) {
            push_child(false);
            push_child(true);
        } else {
            push_child(true);
            push_child(false);
        }
    }

    if (exhausted && !cutoff && !stop())
        return {DenseBoxStatus::Exhausted, threshold};
    return {DenseBoxStatus::Cutoff, threshold};
    }
}

// Isolated pilot for hard mid-size residuals. It keeps the exact active-row
// loss domain and uses exact supporting planes of the PSD risk quadratic plus
// a rational budget price to prune amount intervals. No floating point is
// used for pruning or admission; the pairwise anchor is guidance only and the
// exact tangent is always recomputed at the resulting integer-scaled center.
// Returns false only when the pilot is inapplicable, preserving the caller's
// small fallback. A true return means the pilot owns the residual search:
// exhaustion updates upper/method, while a work-limit cutoff leaves the prior
// bound and method intact (stats.better_q still retains any exact challenger).
template<class N, class Scale, class Q, class RowT, class StatsT, class Stop>
bool box_pilot(const Scale& s, const Q& incumbent_q,
               const std::vector<RowT>& rows, const N& fixed,
               const N& fixed_risk, const std::vector<N>& cross,
               const std::vector<N>& gram, const N& raw, N& upper,
               N& threshold, StatsT& stats, std::uint64_t node_limit,
               bool improve, Stop&& stop) {
    if constexpr (!box_pilot_number_v<N>) return false;
    else {
    if (!improve) return false;
    const std::size_t r = rows.size();
    if (r < 8 || r > 48) return false;
    std::uint64_t total_choices = 0;
    for (const auto& row : rows) {
        total_choices += row.choices.size();
        if (total_choices > 4096) return false;
    }
    if (total_choices < r) return false;
    auto res = dense_box_core<N>(s, incumbent_q, rows, fixed, fixed_risk,
                                 cross, gram, threshold, stats, node_limit,
                                 stop);
    threshold = res.threshold;
    if (res.status == DenseBoxStatus::Exhausted) {
        upper = raw - threshold;
        stats.method = "residual";
    }
    return true;
    }
}

} // namespace lotsolve::root_cert::strict
