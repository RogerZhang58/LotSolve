#pragma once
// Full-gap exact lift for large residuals whose old 16-row window has T < D.
// Included by root_strict.hpp after the shared exact row/dense helpers.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>
#include "root_strict_screen.hpp"

namespace detail {

constexpr std::size_t kLiftInitialCore = kLargeRank;
constexpr std::size_t kLiftMaxCore = 48;
constexpr std::size_t kLiftMinCoreChoices = 48;
constexpr int kLiftMaxAttempts = 5;
constexpr std::size_t kLiftPromoteBatch = 8;
constexpr std::size_t kLiftChoiceCap = kLargeDeviationLimit;
constexpr std::size_t kLiftCutLogCap = 512;
constexpr std::size_t kLiftModerateMaxRows = 160;
constexpr std::size_t kLiftModerateMaxChoices = 2048;

template<class N> struct LiftChoice {
    N amount, loss, delta;
    std::int64_t shares;
};
template<class N> struct LiftRow {
    std::size_t id = 0;
    N qAmount = 0, qLoss = 0;
    bool qSeen = false;
    std::vector<LiftChoice<N>> choices;
};

// Append up to the remaining promotion capacity using the globally strongest
// eligible ordinary threats, keeping any already chosen restoring-cash rows
// as an untouched prefix. Scans every outside row and ranks ties by row id.
template<class N, class Rows, class Tick>
bool lift_select_ordinary_threats(
        const std::vector<std::size_t>& outside,
        const std::vector<N>& threat, const Rows& rows,
        std::vector<std::size_t>& chosen, std::size_t batch, Tick tick) {
    if (chosen.size() >= batch) return true;
    const std::size_t capacity = batch - chosen.size();
    auto selected = [&](std::size_t idx) {
        for (std::size_t c : chosen)
            if (c == idx) return true;
        return false;
    };
    std::vector<std::size_t> top;
    top.reserve(capacity);
    for (std::size_t idx : outside) {
        if (tick()) return false;
        if (idx >= threat.size() || idx >= rows.size()) return false;
        if (!(threat[idx] > 0)) continue;
        if (selected(idx)) continue;
        bool duplicate = false;
        for (std::size_t t = 0; t < top.size(); ++t) {
            if (tick()) return false;
            if (top[t] == idx) {
                duplicate = true;
                break;
            }
        }
        if (duplicate) continue;
        std::size_t pos = top.size();
        for (std::size_t t = 0; t < top.size(); ++t) {
            if (tick()) return false;
            const std::size_t other = top[t];
            if (threat[idx] > threat[other] ||
                (threat[idx] == threat[other] &&
                 rows[idx].id < rows[other].id)) {
                pos = t;
                break;
            }
        }
        if (pos >= capacity) continue;
        if (top.size() < capacity) top.push_back(idx);
        else top.back() = idx;
        for (std::size_t t = top.size() - 1; t > pos; --t) {
            if (tick()) return false;
            top[t] = top[t - 1];
        }
        top[pos] = idx;
    }
    if (tick()) return false;
    for (std::size_t idx : top) chosen.push_back(idx);
    return true;
}

template<class N> N lift_floor_div(const N& a, const N& b) {
    // b > 0. Exact floor division for signed arbitrary-precision integers.
    if (a >= 0) return a / b;
    return -((-a + b - N(1)) / b);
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
                         std::uint64_t* shared_attempts,
                         N* fallback_loss) {
    if constexpr (!box_pilot_number_v<N>) {
        (void)s; (void)q; (void)plans; (void)maxima; (void)activeRows;
        (void)lin; (void)quad; (void)raw; (void)gap; (void)fee; (void)stop;
        (void)upper; (void)stats; (void)node_limit; (void)remaining;
        (void)shared_attempts; (void)fallback_loss;
        return false;
    } else {
        const std::size_t n = plans.size(), k = s.VI.size();
        const std::uint64_t effective_node_limit =
            std::min(node_limit, kLargeNodeCap);
        if (!(gap > 0) || stop() ||
            stats.nodes + 1 >= effective_node_limit)
            return false;
        std::uint64_t local_dense_work = 0;
        std::uint64_t& dense_work =
            shared_attempts ? *shared_attempts : local_dense_work;
        std::uint64_t work = 0;
        auto tick = [&]() -> bool {
            return ((work++ & 255U) == 0) && stop();
        };

        std::vector<unsigned char> isCore(n, 0);
        std::vector<std::size_t> coreIds;
        coreIds.reserve(kLiftMaxCore);

        // Initial core: up to 16 smallest row-deviation losses. Rows whose
        // incumbent is not a maximizer have d_i = 0 and are always included.
        struct Rank {
            std::size_t id;
            N diff;
        };
        std::vector<Rank> rank;
        rank.reserve(activeRows.size());
        for (std::size_t i = 0; i < activeRows.size(); ++i) {
            if (tick()) return false;
            const std::size_t id = activeRows[i].id;
            N diff = maxima[id].best - maxima[id].alt;
            rank.push_back({id, std::move(diff)});
        }
        if (!cancellable_sort(rank, [](const Rank& a, const Rank& b) {
                if (a.diff != b.diff) return a.diff < b.diff;
                return a.id < b.id;
            }, stop))
            return false;
        const std::size_t initCore =
            std::min(kLiftInitialCore, rank.size());
        for (std::size_t i = 0; i < initCore; ++i) {
            const std::size_t id = rank[i].id;
            if (!isCore[id]) {
                isCore[id] = 1;
                coreIds.push_back(id);
            }
        }

        // Full-D rescan of every active row, retaining all states with
        // loss < D (q included so incumbent maximality can be checked).
        std::vector<LiftRow<N>> rows;
        rows.reserve(activeRows.size());
        std::vector<std::size_t> activeIdx(
            n, std::numeric_limits<std::size_t>::max());
        std::size_t totalChoices = 0;
        bool cap_hit = false;
        for (const auto& row : activeRows) {
            if (stop()) return false;
            const std::size_t id = row.id;
            LiftRow<N> lr;
            lr.id = id;
            lr.qAmount = s.price[id] * q[id];
            auto price_fee = [&](int side, std::int64_t amount) -> N {
                return fee(id, side, amount);
            };
            auto record = [&](std::int64_t target, const N& amount,
                              const N& loss) -> bool {
                if (totalChoices >= kLiftChoiceCap) {
                    cap_hit = true;
                    return false;
                }
                if (target == q[id]) {
                    lr.qSeen = true;
                    lr.qLoss = loss;
                }
                LiftChoice<N> c;
                c.amount = amount;
                c.loss = loss;
                c.delta = amount - lr.qAmount;
                c.shares = target;
                lr.choices.push_back(std::move(c));
                ++totalChoices;
                return true;
            };
            if (!scan_row_budget(plans[id], q[id], s.price[id], lin[id],
                                 quad[id], s.etaCoef, s.U, price_fee,
                                 maxima[id].best, gap, true, record, stop,
                                 stats, remaining)) {
                (void)cap_hit;
                return false;
            }
            if (!cancellable_sort(lr.choices,
                    [](const LiftChoice<N>& a, const LiftChoice<N>& b) {
                        if (a.loss != b.loss) return a.loss < b.loss;
                        if (a.amount != b.amount) return a.amount < b.amount;
                        return a.shares < b.shares;
                    }, stop))
                return false;
            activeIdx[id] = rows.size();
            rows.push_back(std::move(lr));
        }
        if (stop()) return false;
        const bool moderate_cash_retry =
            rows.size() > kLiftMaxCore &&
            rows.size() <= kLiftModerateMaxRows &&
            totalChoices <= kLiftModerateMaxChoices && k <= 128;

        // Every noncore row must have q as a maximizer (loss 0); otherwise
        // promote it into the core before attempting the lift.
        for (std::size_t idx = 0; idx < rows.size(); ++idx) {
            if (tick()) return false;
            const std::size_t id = rows[idx].id;
            if (isCore[id]) continue;
            if (!(rows[idx].qSeen && rows[idx].qLoss == 0)) {
                if (coreIds.size() >= kLiftMaxCore) return false;
                isCore[id] = 1;
                coreIds.push_back(id);
            }
        }
        {
            std::size_t cc = 0;
            for (std::size_t id : coreIds) {
                if (tick()) return false;
                const auto pos = activeIdx[id];
                if (pos == std::numeric_limits<std::size_t>::max())
                    return false;
                cc += rows[pos].choices.size();
                if (cc > 65535) return false;
            }
            if (cc < kLiftMinCoreChoices) return false;
        }

        const bool risk_active = (s.LI != 0 && k != 0);
        const N budget_delta = (s.MMI - s.MPI) * s.C;
        bool have_best_floor = false;
        N best_floor = 0;
        N dense_threshold = gap;
        bool have_lift_witness = false;
        N witness_loss = 0;
        bool direct_pass = false;
        auto apply_floor = [&]() {
            if (!have_best_floor) return;
            const N cand = raw - best_floor;
            if (cand < upper) {
                upper = cand;
                stats.method = "margin";
            }
        };

        for (int attempt = 0; attempt < kLiftMaxAttempts; ++attempt) {
            if (stop()) return false;
            if (coreIds.size() > kLiftMaxCore && !direct_pass) {
                apply_floor();
                return false;
            }
            if (direct_pass && coreIds.size() != rows.size()) {
                apply_floor();
                return false;
            }

            // Reuse Active<N>/Choice<N> so the dense-kernel specialization is
            // shared with the existing large-core pre-pass.
            std::vector<Active<N>> coreRows;
            coreRows.reserve(coreIds.size());
            std::size_t coreChoices = 0;
            for (std::size_t id : coreIds) {
                if (tick()) return false;
                const auto pos = activeIdx[id];
                if (pos == std::numeric_limits<std::size_t>::max()) {
                    apply_floor();
                    return false;
                }
                coreChoices += rows[pos].choices.size();
                if (coreChoices > 65535) {
                    apply_floor();
                    return false;
                }
                Active<N> ar;
                ar.id = id;
                ar.choices.reserve(rows[pos].choices.size());
                for (const auto& c : rows[pos].choices) {
                    if (tick()) return false;
                    Choice<N> ch;
                    ch.amount = c.amount;
                    ch.loss = c.loss;
                    ch.shares = c.shares;
                    ar.choices.push_back(std::move(ch));
                }
                coreRows.push_back(std::move(ar));
            }
            const std::size_t rc = coreRows.size();
            if (rc == 0) {
                apply_floor();
                return false;
            }

            // Rebuild the exact noncore baseline and core risk geometry.
            N fixed = 0;
            std::vector<N> z(k, N(0));
            for (std::size_t j = 0; j < k; ++j) {
                if (tick()) return false;
                z[j] = -(s.VI[j] * s.A);
            }
            for (std::size_t i = 0; i < n; ++i) {
                if (tick()) return false;
                if (isCore[i] || q[i] == 0) continue;
                N m = s.price[i] * q[i];
                fixed += m;
                for (std::size_t j = 0; j < k; ++j) {
                    if (tick()) return false;
                    z[j] += s.BI[i * k + j] * m;
                }
            }
            if (stop()) return false;

            std::vector<N> fz0(k, N(0)), fbCore(rc * k, N(0)),
                cross(rc, N(0)), gram(rc * rc, N(0));
            N fixed_risk = 0;
            if (risk_active) {
                for (std::size_t j = 0; j < k; ++j) {
                    if (tick()) return false;
                    N sum = 0;
                    for (std::size_t l = 0; l < k; ++l) {
                        if (tick()) return false;
                        sum += s.FI[j * k + l] * z[l];
                    }
                    fz0[j] = std::move(sum);
                }
                for (std::size_t j = 0; j < k; ++j) {
                    if (tick()) return false;
                    fixed_risk += z[j] * fz0[j];
                }
                for (std::size_t u = 0; u < rc; ++u) {
                    if (tick()) return false;
                    const std::size_t id = coreIds[u];
                    for (std::size_t j = 0; j < k; ++j) {
                        if (tick()) return false;
                        N sum = 0;
                        for (std::size_t l = 0; l < k; ++l) {
                            if (tick()) return false;
                            sum += s.FI[j * k + l] * s.BI[id * k + l];
                        }
                        fbCore[u * k + j] = std::move(sum);
                    }
                    N cval = 0;
                    for (std::size_t j = 0; j < k; ++j) {
                        if (tick()) return false;
                        cval += s.BI[id * k + j] * fz0[j];
                    }
                    cross[u] = cval + cval;
                    for (std::size_t v = 0; v <= u; ++v) {
                        if (tick()) return false;
                        N g = 0;
                        const std::size_t vid = coreIds[v];
                        for (std::size_t j = 0; j < k; ++j) {
                            if (tick()) return false;
                            g += s.BI[vid * k + j] * fbCore[u * k + j];
                        }
                        if (v < u) g = g + g;
                        gram[u * rc + v] = std::move(g);
                    }
                }
            }
            if (stop()) return false;

            struct SignStat {
                bool any = false;
                N minLoss = 0, bestNum = 0, bestDen = 1, maxDelta = 0;
            };
            SignStat posStat, negStat;
            struct RestoreRow {
                std::size_t idx = 0;
                bool hasPos = false, hasNeg = false;
                N posMinLoss = 0, posMaxDelta = 0;
                N negMinLoss = 0, negMaxDelta = 0;
            };
            std::vector<RestoreRow> restoreRows;
            restoreRows.reserve(rows.size());
            std::vector<std::size_t> outside;
            outside.reserve(rows.size());
            N hMin = 0, hMax = 0;
            for (std::size_t idx = 0; idx < rows.size(); ++idx) {
                if (tick()) return false;
                const std::size_t id = rows[idx].id;
                if (isCore[id]) continue;
                outside.push_back(idx);
                N rmin = 0, rmax = 0;
                RestoreRow rr;
                rr.idx = idx;
                for (const auto& c : rows[idx].choices) {
                    if (tick()) return false;
                    if (c.shares == q[id]) continue;
                    if (c.delta < rmin) rmin = c.delta;
                    if (c.delta > rmax) rmax = c.delta;
                    if (c.delta == 0) continue;
                    const bool pos = c.delta > 0;
                    const N absD = pos ? c.delta : -c.delta;
                    SignStat& st = pos ? posStat : negStat;
                    if (!st.any) {
                        st.any = true;
                        st.minLoss = c.loss;
                        st.bestNum = c.loss;
                        st.bestDen = absD;
                        st.maxDelta = absD;
                    } else {
                        if (c.loss < st.minLoss) st.minLoss = c.loss;
                        const N lhs = c.loss * st.bestDen;
                        const N rhs = st.bestNum * absD;
                        if (lhs < rhs) {
                            st.bestNum = c.loss;
                            st.bestDen = absD;
                        }
                        if (absD > st.maxDelta) st.maxDelta = absD;
                    }
                    if (pos) {
                        if (!rr.hasPos || c.loss < rr.posMinLoss)
                            rr.posMinLoss = c.loss;
                        if (!rr.hasPos || absD > rr.posMaxDelta)
                            rr.posMaxDelta = absD;
                        rr.hasPos = true;
                    } else {
                        if (!rr.hasNeg || c.loss < rr.negMinLoss)
                            rr.negMinLoss = c.loss;
                        if (!rr.hasNeg || absD > rr.negMaxDelta)
                            rr.negMaxDelta = absD;
                        rr.hasNeg = true;
                    }
                }
                if (rr.hasPos || rr.hasNeg) restoreRows.push_back(std::move(rr));
                hMin += rmin;
                hMax += rmax;
            }
            if (stop()) return false;

            DenseCutLog<N> cut_log;
            if (!direct_pass) cut_log.cap = kLiftCutLogCap;
            auto res = dense_box_core<N>(
                s, q, coreRows, fixed, fixed_risk, cross, gram,
                dense_threshold, stats, node_limit, stop,
                direct_pass ? nullptr : &cut_log, &dense_work);
            if (res.threshold < dense_threshold) {
                dense_threshold = res.threshold;
                have_lift_witness = true;
                witness_loss = dense_threshold;
                if (fallback_loss) *fallback_loss = dense_threshold;
            }
            if (stop()) return false;
            if (res.status != DenseBoxStatus::Exhausted) {
                apply_floor();
                return false;
            }
            if (direct_pass) {
                bool complete = coreRows.size() == rows.size();
                for (std::size_t idx = 0;
                     idx < rows.size() && complete; ++idx) {
                    if (tick()) return false;
                    if (!isCore[rows[idx].id]) complete = false;
                }
                if (!complete) {
                    apply_floor();
                    return false;
                }
                const N target = res.threshold;
                const N cand = raw - target;
                const bool exact = (target == gap) ||
                    (have_lift_witness && witness_loss == target &&
                     !stats.better_q.empty());
                if (cand < upper) {
                    upper = cand;
                    stats.method = exact ? "residual" : "margin";
                } else if (cand == upper && exact) {
                    stats.method = "residual";
                }
                return true;
            }
            if (cut_log.overflow ||
                (cut_log.cuts.empty() && cut_log.cash.empty())) {
                apply_floor();
                return false;
            }

            const N target = res.threshold;
            bool anyFail = false;
            bool hasFloor = false;
            N minFloor = 0;
            bool cashUnresolved = false;
            bool unresolvedPos = false, unresolvedNeg = false;
            bool haveCorePos = false, haveCoreNeg = false;
            N minCorePos = 0, minCoreNeg = 0;
            // Core-cash-infeasible branches can only be ignored when no
            // simultaneous outside amount range can bring them into [lo,hi].
            // Reachable boxes are covered by an exact restoring-sign floor.
            for (const auto& cash : cut_log.cash) {
                if (tick()) return false;
                const N lowerNeed = s.lo - cash.maxMoney;
                const N upperNeed = s.hi - cash.minMoney;
                const N left = hMin > lowerNeed ? hMin : lowerNeed;
                const N right = hMax < upperNeed ? hMax : upperNeed;
                if (!(left <= right)) continue;
                const bool positive = cash.maxMoney < s.lo;
                const N required = positive
                    ? s.lo - cash.maxMoney
                    : cash.minMoney - s.hi;
                const SignStat& st = positive ? posStat : negStat;
                N restoreLB = gap;
                if (st.any) {
                    const N num = st.bestNum * required;
                    const N ratio = lift_floor_div(num, st.bestDen);
                    restoreLB = st.minLoss > ratio ? st.minLoss : ratio;
                    if (restoreLB > gap) restoreLB = gap;
                }
                N branchFloor = cash.minCoreLoss + restoreLB;
                if (branchFloor > gap) branchFloor = gap;
                if (!hasFloor || branchFloor < minFloor) {
                    hasFloor = true;
                    minFloor = branchFloor;
                }
                if (!(branchFloor >= target)) {
                    cashUnresolved = true;
                    if (positive) {
                        unresolvedPos = true;
                        if (!haveCorePos || cash.minCoreLoss < minCorePos) {
                            haveCorePos = true;
                            minCorePos = cash.minCoreLoss;
                        }
                    } else {
                        unresolvedNeg = true;
                        if (!haveCoreNeg || cash.minCoreLoss < minCoreNeg) {
                            haveCoreNeg = true;
                            minCoreNeg = cash.minCoreLoss;
                        }
                    }
                }
            }
            struct ScreenShiftCacheEntry {
                unsigned shift = 0;
                N scale = 0;
                std::vector<LiftScreenSlopes> slopes;
            };
            bool screen_active = lift_screen_eligible<N>(
                risk_active, s.LI, k, outside.size(),
                cut_log.cuts.size());
            unsigned screen_b_shift = 0;
            std::vector<std::int64_t> screen_b;
            std::vector<LiftScreenRow<N>> screenRows;
            std::vector<ScreenShiftCacheEntry> screen_cache;
            std::int64_t screen_E = 0;
            if (screen_active) {
                unsigned max_bits = 0;
                for (std::size_t oi = 0;
                     oi < outside.size() && screen_active; ++oi) {
                    if (tick()) return false;
                    const std::size_t id = rows[outside[oi]].id;
                    for (std::size_t j = 0; j < k; ++j) {
                        unsigned bits = 0;
                        if (!lift_screen_magnitude_bits(
                                s.BI[id * k + j], bits)) {
                            screen_active = false;
                            break;
                        }
                        if (bits > max_bits) max_bits = bits;
                    }
                }
                if (screen_active &&
                    !lift_screen_choose_shift(max_bits, screen_b_shift))
                    screen_active = false;
                if (screen_active) {
                    screen_b.resize(outside.size() * k);
                    for (std::size_t oi = 0;
                         oi < outside.size() && screen_active; ++oi) {
                        if (tick()) return false;
                        const std::size_t id = rows[outside[oi]].id;
                        for (std::size_t j = 0; j < k; ++j) {
                            if (!lift_screen_narrow(
                                    s.BI[id * k + j], screen_b_shift,
                                    screen_b[oi * k + j])) {
                                screen_active = false;
                                break;
                            }
                        }
                    }
                }
                if (screen_active) {
                    screen_E = static_cast<std::int64_t>(k) *
                        (std::int64_t(2) * kLiftScreenNarrowMax + 1);
                    screenRows.reserve(outside.size());
                    for (std::size_t oi = 0; oi < outside.size(); ++oi) {
                        if (tick()) return false;
                        const std::size_t idx = outside[oi];
                        const std::size_t id = rows[idx].id;
                        LiftScreenRow<N> screenRow;
                        for (const auto& c : rows[idx].choices) {
                            if (tick()) return false;
                            if (c.shares == q[id]) continue;
                            lift_screen_add_choice(
                                screenRow, c.loss, c.delta);
                        }
                        screenRows.push_back(std::move(screenRow));
                    }
                }
                if (!screen_active) {
                    screen_b.clear();
                    screenRows.clear();
                    screen_cache.clear();
                } else {
                    screen_cache.reserve(kLiftScreenMaxCachedShifts);
                }
            }
            std::vector<N> threat;
            std::vector<N> cutVec(k, N(0));

            for (const auto& cut : cut_log.cuts) {
                if (tick()) return false;
                if (cut.anchor.size() != rc || cut.pd <= 0) {
                    apply_floor();
                    return false;
                }
                if (risk_active) {
                    for (std::size_t j = 0; j < k; ++j) {
                        if (tick()) return false;
                        N sum = fz0[j];
                        for (std::size_t u = 0; u < rc; ++u) {
                            if (tick()) return false;
                            sum += cut.anchor[u] * fbCore[u * k + j];
                        }
                        cutVec[j] = std::move(sum);
                    }
                }
                bool cut_screen = screen_active && risk_active;
                unsigned cut_screen_shift = 0;
                std::vector<std::int64_t> cut_narrow;
                const std::vector<LiftScreenSlopes>* cut_slopes = nullptr;
                LiftScreenPrices cut_prices;
                if (cut_screen) {
                    unsigned max_bits = 0;
                    for (std::size_t j = 0; j < k; ++j) {
                        if (tick()) return false;
                        unsigned bits = 0;
                        if (!lift_screen_magnitude_bits(
                                cutVec[j], bits)) {
                            cut_screen = false;
                            break;
                        }
                        if (bits > max_bits) max_bits = bits;
                    }
                    if (cut_screen &&
                        !lift_screen_choose_shift(
                            max_bits, cut_screen_shift))
                        cut_screen = false;
                    if (cut_screen &&
                        (screen_b_shift > kLiftScreenMaxTotalShift ||
                         cut_screen_shift >
                             kLiftScreenMaxTotalShift - screen_b_shift))
                        cut_screen = false;
                    const unsigned total_shift =
                        screen_b_shift + cut_screen_shift;
                    if (cut_screen) {
                        cut_narrow.resize(k);
                        for (std::size_t j = 0; j < k; ++j) {
                            if (!lift_screen_narrow(
                                    cutVec[j], cut_screen_shift,
                                    cut_narrow[j])) {
                                cut_screen = false;
                                break;
                            }
                        }
                    }
                    if (cut_screen) {
                        std::size_t found = screen_cache.size();
                        for (std::size_t ci = 0;
                             ci < screen_cache.size(); ++ci) {
                            if (screen_cache[ci].shift == total_shift) {
                                found = ci;
                                break;
                            }
                        }
                        if (found == screen_cache.size()) {
                            if (screen_cache.size() >=
                                kLiftScreenMaxCachedShifts) {
                                cut_screen = false;
                            } else {
                                ScreenShiftCacheEntry entry;
                                entry.shift = total_shift;
                                if (!lift_screen_make_scale(
                                        s.LI, total_shift, entry.scale)) {
                                    cut_screen = false;
                                } else {
                                    entry.slopes.resize(
                                        screenRows.size());
                                    for (std::size_t oi = 0;
                                         oi < screenRows.size(); ++oi) {
                                        if (tick()) return false;
                                        entry.slopes[oi] =
                                            lift_screen_row_slopes(
                                                screenRows[oi],
                                                budget_delta,
                                                entry.scale);
                                    }
                                    screen_cache.push_back(
                                        std::move(entry));
                                    found = screen_cache.size() - 1;
                                }
                            }
                        }
                        if (cut_screen) {
                            cut_slopes = &screen_cache[found].slopes;
                            cut_prices = lift_screen_cut_prices(
                                cut.pn, cut.pd,
                                screen_cache[found].scale);
                        }
                    }
                }
                struct ThreatItem {
                    bool valid = false;
                    std::size_t idx = 0;
                    N corr = 0;
                };
                constexpr int kLocalThreat = 6;
                ThreatItem top[kLocalThreat];
                auto add_local = [&](std::size_t idx, const N& corr) {
                    if (!(corr < 0)) return;
                    int pos = kLocalThreat;
                    for (int t = 0; t < kLocalThreat; ++t) {
                        if (!top[t].valid || corr < top[t].corr) {
                            pos = t;
                            break;
                        }
                    }
                    if (pos >= kLocalThreat) return;
                    for (int t = kLocalThreat - 1; t > pos; --t)
                        top[t] = std::move(top[t - 1]);
                    top[pos].valid = true;
                    top[pos].idx = idx;
                    top[pos].corr = corr;
                };

                N cutSum = cut.lbn;
                for (std::size_t oi = 0; oi < outside.size(); ++oi) {
                    if (tick()) return false;
                    const std::size_t idx = outside[oi];
                    const std::size_t id = rows[idx].id;
                    if (cut_screen && screenRows[oi].lossesOk) {
                        std::int64_t D = 0;
                        const std::int64_t* b =
                            &screen_b[oi * k];
                        for (std::size_t j = 0; j < k; ++j)
                            D += b[j] * cut_narrow[j];
                        if (lift_screen_can_skip(
                                screenRows[oi], (*cut_slopes)[oi],
                                cut_prices, D, screen_E))
                            continue;
                    }
                    N extra = budget_delta * cut.pd + cut.pn;
                    if (risk_active) {
                        N dot = 0;
                        for (std::size_t j = 0; j < k; ++j) {
                            if (tick()) return false;
                            dot += s.BI[id * k + j] * cutVec[j];
                        }
                        extra += N(2) * s.LI * cut.pd * dot;
                    }
                    N bestCorr = 0;
                    for (const auto& c : rows[idx].choices) {
                        if (tick()) return false;
                        if (c.shares == q[id]) continue;
                        N corr = c.loss * cut.pd + c.delta * extra;
                        if (corr < bestCorr) bestCorr = std::move(corr);
                    }
                    cutSum += bestCorr;
                    if (bestCorr < 0) add_local(idx, bestCorr);
                }
                const N need = target * cut.pd;
                if (cutSum < need) {
                    anyFail = true;
                    if (threat.empty())
                        threat.assign(rows.size(), N(0));
                    for (int t = 0; t < kLocalThreat; ++t) {
                        if (top[t].valid && top[t].corr < 0)
                            threat[top[t].idx] += -top[t].corr;
                    }
                }
                const N fl = lift_floor_div(cutSum, cut.pd);
                if (!hasFloor || fl < minFloor) {
                    hasFloor = true;
                    minFloor = fl;
                }
            }
            N Lcap = minFloor;
            if (Lcap > gap) Lcap = gap;
            if (Lcap < 0) Lcap = N(0);
            if (hasFloor) {
                if (!have_best_floor || best_floor < Lcap) {
                    have_best_floor = true;
                    best_floor = Lcap;
                }
            }
            // The completed pass certifies this floor globally. Publish it
            // before any stop check or cancellable retry/promotion can exit.
            apply_floor();
            if (stop()) return false;
            if (!anyFail && !cashUnresolved) {
                const N cand = raw - target;
                const bool exact = (target == gap) ||
                    (have_lift_witness && witness_loss == target &&
                     !stats.better_q.empty());
                if (cand < upper) {
                    upper = cand;
                    stats.method = exact ? "residual" : "margin";
                } else if (cand == upper && exact) {
                    stats.method = "residual";
                }
                return true;
            }
            if (attempt + 1 >= kLiftMaxAttempts)
                break;
            if (moderate_cash_retry && !direct_pass &&
                cashUnresolved && !outside.empty()) {
                // One bounded all-active retry. With every active row in the
                // core there are no outside choices, so exhaustion proves the
                // full gap domain; inactive rows stay fixed at q because any
                // deviation loses at least the original gap. No cut log is
                // needed (and the earlier log-cap path is not bypassed).
                for (std::size_t idx : outside) {
                    if (tick()) return false;
                    const std::size_t id = rows[idx].id;
                    if (isCore[id]) continue;
                    isCore[id] = 1;
                    coreIds.push_back(id);
                }
                if (stop()) return false;
                direct_pass = true;
                continue;
            }
            if (coreIds.size() >= kLiftMaxCore)
                break;

            const std::size_t batch = std::min<std::size_t>(
                kLiftPromoteBatch, kLiftMaxCore - coreIds.size());
            std::vector<std::size_t> chosen;
            chosen.reserve(batch);
            auto already_chosen = [&](std::size_t idx) {
                for (std::size_t c : chosen)
                    if (c == idx) return true;
                return false;
            };
            bool aborted = false;
            auto select_sign_candidates = [&](bool neg) {
                if (aborted) return;
                if (!(neg ? unresolvedNeg : unresolvedPos)) return;
                const bool haveCore = neg ? haveCoreNeg : haveCorePos;
                const N& coreMin = neg ? minCoreNeg : minCorePos;
                std::vector<std::size_t> topPos;
                topPos.reserve(batch);
                for (std::size_t ri = 0; ri < restoreRows.size(); ++ri) {
                    if (tick()) { aborted = true; return; }
                    const auto& rr = restoreRows[ri];
                    if (!(neg ? rr.hasNeg : rr.hasPos)) continue;
                    const N& minL = neg ? rr.negMinLoss : rr.posMinLoss;
                    if (haveCore && !(coreMin + minL < target)) continue;
                    const N& maxD = neg ? rr.negMaxDelta : rr.posMaxDelta;
                    std::size_t pos = topPos.size();
                    for (std::size_t t = 0; t < topPos.size(); ++t) {
                        if (tick()) { aborted = true; return; }
                        const auto& oo = restoreRows[topPos[t]];
                        const N& ol = neg ? oo.negMinLoss : oo.posMinLoss;
                        const N& od = neg ? oo.negMaxDelta : oo.posMaxDelta;
                        const bool before = (minL < ol) ||
                            (minL == ol &&
                             (maxD > od ||
                              (maxD == od &&
                               rows[rr.idx].id < rows[oo.idx].id)));
                        if (before) { pos = t; break; }
                    }
                    if (pos >= batch) continue;
                    if (topPos.size() < batch) topPos.push_back(ri);
                    else topPos.back() = ri;
                    for (std::size_t t = topPos.size() - 1; t > pos; --t) {
                        if (tick()) { aborted = true; return; }
                        topPos[t] = topPos[t - 1];
                    }
                    topPos[pos] = ri;
                }
                if (aborted) return;
                for (std::size_t ri : topPos) {
                    if (chosen.size() >= batch) break;
                    if (tick()) { aborted = true; return; }
                    const std::size_t idx = restoreRows[ri].idx;
                    if (already_chosen(idx)) continue;
                    chosen.push_back(idx);
                }
            };
            if (unresolvedNeg) select_sign_candidates(true);
            if (unresolvedPos) select_sign_candidates(false);
            if (aborted) return false;
            if (anyFail && !threat.empty()) {
                if (!lift_select_ordinary_threats(
                        outside, threat, rows, chosen, batch,
                        [&]() { return tick(); }))
                    return false;
            }
            if (chosen.empty()) break;
            for (std::size_t idx : chosen) {
                if (coreIds.size() >= kLiftMaxCore) break;
                const std::size_t id = rows[idx].id;
                if (isCore[id]) continue;
                isCore[id] = 1;
                coreIds.push_back(id);
            }
        }

        // Complete lift bounds that did not reach the dense target still give
        // an honest global loss floor; keep the earlier search as fallback.
        apply_floor();
        return false;
    }
}

} // namespace detail
