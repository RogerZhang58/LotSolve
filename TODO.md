# LotSolve TODO — v0.2.0

Planned work, not a description of v0.1.2. The goal is to find more feasible portfolios and better incumbents within the caller's time limit, without weakening the [model](docs/model.md) or the [result contract](docs/api.md).

## Search and verification

- [ ] **Exact fallback for small problems.** If the search has no feasible solution or a gap remains, estimate the product of legal per-asset state counts with a bounded, overflow-safe calculation. This is distinct from `max_states`, which caps their sum. Within a measured work budget, enumerate the full legal domain, prune only with valid bounds, and validate every candidate against the original constraints. Retain the best checked portfolio on interruption. A partial enumeration is not a proof of exhaustion.
- [ ] **Coordinated trades.** When changing one or two assets cannot restore feasibility, try a bounded set of multi-asset moves that repair the market-value band and risk together. Preserve locked shares, minimum sizes, increments and odd-lot rules. Calculate fees and turnover from net orders relative to the original holdings, not the last trial move.
- [ ] **Variance-aware improvements.** Consider alternatives that satisfy the hard variance cap even if an unconstrained candidate scores higher. A relaxed bound may guide the search, but cannot make a candidate feasible. Independently recheck improvements before replacing the incumbent. Keep an already feasible starting portfolio unless the new one is at least as good.
- [ ] **Time budget.** Avoid repeating the exact positive-semidefinite check for the same validated matrix in a single solve. Make long elimination loops interruptible. Preserve independent validation for standalone entry points. Distinguish cancellation, invalid input and an inconclusive search; never use an interrupted check as a proof.

## Regression cases and acceptance

- [ ] Add the following synthetic cases at the public API. Use an exact market-value target, no fees or penalties, and no initial holdings unless specified. Each asset can be bought at most once, in units of one. Omitted risks are zero.

| Case | Target | Prices | Expected returns | Additional rules | Expected best holdings |
| --- | ---: | --- | --- | --- | --- |
| Tight budget | 6 | 5, 4, 3, 3 | 1/4, 1/8, 0, 0 | Also try a negative second return | 0, 0, 1, 1 |
| Only feasible portfolio under a cap | 2 | 2, 1, 1 | 1/8, 0, 0 | First specific variance 1/4, portfolio variance cap 0.01 | 0, 1, 1 |
| Improve on a feasible starting portfolio | 2 | 2, 1, 1, 2 | 1/8, 1/16, 1/16, 0 | Same risk rule. Hold one unit of the fourth asset; it is sellable, with no additional buys. | 0, 1, 1, 0 |

- [ ] Check the cases against an independent exhaustive oracle. On additional small problems with and without a cap, report missed solutions, inferior results, best scores reached and optima proved **separately**. Verify legal holdings, rounded fees, exact scores and all published bounds, including bounds returned without a portfolio. No invalid portfolio, understated upper bound or false optimality claim is acceptable.
- [ ] Compare like-for-like time budgets on larger synthetic problems. Track time to first feasible candidate, end-to-end latency and termination reason. Exercise interruption before the first candidate, during improvement and during certification. Keep exact equality of verified endpoints and the overall deadline as requirements for `optimal=true`.

## 中文摘要

v0.2.0 计划补足小规模问题的精确搜索，增加多资产联动调整，并在方差上限内寻找更好的可行解。单次求解中复用已完成的风险矩阵检查，让耗时步骤能响应截止时间。以上三组反例将纳入回归测试；分别统计有没有找到解、是否找到最优解、能否证明最优，不把超时或未找到解解释为无解。
