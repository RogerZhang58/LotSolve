# What LotSolve optimizes

A single call chooses **target holdings**, not continuous weights to round afterwards. The previous holdings determine which trades are legal and what they cost. They are not a restriction to a neighborhood of the current portfolio.

## Model

Use a common currency and a common forecast horizon. Let $A > 0$ be the reference notional, $p_i > 0$ the price per share, $q_i^0$ the current shares and $q_i$ the target shares. Define

$$
w_i=p_i q_i/A,\qquad w_i^0=p_i q_i^0/A,\qquad g=B^\mathsf{T} w,\qquad V=g^\mathsf{T} F g+\sum_i d_i w_i^2.
$$

Here $B$ has one row per asset and one column per factor. $F$ is the symmetric positive semidefinite factor covariance matrix. $d_i$ is a nonnegative specific **variance**, not a volatility. The objective is

$$
\max_q\; \alpha^\mathsf{T} w - \lambda V - \frac{1}{A}\sum_i C_i(q_i-q_i^0) - \eta\sum_i |w_i-w_i^0|.
$$

There is no factor of one half in either penalty. The model score is not realized profit. The caller supplies expected returns and risk inputs; the solver does not forecast them.

- Holdings are nonnegative integers. Rules apply to the **net order** $q_i-q_i^0$, not to the entire target. A zero trade incurs no fee. Buy and sell permissions, minimum quantities, increments, buy limits, sellable quantities and applicable odd-lot rules restrict the choices.
- The closed market-value band is $A-u \le \sum_i p_iq_i \le A+o$. The allowances $u,o$ are currency amounts. Fees enter the objective; the market-value band is **not** a cash constraint inclusive of fees. With a variance limit $H$, require $V \le H$ as well.
- Fees are evaluated per asset and net side. For a nonzero trade, round commission, sell tax, other charges and slippage separately to the chosen unit. Use the larger of the rounded commission and rounded minimum. Rounding the total instead gives a different problem.

## What a certificate means

[Derivation, worked examples and references](theory.md) · [中文推导与参考论文](theory.zh-CN.md)

For a checked feasible portfolio with score $J$ and a valid full-domain upper bound $G$, the unknown optimum $J^*$ satisfies

$$
J \le J^* \le G.
$$

A positive gap limits how much the **model score** could improve. Missing bounds are not zero gaps. Only exact equality of the verified endpoints proves global optimality. Multiple portfolios may attain the same optimum.

Search uses floating-point guidance. The certificate uses decimal money and fee arithmetic and the exact rational values of the binary64 return and risk inputs. A display rounded to zero, or a matrix that only becomes positive semidefinite after rounding, is not a proof. A time or search limit is not a proof of infeasibility. Time limits are cooperative, not a hard real-time guarantee.

This is a specialized long-only rebalancing model, not a general mixed-integer programming system or an order execution service.
