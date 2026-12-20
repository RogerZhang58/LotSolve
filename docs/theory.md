# How LotSolve proves global optimality for integer holdings

[简体中文](theory.zh-CN.md) · [Model and fee conventions](model.md) · [API and results](api.md) · [Runnable example](../examples/portfolio.json)

**Finding a good portfolio and proving that it is optimal are different tasks.** Floating-point guidance helps with the first. The second requires ruling out every feasible portfolio with a higher score. If a checked portfolio scores $L$ and a certified upper bound $U$ covers the whole feasible set, then $L\le J^\star\le U$. Equality of the endpoints proves global optimality, not uniqueness.

A close precedent is the factor model with roundlot constraints studied by Sun, Niu and Li. Their abstract describes exploiting separability to derive Lagrangian bounds and using branch and bound.[1] The proof below follows directly from LotSolve's objective. It does not assume identical fees, search procedures or performance.

## 1. Why choose shares directly?

Mean–variance selection trades expected return against return variance.[2] Fixed fees or breakpoints can make a continuous transaction-cost model nonconvex.[3] Buying even one share can incur a minimum commission. A fraction of a full order need not cost the same fraction of its fee.

Let $A>0$ be the reference notional, $p_i>0$ the price, $q_i^0$ the current holding and $S_i$ the complete set of legal nonnegative integer target holdings for asset $i$. **Trading rules apply to the net order** $t-q_i^0$. Each row accounts for no trade, direction permissions, increments, minima, limits, sellable shares and odd lots. Current holdings determine costs and legality, not a local search radius.

$$
\begin{aligned}
w_i(t)&=p_i t/A, & w_i^0&=w_i(q_i^0), & w_i&=w_i(q_i),\\
W&=\sum_i w_i, & g&=B^\mathsf{T}w, & V&=g^\mathsf{T}Fg+\sum_i d_iw_i^2.
\end{aligned}
$$

$$
\max_{q_i\in S_i}\ J(q)=\alpha^\mathsf{T}w-\lambda V
-\frac{1}{A}\sum_i C_i(q_i-q_i^0)-\eta\sum_i |w_i-w_i^0|.
$$

- The caller supplies expected returns $\alpha_i$. The rows of $B$ are asset exposures, $F$ is a symmetric positive semidefinite factor covariance matrix, and $d_i\ge0$ are specific variances. Both $\lambda$ and $\eta$ are nonnegative. Neither penalty has a factor of one half. Compare the factor model in equation (2) of Moehle et al.[4]
- $C_i$ is the sum of separately rounded charges for the net order, zero for no trade. Market value must satisfy $\ell\le W\le u$, where $\ell=1-\texttt{allowed\_under}/A$ and $u=1+\texttt{allowed\_over}/A$. Fees enter the score, not this band. This is not a cash constraint inclusive of fees.
- With a variance cap $H$, a feasible portfolio must also satisfy $V\le H$. We drop this constraint to derive the bound below, but enforce it when checking a portfolio. Enlarging the set can weaken the bound, never put it below the original optimum.

## 2. Separate the work by asset

Let $b_i$ be row $i$ of $B$ transposed. Each legal target $t$ contributes an exposure vector $z_i(t)$ and a local score $a_i(t)$:

$$
\begin{aligned}
z_i(t)&=b_i w_i(t),\\
a_i(t)&=\alpha_i w_i(t)-C_i(t-q_i^0)/A
-\eta|w_i(t)-w_i^0|-\lambda d_i w_i(t)^2,\\
g&=\sum_i z_i(q_i),\qquad
J(q)=\sum_i a_i(q_i)-\lambda g^\mathsf{T}Fg.
\end{aligned}
$$

This is an exact rearrangement. Fees, turnover and specific risk are local. Market value and common factor risk still couple the rows.

**Continuous relaxation.** An integer portfolio selects a single state in each row. Allow nonnegative mixtures $x_{it}$ with $\sum_{t\in S_i}x_{it}=1$ instead. With the cap relaxed, the problem is to maximize

$$
\begin{aligned}
\bar g&=\sum_{i,t}x_{it}z_i(t),\qquad
\ell\le \sum_{i,t}x_{it} w_i(t)\le u,\\
\Phi(x)&=\sum_{i,t}x_{it}a_i(t)-\lambda\bar g^\mathsf{T}F\bar g.
\end{aligned}
$$

Every integer choice embeds unchanged, so the **optimum** of the relaxation is an upper bound. A single iterate's score need not be. Mix the fees of the states; do not charge a new fee on the average trade. Mix specific variances at the state level too. Writing $\bar w_i=\sum_t x_{it}w_i(t)$ gives

$$
\sum_t x_{it} d_i w_i(t)^2-d_i\bar w_i^2
=d_i\sum_t x_{it}\big(w_i(t)-\bar w_i\big)^2\ge 0.
$$

Squaring the average weight instead can understate risk and give a weaker upper bound.

**Why can a few factors help?** The number of coupling constraints matters in convexifying separable problems.[5] Here is a direct counting argument. Take $R^\mathsf{T}R=F$ and $r=\operatorname{rank}(RB^\mathsf{T})$. At a relaxed optimum, fix $R\bar g$ and the total market value. What remains is a linear program with at most $r+1$ independent equations besides the $n$ row sums. Take an optimal extreme point. Columns for its positive entries must be independent: a dependence would permit small perturbations in both directions. There are thus at most $n+r+1$ positive entries, at least one per row. **Some** relaxed optimum mixes at most $r+1$ rows. This does not describe every iterate, justify fixing other rows, or guarantee a small integer gap. The factorization $R$ is only for this argument.

**Search.** Frank–Wolfe (conditional gradient) uses a linear subproblem to choose a direction.[6][7] At exposure $v=\bar g$, the linearized state coefficient is $a_i(t)-2\lambda v^\mathsf{T}Fz_i(t)$. At any fixed mean weight in one row, its best linear score lies on the upper concave envelope of the row's points. The linear risk term only shifts the slopes, so the search can reuse hull segments and allocate budget by marginal score within the band. **Do not remove points below the hull from the integer problem.** One of them might be the only way to hit the budget exactly.

## 3. An upper bound on every feasible portfolio

Choose any factor vector $v$ and nonnegative budget multipliers $\mu_+,\mu_-$. Write $\rho=\mu_+-\mu_-$. Pricing the shared budget lets us maximize a modified score independently in each row. This is Lagrangian relaxation for a maximization problem.[8]

$$
\begin{aligned}
s_i(t)&=a_i(t)-2\lambda v^\mathsf{T}Fz_i(t)-\rho w_i(t),\\
m_i&=\max_{t\in S_i}s_i(t),\qquad \delta_i(t)=m_i-s_i(t),\\
G_0&=\lambda v^\mathsf{T}Fv+\mu_+u-\mu_-\ell+\sum_i m_i.
\end{aligned}
$$

The maximum $m_i$ must cover the full legal row. The loss $\delta_i(t)$ measures how far state $t$ falls below that maximum. Substitute the definitions, use $\sum_i z_i(q_i)=g$ and $\sum_i w_i=W$, and complete the square:

$$
\boxed{\begin{aligned}
G_0-J(q)={}&\sum_i\delta_i(q_i)\\
&+\lambda(g-v)^\mathsf{T}F(g-v)\\
&+\mu_+(u-W)+\mu_-(W-\ell)\ \ge 0.
\end{aligned}}
$$

The terms are **row losses, the error of the risk tangent, and priced budget slack**. The row maxima make the first nonnegative. Positive semidefiniteness of $F$ and $\lambda\ge0$ give the second. Feasibility and nonnegative multipliers give the last two. Thus $G_0$ is a full-domain upper bound.

**Neither convergence of Frank–Wolfe nor strong duality for the integer problem is required.** Poor choices of tangent or prices may give a loose bound, not an invalid one. The search proposes these parameters in floating point. Certification recomputes the bound in exact arithmetic; it does not trust the search estimate.

## 4. When the bound is above the incumbent

Let $\hat q$ be an independently checked portfolio, $L=J(\hat q)$ and $\Delta=G_0-L$. If $\Delta=0$, we are done. Otherwise every strictly better portfolio satisfies

$$
J(q)>L\quad\Longrightarrow\quad
\sum_i\delta_i(q_i)\le G_0-J(q)<\Delta.
$$

Consequently a state with loss at least $\Delta$ cannot occur in a **strict improvement**. A tie may be left out. The aim is to prove the optimal value, not enumerate all maximizers.

**Row exclusion.** Find the cheapest departure from the incumbent in each row, taking the minimum of an empty set as $+\infty$:

$$
e_i=\min_{t\in S_i,\ t\ne\hat q_i}\delta_i(t),\qquad e=\min_i e_i.
$$

Every other portfolio changes at least one row. Hence $U=\max\{L,G_0-e\}$ remains an upper bound. If no alternative exists or $e\ge\Delta$, the incumbent is optimal. Departures here refer to **the candidate** $\hat q$; fees still refer to **the original holdings** $q^0$.

**Residual search.** Choose $0<T\le\Delta$. Within a window of total row loss below $T$, define the core by $e_i<T/2$. At most one row outside the core can change: two departures already cost at least $T$. This allows a large problem to be split into core choices and single departures. Completing only a narrow window $T<\Delta$ is insufficient unless all remaining potential improvements are covered or bounded separately. Branches can be pruned using remaining market-value ranges, row losses and bounds on the risk remainder. Reaching a work limit does not prove exhaustion.

A proved lower bound $D$ on the total loss $G_0-J(q)$ for every feasible portfolio lowers the upper bound to $G_0-D$. This loss includes the risk and budget terms. If a better candidate is found, check it independently before comparing the new endpoints. With a variance cap, an improvement in the cap-relaxed problem need not be feasible.

## 5. Two examples to check by hand

### Only the minimum commission changes

In the [sample request](../examples/portfolio.json), the notional is 20, both prices are 2, the starting holdings are $(0,10)$, the increment is five shares and market value must equal 20. Expected returns are $1/8$ and $1/16$. There is no risk or turnover penalty. Switching incurs one buy and one sell, each costing the minimum $c$.

| Target shares | Score at 0.10 per order | Score at 1.00 per order |
| --- | ---: | ---: |
| (0, 10) | 1/16 | **1/16** |
| (5, 5) | 67/800 | −1/160 |
| (10, 0) | **23/200** | 1/40 |

We can also prove the result without enumerating portfolios. Set $\mu_+=3/32,\ \mu_-=0$. Compare weights $0,1/2,1$ separately in each row. At $c=0.10$, the fee per order divided by the notional is $1/200$, so

$$
\begin{aligned}
\max s_A&=1/8-1/200-3/32=21/800,\\
\max s_B&=-1/200,\\
G_0&=3/32+21/800-1/200=23/200.
\end{aligned}
$$

The portfolio $(10,0)$ attains the bound. At $c=1.00$ the same budget price gives row maxima $0$ and $-1/32$. The bound is $1/16$, attained by not trading. The price is chosen for hand calculation; the solver may reach the same proof by a different route.

### Solving the relaxation is not enough

Set both prices and the notional to 1. Each asset permits zero or one share, and the portfolio must be fully invested. Take $B=F=I_2$, $\lambda=1$, and zero expected returns, specific risk, fees and turnover penalty. For relaxed weight $x$ in the first asset,

$$
\Phi(x)=-x^2-(1-x)^2=-\tfrac12-2(x-\tfrac12)^2.
$$

At $x=1/2$ the relaxation is optimal and the Frank–Wolfe gap is zero. But the only integer portfolios are $(1,0)$ and $(0,1)$, both scoring $-1$. More continuous iterations cannot close the difference between $-1/2$ and $-1$. Bounding the two integer choices separately brings the global upper bound down to $-1$.

## 6. From the equations to the implementation

| What to inspect | Entry points |
| --- | --- |
| Legal states and component fees | [domain.cpp](../cpp/domain.cpp), [fees.cpp](../cpp/fees.cpp) |
| State scores, conditional gradient and linear budget problem | `run_fw` in [root_fast.cpp](../cpp/root_fast.cpp), [root_fast_linear.hpp](../cpp/root_fast_linear.hpp) |
| Exact PSD check, tangent and budget bound | [proof_psd.cpp](../cpp/proof_psd.cpp), [root_cert.cpp](../cpp/root_cert.cpp) |
| Exclusion, residual search, interval bounds and wider coverage | [root_strict.hpp](../cpp/root_strict.hpp), [box](../cpp/root_strict_box.hpp), [lift](../cpp/root_strict_lift.hpp) |
| Independent evaluation and final decision | [proof_point.cpp](../cpp/proof_point.cpp), `audit` and `finish` in [lotsolve.cpp](../src/lotsolve.cpp) |

Money uses the API's decimal conventions. Return and risk parameters are checked at their exact input binary64 values. `exact_objective` is the checked score. `exact_upper_bound` is the final bound, not necessarily $G_0$. When both exist, `exact_gap` is their difference. `optimal` requires a checked portfolio, exact equality and completion before the overall deadline. A displayed zero, a missing bound, or `proof_method` alone is not a certificate. Optimality concerns the supplied model. It does not validate forecasts or promise a proof within a fixed time for every instance.

## 7. Related approaches and scope

- For another way of combining Frank–Wolfe with integer branch and bound, see Hendrych et al.[9] Their linear oracle calls a mixed-integer solver. LotSolve uses the row and market-value structure above. The ADMM heuristic of Moehle et al. is not the search path here either.[4]
- For a cap on the number of positions, see the lot model with concave transaction costs of Li et al., the cardinality-constrained branch and bound of Xu et al., and the sparse portfolio method of Bertsimas and Cory-Wright.[10][11][12] **A trading increment is not a cardinality cap.** This model does not impose the latter.

These references provide foundations and comparisons, not a claim of reproducing the papers or using their code.

## Sources

[1] https://doi.org/10.1080/02331930902741747 — Sun, Niu & Li (2009). An exact algorithm for factor model in portfolio selection with roundlot constraints. Optimization 58(3), 305–318.

[2] https://doi.org/10.1111/j.1540-6261.1952.tb01525.x — Markowitz (1952). Portfolio Selection. The Journal of Finance 7(1), 77–91.

[3] https://doi.org/10.1007/s10479-006-0145-1 — Lobo, Fazel & Boyd (2007). Portfolio optimization with linear and fixed transaction costs. Annals of Operations Research 152, 341–365.

[4] https://arxiv.org/pdf/2103.05455 — Moehle, Gindi, Boyd & Kochenderfer. Portfolio Construction as Linearly Constrained Separable Optimization. arXiv:2103.05455.

[5] https://arxiv.org/pdf/1410.4158 — Udell & Boyd. Bounding Duality Gap for Separable Problems with Linear Constraints. arXiv:1410.4158.

[6] https://doi.org/10.1002/nav.3800030109 — Frank & Wolfe (1956). An algorithm for quadratic programming. Naval Research Logistics Quarterly.

[7] https://proceedings.mlr.press/v28/jaggi13.html — Jaggi (2013). Revisiting Frank-Wolfe: Projection-Free Sparse Convex Optimization. ICML, PMLR 28(1), 427–435.

[8] https://doi.org/10.1287/mnsc.27.1.1 — Fisher (1981). The Lagrangian Relaxation Method for Solving Integer Programming Problems. Management Science.

[9] https://arxiv.org/pdf/2208.11010 — Hendrych, Troppens, Besançon & Pokutta. Convex mixed-integer optimization with Frank-Wolfe methods. arXiv:2208.11010.

[10] https://doi.org/10.1111/j.1467-9965.2006.00262.x — Li, Sun & Wang (2006). Optimal Lot Solution to Cardinality Constrained Mean–Variance Formulation for Portfolio Selection. Mathematical Finance.

[11] https://doi.org/10.1287/ijoc.2022.0344 — Xu, Tang, Yiu & Peng. An Efficient Global Optimal Method for Cardinality Constrained Portfolio Optimization. INFORMS Journal on Computing.

[12] https://doi.org/10.1287/ijoc.2021.1127 — Bertsimas & Cory-Wright (2022). A Scalable Algorithm for Sparse Portfolio Selection. INFORMS Journal on Computing 34(3), 1489–1511.
