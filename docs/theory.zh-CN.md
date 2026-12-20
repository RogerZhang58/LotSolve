# LotSolve 如何证明整数持仓全局最优

[English](theory.md) · [模型与计费口径](model.md) · [接口和返回值](api.md) · [可运行算例](../examples/portfolio.json)

**找到好持仓和证明它最优，是两个问题。** 前者可以利用浮点近似；后者要排除所有得分更高的合法持仓。记已验解得分为 $L$，全局最优值为 $J^\star$，经证明的全域上界为 $U$。只要 $L\le J^\star\le U$ 且 $L=U$，就得到了全局最优解，哪怕还有别的持仓与它并列。

最接近这个问题的论文是 Sun、Niu 和 Li 关于整手约束与因子模型的研究。其摘要明确提到用可分离结构推导拉格朗日界，再做分支定界。[1] 下文从 LotSolve 的目标函数直接推导证明，不假设两者的费用规则、搜索步骤或性能相同。

## 1. 为什么直接选股数

均值–方差模型权衡预期收益和收益方差。[2] 加入固定费用或费率折点后，直接按连续权重求解会遇到非凸成本。[3] 例如加仓一股就可能触发最低佣金，不能把一笔完整委托的费用按股数比例拆开。

设 $A>0$ 为参考金额，$p_i>0$ 为单价，$q_i^0$ 为原持股数，$S_i$ 为资产 $i$ 所有合法的非负整数目标股数。**交易规则作用于净委托** $t-q_i^0$：不交易、买卖权限、交易步长、起点、可卖量和零股规则都在形成 $S_i$ 时处理。原持仓决定可交易范围和成本，并不把求解限制在原持仓附近。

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

- $\alpha_i$ 是调用者提供的预期收益率。$B$ 每行对应一项资产，$F$ 是对称半正定的因子协方差矩阵，$d_i\ge0$ 是特异方差。$\lambda,\eta\ge0$，两项惩罚都不除以二。因子风险结构可对照 Moehle 等的式 (2)。[4]
- $C_i$ 是按净委托分项舍入后的费用，不交易为零。持仓市值满足 $\ell\le W\le u$，其中 $\ell=1-\texttt{allowed\_under}/A$，$u=1+\texttt{allowed\_over}/A$。费用进目标函数，不进这个市值区间；它不是含手续费的现金余额约束。
- 若指定方差上限 $H$，合法持仓还必须满足 $V\le H$。下文构造上界时放松这条约束，检查实际持仓时仍严格执行。扩大集合可以让上界变松，但不会让它低于原问题最优值。

## 2. 把单只资产能算的部分先算完

令 $b_i$ 为 $B$ 的第 $i$ 行转成的列向量。对每个合法股数 $t$，先算它贡献的因子暴露 $z_i(t)$ 和本地得分 $a_i(t)$：

$$
\begin{aligned}
z_i(t)&=b_i w_i(t),\\
a_i(t)&=\alpha_i w_i(t)-C_i(t-q_i^0)/A
-\eta|w_i(t)-w_i^0|-\lambda d_i w_i(t)^2,\\
g&=\sum_i z_i(q_i),\qquad
J(q)=\sum_i a_i(q_i)-\lambda g^\mathsf{T}Fg.
\end{aligned}
$$

这个改写没有近似。佣金、换手、特异风险都可逐项计算；资产之间还要通过总市值和共同因子风险一起判断。

**连续松弛。** 整数选择相当于每只资产只选一个状态。暂时允许分配非负比例 $x_{it}$，每行满足 $\sum_{t\in S_i}x_{it}=1$。在放松方差上限后，得到

$$
\begin{aligned}
\bar g&=\sum_{i,t}x_{it}z_i(t),\qquad
\ell\le \sum_{i,t}x_{it} w_i(t)\le u,\\
\Phi(x)&=\sum_{i,t}x_{it}a_i(t)-\lambda\bar g^\mathsf{T}F\bar g.
\end{aligned}
$$

每个整数解都能原样放进来，所以松弛问题的**最优值**是上界；任意一次迭代的得分却不一定是。用状态比例混合费用，不对平均股数重新收费。令 $\bar w_i=\sum_t x_{it} w_i(t)$，特异风险也按状态混合，因为

$$
\sum_t x_{it} d_i w_i(t)^2-d_i\bar w_i^2
=d_i\sum_t x_{it}\big(w_i(t)-\bar w_i\big)^2\ge 0.
$$

若改成平均权重的平方，就可能低估风险，使最大化问题的上界更松。

**为什么少数因子有帮助？** 可分离问题的凸化与耦合约束数量有关。[5] 这里可以直接数：取 $R^\mathsf{T}R=F$，记 $r=\operatorname{rank}(RB^\mathsf{T})$。固定一个松弛最优点的 $R\bar g$ 和总市值，剩下的是线性规划。除 $n$ 个行和等式外，最多再有 $r+1$ 个独立等式。取最优极点，正变量对应的列必线性无关，否则能沿零空间作双向小扰动。因此至多有 $n+r+1$ 个正变量，每行至少占一个，故**存在**至多 $r+1$ 行混合的松弛最优解。这不保证迭代点如此，也不能据此固定其他资产或断言整数差距很小。这里的 $R$ 只用于论证。

**搜索。** Frank–Wolfe（条件梯度）法用线性子问题决定改进方向。[6][7] 对当前暴露 $v=\bar g$，线性化后各状态的系数为 $a_i(t)-2\lambda v^\mathsf{T}Fz_i(t)$。给定一只资产的平均权重时，最佳线性得分落在该行点集的上凹包上。风险线性项只改变斜率，所以可以复用包上的线段，在市值区间内按边际得分分配预算。**包内点不能从整数问题删除**：它可能是唯一能凑准预算的股数。

## 3. 一个覆盖全部合法持仓的上界

取任意因子向量 $v$，取非负的预算乘子 $\mu_+,\mu_-$，记 $\rho=\mu_+-\mu_-$。它们相当于给占用预算标价，把共同的预算约束拆成各行可以独立计算的项。这是拉格朗日松弛在最大化问题中的用法。[8]

$$
\begin{aligned}
s_i(t)&=a_i(t)-2\lambda v^\mathsf{T}Fz_i(t)-\rho w_i(t),\\
m_i&=\max_{t\in S_i}s_i(t),\qquad \delta_i(t)=m_i-s_i(t),\\
G_0&=\lambda v^\mathsf{T}Fv+\mu_+u-\mu_-\ell+\sum_i m_i.
\end{aligned}
$$

$m_i$ 必须是整行合法状态的最大值。$\delta_i(t)$ 表示选择状态 $t$ 比该行最高分少多少。把上式代回，利用 $\sum_i z_i(q_i)=g$ 和 $\sum_i w_i=W$，合并交叉项并配方，得到

$$
\boxed{\begin{aligned}
G_0-J(q)={}&\sum_i\delta_i(q_i)\\
&+\lambda(g-v)^\mathsf{T}F(g-v)\\
&+\mu_+(u-W)+\mu_-(W-\ell)\ \ge 0.
\end{aligned}}
$$

右边依次是**单股选择损失、风险曲面的切线误差、预算余量的标价**。第一项由逐行取最大值得到，第二项由 $F$ 半正定及 $\lambda\ge0$ 得到，后两项由预算可行及乘子非负得到。每项都非负，所以 $G_0$ 是全域上界。

这条恒等式解释了搜索和证明为什么可以分开：**不要求 Frank–Wolfe 已收敛，也不要求整数问题满足强对偶。** 切点和价格选得差会使界变松，不能使正确复算的界失效。代码用浮点数挑选这些参数，再用精确算术核算上界，不把搜索阶段的估计值当作证书。

## 4. 上界高于已验解时，如何缩小搜索范围

设 $\hat q$ 已通过独立复算，$L=J(\hat q)$，初始差距 $\Delta=G_0-L$。若 $\Delta=0$ 已经证完。否则，由上面的恒等式，任何严格更优解都必须满足

$$
J(q)>L\quad\Longrightarrow\quad
\sum_i\delta_i(q_i)\le G_0-J(q)<\Delta.
$$

所以某个状态只要损失达到 $\Delta$，就不可能出现在**严格更优**的组合中。等号处可能存在并列最优解；这里要证明最优值，不是枚举所有并列解。

**排除整行。** 对每行，找出不选当前股数时的最小损失，空集取 $+\infty$：

$$
e_i=\min_{t\in S_i,\ t\ne\hat q_i}\delta_i(t),\qquad e=\min_i e_i.
$$

任何不同于 $\hat q$ 的组合至少要换一行，所以 $U=\max\{L,G_0-e\}$ 仍是上界。若没有替代状态或 $e\ge\Delta$，当前解即为全局最优。注意替代状态是相对**当前候选** $\hat q$，费用仍相对**原持仓** $q^0$。

**处理剩余组合。** 选 $0<T\le\Delta$。在总行损失小于 $T$ 的窗口内，把 $e_i<T/2$ 的行放入核心区。其余行至多改变一行，否则两行的损失已达到 $T$。这解释了大问题中为什么能分开检查核心组合和单行偏离。若 $T<\Delta$，只搜完这个窄窗口仍不够，必须另外覆盖其余可能改进的组合，或用有效的界排除它们。分支可用剩余市值范围、行损失和风险余项剪枝。资源耗尽不代表剩余分支已经证明完毕。

若证明所有合法组合的总损失 $G_0-J(q)$ 至少为 $D$，即可把上界降到 $G_0-D$。这里的总损失包括风险和预算项。若找到了更好的候选，先独立复算它的可行性和得分，再比较新的上下界。启用方差上限时，放松上限得到的改进点不能直接当作可行解。

## 5. 两个可以手算的例子

### 仅改变最低佣金

沿用[示例](../examples/portfolio.json)：参考金额 20，两只资产单价均为 2，原持仓为 $(0,10)$，每次按 5 股增减，持仓市值必须恰好为 20。两项预期收益率分别为 $1/8$ 和 $1/16$，没有风险或换手惩罚。若换仓，一买一卖都要付最低佣金 $c$。

| 目标股数 | 每笔 0.10 时的得分 | 每笔 1.00 时的得分 |
| --- | ---: | ---: |
| (0, 10) | 1/16 | **1/16** |
| (5, 5) | 67/800 | −1/160 |
| (10, 0) | **23/200** | 1/40 |

不用枚举组合也能证明。取 $\mu_+=3/32,\ \mu_-=0$，两只资产各自只需比较权重 $0,1/2,1$。当 $c=0.10$ 时，每笔费用除以参考金额等于 $1/200$，故

$$
\begin{aligned}
\max s_A&=1/8-1/200-3/32=21/800,\\
\max s_B&=-1/200,\\
G_0&=3/32+21/800-1/200=23/200.
\end{aligned}
$$

上界正好由 $(10,0)$ 达到。若 $c=1.00$，同一预算价格下两行最大值变为 $0$ 与 $-1/32$，上界为 $1/16$，不交易就能达到。这里的价格是为手算选的，实际求解器可能经其他路径证明同一结果。

### 连续问题已经最优，整数证明还没结束

设参考金额和两只资产的单价都是 1，每只只能持有 0 或 1 股，恰好满仓。令 $B=F=I_2$，$\lambda=1$，预期收益、特异风险、费用和换手惩罚均为零。若第一只的松弛权重为 $x$，则

$$
\Phi(x)=-x^2-(1-x)^2=-\tfrac12-2(x-\tfrac12)^2.
$$

$x=1/2$ 时连续目标最优，Frank–Wolfe 间隙为零。但合法整数解只能是 $(1,0)$ 或 $(0,1)$，得分均为 $-1$。从 $-1/2$ 到 $-1$ 的差距不能靠多做连续迭代消除。按两种整数选择分别定界后，才能把全域上界收紧到 $-1$。

## 6. 从公式查到代码

| 要核对的内容 | 实现入口 |
| --- | --- |
| 合法股数、分项计费 | [domain.cpp](../cpp/domain.cpp)、[fees.cpp](../cpp/fees.cpp) |
| 状态得分、条件梯度、预算线性子问题 | [root_fast.cpp](../cpp/root_fast.cpp) 的 `run_fw`、[root_fast_linear.hpp](../cpp/root_fast_linear.hpp) |
| 精确半正定检查、切点与预算上界 | [proof_psd.cpp](../cpp/proof_psd.cpp)、[root_cert.cpp](../cpp/root_cert.cpp) |
| 排除、剩余搜索、区间定界、扩大覆盖 | [root_strict.hpp](../cpp/root_strict.hpp)、[box](../cpp/root_strict_box.hpp)、[lift](../cpp/root_strict_lift.hpp) |
| 独立复算与最终判断 | [proof_point.cpp](../cpp/proof_point.cpp)、[lotsolve.cpp](../src/lotsolve.cpp) 的 `audit` 和 `finish` |

金额按接口约定的十进制语义处理，收益与风险参数按所输入的 binary64 数值精确复算。`exact_objective` 是已验解的得分，`exact_upper_bound` 是最终界，未必等于初始的 $G_0$。当二者都可用时，`exact_gap` 为它们之差。只有通过验解、上下界精确相等且未超过总体时限，`optimal` 才为真。显示为零、缺少上界或只看 `proof_method` 都不能代替这个判断。最优性针对给定模型，不验证收益预测，也不保证任意实例都能在时限内证完。

## 7. 延伸阅读及适用范围

- 想看另一种把 Frank–Wolfe 与整数分支定界结合的方法，可读 Hendrych 等。[9] 其线性子问题调用混合整数求解器；LotSolve 使用上面的逐资产状态和市值结构。Moehle 等的 ADMM 启发式也不是本版本的求解路径。[4]
- 研究持仓数量上限时，可读 Li 等的整手与凹交易费用模型、Xu 等的基数约束分支定界，以及 Bertsimas 和 Cory-Wright 的稀疏组合方法。[10][11][12] **交易步长不等于持仓数量上限**，本模型没有附加持仓数量限制。

以下列出方法依据和相关工作，不表示复现了论文算法或采用了论文代码。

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
