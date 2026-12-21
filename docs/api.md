# LotSolve API

Both interfaces call the same native solver. [Model](model.md) · [C++ types](../include/lotsolve/lotsolve.hpp) · [Runnable request](../examples/portfolio.json)

| Interface | Call or input | Output |
| --- | --- | --- |
| C++20 | `lotsolve::solve(problem, options)`; `options` defaults to `lotsolve::Options{}` | `lotsolve::Result` |
| Python | `lotsolve.solve(problem)` or `lotsolve.solve(problem, options)` with dictionaries | A dictionary |
| CLI | `lotsolve [FILE]`; omit the filename to read standard input. The top-level object has a `problem` and optional `options`. | One JSON object on standard output |

For example, a minimal JSON request is:

```json
{
  "problem": {
    "planning_notional": 20,
    "assets": [{"price": 2, "max_net_buy": 10, "buy_increment": 5}]
  },
  "options": {"time_limit_seconds": 2}
}
```

Use finite numbers, integer share counts, actual booleans for flags and **strings** for fee amounts and rates. Unknown keys and duplicate JSON keys are errors. An invalid request is distinct from a valid solve without a portfolio. The CLI reports input errors on standard error with a nonzero exit status. A successful process exit only means the call completed: inspect the result flags.

Money fields (`planning_notional`, `allowed_under`, `allowed_over` and asset
`price`) use the shortest decimal that round-trips to their native binary64
value. Python integer inputs and JSON numeric tokens must equal that decimal
in value. For example, JSON `0.1`, `1.10` and `1e1` are accepted by this check.
`9007199254740993`, `10.0000000000000001` and a nonzero amount that underflows
to zero are rejected when conversion changes their value. Monetary strings
and booleans are invalid. Python floats are already binary64, so their
canonical decimal is used directly and precision lost before the call cannot
be recovered. Risk, alpha and penalty fields continue to use binary64.

## Problem

`assets` is a nonempty ordered list. `planning_notional` is a positive amount in the same currency as prices and fees. No default currency or exchange is assumed.

| Field | Default | Meaning |
| --- | --- | --- |
| `allowed_under`, `allowed_over` | 0, 0 | Nonnegative currency amounts below and above the reference notional. Both zero means an exact market-value target. |
| `factor_covariance` | `[]` | Flat row-major array of length *k* × *k* for *k* factor loadings per asset. Must be symmetric and positive semidefinite. For no factors leave both this and every asset's loadings empty. |
| `risk_penalty`, `turnover_penalty` | 0, 0 | Nonnegative penalties for variance and total absolute change in weights. |
| `variance_cap` | none | Optional nonnegative limit on portfolio variance. Zero is an active constraint. |
| `fees` | zero fees | Per-order schedule described below. |

### Asset

| Field | Default | Meaning |
| --- | --- | --- |
| `name` | empty string | Optional label; results are positional. |
| `price` | required | Positive price per share. |
| `effective_alpha` | 0 | Expected return as a fraction, not a percentage. |
| `specific_variance`, `factor_loadings` | 0, `[]` | Nonnegative residual variance and a list of *k* exposures in covariance order. |
| `current_shares`, `sellable_shares` | 0, 0 | Current holding and the portion available to sell. The latter cannot exceed the former. |
| `max_net_buy` | 0 | Maximum additional shares to buy, **not** a cap on total holdings. Set explicitly to allow buying. |
| `buy_allowed`, `sell_allowed` | true, true | Direction permissions. A zero trade remains available. |
| `buy_increment`, `sell_increment` | 1, 1 | Positive share increments for regular orders. |
| `min_buy_shares`, `min_sell_shares` | 0, 0 | A positive minimum must be a multiple of the respective increment. Zero means one increment for regular trades. |
| `odd_lot_sell` | false | Also allow sale of the current holding's nonzero remainder modulo `sell_increment`, alone or with a permissible regular sale. |

Counts are nonnegative and limited to 2⁵³−1, including reachable holdings. When a positive `min_sell_shares` exceeds the entire current holding, the whole balance can be sold if selling is enabled and all shares are available, independently of the odd-lot flag. Always set sellability explicitly. These are modeling choices, not live exchange rules.

### Fees

`rounding` is `half_up` (default), `ceiling` or `floor` in Python and JSON; the C++ equivalents are `lotsolve::Rounding::HalfUp`, `Ceiling` and `Floor`. `rounding_unit` is a positive decimal string, default `"0.01"`. All other fee fields default to `"0"`:

- `minimum_commission`: amount per nonzero net order, in currency units.
- `commission_rate`, `sell_tax_rate`, `buy_other_rate`, `sell_other_rate`, `buy_slippage_rate`, `sell_slippage_rate`: nonnegative decimal rate strings. For example, `"0.001"` means 0.1% of traded value.

## Options

| Field | Default | Meaning |
| --- | ---: | --- |
| `time_limit_seconds` | 2 | Nonnegative cooperative time budget from entry to the C++ solver, including input preparation, search, certification and audit. Excludes JSON, Python binding conversions and caller I/O. Zero requests immediate expiry. |
| `iterations` | 80 | Nonnegative search iteration limit, clamped to 80. This is not the number of proofs or legal portfolios. |
| `max_states` | 5000000 | Positive capacity for the sum of per-asset state counts, **not** the size of their Cartesian product. Exceeding capacity can raise an error; no smaller domain is silently substituted. |
| `warm_start_old_holdings` | true | Use the current holdings as a search seed if they satisfy the current constraints. Set to false to skip this seed. Current holdings still determine legal trades, fees and turnover. Python and JSON require a boolean. |

The cooperative deadline applies in both modes. If it prevents the independent
audit from running, the solve can return without a checked portfolio even after
search has observed a feasible candidate.

## Result

1. Check `has_solution`. Only then are `shares`, `market_value`, `fee` and `objective` meaningful. These holdings have passed an independent feasibility and score check. If false, there is no checked solution; do not interpret default values as a zero portfolio.
2. Check `optimal`. This requires a verified solution and a matching full-domain bound before the overall deadline. `timed_out` refers to the overall budget. `search_timed_out` and `certificate_timed_out` refer to phase budgets; one phase reaching its limit need not exhaust the total budget.
3. `upper_bound` is optional. When both endpoints exist, `gap` is the absolute difference `upper_bound - objective` in score units. Missing optional values are `std::nullopt`, Python `None` or JSON `null`.
4. `exact_market_value`, `exact_fee`, `exact_objective`, `exact_upper_bound` and `exact_gap` hold fractions with decimal string fields `numerator` and `denominator`. These are authoritative; floating-point fields are for display. In Python, use `fractions.Fraction(int(f["numerator"]), int(f["denominator"]))` for an available fraction `f`.
5. Diagnostics: `elapsed_seconds`, `search_seconds`, `certificate_seconds`, `search_states`, `proof_states`, `proof_method`. Times are not additive: the overall clock also covers preparation and checks. The method name is diagnostic, not an optimality test.

- `warm_start_used` is true when search accepted the current holdings as a feasible seed.
- `first_feasible_seconds` measures time from entry to the C++ solver to the first feasible candidate observed by search. It is optional and can be present even when the solve returns without an audited solution.
- `iterations` counts completed search iterations.
- `promoted` is true when the solver independently audited and adopted a strictly better candidate from the certificate phase.

Invalid data may cause a C++ exception or a Python error. A deadline can stop processing before all input checks. Do not use a time-limited solve as an input validator.
