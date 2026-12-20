# LotSolve

**Optimize shares, not just weights.** · [简体中文](README.zh-CN.md) · [Mathematical model](docs/model.md) · [Proof and references](docs/theory.md) · [API](docs/api.md)

LotSolve is a C++20 library for long-only portfolio rebalancing, with an optional Python interface and JSON command-line tool. It chooses integer target holdings directly, accounting for lot sizes, locked shares, rounded fees, turnover and factor risk. You supply the forecasts and the trading rules. No external solver, market data service or brokerage connection is needed.

A feasible answer and a proven optimum are different results. LotSolve checks the portfolio independently and reports `optimal` only when its exact objective equals a certified upper bound over **all legal portfolios**, within the time limit. You can use a checked incumbent without a proof, or require a proof before accepting it.

## When is a trade worth making?

You hold ten shares of B. A and B both cost 2, trades come in lots of five, and the target market value is exactly 20. A has twice B's expected return. Moving from B to A costs one sell commission and one buy commission. Changing just the minimum commission changes the decision:

| Minimum per order | Target [A, B] | Total fees | Best model score |
| ---: | ---: | ---: | ---: |
| 0.10 | [10, 0] | 0.20 | 0.115 |
| 1.00 | [0, 10] | 0 | 0.0625 |

Here there is no risk or turnover penalty. At the higher fee, switching entirely would leave a score of only 0.025. These are synthetic inputs, not a return forecast or a benchmark.

## Build from source

Start at the repository root. Use a C++20 compiler, CMake 3.20 or newer and Boost headers including Multiprecision (on Debian/Ubuntu: `build-essential cmake libboost-dev`). On nonstandard installations pass `-DBOOST_MULTIPRECISION_INCLUDE_DIR=/path/to/include` to CMake. The directory must contain `boost/`.

### C++ only

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DLOTSOLVE_BUILD_EXAMPLES=ON
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
./build/lotsolve_example
cmake --install build --prefix "$PWD/stage"
```

The [example](examples/portfolio.cpp) uses only the [public header](include/lotsolve/lotsolve.hpp). To use the installed library in a separate project, copy `examples/portfolio.cpp` to `consumer/portfolio.cpp` and create `consumer/CMakeLists.txt`:

```cmake
cmake_minimum_required(VERSION 3.20)
project(PortfolioExample LANGUAGES CXX)
find_package(LotSolve CONFIG REQUIRED)
add_executable(portfolio portfolio.cpp)
target_link_libraries(portfolio PRIVATE LotSolve::LotSolve)
```

```sh
cmake -S consumer -B consumer/build -DCMAKE_PREFIX_PATH="$PWD/stage"
cmake --build consumer/build
./consumer/build/portfolio
```

### Python and CLI

Use a Python environment with development headers and `venv`. This builds the native extension from the checkout; pip obtains the build dependencies. For a custom Boost path, set `CMAKE_ARGS` to the CMake option above before installing.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
```

Run the example from the table:

```python
import lotsolve

problem = {
    "planning_notional": 20,
    "assets": [
        {"price": 2, "effective_alpha": 0.125,
         "max_net_buy": 10, "buy_increment": 5},
        {"price": 2, "effective_alpha": 0.0625, "current_shares": 10,
         "sellable_shares": 10, "sell_increment": 5},
    ],
    "fees": {"minimum_commission": "0.10"},
}
for minimum in ("0.10", "1.00"):
    problem["fees"]["minimum_commission"] = minimum
    result = lotsolve.solve(problem)
    if result["optimal"]:
        print(result["shares"], result["objective"])
    else:
        print("No timely proof", result["has_solution"], result["gap"])
```

The CLI reads a request from a file or standard input and prints a JSON result. See the [request format and result fields](docs/api.md).

```sh
lotsolve examples/portfolio.json
lotsolve < examples/portfolio.json
```

## Read the result before using it

- `shares` are **targets**, in input order. Subtract current shares to get signed orders. The budget is a market-value band, **not** a cash constraint including fees.
- Check `has_solution` before reading a portfolio. No checked solution does not mean infeasibility. A missing bound or gap is not zero.
- `optimal` requires an on-time exact proof. Use the `exact_*` fields for comparisons; decimal displays may round. Ties are possible. A time limit is cooperative, not a real-time guarantee.
- The inputs describe a single decision. There is no implicit exchange calendar, execution simulator, strategy or broker. See [model and limitations](docs/model.md).

## License

[Apache-2.0](LICENSE). See [NOTICE](NOTICE) and [third-party notices](THIRD_PARTY_NOTICES.txt) for attribution and dependency terms.
