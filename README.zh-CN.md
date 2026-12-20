# LotSolve

**直接求目标股数，不必先求权重再取整。** · [English](README.md) · [数学模型](docs/model.md) · [最优性证明与论文](docs/theory.zh-CN.md) · [接口说明](docs/api.md)

LotSolve 是一个只做多的整数持仓优化器。核心用 C++20 编写，可单独安装，也可通过 Python 或 JSON 命令行调用。你提供预期收益、风险数据和交易规则，它在整手、可卖数量、费用、换手与风险约束下求目标股数。不需要其他求解器、行情服务或券商账户。

找到可行持仓不等于证明它最优。LotSolve 会独立复算持仓，只有在时限内证明「这个组合的精确得分等于所有合法组合的得分上界」，才返回 `optimal=true`。未证最优时，可以按你的要求决定是否接受已经复核的可行解。

## 最低佣金能改变买卖决定吗？

现在持有 B 的 10 股。A、B 的单价都是 2，每次按 5 股的整数倍买卖，要求持仓市值恰好为 20。A 的预期收益率是 B 的两倍，但换仓要付一笔卖出佣金和一笔买入佣金。只改变每笔最低佣金，最优持仓就会变：

| 每笔最低佣金 | 目标股数 [A, B] | 总费用 | 最优得分 |
| ---: | ---: | ---: | ---: |
| 0.10 | [10, 0] | 0.20 | 0.115 |
| 1.00 | [0, 10] | 0 | 0.0625 |

这里不设风险和换手惩罚。最低佣金为 1.00 时，如果全部换成 A，扣费后得分只有 0.025，不如继续持有 B。数字来自教学算例，不代表真实收益和性能测试。

## 从源码安装

以下命令从仓库根目录执行。需要支持 C++20 的编译器、CMake 3.20 或更高版本，以及含 Multiprecision 的 Boost 头文件。Debian/Ubuntu 对应 `build-essential cmake libboost-dev`。若 Boost 不在标准位置，给 CMake 增加 `-DBOOST_MULTIPRECISION_INCLUDE_DIR=/path/to/include`，该目录下应有 `boost/`。

### 只用 C++

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DLOTSOLVE_BUILD_EXAMPLES=ON
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
./build/lotsolve_example
cmake --install build --prefix "$PWD/stage"
```

[C++ 示例](examples/portfolio.cpp)只依赖[公开头文件](include/lotsolve/lotsolve.hpp)。在另一个工程里使用时，把该示例复制为 `consumer/portfolio.cpp`，再创建 `consumer/CMakeLists.txt`：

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

### Python 与命令行

需要 Python 开发头文件和 `venv`。下面从当前源码构建原生扩展，pip 会安装构建依赖。若要指定 Boost 路径，安装前把上面的参数设到环境变量 `CMAKE_ARGS`。

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
```

运行开头的算例：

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

命令行从文件或标准输入读取请求，返回 JSON。详见[输入格式和结果字段](docs/api.md)。

```sh
lotsolve examples/portfolio.json
lotsolve < examples/portfolio.json
```

## 使用结果前请检查

- `shares` 是按输入顺序排列的目标股数，减去原持仓才是买卖股数。预算约束的是持仓市值，不保证现金够支付费用。
- 先检查 `has_solution`。没有通过复核的持仓，不代表问题无解。没有上界或差距数据，也不代表差距为零。
- `optimal` 要求按时获得精确证明。比较时用 `exact_*`，不要根据显示的小数判定。可能有并列最优解。时限通过阶段检查执行，不保证硬实时返回。
- 每次调用只处理一次调仓，不内置交易日历、撮合、交易策略或下单功能。更多限制见[数学模型](docs/model.md)。

## 许可

采用 [Apache-2.0](LICENSE)，另见[署名说明](NOTICE)和[第三方许可](THIRD_PARTY_NOTICES.txt)。
