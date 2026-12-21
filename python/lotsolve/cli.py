import argparse
import json
import math
import sys
from decimal import Decimal, InvalidOperation

from . import solve
from ._native import _canonical_money


class _RequestParser(argparse.ArgumentParser):
    def error(self, message):
        super().error("invalid command-line arguments")


class _JSONFloat(float):
    def __new__(cls, token):
        value = super().__new__(cls, token)
        value.token = token
        return value


class _ObjectPairs(list):
    pass


def _reject_constant(value):
    raise ValueError("invalid JSON constant")


def _decode(value, path="request"):
    if isinstance(value, _ObjectPairs):
        result = {}
        for key, item in value:
            if key in result:
                raise ValueError(f"duplicate JSON field in {path}")
            child = f"{path}.{key}" if key in {"problem", "options", "assets", "fees"} else path
            result[key] = _decode(item, child)
        return result
    if isinstance(value, list):
        return [_decode(item, f"{path}[{index}]") for index, item in enumerate(value)]
    return value


def _check_money(obj, field, path):
    value = obj.get(field)
    if isinstance(value, _JSONFloat):
        if value == 0:
            # JSON already validated the token. Only the significand decides
            # whether it is zero, even when Decimal cannot represent the exponent.
            significand = value.token.lower().partition("e")[0]
            matches = not significand.strip("-0.")
        else:
            try:
                matches = math.isfinite(value) and (
                    Decimal(value.token) == Decimal(_canonical_money(value))
                )
            except InvalidOperation:
                matches = False
        if not matches:
            raise ValueError(f"{path}.{field} loses precision in canonical decimal")


def _load(source):
    try:
        raw = json.load(
            source,
            parse_float=_JSONFloat,
            parse_constant=_reject_constant,
            object_pairs_hook=_ObjectPairs,
        )
    except (ValueError, ArithmeticError, RecursionError):
        raise ValueError("invalid JSON request") from None
    return _decode(raw)


def main():
    parser = _RequestParser(description="Solve a LotSolve JSON request.")
    parser.add_argument(
        "file", nargs="?", help="request file (default: standard input)"
    )
    args = parser.parse_args()

    try:
        if args.file is None:
            request = _load(sys.stdin)
        else:
            try:
                source = open(args.file, encoding="utf-8")
            except (OSError, ValueError):
                raise OSError("could not read request") from None
            with source:
                request = _load(source)
        if not isinstance(request, dict) or "problem" not in request:
            raise ValueError("expected a JSON object with a problem field")
        if request.keys() - {"problem", "options"}:
            raise ValueError("unknown request field")

        problem = request["problem"]
        if isinstance(problem, dict):
            for field in ("planning_notional", "allowed_under", "allowed_over"):
                _check_money(problem, field, "problem")
            assets = problem.get("assets")
            if isinstance(assets, list):
                for index, asset in enumerate(assets):
                    if isinstance(asset, dict):
                        _check_money(asset, "price", f"problem.assets[{index}]")

        result = solve(problem, request.get("options", {}))
        # An exact fraction can exceed the range of its floating-point display.
        for key, value in result.items():
            if isinstance(value, float) and not math.isfinite(value):
                result[key] = None
        print(json.dumps(result, allow_nan=False))
    except OSError:
        print("lotsolve: could not read request", file=sys.stderr)
        return 1
    except RecursionError:
        print("lotsolve: request nesting is too deep", file=sys.stderr)
        return 1
    except (TypeError, ValueError, ArithmeticError, RuntimeError) as error:
        print(f"lotsolve: {error}", file=sys.stderr)
        return 1
    return 0
