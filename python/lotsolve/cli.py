import argparse
import json
import math
import sys

from . import solve


def _reject_constant(value):
    raise ValueError(f"invalid JSON constant {value}")


def main():
    parser = argparse.ArgumentParser(description="Solve a LotSolve JSON request.")
    parser.add_argument(
        "file", nargs="?", help="request file (default: standard input)"
    )
    args = parser.parse_args()

    try:
        if args.file is None:
            request = json.load(sys.stdin, parse_constant=_reject_constant)
        else:
            with open(args.file, encoding="utf-8") as source:
                request = json.load(source, parse_constant=_reject_constant)
        if not isinstance(request, dict) or "problem" not in request:
            raise ValueError("expected a JSON object with a problem field")
        unknown = request.keys() - {"problem", "options"}
        if unknown:
            raise ValueError(f"unknown request field {min(unknown)!r}")

        result = solve(request["problem"], request.get("options", {}))
        # An exact fraction can exceed the range of its floating-point display.
        for key, value in result.items():
            if isinstance(value, float) and not math.isfinite(value):
                result[key] = None
        print(json.dumps(result, allow_nan=False))
    except (OSError, TypeError, ValueError, ArithmeticError, RuntimeError) as error:
        print(f"lotsolve: {error}", file=sys.stderr)
        return 1
    return 0
