import json
import subprocess
import sys
import unittest
from importlib.util import find_spec


def switch_problem():
    return {
        "planning_notional": 20,
        "assets": [
            {
                "price": 2,
                "effective_alpha": 0.125,
                "max_net_buy": 10,
                "buy_increment": 5,
            },
            {
                "price": 2,
                "effective_alpha": 0.0625,
                "current_shares": 10,
                "sellable_shares": 10,
                "sell_increment": 5,
            },
        ],
        "fees": {"minimum_commission": "0.10"},
    }


def risk_problem():
    return {
        "planning_notional": 6,
        "assets": [
            {
                "price": 1.1,
                "effective_alpha": 1,
                "max_net_buy": 4,
                "buy_increment": 2,
                "min_buy_shares": 2,
                "factor_loadings": [1, 0],
            },
            {
                "price": 1.1,
                "effective_alpha": -1,
                "current_shares": 3,
                "sellable_shares": 3,
                "sell_increment": 2,
                "odd_lot_sell": True,
                "factor_loadings": [0, 1],
            },
            {
                "price": 1.6,
                "current_shares": 1,
                "sellable_shares": 1,
                "sell_allowed": False,
                "factor_loadings": [1, 1],
            },
        ],
        "factor_covariance": [0.25, 0.125, 0.125, 0.25],
        "risk_penalty": 0.5,
        "fees": {"minimum_commission": "0.1"},
    }


class LotSolveTests(unittest.TestCase):
    def solver(self):
        self.assertIsNotNone(
            find_spec("lotsolve"), "public lotsolve package is missing"
        )
        import lotsolve

        self.assertTrue(callable(lotsolve.solve))
        return lotsolve.solve

    def assert_fraction(self, result, field, numerator, denominator):
        self.assertEqual(
            result[field], {"numerator": numerator, "denominator": denominator}
        )

    def test_commission_flip(self):
        solve = self.solver()
        problem = switch_problem()
        for minimum, shares, numerator, denominator in (
            ("0.10", [10, 0], "23", "200"),
            ("1.00", [0, 10], "1", "16"),
        ):
            with self.subTest(minimum=minimum):
                problem["fees"]["minimum_commission"] = minimum
                result = solve(problem)
                self.assertIs(result["has_solution"], True)
                self.assertIs(result["optimal"], True)
                self.assertEqual(result["shares"], shares)
                self.assert_fraction(result, "exact_objective", numerator, denominator)
                self.assertEqual(result["exact_upper_bound"], result["exact_objective"])
                self.assert_fraction(result, "exact_gap", "0", "1")

    def test_risk_odd_lots_and_cap(self):
        solve = self.solver()
        problem = risk_problem()
        result = solve(problem)
        self.assertIs(result["optimal"], True)
        self.assertEqual(result["shares"], [4, 0, 1])
        self.assert_fraction(result, "exact_market_value", "6", "1")
        self.assert_fraction(result, "exact_fee", "1", "5")
        self.assert_fraction(result, "exact_objective", "959", "1800")
        self.assertEqual(result["proof_states"], 8)
        self.assertEqual(solve(dict(problem, variance_cap=None))["shares"], [4, 0, 1])
        capped = solve(dict(problem, variance_cap=0))
        self.assertIs(capped["has_solution"], False)
        self.assertIs(capped["optimal"], False)

    def test_deadline(self):
        result = self.solver()(risk_problem(), {"time_limit_seconds": 0})
        self.assertIs(result["timed_out"], True)
        self.assertIs(result["has_solution"], False)
        self.assertIs(result["optimal"], False)
        self.assertIsNone(result["gap"])
        self.assertIsNone(result["exact_gap"])

    def test_bad_fields(self):
        solve = self.solver()
        for update in (
            {"unknown": 0},
            {"planning_notional": True},
            {"risk_penalty": float("inf")},
            {"assets": [{"price": 2, "max_net_buy": True}]},
            {"assets": [{"price": 2, "max_net_buy": 10.5}]},
            {"assets": [{"price": 2, "buy_allowed": "false"}]},
            {"fees": {"rounding": "nearest"}},
            {"fees": {"minimum_commission": 1}},
        ):
            with (
                self.subTest(update=update),
                self.assertRaises((TypeError, ValueError)),
            ):
                solve(dict(switch_problem(), **update))
        for options in ({"iterations": -1}, {"max_states": True}, {"unknown": 0}):
            with (
                self.subTest(options=options),
                self.assertRaises((TypeError, ValueError)),
            ):
                solve(switch_problem(), options)

    def test_cli(self):
        command = [sys.executable, "-I", "-B", "-m", "lotsolve"]
        request = {"problem": switch_problem()}
        valid = subprocess.run(
            command,
            input=json.dumps(request),
            text=True,
            capture_output=True,
            check=True,
        )
        result = json.loads(valid.stdout)
        self.assertIs(result["optimal"], True)
        self.assertEqual(result["shares"], [10, 0])
        self.assert_fraction(result, "exact_objective", "23", "200")

        request["options"] = {"time_limit_seconds": 0}
        valid = subprocess.run(
            command,
            input=json.dumps(request),
            text=True,
            capture_output=True,
            check=True,
        )
        result = json.loads(valid.stdout)
        self.assertIs(result["timed_out"], True)
        self.assertIs(result["optimal"], False)
        nonstandard = json.dumps({"problem": switch_problem()}).replace(
            '"planning_notional": 20',
            '"planning_notional": NaN, "planning_notional": 20',
        )
        for invalid in (nonstandard, '{"problem": {}}', "[]", "{"):
            with self.subTest(invalid=invalid):
                failed = subprocess.run(
                    command, input=invalid, text=True, capture_output=True, check=False
                )
                self.assertNotEqual(failed.returncode, 0)
                self.assertEqual(failed.stdout, "")
                self.assertIn("lotsolve:", failed.stderr)
