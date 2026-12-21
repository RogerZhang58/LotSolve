import json
import subprocess
import sys
import unittest
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory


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

    def test_infeasible_prior_is_not_used(self):
        result = self.solver()(dict(risk_problem(), variance_cap=0))
        self.assertIs(result["warm_start_used"], False)
        self.assertIsNone(result["first_feasible_seconds"])
        self.assertIs(result["promoted"], False)

    def test_cold_start_preserves_trading_constraints_and_fees(self):
        result = self.solver()(switch_problem(), {"warm_start_old_holdings": False})
        self.assertIs(result["warm_start_used"], False)
        self.assertEqual(result["shares"], [10, 0])
        self.assert_fraction(result, "exact_fee", "1", "5")
        self.assert_fraction(result, "exact_objective", "23", "200")
        self.assertIsInstance(result["iterations"], int)
        self.assertGreaterEqual(result["first_feasible_seconds"], 0)
        self.assertLessEqual(result["first_feasible_seconds"], result["elapsed_seconds"])

    def test_api_example_zero_objective(self):
        problem = {
            "planning_notional": 20,
            "assets": [{"price": 2, "max_net_buy": 10, "buy_increment": 5}],
        }
        result = self.solver()(problem)
        self.assertTrue(result["optimal"])
        self.assertEqual(result["shares"], [10])
        for key in ("exact_objective", "exact_upper_bound", "exact_gap"):
            self.assert_fraction(result, key, "0", "1")

    def test_prior_is_only_feasible_under_cap(self):
        problem = {
            "planning_notional": 2,
            "variance_cap": 0.01,
            "assets": [
                {"price": 2, "effective_alpha": 0.125,
                 "specific_variance": 0.25, "max_net_buy": 1},
                {"price": 1, "current_shares": 1, "sellable_shares": 1},
                {"price": 1, "current_shares": 1, "sellable_shares": 1},
            ],
        }
        result = self.solver()(problem)
        self.assertTrue(result["has_solution"])
        self.assertEqual(result["shares"], [0, 1, 1])
        self.assert_fraction(result, "exact_objective", "0", "1")
        self.assertIs(result["warm_start_used"], True)
        warm = self.solver()(problem, {"warm_start_old_holdings": True, "iterations": 0})
        self.assertEqual(warm["shares"], [0, 1, 1])
        self.assertIs(warm["warm_start_used"], True)
        self.assertEqual(warm["iterations"], 0)
        self.assertGreaterEqual(warm["first_feasible_seconds"], 0)
        self.assertLessEqual(warm["first_feasible_seconds"], warm["elapsed_seconds"])

    def test_deadline(self):
        result = self.solver()(risk_problem(), {"time_limit_seconds": 0})
        self.assertIs(result["timed_out"], True)
        self.assertIs(result["has_solution"], False)
        self.assertIs(result["optimal"], False)
        self.assertIsNone(result["gap"])
        self.assertIsNone(result["exact_gap"])
        self.assertIs(result["warm_start_used"], False)
        self.assertIsNone(result["first_feasible_seconds"])
        self.assertEqual(result["iterations"], 0)
        self.assertIs(result["promoted"], False)

    def test_warm_start_requires_bool(self):
        solve = self.solver()
        for value in (0, 1, "false", None):
            with self.subTest(value=value), self.assertRaisesRegex(TypeError, "must be a bool"):
                solve(switch_problem(), {"warm_start_old_holdings": value})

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

    def test_cli_duplicate_fields(self):
        command = [sys.executable, "-I", "-B", "-m", "lotsolve"]
        request = json.dumps({"problem": switch_problem()})
        duplicates = (
            request.replace('"price": 2', '"price": 3, "price": 2', 1),
            request.replace('"problem":', '"problem": {}, "problem":', 1),
        )
        with TemporaryDirectory() as directory:
            path = Path(directory) / "request.json"
            for duplicate in duplicates:
                path.write_text(duplicate, encoding="utf-8")
                for args, stdin in ((command, duplicate), ([*command, str(path)], None)):
                    with self.subTest(duplicate=duplicate, from_file=stdin is None):
                        failed = subprocess.run(
                            args, input=stdin, text=True, capture_output=True, check=False
                        )
                        self.assertNotEqual(failed.returncode, 0)
                        self.assertEqual(failed.stdout, "")
                        self.assertIn("duplicate JSON field", failed.stderr)

    def test_release_candidate_private_arguments(self):
        solve = self.solver()
        problem = switch_problem()
        marker = "synthetic_request_marker"
        problem["assets"][0]["name"] = marker
        for invoke in (
            lambda: solve(problem, None),
            lambda: solve([problem]),
            lambda: solve(problem, {}, problem),
            lambda: solve(problem, **{marker: problem}),
        ):
            with self.assertRaises(TypeError) as caught:
                invoke()
            self.assertNotIn(marker, str(caught.exception))
        self.assertTrue(solve(problem=problem)["has_solution"])

    def test_release_candidate_money_int(self):
        solve = self.solver()
        problem = {
            "planning_notional": 9007199254740993,
            "assets": [{"price": 9007199254740992, "current_shares": 1}],
        }
        with self.assertRaisesRegex(ValueError, "problem.planning_notional"):
            solve(problem)
        problem["planning_notional"] -= 1
        self.assertTrue(solve(problem)["has_solution"])

    def test_release_candidate_exact_point(self):
        solve = self.solver()
        problem = {
            "planning_notional": 1,
            "variance_cap": 0,
            "assets": [{"price": 1, "current_shares": 1, "factor_loadings": [2, 2]}],
            "factor_covariance": [1e308, -1e308, -1e308, 1e308],
        }
        result = solve(problem, {"iterations": 0})
        self.assertEqual(result["shares"], [1])
        self.assert_fraction(result, "exact_objective", "0", "1")

        problem["factor_covariance"] = [0, 0, 0, 0]
        problem["risk_penalty"] = 1e308
        result = solve(problem)
        self.assertEqual(result["shares"], [1])
        self.assert_fraction(result, "exact_objective", "0", "1")

    def test_release_candidate_cli_rejections(self):
        command = [sys.executable, "-I", "-B", "-m", "lotsolve"]
        marker = "synthetic_request_marker"
        problem = switch_problem()
        problem["assets"][0]["name"] = marker
        valid = json.dumps({"problem": problem})
        with TemporaryDirectory() as directory:
            path = Path(directory) / f"{marker}.json"
            for payload in (
                json.dumps({"problem": problem, "options": None}),
                json.dumps({"problem": problem, "options": []}),
                json.dumps({"problem": [problem]}),
                json.dumps({"problem": problem, marker: 1}),
                valid.replace('"name":', f'"{marker}": 1, "{marker}":'),
                valid.replace('"name":', f'"{marker}":'),
                valid.replace(
                    '"planning_notional": 20', '"planning_notional": 20.000000000000001'
                ),
                valid.replace('"price": 2', '"price": 2.00000000000000001', 1),
                valid.replace('"problem": {', '"problem": {"allowed_under": 1e-999,'),
                valid.replace('"problem": {', '"problem": {"allowed_over": 1e999,'),
            ):
                path.write_text(payload, encoding="utf-8")
                for args, stdin in ((command, payload), ([*command, str(path)], None)):
                    with self.subTest(from_file=stdin is None, payload=payload):
                        result = subprocess.run(args, input=stdin, text=True, capture_output=True)
                        self.assertNotEqual(result.returncode, 0)
                        self.assertEqual(result.stdout, "")
                        self.assertNotIn(marker, result.stderr)

            control = valid.replace('"planning_notional": 20', '"planning_notional": 2e1')
            control = control.replace('"price": 2', '"price": 2.00')
            path.write_text(control, encoding="utf-8")
            for args, stdin in ((command, control), ([*command, str(path)], None)):
                result = subprocess.run(
                    args, input=stdin, text=True, capture_output=True, check=True
                )
                self.assertTrue(json.loads(result.stdout)["has_solution"])

            missing = subprocess.run(
                [*command, str(path.with_suffix(".missing"))],
                text=True, capture_output=True, check=False,
            )
            self.assertNotEqual(missing.returncode, 0)
            self.assertEqual(missing.stdout, "")
            self.assertNotIn(marker, missing.stderr)

    def test_python_validation_r2_cli_money(self):
        command = [sys.executable, "-IB", "-m", "lotsolve"]
        request = json.dumps({"problem": switch_problem()})
        for token in ("0e999999999999999999999", "-0.000e-999999999999999999999",
                      "0.1", "1.10", "1e1"):
            with self.subTest(token=token):
                payload = request.replace('"problem": {', f'"problem": {{"allowed_under": {token},')
                result = subprocess.run(command, input=payload, text=True, capture_output=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertTrue(json.loads(result.stdout)["has_solution"])

        payload = request.replace(
            '"problem": {', '"problem": {"allowed_under": 1e-999999999999999999999,'
        )
        result = subprocess.run(command, input=payload, text=True, capture_output=True)
        self.assertEqual(result.returncode, 1)
        self.assertEqual(result.stdout, "")
        self.assertIn("problem.allowed_under loses precision", result.stderr)

    def test_python_validation_r2_dict_access(self):
        solve = self.solver()
        marker = "synthetic_mapping_marker"
        calls = []

        def fail(*args):
            calls.append(True)
            raise ValueError(marker)

        class CollidingKey:
            def __hash__(self):
                return hash("assets")

            __eq__ = fail

        class StringKey(str):
            __hash__ = str.__hash__
            __eq__ = fail

        class DictSubclass(dict):
            __contains__ = fail
            __getitem__ = fail

        for key in (CollidingKey(), StringKey("assets")):
            with self.subTest(key_type=type(key)):
                with self.assertRaises((TypeError, ValueError)) as caught:
                    solve({key: [], "planning_notional": 1})
                self.assertNotIn(marker, str(caught.exception))
                self.assertEqual(calls, [])

        problem = switch_problem()
        problem["assets"][0] = DictSubclass(problem["assets"][0])
        problem["fees"] = DictSubclass(problem["fees"])
        result = solve(problem=DictSubclass(problem), options=DictSubclass(iterations=0))
        self.assertTrue(result["has_solution"])
        self.assertEqual(calls, [])
