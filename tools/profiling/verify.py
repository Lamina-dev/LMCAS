"""Optional development-only oracle: pip install sympy==1.14.0 mpmath==1.3.0.

Read one production JSON object on stdin. No oracle value enters production.
Exact checks and numerical diagnostics are reported distinctly.
"""

import json
import sys

import mpmath as mp
import sympy as sp


def main():
    if sp.__version__ != "1.14.0" or mp.__version__ != "1.3.0":
        raise ValueError("requires sympy==1.14.0 and mpmath==1.3.0")
    row = json.load(sys.stdin)
    if row["case"].startswith(("dag_", "shape_")):
        print(json.dumps({"status": "UNRESOLVED", "reason": "generated workload has no expanded text"}))
        return 0
    variable = sp.Symbol(row["variable"], real=True)
    parameter = sp.Symbol("a", positive=True) if row["positive_parameter"] else sp.Symbol("a", real=True)
    relations = {"eq": sp.Eq, "ne": sp.Ne, "lt": sp.Lt, "le": sp.Le, "gt": sp.Gt, "ge": sp.Ge}
    def piecewise(*items):
        pairs = list(zip(items[::2], items[1::2]))
        if len(items) % 2:
            pairs.append((items[-1], True))
        return sp.Piecewise(*pairs, evaluate=False)

    names = {row["variable"]: variable, "a": parameter, "ln": sp.log, "abs": sp.Abs,
        "rational": sp.Rational,
        "relation": lambda op, left, right: relations[op](left, right),
        "logical_and": sp.And, "logical_or": sp.Or, "logical_not": sp.Not, "piecewise": piecewise,
        "vector": lambda *items: list(items), "complex": lambda real, imag: real + sp.I * imag,
        "integral": lambda coordinate, lower, upper, body: sp.Integral(body, (coordinate, lower, upper))}
    source = sp.sympify(row["input"], locals=names)
    actual = sp.sympify(row["actual"], locals=names, rational=True)
    operation = row["operation"]
    result = {"sympy": sp.__version__, "mpmath": mp.__version__, "status": "UNRESOLVED", "conditions_checked": False}
    if row["status"] == "UNEVALUATED":
        result["reason"] = "production retained an obligation"
    elif operation in ("primitive", "differentiate", "expand", "factor"):
        residual = sp.diff(actual, variable) - source if operation == "primitive" else (
            actual - sp.diff(source, variable) if operation == "differentiate" else actual - source)
        if not actual.has(sp.Piecewise):
            residual = sp.simplify(residual)
        if residual == 0:
            result["status"] = "EXACT"
        else:
            checked = 0
            for x in (sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(3, 2), sp.Rational(5, 2)):
                for a in (sp.Integer(1), sp.Integer(2), sp.Integer(3), sp.Integer(-2), sp.Integer(0),
                          sp.Rational(1, 9), sp.Rational(1, 16), sp.Rational(-5, 4), sp.Rational(-1, 9)):
                    if row["positive_parameter"] and a <= 0:
                        continue
                    point = {variable: x, parameter: a}
                    if source.subs(point).is_real is not True:
                        continue
                    value = residual.subs(point).evalf(70)
                    if value.is_finite is not True:
                        continue
                    checked += 1
                    if abs(complex(value)) > 1e-45:
                        result.update(status="MISMATCH", point={str(variable): str(x), "a": str(a)}, residual=str(value))
                        print(json.dumps(result))
                        return 1
            result.update(status="SAMPLED" if checked else "UNRESOLVED", checked_points=checked,
                limitation="point samples are not a domain or branch proof")
    elif operation == "integrate":
        mp.mp.dps = 70
        function = sp.lambdify(variable, source.function, "mpmath")
        _, lower, upper = source.limits[0]
        reference = mp.quad(function, [mp.mpf(str(sp.N(lower, 75))), mp.mpf(str(sp.N(upper, 75)))])
        error = abs(mp.mpc(str(sp.N(actual, 70))) - reference)
        result.update(status="SAMPLED" if error < mp.mpf("1e-55") else "MISMATCH", absolute_error=str(error),
            limitation="independent numerical quadrature, not a symbolic proof")
    elif operation == "query":
        expected = source.is_positive
        verdict = row["verdict"]
        result["status"] = "EXACT" if expected is not None and verdict == (0 if expected else 1) else (
            "UNRESOLVED" if verdict == 2 or expected is None else "MISMATCH")
    elif operation == "number":
        result["status"] = "EXACT" if sp.simplify(actual-source) == 0 else "MISMATCH"
    elif operation == "gcd":
        result["status"] = "EXACT" if actual == sp.gcd(*source) else "MISMATCH"
    elif operation == "roots":
        work = row["workload"]
        reference = sp.solveset(source, variable, domain=sp.Interval(work["lower"], work["upper"]))
        if isinstance(reference, sp.FiniteSet):
            values = sorted(actual)
            expected = sorted(reference, key=lambda value: value.evalf())
            tolerance = sp.Rational(work["tolerance"])
            agrees = len(values) == len(expected) and all(
                abs(sp.N(left-right, row["precision"] + 20)) <= tolerance for left, right in zip(values, expected))
            result.update(status="SAMPLED" if agrees else "MISMATCH", reference_roots=[str(value) for value in reference])
    elif operation == "fft":
        mp.mp.dps = max(70, row["precision"] + 20)
        n = len(source)
        errors = []
        for k, value in enumerate(actual):
            reference = sum(mp.mpf(str(item)) * mp.exp(-2j * mp.pi * j * k / n) for j, item in enumerate(source))
            observed = mp.mpc(str(sp.N(sp.re(value), mp.mp.dps)), str(sp.N(sp.im(value), mp.mp.dps)))
            errors.append(abs(reference - observed))
        error = max(errors)
        tolerance = mp.power(10, 4-row["precision"]) * max(1, max(abs(mp.mpf(str(value))) for value in source))
        result.update(status="SAMPLED" if len(actual) == n and error < tolerance else "MISMATCH", absolute_error=str(error))
    elif operation == "interpolation":
        # Equal-spaced PCHIP: harmonic interior slopes and one-sided endpoints.
        work = row["workload"]
        ordinates = list(map(sp.Rational, work["y"]))
        differences = [right - left for left, right in zip(ordinates, ordinates[1:])]
        slopes = [(3 * differences[0] - differences[1]) / 2]
        slopes.extend(2 * left * right / (left + right) for left, right in zip(differences, differences[1:]))
        slopes.append((3 * differences[-1] - differences[-2]) / 2)
        errors = []
        for point, observed in zip(work["queries"], actual):
            index = int(point)
            t = sp.Rational(str(point)) - index
            reference = (2*t**3-3*t**2+1)*ordinates[index] + (t**3-2*t**2+t)*slopes[index] + (
                -2*t**3+3*t**2)*ordinates[index+1] + (t**3-t**2)*slopes[index+1]
            errors.append(abs(sp.N(observed-reference, row["precision"]+20)))
        error = max(errors)
        tolerance = sp.Rational(1, 10) ** (row["precision"]-4)
        result.update(status="SAMPLED" if len(actual) == len(work["queries"]) and error < tolerance else "MISMATCH", absolute_error=str(error))
    elif operation == "approximate":
        error = abs(sp.N(actual - source, row["precision"] + 20))
        tolerance = sp.Rational(1, 10) ** (row["precision"] - 4)
        result.update(status="SAMPLED" if error < tolerance else "MISMATCH", absolute_error=str(error))
    print(json.dumps(result))
    return 1 if result["status"] == "MISMATCH" else 0


if __name__ == "__main__":
    sys.exit(main())
