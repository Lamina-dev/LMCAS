"""Replay the public kernel and CLI requests, retaining evidence separately from execution."""

import argparse
import ast
from collections import Counter
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path
import re
import subprocess
import sys

from cli import arguments


ROOT = Path(__file__).parent


def load(name):
    rows = {}
    with (ROOT / name).open(encoding="utf-8") as source:
        for line in source:
            row = json.loads(line)
            key = row["id"]
            if not key or key in rows:
                raise ValueError(f"{name}: missing or duplicate ID {key!r}")
            rows[key] = row
    return rows


def validate(cases, requests):
    seen = set()
    for name, case in cases.items():
        if not case["requests"] or not all(case[k] for k in ("input", "domain", "reference", "equivalence", "verification")):
            raise ValueError(f"{name}: incomplete goal")
        for key in case["requests"]:
            if key in seen or key not in requests or requests[key]["case"] != name:
                raise ValueError(f"{name}: duplicate, absent or misassigned request {key}")
            seen.add(key)
    if seen != requests.keys():
        raise ValueError(f"orphan requests: {sorted(requests.keys() - seen)}")
    if len(cases) != 245 or len(requests) != 295:
        raise ValueError(f"incomplete inventory: {len(cases)} cases, {len(requests)} requests")


def invoke(command, timeout):
    result = subprocess.run(command, text=True, encoding="utf-8", capture_output=True, timeout=timeout)
    return result.returncode, result.stdout.strip(), result.stderr.strip()


def structure(text, definitions=None):
    def key(node):
        if isinstance(node, ast.Name):
            if definitions and node.id in definitions:
                return structure(definitions[node.id], definitions)
            return node.id
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and not node.keywords:
            name = node.func.id
            args = [key(arg) for arg in node.args]
            if name in {"cases", "values", "conditions", "branches"}:
                args.sort(key=repr)
            return name, tuple(args)
        if isinstance(node, ast.BinOp):
            args = [key(node.left), key(node.right)]
            if isinstance(node.op, (ast.Add, ast.Mult)):
                args.sort(key=repr)
            return type(node.op).__name__, tuple(args)
        if isinstance(node, ast.UnaryOp):
            return type(node.op).__name__, key(node.operand)
        return ast.dump(node)

    return key(ast.parse(text.replace("^", "**"), mode="eval").body)


def scalar_check(options, answer, expected):
    if answer == expected:
        return "PROVEN", "exact reference"
    expr = f"({answer})-({expected})"
    code, value, error = invoke([options.cli, "simplify", expr], options.timeout)
    if not code and value == "0":
        return "PROVEN", "symbolic difference = 0"
    if not code and re.fullmatch(r"-?[1-9][0-9]*(/[1-9][0-9]*)?", value):
        return "MISMATCH", f"difference = {value}"
    if not code:
        rc, proof, _ = invoke([options.api, "equivalent", answer, expected], options.timeout)
        if not rc and proof in ("PROVEN", "MISMATCH"):
            return proof, "kernel equivalence with all premises discharged"
    return "UNVERIFIED", error or f"residual: {value}"


def check_primitive_domain(request, conditions):
    # The listed factors have the same real zeros as the original denominator.
    factors = request["nonzero_domain"]
    operation, args = structure(request["args"][0])
    integrand = args[-1]
    if (operation != "primitive" or args[0] != structure('"real"') or integrand[0] != "Div"
            or not factors or integrand[1][1] != structure(factors[0])):
        raise ValueError("nonzero domain must start with the real integrand denominator")
    allowed = {structure(factor) for factor in factors}
    for fact in conditions:
        property_name, _, subject = fact.partition(":")
        if property_name != "Nonzero" or structure(subject) not in allowed:
            return "MISMATCH", "unexpected primitive restriction: " + fact
    if not conditions:
        return "MISMATCH", "missing integrand exclusions"
    return "PROVEN", "reference primitive on the full nonzero domain"


def check(request, result, options):
    answer = result["answer"]
    if "error" in request:
        if result["exit"] == 1 and request["error"] in (answer + result["stderr"]):
            return "EXPECTED_ERROR", request["error"]
        return "MISMATCH", "expected " + request["error"]
    if result["exit"] or not answer or result["status"] == "ERROR":
        return "ERROR", "request failed"
    if result["status"] == "UNEVALUATED":
        return "UNVERIFIED", "unevaluated request"
    if "decimal" in request:
        try:
            matches = Decimal(answer) == Decimal(request["decimal"])
        except InvalidOperation:
            matches = False
        return ("NUMERIC" if matches else "MISMATCH"), f"mpmath 1.3.0, 80 dps, rounded to {request['digits']} digits"
    if "conditions" in request and result["conditions"] != request["conditions"]:
        return "MISMATCH", "expected premises: " + str(request["conditions"])
    if "branches" in request or "identity" in request:
        expected = request.get("identity")
        if "branches" in request:
            branches = [f"case(conditions({guards}),values({points}))" for guards, points in request["branches"]]
            expected = "cases(" + ",".join(branches) + ")"
        if structure(answer) == structure(expected, request.get("definitions")):
            if "nonzero_domain" in request and "identity" in request:
                return check_primitive_domain(request, result["conditions"])
            verdict, evidence = "PROVEN", "reference identity with all guards and components"
        elif "scalar" not in request:
            return "MISMATCH", "reference structure: " + expected
        else:
            verdict, evidence = scalar_check(options, answer, request["scalar"])
    elif "expansion" in request:
        source, _, rest = answer.partition(" expand=")
        expanded, _, intervals = rest.partition(" inequality=")
        if (source.startswith("input=nary_multiply(") != (request["args"][0] == "nary")
                or intervals != request["intervals"]):
            return "MISMATCH", "factor representation or interval endpoints"
        verdict, evidence = scalar_check(options, expanded, request["expansion"])
    elif "scalar" in request:
        verdict, evidence = scalar_check(options, answer, request["scalar"])
    elif "exact" in request:
        verdict = "PROVEN" if answer == request["exact"] else "MISMATCH"
        evidence = "expected " + request["exact"]
    else:
        return "UNVERIFIED", "requires case criterion"
    if verdict == "PROVEN" and result["status"] == "CONDITIONAL":
        verdict = "CONDITIONAL"
    return verdict, evidence


def replay(request, options):
    entry = request["entry"]
    args = request["args"]
    if entry == "lmcas_cli":
        command = [options.cli, *arguments(args)]
    else:
        if "equations" in request:
            args = [args[0], *request["equations"], *args[2:]]
        command = [options.api, entry, *args]
    row = dict(case=request["case"], id=request["id"], command=command)
    try:
        code, output, error = invoke(command, options.timeout)
        if entry == "lmcas_cli":
            status = "VALUE"
            if code:
                status = "ERROR"
            elif output.startswith("unevaluated("):
                status = "UNEVALUATED"
            elif "conditional(" in output:
                status = "CONDITIONAL"
            answer, conditions = output, []
        else:
            status, answer, *conditions = output.split("\t") if "\t" in output else ("ERROR", output)
        row.update(exit=code, status=status, answer=answer, conditions=conditions, stderr=error)
        row["verification"], row["evidence"] = check(request, row, options)
        for candidate in request.get("reject", ()):
            verdict, evidence = check(request, dict(row, answer=candidate), options)
            if verdict not in ("MISMATCH", "UNVERIFIED"):
                row.update(verification="MISMATCH", evidence=f"counterexample {candidate}: {verdict}: {evidence}")
                break
        if "integral" in request:
            extra = [options.api, entry, "--integrate", *args]
            rc, value, diagnostic = invoke(extra, options.timeout)
            row["supplement"] = dict(command=extra, exit=rc, output=value, stderr=diagnostic)
            premises = request.get("conditions", [])
            status = "CONDITIONAL" if premises else "VALUE"
            expected = "\t".join([status, f"{request['exact']} integral={request['integral']} rounded={request['rounded']}", *premises])
            if rc or value != expected:
                row.update(verification="MISMATCH", evidence="integral over returned inflection points: " + expected)
    except subprocess.TimeoutExpired as error:
        row.update(verification="TIMEOUT", evidence=str(error))
        row.setdefault("status", "TIMEOUT")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--api")
    parser.add_argument("--cli")
    parser.add_argument("--timeout", type=float)
    parser.add_argument("--strict", action="store_true")
    parser.add_argument("cases", nargs="*")
    args = parser.parse_args()
    cases, requests = load("cases.jsonl"), load("requests.jsonl")
    validate(cases, requests)
    if not args.list and not (args.api and args.cli):
        parser.error("--api and --cli are required for replay")
    if len(set(args.cases)) != len(args.cases) or set(args.cases) - cases.keys():
        parser.error("duplicate or unknown case")
    statuses, proofs, groups = Counter(), Counter(), Counter()
    for key in args.cases or cases:
        case = cases[key]
        if args.list:
            print(json.dumps(dict(case=case, requests=[requests[i] for i in case["requests"]])))
            continue
        verdicts = set()
        for name in case["requests"]:
            row = replay(requests[name], args)
            print(json.dumps(row), flush=True)
            statuses[row["status"]] += 1
            proofs[row["verification"]] += 1
            verdicts.add(row["verification"])
        grade = next((v for v in ("MISMATCH", "ERROR", "TIMEOUT", "UNVERIFIED", "NUMERIC", "CONDITIONAL")
                      if v in verdicts), "PROVEN")
        groups[grade] += 1
    if not args.list:
        print(json.dumps(dict(requests=sum(statuses.values()), status=statuses, verification=proofs, cases=groups)))
    return int(bool(groups.keys() & {"MISMATCH", "ERROR", "TIMEOUT"}) or (args.strict and bool(groups.keys() - {"PROVEN"})))


if __name__ == "__main__":
    sys.exit(main())
