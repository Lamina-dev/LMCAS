"""Measure generated expression shapes in fresh processes, optionally against another build."""

import argparse
import json
import pathlib
import statistics
import sys

from run import measure, positive, records


# Case, depth/width/order, decimal precision.
WORKLOADS = (
    ("shape_deep", 256, 34),
    ("shape_left", 256, 34),
    ("shape_right", 256, 34),
    ("shape_wide", 1024, 34),
    ("dag_normalize", 20, 34),
    ("dag_braid", 18, 34),
    ("dag_coefficients", 13, 34),
    ("shape_polynomial", 256, 34),
    ("numeric_pi", 1, 512),
    ("numeric_ln", 1, 512),
    ("shape_sparse", 4096, 34),
    ("shape_series", 16, 34),
    ("shape_series", 32, 34),
    ("shape_series", 64, 34),
)


def sample(executable, case, levels, precision):
    command = [str(executable.resolve()), "--case", case, "--levels", str(levels),
        "--precision", str(precision), "--core-check"]
    code, stdout, stderr, metrics = measure(command)
    if code:
        raise ValueError(f"{case} exited {code}: {stderr or stdout}")
    row, = records(stdout)
    if (row["case"] != case or row["precision"] != precision or row["max_steps"] != 0 or
            row["status"] != ("PROOF" if case == "dag_braid" else "VALUE") or row["conditions"]):
        raise ValueError(f"unexpected production result for {case}: {row}")
    result = {key: row[key] for key in ("workload", "input_nodes", "output_nodes", "instrumented")}
    if "structural_hash" in row:
        result["structural_hash"] = row["structural_hash"]
    else:
        result["actual"] = row["actual"]
    costs = {key: row[key] for key in ("construct_wall_seconds", "wall_seconds", "construct_steps", "steps")}
    costs.update((key, value) for key, value in metrics.items() if key.startswith("peak_"))
    if row["instrumented"]:
        for key in ("Expression", "DecimalNew", "DecimalCopy"):
            costs[key] = row["counters"][key]
            costs["construct_" + key] = row["construction_counters"][key]
    return result, costs


def compare(builds, workload, repetitions):
    case, levels, precision = workload
    samples = {label: [] for label, _ in builds}
    reference = None
    for i in range(repetitions):
        for label, executable in (reversed(builds) if i % 2 else builds):
            result, costs = sample(executable, *workload)
            if reference is not None and result != reference:
                raise ValueError(f"{case} {levels}: different results or instrumentation: {reference} vs {result}")
            reference = result
            samples[label].append(costs)
    row = dict(case=case, levels=levels, precision=precision, repetitions=repetitions, **reference)
    for label, values in samples.items():
        row[label] = {key: statistics.median(item[key] for item in values) for key in values[0]}
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=pathlib.Path)
    parser.add_argument("--baseline", type=pathlib.Path)
    parser.add_argument("--repetitions", type=positive, default=3, help="fresh processes per build; reports medians")
    parser.add_argument("--case", choices=sorted({case for case, _, _ in WORKLOADS}), action="append")
    args = parser.parse_args()
    builds = [("current", args.executable)]
    if args.baseline:
        builds.insert(0, ("baseline", args.baseline))
    for workload in WORKLOADS:
        if not args.case or workload[0] in args.case:
            print(json.dumps(compare(builds, workload, args.repetitions)), flush=True)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit(str(error))
