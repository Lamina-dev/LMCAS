"""Record the commands and assertion modes of a built CTest configuration."""

import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys


def assertion(command):
    script = Path(command[-1]).name
    if script == "expect_error.cmake":
        return "expected error"
    if script == "expect_output.cmake":
        return "exact output"
    if script == "test_calculator_runner.py":
        return "runner protocol"
    if Path(command[0]).stem == "lamina" and script.endswith(".lm"):
        return "run"
    return "test assertions"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--config")
    args = parser.parse_args()
    command = ["ctest", "--test-dir", str(args.build), "--show-only=json-v1"]
    if args.config:
        command.extend(["-C", args.config])
    manifest = json.loads(subprocess.check_output(command))
    counts = Counter()
    for test in manifest["tests"]:
        if not test.get("command"):
            parser.error(f"build the test executable first: {test['name']}")
        test["assertion"] = assertion(test["command"])
        if test["name"].startswith("cas_"):
            counts[test["assertion"]] += 1
    manifest["cas_counts"] = counts
    json.dump(manifest, sys.stdout, indent=2)
    print()


if __name__ == "__main__":
    main()
