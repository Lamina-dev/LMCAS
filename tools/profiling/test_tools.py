import json
import pathlib
import subprocess
import sys
import tempfile

from math_stack import filter_backtrace
from run import command_json, records


ROOT = pathlib.Path(__file__).resolve().parent


def rejects(function, value):
    try:
        function(value)
    except ValueError:
        return
    raise AssertionError("invalid input accepted: " + repr(value))


def main():
    trace = "#0  0x123 in std::move (value=lmcas::Expression)\n#1  lmcas::calculus::integrate (value=...) at integral.cpp:1\n    body = 1\n#2  main () at main.cpp:2\n"
    filtered = filter_backtrace(trace)
    assert filtered == "#1  lmcas::calculus::integrate (value=...) at integral.cpp:1\n    body = 1\n"
    rejects(filter_backtrace, "not a trace\n")
    rejects(filter_backtrace, "#broken frame\n")
    rejects(records, '{"phase":"production","case":"fixture","status":"bogus"}\n')
    rejects(command_json, "[]")
    rejects(command_json, '["perf", 1]')
    rejects(records, "not JSON\n")
    rejects(records, '{}\n')
    rejects(records, "")
    with tempfile.TemporaryDirectory(prefix="lmcas-profile-tools-") as directory:
        fixture = pathlib.Path(directory) / "fixture.py"
        runner = ROOT / "run.py"
        command = [sys.executable, str(runner), sys.executable, "--case", "fixture", "--repetitions", "1",
            "--wrapper-json", json.dumps([sys.executable, str(fixture)])]
        fixture.write_text('import json,sys\nprint(json.dumps(dict(phase="production",case="fixture",status="VALUE",repetition=0)))\nsys.exit(7)\n')
        failed = subprocess.run(command, capture_output=True, text=True, check=False)
        assert failed.returncode == 7, (failed.stdout, failed.stderr)
        rows = [json.loads(line) for line in failed.stdout.splitlines()]
        assert rows[0]["exit_code"] == 7 and rows[1]["status"] == "VALUE", rows
        assert rows[0]["cpu_seconds"] >= 0 and rows[0]["wall_seconds"] > 0, rows
        fixture.write_text('print("malformed output")\n')
        malformed = subprocess.run(command, capture_output=True, text=True, check=False)
        assert malformed.returncode == 2 and '"phase": "runner_error"' in malformed.stdout, malformed.stdout
        fixture.write_text('import json\nprint(json.dumps(dict(phase="production",case="fixture",status="VALUE",repetition=0)))\n')
        succeeded = subprocess.run(command, capture_output=True, text=True, check=False)
        assert succeeded.returncode == 0, succeeded.stderr
        fixture.write_text('import json,sys,time\n'
            'case=sys.argv[sys.argv.index("--case")+1]\n'
            'print(json.dumps(dict(phase="stage",stage="basis",case=case,status="VALUE",repetition=0)),flush=True)\n'
            'if case=="fixture":\n'
            '    print("{",end="",flush=True)\n'
            '    time.sleep(10)\n'
            'print(json.dumps(dict(phase="production",case=case,status="VALUE",repetition=0)))\n')
        limited = subprocess.run(command + ["--timeout", "1", "--case", "other", "--jobs", "2"],
            capture_output=True, text=True, check=False, timeout=6)
        assert limited.returncode == 124, (limited.stdout, limited.stderr)
        rows = [json.loads(line) for line in limited.stdout.splitlines()]
        assert [row["phase"] for row in rows] == ["process", "stage", "process", "stage", "production"], rows
        assert rows[0]["status"] == "TIMEOUT" and rows[0]["timeout_seconds"] == 1, rows
        assert rows[1]["case"] == "fixture" and rows[1]["stage"] == "basis", rows
        assert not rows[2]["timed_out"] and rows[-1]["case"] == "other", rows
        fixture.write_text('import json\nprint(json.dumps(dict(phase="production",case="fixture",status="VALUE",repetition=0)))\n')
        verifier = pathlib.Path(directory) / "verifier.py"
        verifier.write_text('import json,sys\njson.load(sys.stdin)\nprint(json.dumps(dict(status="MISMATCH")))\nsys.exit(9)\n')
        verified = subprocess.run(command + ["--verify-command-json", json.dumps([sys.executable, str(verifier)])],
            capture_output=True, text=True, check=False)
        assert verified.returncode == 9, (verified.stdout, verified.stderr)
        assert json.loads(verified.stdout.splitlines()[-1])["phase"] == "verification"
        verifier.write_text('import json\nprint(json.dumps(dict(status="MISMATCH")))\n')
        mismatch = subprocess.run(command + ["--verify-command-json", json.dumps([sys.executable, str(verifier)])],
            capture_output=True, text=True, check=False)
        assert mismatch.returncode == 1, (mismatch.stdout, mismatch.stderr)
    print("Profiling runner and text filter passed")


if __name__ == "__main__":
    main()
