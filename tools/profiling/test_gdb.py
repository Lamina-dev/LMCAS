import pathlib
import subprocess
import sys
import tempfile


def main():
    debugger, executable = sys.argv[1:]
    printers = pathlib.Path(__file__).with_name("gdb_printers.py").resolve().as_posix()
    commands = '\n'.join([
        "set pagination off", "set confirm off", "set print elements 64", "set may-call-functions off",
        "source " + printers,
        "break lmcas::profile_stop", "run",
        "print value", "print number", "print condition", "print success", "print failure",
        "echo ---FILTERED---\\n", "enable frame-filter global lmcas-math", "backtrace",
        "echo ---END---\\n", "quit",
    ])
    with tempfile.TemporaryDirectory(prefix="lmcas-gdb-") as directory:
        script = pathlib.Path(directory) / "commands.gdb"
        script.write_text(commands + '\n', encoding="utf-8")
        result = subprocess.run([debugger, "--batch", "--nx", "-x", str(script), executable],
            capture_output=True, text=True, encoding="utf-8", errors="replace", check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Traceback" not in result.stderr and "Python Exception" not in result.stderr, result.stderr
    for expected in ("Expression(Number", "Number(17)", "Condition(Real)", "Outcome(value)", "Outcome(failure)", "debug cancellation"):
        assert expected in result.stdout, (expected, result.stdout, result.stderr)
    filtered = result.stdout.split("---FILTERED---", 1)[1].split("---END---", 1)[0]
    assert "lmcas::profile_stop" in filtered and "lmcas::profile_fixture" in filtered, filtered
    assert " main (" not in filtered, filtered
    print("GDB printers and mathematical frame filter passed")


if __name__ == "__main__":
    main()
