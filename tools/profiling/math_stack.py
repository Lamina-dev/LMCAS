"""Filter a GDB text backtrace without changing or running the inferior."""

import argparse
import re
import sys


MATH_PATTERN = r"(?:^|::)(?:lmcas::|lmmc_|lmmp_)"


def filter_backtrace(text, pattern=MATH_PATTERN):
    matcher = re.compile(pattern)
    frames = []
    current = None
    for line in text.splitlines(keepends=True):
        if line.startswith("#"):
            if not re.match(r"^#\d+\s+", line):
                raise ValueError("malformed GDB frame header")
            current = [line]
            frames.append(current)
        elif current is not None and line[:1].isspace():
            current.append(line)
        else:
            current = None
    if not frames:
        raise ValueError("no GDB frames found")
    selected = []
    for frame in frames:
        name = re.sub(r"^#\d+\s+(?:0x[0-9a-fA-F]+\s+in\s+)?", "", frame[0]).split(" (", 1)[0]
        if matcher.search(name):
            selected.extend(frame)
    return "".join(selected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--match", default=MATH_PATTERN)
    args = parser.parse_args()
    try:
        sys.stdout.write(filter_backtrace(sys.stdin.read(), args.match))
    except (ValueError, re.error) as error:
        print(str(error), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
