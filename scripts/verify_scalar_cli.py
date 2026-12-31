"""Independent process-level oracle for the bounded BQN scalar runner."""
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "bqn" / "cli" / "scalar_diffusion.bqn"


def literal_step(field, rows, cols, alpha):
    out = []
    for y in range(rows):
        for x in range(cols):
            center = field[y * cols + x]
            north = field[((y - 1) % rows) * cols + x]
            south = field[((y + 1) % rows) * cols + x]
            west = field[y * cols + ((x - 1) % cols)]
            east = field[y * cols + ((x + 1) % cols)]
            out.append((1 - 4 * alpha) * center + alpha * (north + south + west + east))
    return out


def run(binary, args, cwd, wrapper=None):
    command = [str(wrapper)] if wrapper else [str(binary), str(SOURCE)]
    return subprocess.run(
        [*command, *[str(x) for x in args]],
        cwd=cwd, env={**os.environ, "BQN": str(binary)}, capture_output=True, text=True, timeout=20,
    )


def verify(binary, cwd, wrapper=None):
    cases = 0
    compared = 0
    for rows, cols in [(1, 1), (1, 7), (7, 1), (2, 5), (5, 2), (3, 4), (8, 8)]:
        field = [((i * 17 + 3) % 19 - 9) / 4 for i in range(rows * cols)]
        for steps, alpha in [(0, 0.125), (1, 0.125), (8, 0.125), (4, 0.25), (64, 0.0625)]:
            proc = run(binary, [rows, cols, steps, alpha, *field], cwd, wrapper)
            if proc.returncode:
                raise AssertionError(f"native CLI rejected valid fixture {rows}x{cols}: {proc.stderr}")
            lines = proc.stdout.splitlines()
            if lines[:4] != ["VANE-SCALAR-1", str(rows), str(cols), str(steps)]:
                raise AssertionError(f"malformed CLI header: {lines[:4]}")
            actual = [float(x.replace("¯", "-")) for x in lines[4:]]
            expected = field.copy()
            for _ in range(steps):
                expected = literal_step(expected, rows, cols, alpha)
            assert len(actual) == len(expected), (rows, cols, len(actual))
            for a, e in zip(actual, expected):
                assert math.isfinite(a) and math.isclose(a, e, rel_tol=2e-12, abs_tol=2e-12), (a, e)
            assert math.isclose(math.fsum(actual), math.fsum(field), rel_tol=0, abs_tol=2e-10)
            assert min(actual) >= min(field) - 2e-12
            assert max(actual) <= max(field) + 2e-12
            cases += 1
            compared += len(actual)

    invalid = [
        [], [0, 2, 1, .125, 0, 1], [33, 1, 1, .125, 0],
        [1.5, 2, 1, .125, 0, 1, 2], [1, 1, -1, .125, 0],
        [1, 1, 65, .125, 0], [1, 1, 1.5, .125, 0],
        [1, 1, 1, .251, 0], [1, 1, 1, -.01, 0],
        [1, 1, 1, .125], [1, 1, 1, .125, 0, 1],
        [1, 1, 1, .125, "not-a-number"], [1, 1, 1, .125, 1000001],
    ]
    for args in invalid:
        proc = run(binary, args, cwd, wrapper)
        if proc.returncode == 0 or "VANE-SCALAR-1" in proc.stdout:
            raise AssertionError(f"invalid fixture accepted: {args!r}")
    print(f"Native scalar CLI: {cases} processes, {compared} independent cell comparisons, {len(invalid)} rejected inputs")


if __name__ == "__main__":
    binary = Path(sys.argv[1]).resolve()
    wrapper = Path(sys.argv[3]).resolve() if len(sys.argv) == 4 and sys.argv[2] == "--wrapper" else None
    if len(sys.argv) != 2 and wrapper is None:
        raise SystemExit("usage: verify_scalar_cli.py BQN [--wrapper PATH]")
    # Process working directory is intentionally independent of the source directory.
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(prefix="vane-scalar-cli-") as cwd:
        verify(binary, cwd, wrapper)
