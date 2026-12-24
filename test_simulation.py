"""Run after make. Pass --mpi to compare the hybrid version as well."""
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CASES = {
    "1 2 3 10 1": "1.570 0.056 0",
    "1 1 5 100 1": "0.786 0.027 0",
    "-10 3 3 100 10": "1.733 1.643 2",
    "-50 10000 200 500000 10": "5025.384 5303.928 4",
}


def run(command, args, valid=True):
    process = subprocess.run(
        command.split() + args.split(),
        cwd=ROOT, capture_output=True, text=True, timeout=30,
        env={**os.environ, "OMP_NUM_THREADS": "2"},
    )
    if (process.returncode == 0) != valid or process.returncode < 0:
        raise RuntimeError(f"{command} {args} failed: {process.stderr}")
    return " ".join(process.stdout.split())


if __name__ == "__main__":
    commands = ["build/parsim", "build/parsim-omp"]
    if "--mpi" in sys.argv:
        commands += [f"mpirun -np {n} build/parsim-mpi" for n in (1, 2, 4)]
    for cmd in commands:
        for arguments, expected in CASES.items():
            output = run(cmd, arguments)
            if output != expected:
                raise AssertionError(f"{cmd} {arguments}: expected {expected}, got {output}")
        if not cmd.startswith("mpirun"):
            for bad in ("", "1 2 0 3 5", "1 nan 4 3 1", "1 2 3 0 1", "1 2 3 4 5x"):
                run(cmd, bad, valid=False)
        print(f"Passed: {cmd}")
