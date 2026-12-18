"""Rebuild the finite certificates and compare them with independent calculations."""
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]


def main():
    if not __debug__:
        raise RuntimeError("Run the proof with assertions enabled.")
    checks = (
        "scripts/binary.py",
        "scripts/compare.py",
        "scripts/diagnostics.py",
        "checks/binary_primary.py",
        "checks/audit_primary.py",
    )
    for i, path in enumerate(checks, 1):
        print(f"\n[{i}/{len(checks)}] uv run --locked {path}", flush=True)
        subprocess.run(["uv", "run", "--locked", path], cwd=ROOT, check=True)
    print("\nAll finite checks passed. The mathematical argument is in proofs/erdos1160.pdf.")


if __name__ == "__main__":
    main()
