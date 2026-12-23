"""Rebuild the numerical checks from source in an isolated temporary directory."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

CODE = Path(__file__).resolve().parent / "code"
# Trace certificates must be generated before the independent checks read them.
CHECKS = (
    "trace/counter trace/lift trace/sharp trace/coordinate trace/pure "
    "trace/eta_axes trace/exact trace/level_proof trace/nine trace/approx "
    "audit/adjoint audit/fibers audit/identities audit/thirteenth audit/pure_check "
    "audit/level bias/verify bias/axischeck bias/leading bias/sector "
    "audit/nine sources/eta sparse_general/verify"
).split()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    if sys.version_info < (3, 10):
        sys.exit("Python 3.10 or later is required.")
    if not __debug__:
        sys.exit("Run without -O so that all assertions are checked.")
    expected = {p.relative_to(CODE).with_suffix("").as_posix()
                for p in CODE.rglob("*.json")}
    if expected != set(CHECKS):
        sys.exit(f"Unexpected or missing snapshots: {expected ^ set(CHECKS)}")
    with tempfile.TemporaryDirectory(prefix="eta-density-") as tmp:
        work = Path(tmp) / "code"
        shutil.copytree(CODE, work, ignore=shutil.ignore_patterns("*.json", "__pycache__"))
        for index, name in enumerate(CHECKS, 1):
            print(f"[{index:2}/{len(CHECKS)}] {name}", flush=True)
            result = subprocess.run(
                [sys.executable, "-E", "-s", "-B", "-X", "utf8", name + ".py"],
                cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            )
            if result.returncode:
                sys.exit(result.stdout.decode("utf-8", errors="replace"))
            path = name + ".json"
            if read(work / path) != read(CODE / path):
                sys.exit(f"Snapshot mismatch in {path}")
    print(f"Matched {len(CHECKS)} regenerated JSON snapshots.")


if __name__ == "__main__":
    main()
