"""Check that every lifelines reference value is the one saved from the last run with pandas 2.

lifelines 0.30.3 (the newest) declares pandas<3.0, and requirements.txt pins pandas 3.1.2, so the workflows install
lifelines with --no-deps (requirements-nodeps.txt). The owner chose this on 2026-12-08: install it anyway, and verify.
This script is the verification. Every lifelines value in

- references/09_survival_and_person_time.csv (what lifelines gave; written by scripts/references/09_...py), and
- results/09_survival_and_person_time.csv (the reference column the notebook compared simplydata with)

must be exactly equal to the value saved in tests/lifelines_baseline_2026-11-24.csv: the same files as committed on
main from the fifth pass (run 45443130321, 2026-11-24, pandas 2.3.3, simplydata 3f0192b). The files keep 17
significant digits, which give back the same double, so equal means the same number, with no tolerance. A value
that differs, a lifelines row that is missing and a lifelines row that is new each fail the check and are listed.

    python scripts/check_lifelines.py --since run_started.stamp   # after the notebooks ran (the workflows)
    python scripts/check_lifelines.py --make-baseline origin/main  # how the baseline file was written

--since names a file made just before the notebooks ran: both files must be newer, so the check cannot pass on the
committed copies when the run did not write them.
"""

from __future__ import annotations

import csv
import io
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BASELINE = ROOT / "tests" / "lifelines_baseline_2026-11-24.csv"
# file -> (column naming the reference, column holding its value)
FILES = {
    "references/09_survival_and_person_time.csv": ("source", "value"),
    "results/09_survival_and_person_time.csv": ("reference source", "reference"),
}
KEY = ("dataset", "method", "quantity")


def lifelines_rows(name: str, text: str) -> dict[tuple, str]:
    source, value = FILES[name]
    rows = {}
    for row in csv.DictReader(io.StringIO(text)):
        if row[source].startswith("lifelines"):
            key = (name, *(row[k] for k in KEY), row[source])
            if key in rows:
                raise SystemExit(f"two lifelines rows with the same key in {name}: {key}")
            rows[key] = row[value]
    return rows


def make_baseline(ref: str) -> int:
    with BASELINE.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["file", *KEY, "reference source", "value"])
        for name in FILES:
            text = subprocess.run(["git", "show", f"{ref}:{name}"], cwd=ROOT, check=True, capture_output=True,
                                  text=True, encoding="utf-8").stdout
            for key, value in lifelines_rows(name, text).items():
                writer.writerow([*key, value])
    print(f"wrote {BASELINE.relative_to(ROOT)} from {ref}")
    return 0


def check(since: Path) -> int:
    saved: dict[tuple, str] = {}
    with BASELINE.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            saved[(row["file"], *(row[k] for k in KEY), row["reference source"])] = row["value"]
    now: dict[tuple, str] = {}
    problems = []
    for name in FILES:
        path = ROOT / name
        if path.stat().st_mtime <= since.stat().st_mtime:
            problems.append(f"{name} was not written by this run (older than {since.name})")
        now.update(lifelines_rows(name, path.read_text(encoding="utf-8")))
    same = 0
    for key, old in saved.items():
        new = now.get(key)
        where = f"{key[0]} | {key[1]} | {key[2]} | {key[3]} | {key[4]}"
        if new is None:
            problems.append(f"MISSING  {where}: saved {old}, no value now")
        elif float(new) != float(old):
            problems.append(f"DIFFERS  {where}: saved {old}, now {new}")
        else:
            same += 1
    for key in now.keys() - saved.keys():
        problems.append(f"NEW      {' | '.join(key)}: {now[key]} (not in the baseline)")
    print(f"lifelines values: {same} of {len(saved)} exactly equal to the 2026-11-24 run (pandas 2.3.3)")
    for p in problems:
        print(p)
    if problems:
        print(f"\nFAILED: {len(problems)} problem(s) above. lifelines runs here outside its declared pandas<3.0 "
              "limit, so its values count only when every one is the same as on 2026-11-24.")
        return 1
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--make-baseline":
        sys.exit(make_baseline(sys.argv[2]))
    if len(sys.argv) == 3 and sys.argv[1] == "--since":
        sys.exit(check(Path(sys.argv[2])))
    sys.exit(__doc__)
