"""Check that every lifelines reference value is the one saved from the last run with pandas 2.

lifelines 0.30.3 (the newest) declares pandas<3.0, and requirements.txt pins pandas 3.1.2, so the workflows install
lifelines with --no-deps (requirements-nodeps.txt). The owner chose this on 2026-12-08: install it anyway, and verify.
This script is the verification. Every lifelines value in

- references/09_survival_and_person_time.csv (what lifelines gave; written by scripts/references/09_...py), and
- results/09_survival_and_person_time.csv (the reference column the notebook compared simplydata with)

must agree to 12 significant digits with the value saved in tests/lifelines_baseline_2026-11-24.csv: the same files
as committed on main from the fifth pass (run 45443130321, 2026-11-24, pandas 2.3.3, simplydata 3f0192b). The rule:
abs(now - saved) <= 0.5e-11 * abs(saved); a saved value of exactly 0 must still be exactly 0. The owner decided this
on 2026-12-09 ("keep it 12 significant digits"): on pandas 3, outside lifelines' declared pandas<3.0 limit, its values
moved only in the 16th to 17th significant digit (machine rounding), so exact equality was replaced by 12 significant
digits. Each value is printed as exactly equal or agreeing to 12 significant digits. A value that differs by more, a
lifelines row that is missing and a lifelines row that is new each fail the check and are listed.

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
RELATIVE = 0.5e-11  # 12 significant digits (owner's decision, 2026-12-09)


def agrees(new: float, old: float) -> bool:
    """The same to 12 significant digits: abs(new - old) <= 0.5e-11 * abs(old); a saved 0 must stay exactly 0."""
    if old == 0:
        return new == 0
    return abs(new - old) <= RELATIVE * abs(old)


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
    exact = close = 0
    lines = []
    for key, old in saved.items():
        new = now.get(key)
        where = f"{key[0]} | {key[1]} | {key[2]} | {key[3]} | {key[4]}"
        if new is None:
            problems.append(f"MISSING  {where}: saved {old}, no value now")
        elif float(new) == float(old):
            exact += 1
            lines.append(f"EXACTLY EQUAL                    {where}: {new}")
        elif agrees(float(new), float(old)):
            close += 1
            lines.append(f"AGREES TO 12 SIGNIFICANT DIGITS  {where}: saved {old}, now {new} "
                         f"(relative difference {abs(float(new) - float(old)) / abs(float(old)):.1e})")
        else:
            problems.append(f"DIFFERS  {where}: saved {old}, now {new} (more than 12 significant digits apart)")
    for key in now.keys() - saved.keys():
        problems.append(f"NEW      {' | '.join(key)}: {now[key]} (not in the baseline)")
    for line in lines:
        print(line)
    print(f"lifelines values: {exact + close} of {len(saved)} agree to 12 significant digits with the 2026-11-24 run "
          f"(pandas 2.3.3) ({exact} exactly equal)")
    for p in problems:
        print(p)
    if problems:
        print(f"\nFAILED: {len(problems)} problem(s) above. lifelines runs here outside its declared pandas<3.0 "
              "limit, so its values count only when every one agrees to 12 significant digits with 2026-11-24 "
              "(owner's decision, 2026-12-09).")
        return 1
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--make-baseline":
        sys.exit(make_baseline(sys.argv[2]))
    if len(sys.argv) == 3 and sys.argv[1] == "--since":
        sys.exit(check(Path(sys.argv[2])))
    sys.exit(__doc__)
