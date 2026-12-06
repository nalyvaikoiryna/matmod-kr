"""Extract repeated paired TSH and free-T4 tests from the public MIMIC-IV demo."""

import csv
import gzip
import io
import math
import subprocess
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path


URL = "https://physionet.org/files/mimic-iv-demo/2.2/hosp/labevents.csv.gz"
OUTPUT = Path(__file__).resolve().parent / "data" / "pairs.csv"
ITEMS = {"50993": ("tsh_uIU_mL", "uIU/mL"), "50995": ("ft4_ng_dL", "ng/dL")}
FIELDS = ("subject_id", "specimen_id", "charttime", "tsh_uIU_mL", "ft4_ng_dL",
          "tsh_labevent_id", "ft4_labevent_id")


def main():
    if len(sys.argv) > 1:
        compressed = Path(sys.argv[1]).read_bytes()
    else:
        compressed = subprocess.check_output(
            ["curl", "-L", "--fail", "--silent", "--show-error", URL]
        )

    events = defaultdict(dict)
    source = io.StringIO(gzip.decompress(compressed).decode("utf-8"))
    for row in csv.DictReader(source):
        item = row["itemid"]
        if item not in ITEMS or not row["valuenum"]:
            continue
        value = float(row["valuenum"])
        if not math.isfinite(value):
            continue
        name, unit = ITEMS[item]
        if row["valueuom"] != unit:
            raise ValueError(f"Unexpected unit for {item}: {row['valueuom']}")
        key = (row["subject_id"], row["specimen_id"], row["charttime"])
        if item in events[key]:
            raise ValueError(f"Duplicate {item} in sample {key}")
        events[key][item] = (row["valuenum"], row["labevent_id"])

    paired = []
    dates = defaultdict(set)
    for (subject, specimen, charttime), tests in events.items():
        if len(tests) != 2:
            continue
        tsh, ft4 = tests["50993"], tests["50995"]
        paired.append((subject, specimen, charttime, tsh[0], ft4[0], tsh[1], ft4[1]))
        dates[subject].add(datetime.fromisoformat(charttime).date())
    paired = [row for row in paired if len(dates[row[0]]) >= 2]
    paired.sort(key=lambda row: (row[0], row[2]))
    if len(paired) != 17 or len({row[0] for row in paired}) != 5:
        raise ValueError("Unexpected number of repeat pairs in MIMIC-IV Demo v2.2")

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(paired)
    print(f"Saved {len(paired)} pairs for {len({row[0] for row in paired})} patients to {OUTPUT}")


if __name__ == "__main__":
    main()
