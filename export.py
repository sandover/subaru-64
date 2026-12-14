"""Write analysis copies. Preserve original labels in the MPC records."""

import json, csv
from pathlib import Path

out = Path("astrometry")
source = json.load(open("identity/current.json"))
reports = [r for item in source["found"] for group in item.values() for r in group]
assert len(reports) == 10 and all(r["status"] == "I" for r in reports)
(out / "original.obs").write_text("".join(r["obs80"] + "\n" for r in reports))
rows = list(csv.DictReader(open("data/positions.csv")))
for name in ("original", "primary", "additional"):
    with open(out / (name + ".psv"), "w") as f:
        print("trkSub|mode|stn|obsTime|ra|dec|astCat", file=f)
        for r in rows:
            kind = "original" if r["source"].startswith("H") else "additional"
            if name not in ("primary", kind):
                continue
            print(
                "S64test",
                "CCD",
                r["station"],
                r["utc"] + "Z",
                format(float(r["ra_deg"]), ".9f"),
                format(float(r["dec_deg"]), ".9f"),
                "UNK",
                sep="|",
                file=f,
            )
