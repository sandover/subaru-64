"""Check the public astrometry exports against the fit inputs and original records."""

import csv
from datetime import datetime, timedelta
from pathlib import Path


def table(name):
    with open(name, newline="") as stream:
        return list(
            csv.DictReader(stream, delimiter="|" if name.endswith(".psv") else ",")
        )


def export(name):
    rows = table("astrometry/" + name + ".psv")
    values = [
        (
            datetime.fromisoformat(r["obsTime"].removesuffix("Z")),
            r["stn"],
            float(r["ra"]),
            float(r["dec"]),
        )
        for r in rows
    ]
    assert len(set((r[0], r[1]) for r in values)) == len(rows)
    return set(values)


def compare(published, source):
    for (t, s, a, d), (u, z, b, e) in zip(
        sorted(published), sorted(source), strict=True
    ):
        assert (
            abs((t - u).total_seconds()) <= 0.001
            and s == z
            and max(abs(a - b), abs(d - e)) < 1e-9
        ), (t, u, s, z, a, b, d, e)


def angle(field):
    h, m, s = map(float, field.split())
    return h + m / 60 + s / 3600


def original(line):
    y, m, day = line[15:32].split()
    time = datetime(int(y), int(m), 1) + timedelta(days=float(day) - 1)
    dec = angle(line[45:56]) * (-1 if line[44] == "-" else 1)
    return time, line[77:80], 15 * angle(line[32:44]), dec


def check():
    published = export("primary")
    reports = export("original")
    compare(
        reports,
        [
            original(line)
            for line in Path("astrometry/original.obs").read_text().splitlines()
        ],
    )
    assert len(published) == 35 and len(reports) == 10
    rows = table("data/positions.csv")
    compare(
        published,
        [
            (
                datetime.fromisoformat(r["utc"]),
                r["station"],
                float(r["ra_deg"]),
                float(r["dec_deg"]),
            )
            for r in rows
        ],
    )
    added = export("additional")
    assert not added & reports
    assert published == added | reports
    print(
        f"Confirmed {len(published)} fit positions and {len(reports)} original reports."
    )


if __name__ == "__main__":
    check()
