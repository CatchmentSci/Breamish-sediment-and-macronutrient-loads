"""Download 15-min flow for the four donor gauges, 2000 to Sept 2023.

Extends the 2023-2025 files in data/ea/ back to 2000 so that
p10_long_term_loads.m can rebuild Breamish discharge for the whole EA
suspended-solids record.
Source: Environment Agency Hydrology API (Open Government Licence).
Output: data/ea/donor_flow_15min_2000-2023.zip, holding one CSV per gauge
(<name>_flow_15min_2000-2023.csv) with the same columns as the 2023-2025 files.
The deposited zip was downloaded on 31 October 2026; the EA may revise its
data, so a fresh download can differ slightly.
"""
import csv
import io
import os
import sys
import urllib.request
import zipfile

API = "https://environment.data.gov.uk/hydrology/id/measures/{}-flow-i-900-m3s-qualified/readings.csv"
STATIONS = {
    "UswayBurn_Shillmoor": "12ebc12e-43be-4599-ac5b-57c6d357cc47",
    "WoolerWater_Wooler": "e3a215cc-bf59-44e6-9c07-90122efea9e5",
    "Weetwood": "205a2b96-d9cb-4e0a-9b45-32b2fbf6192c",
    "Coquet_Rothbury": "13d2950b-9382-4c47-a378-875a2e2f10de",
}
FIRST_YEAR, END = 2000, "2023-10-01"   # the existing files start on END

ea_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "ea")
out_zip = os.path.join(ea_dir, "donor_flow_15min_2000-2023.zip")
if os.path.isfile(out_zip):
    sys.exit(f"{out_zip} exists; delete it to download again")
archive = zipfile.ZipFile(out_zip, "w", zipfile.ZIP_DEFLATED, compresslevel=9)
for name, sid in STATIONS.items():
    rows = []
    for year in range(FIRST_YEAR, 2024):
        stop = END if year == 2023 else f"{year + 1}-01-01"
        url = API.format(sid) + f"?mineq-date={year}-01-01&max-date={stop}&_limit=50000&_sort=dateTime"
        with urllib.request.urlopen(url, timeout=300) as r:
            reader = csv.DictReader(io.StringIO(r.read().decode("utf-8")))
            for d in reader:
                rows.append((d["dateTime"], d["value"], d["quality"], d["completeness"]))
        print(f"{name} {year}: {len(rows)} rows", file=sys.stderr)
    rows.sort()
    buf = io.StringIO(newline="")
    w = csv.writer(buf)
    w.writerow(["DateTime_UTC", "Flow_m3s", "Quality", "Completeness"])
    w.writerows(rows)
    archive.writestr(f"{name}_flow_15min_2000-2023.csv", buf.getvalue())
    print(f"{name}: {len(rows)} rows")
archive.close()
print(f"written {out_zip}")
