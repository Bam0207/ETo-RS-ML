#!/usr/bin/env python3
"""
6a  Consolidate CIMIS daily weather reports
Paper: Methods 2.7.1 (monthly precipitation climatologies)

Combines the CIMIS daily-report downloads for all stations, 2014-2024, into one
deduplicated table. The precipitation column feeds the almond analysis (6c).

Inputs
  A folder of CIMIS daily-report CSV downloads (all stations, 2014-2024), each
  with the same header (Stn Id, Stn Name, CIMIS Region, Date, Jul, ETo (mm), qc,
  Precip (mm), qc, ...). Consecutive downloads overlap by one day at their
  boundaries. Public; see data/README.md.

Rule
  1. Read every *.csv in the input folder (the output file is skipped).
  2. Strip leading and trailing whitespace from every field.
  3. Keep one row per (station, date). Overlapping duplicates must be
     identical; the script stops if any conflict is found.
  4. Sort by date, then numeric station ID.
  5. Write an unquoted CSV with '\n' line endings and the original header.
No values are filtered, flagged, or altered. QC flags are retained.

Output
  outputs/6_net_irrigation_requirement/6a_daily_weather/daily_2014_2024_consolidated_deduplicated.csv

Usage (from the repository root)
  python3 scripts/6_net_irrigation_requirement/6a_consolidate_daily_weather.py \
      data/external/cimis_daily_reports \
      outputs/6_net_irrigation_requirement/6a_daily_weather/daily_2014_2024_consolidated_deduplicated.csv
"""
import csv
import datetime as dt
import glob
import os
import sys


def main(input_dir, output_csv):
    out_name = os.path.basename(output_csv)
    files = sorted(
        f for f in glob.glob(os.path.join(input_dir, "*.csv"))
        if os.path.basename(f) != out_name
        and not os.path.basename(f).startswith("daily_2014_2024_consolidated")
    )
    if not files:
        sys.exit("No input CSV files found in " + input_dir)

    header = None
    kept = {}
    n_read = 0
    for path in files:
        with open(path, encoding="utf-8", newline="") as f:
            reader = csv.reader(f)
            file_header = next(reader)
            if header is None:
                header = file_header
            elif file_header != header:
                sys.exit("Header differs in " + path)
            for row in reader:
                if not row or not row[0].strip():
                    continue
                row = [v.strip() for v in row]
                n_read += 1
                key = (row[0], row[3])
                if key in kept:
                    if kept[key] != row:
                        sys.exit("Conflicting duplicate for station %s on %s" % key)
                    continue
                kept[key] = row

    def sort_key(row):
        return (dt.datetime.strptime(row[3], "%m/%d/%Y"), int(row[0]))

    rows = sorted(kept.values(), key=sort_key)
    os.makedirs(os.path.dirname(output_csv) or ".", exist_ok=True)
    with open(output_csv, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)

    print("Files read:        %d" % len(files))
    print("Rows read:         %d" % n_read)
    print("Duplicates removed: %d" % (n_read - len(rows)))
    print("Rows written:      %d" % len(rows))
    print("Stations:          %d" % len({r[0] for r in rows}))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
