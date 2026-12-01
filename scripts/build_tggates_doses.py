"""Per-array dose table with harmonized units.

Generates reference/tggates_doses.csv -- one row per CEL array in the ToxicoSet
(2,382 rows, including the two compounds later removed from the curated set).
The ToxicoSet is not modified.

  Rscript scripts/dump_tggates_coldata.R <toxicoset.rds> <coldata.csv>
  python  scripts/build_tggates_doses.py <coldata.csv> <cel_file_attributes.parquet> [--out PATH]

The parquet comes from the Databricks volume:
  /Volumes/revalia_external/tggates_20120704/raw/parquet/cel_file_attributes/
Fetch it with `databricks fs cp` before running; this script does not reach out.

RECONSTRUCTED from reference/tggates_doses.README.md. It reproduces the
committed file; diff before replacing it.

WHY concentration_raw AND NOT the volume's dose:
The volume's `dose` column is ROUNDED TO WHOLE uM. It agrees with the
ToxicoSet's `concentration` for 2,216 of 2,382 arrays and disagrees for 166, in
every case because the volume value is an integer and the ToxicoSet's is not.
For 34 arrays across 6 compounds the rounding reaches ZERO (Fungizone and
Rotenone at 0.08 uM, Cyclosporin A 0.24, Amiodarone 0.28, Doxorubicin 0.40,
Triazolam 0.40).

PRnet treats dose == 0 as a CONTROL (data/Dataset.py, trainer/_utils.py), so
building from the volume's dose would silently reclassify those 34 perturbed
arrays as controls and take the control count from 670 to 704. Use
concentration_um, which is derived from the ToxicoSet's own concentration.
"""
import pathlib
import sys

import pandas as pd

REF = pathlib.Path(__file__).resolve().parent.parent / "reference"
COLDATA, PARQUET = sys.argv[1], sys.argv[2]
DEST = pathlib.Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv \
    else REF / "tggates_doses.csv"

# Compounds dropped from tggates_compounds.csv during curation as not
# chemically compatible with the search space. Their arrays are KEPT here so the
# array inventory stays complete; filter them when assembling a training set.
REMOVED = {"Cyclosporin A", "Tannic acid"}

# Mass -> molar conversion. Unused on the current data (every array is already
# uM) but implemented, because the wider volume does carry mass units for the
# biologics and the handful of compounds the ToxicoSet omits.
#   uM = (mass_per_volume in g/L) / (g/mol) * 1e6
MASS_PER_VOLUME = {"ng/ml": 1e-6, "ug/ml": 1e-3, "mg/ml": 1.0}   # -> g/L


def to_um(value, unit, mw):
    """Return (concentration_um, conversion_method). Blank uM if not convertible."""
    u = str(unit).strip().lower().replace("μ", "u")
    if pd.isna(value):
        return None, "no_concentration"
    if u in ("um", "umol/l", "micromolar"):
        return float(value), "none_already_um"
    if u in MASS_PER_VOLUME:
        if pd.isna(mw) or not mw:
            return None, f"unconverted_no_mw({u})"
        return float(value) * MASS_PER_VOLUME[u] / float(mw) * 1e6, f"mass_to_um({u})"
    return None, f"unconverted_unit({u})"


cd = pd.read_csv(COLDATA)
# CoreGx 2.x renamed drug -> treatment, so colData carries `treatmentid`. The
# reference files use the older `drugid` throughout; normalise here.
if "drugid" not in cd.columns and "treatmentid" in cd.columns:
    cd = cd.rename(columns={"treatmentid": "drugid"})
cd["barcode"] = cd.celfilename.astype(str).str.replace(".CEL", "", regex=False).str.lstrip("0")

pq = pd.read_parquet(PARQUET)
pq.columns = [c.lower() for c in pq.columns]
pq["barcode"] = pq.barcode.astype(str).str.strip().str.lstrip("0")
pq = pq.drop_duplicates("barcode")

keep = ["celfilename", "drugid", "concentration", "dose_level", "duration",
        "exp_id", "group_id", "xptype", "barcode"]
keep = [c for c in keep if c in cd.columns]
d = cd[keep].copy()

cols = [c for c in ("dose", "dose_unit") if c in pq.columns]
d = d.merge(pq[["barcode"] + cols], on="barcode", how="left")
print(f"arrays: {len(d)}   joined to volume: {int(d[cols[0]].notna().sum())}"
      if cols else f"arrays: {len(d)}")
unmatched = d[d[cols[0]].isna()] if cols else d.iloc[:0]
if len(unmatched):
    print(f"UNMATCHED {len(unmatched)}:")
    print(unmatched[["celfilename", "drugid"]].to_string(index=False))

print("\ndose_unit distribution:")
print(d.dose_unit.value_counts(dropna=False).to_string() if "dose_unit" in d else "(absent)")
mix = d.groupby("drugid").dose_unit.nunique()
print(f"compounds mixing units across their own arrays: {int((mix > 1).sum())}")

cmp_ = pd.read_csv(REF / "tggates_compounds.csv")
mw = dict(zip(cmp_.drugid, cmp_.mw_as_supplied))

d = d.rename(columns={"concentration": "concentration_raw",
                      "dose_unit": "dose_unit_raw", "dose": "dose_volume_parquet"})
conv = [to_um(r.concentration_raw, r.dose_unit_raw, mw.get(r.drugid))
        for r in d.itertuples()]
d["concentration_um"] = [c for c, _ in conv]
d["conversion_method"] = [m for _, m in conv]

flags = []
for r in d.itertuples():
    f = []
    if pd.isna(r.concentration_um):
        f.append(f"unconverted: {r.conversion_method}")
    vp = getattr(r, "dose_volume_parquet", None)
    if vp is not None and not pd.isna(vp) and not pd.isna(r.concentration_raw) \
            and abs(float(vp) - float(r.concentration_raw)) > 1e-9:
        vs = int(vp) if float(vp) == int(vp) else vp
        msg = f"volume_dose_disagrees(vol={vs} vs toxicoset={r.concentration_raw}"
        if float(vp) == 0 and float(r.concentration_raw) > 0:
            msg += "; volume rounds a real dose to 0"
        f.append(msg + ")")
    if r.drugid in REMOVED:
        f.append("compound_removed_from_tggates_compounds.csv")
    flags.append("; ".join(f))
d["flag"] = [int(bool(f)) for f in flags]
d["flag_reason"] = flags

d = d.rename(columns={"duration": "duration_h"})
out = d[["celfilename", "drugid", "dose_level", "duration_h", "exp_id",
         "group_id", "xptype", "concentration_raw", "dose_unit_raw",
         "dose_volume_parquet", "concentration_um", "conversion_method",
         "flag", "flag_reason"]]
out.to_csv(DEST, index=False)
print(f"\nwrote {len(out)} rows -> {DEST}")
print(f"flagged: {int(out.flag.sum())}")
print(f"  volume disagreements : {sum('volume_dose_disagrees' in f for f in flags)}")
print(f"    of which round to 0: {sum('rounds a real dose to 0' in f for f in flags)}")
print(f"  removed compounds    : {sum('compound_removed' in f for f in flags)}")
print(f"  unconverted          : {sum(f.startswith('unconverted') for f in flags)}")
print("\nuM range per dose level:")
print(out.groupby("dose_level").concentration_um.agg(["min", "median", "max", "count"]).to_string())
