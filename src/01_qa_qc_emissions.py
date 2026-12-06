import os
import pandas as pd
import numpy as np
import geopandas as gpd

# ==========================================
# CONFIGURATION & PATHS
# ==========================================
RAW_FILE = os.path.join("data", "raw", "2024_ca.csv")
OUT_CSV = os.path.join("data", "processed", "ca_eto_clean.csv")
OUT_LOG = os.path.join("logs", "qa_qc_summary_log.txt")

# Target CAS numbers (stripped of hyphens and leading zeros)
TARGET_CAS = {
    "75218": "Ethylene Oxide",
    "107028": "Acrolein"
}

# California rough bounding box for initial coordinate sanity check
CA_BOUNDS = {
    "lat_min": 32.5, "lat_max": 42.1,
    "lon_min": -124.5, "lon_max": -114.1
}

# Unit conversion: lbs/year -> grams/second
LBS_TO_GRAMS = 453.59237
SECONDS_PER_YEAR = 365 * 24 * 3600  # 31,536,000


def find_col(df, exact_suffix):
    """Match EPA TRI column by its exact name after the number prefix (e.g., '. ST')."""
    matches = [c for c in df.columns if c.upper().endswith(exact_suffix.upper())]
    if not matches:
        raise KeyError(f"Could not find column ending with '{exact_suffix}'. Available: {list(df.columns[:15])}")
    return matches[0]


def main():
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)
    os.makedirs(os.path.dirname(OUT_LOG), exist_ok=True)

    log_lines = [
        "==========================================================",
        "CALIFORNIA AIR TOXICS (EtO / ACROLEIN) QA/QC AUDIT LOG",
        "==========================================================",
        f"Source File: {RAW_FILE}\n"
    ]

    # 1. Load Raw Data (force CAS column to string so leading zeros or .0 aren't mangled)
    print(f"Loading {RAW_FILE}...")
    df = pd.read_csv(RAW_FILE, low_memory=False, dtype=str)
    total_raw_rows = len(df)
    log_lines.append(f"1. Total raw records in 2024_ca.csv: {total_raw_rows:,}")

    # 2. Identify Key Columns Precisely
    col_map = {
        "trifd": find_col(df, ". TRIFD"),
        "facility": find_col(df, ". FACILITY NAME"),
        "city": find_col(df, ". CITY"),
        "county": find_col(df, ". COUNTY"),
        "state": find_col(df, ". ST"),
        "lat": find_col(df, ". LATITUDE"),
        "lon": find_col(df, ". LONGITUDE"),
        "cas": find_col(df, ". CAS#"),
        "chem": find_col(df, ". CHEMICAL"),
        "unit": find_col(df, ". UNIT OF MEASURE"),
        "fugitive": find_col(df, "5.1 - FUGITIVE AIR"),
        "stack": find_col(df, "5.2 - STACK AIR")
    }

    clean_df = df[list(col_map.values())].copy()
    clean_df.columns = list(col_map.keys())

    # 3. Filter for California & Target Chemicals
    clean_df = clean_df[clean_df["state"].str.strip().str.upper() == "CA"].copy()

    # Normalize CAS numbers (strip hyphens, spaces, and leading zeros)
    clean_df["cas_clean"] = (
        clean_df["cas"]
        .str.replace("-", "", regex=False)
        .str.strip()
        .str.lstrip("0")
    )
    clean_df = clean_df[clean_df["cas_clean"].isin(TARGET_CAS.keys())].copy()
    clean_df["target_chemical"] = clean_df["cas_clean"].map(TARGET_CAS)

    filtered_count = len(clean_df)
    log_lines.append(f"2. Records matching CA + EtO (75-21-8) or Acrolein (107-02-8): {filtered_count}")

    if filtered_count == 0:
        print("WARNING: 0 records matched! Check CAS formatting in raw file.")
        with open(OUT_LOG, "w") as f:
            f.write("\n".join(log_lines))
        return

    # 4. Standardize Units & Calculate g/s Emission Rates
    clean_df["fugitive_lbs"] = pd.to_numeric(clean_df["fugitive"], errors="coerce").fillna(0.0)
    clean_df["stack_lbs"] = pd.to_numeric(clean_df["stack"], errors="coerce").fillna(0.0)

    is_grams = clean_df["unit"].str.strip().str.lower() == "grams"
    grams_corrected = int(is_grams.sum())
    if grams_corrected > 0:
        clean_df.loc[is_grams, "fugitive_lbs"] /= LBS_TO_GRAMS
        clean_df.loc[is_grams, "stack_lbs"] /= LBS_TO_GRAMS
    log_lines.append(f"3. Records converted from Grams to Pounds: {grams_corrected}")

    clean_df["total_air_lbs"] = clean_df["fugitive_lbs"] + clean_df["stack_lbs"]
    clean_df["fugitive_gs"] = (clean_df["fugitive_lbs"] * LBS_TO_GRAMS) / SECONDS_PER_YEAR
    clean_df["stack_gs"] = (clean_df["stack_lbs"] * LBS_TO_GRAMS) / SECONDS_PER_YEAR
    clean_df["total_air_gs"] = clean_df["fugitive_gs"] + clean_df["stack_gs"]

    # 5. QA/QC Coordinate & Parameter Auditing
    clean_df["lat"] = pd.to_numeric(clean_df["lat"], errors="coerce")
    clean_df["lon"] = pd.to_numeric(clean_df["lon"], errors="coerce")

    # Ensure Western Hemisphere longitude is negative
    pos_lon_mask = clean_df["lon"] > 0
    if pos_lon_mask.any():
        clean_df.loc[pos_lon_mask, "lon"] *= -1
        log_lines.append(f"   - Corrected {int(pos_lon_mask.sum())} positive longitude sign errors.")

    # Check bounding box validity
    valid_coords = (
        clean_df["lat"].between(CA_BOUNDS["lat_min"], CA_BOUNDS["lat_max"]) &
        clean_df["lon"].between(CA_BOUNDS["lon_min"], CA_BOUNDS["lon_max"])
    )
    invalid_coord_count = int((~valid_coords).sum())
    zero_emission_count = int((clean_df["total_air_lbs"] <= 0).sum())

    # Assign regulatory screening stack height defaults (TRI lacks physical stack height)
    # 10m conservative default for point/stack releases; 3m for fugitive ground releases
    clean_df["assumed_stack_height_m"] = np.where(clean_df["stack_lbs"] > 0, 10.0, 3.0)

    # Build QA/QC Flags
    flags = []
    for idx, row in clean_df.iterrows():
        row_flags = ["DEFAULT_STACK_PARAMS"]
        if not valid_coords.loc[idx]:
            row_flags.append("INVALID_COORDS")
        if row["total_air_lbs"] <= 0:
            row_flags.append("ZERO_AIR_EMISSIONS")
        flags.append("; ".join(row_flags))

    clean_df["qa_qc_flag"] = flags

    # Drop invalid coordinates from modeling-ready output, sort by highest emitters
    modeling_df = clean_df[valid_coords].sort_values(by="total_air_lbs", ascending=False).copy()

    # Validate geometry with GeoPandas (EPSG:4326)
    gdf = gpd.GeoDataFrame(
        modeling_df,
        geometry=gpd.points_from_xy(modeling_df["lon"], modeling_df["lat"]),
        crs="EPSG:4326"
    )

    # 6. Export Clean Data & Summary Log
    gdf.drop(columns=["geometry", "cas_clean"]).to_csv(OUT_CSV, index=False)

    log_lines.extend([
        f"4. Records flagged for invalid/outside-CA coordinates (removed): {invalid_coord_count}",
        f"5. Records flagged for zero fugitive/stack air emissions: {zero_emission_count}",
        f"6. Records assigned conservative screening stack heights (10m stack / 3m fugitive): {len(modeling_df)}",
        f"7. Final clean records exported to {OUT_CSV}: {len(modeling_df)}\n",
        "--- TOP 5 EMITTING FACILITIES (BY TOTAL AIR LBS/YR) ---"
    ])

    for _, r in modeling_df.head(5).iterrows():
        log_lines.append(
            f"  * {r['facility']} ({r['city']}, {r['county']} County) | "
            f"{r['target_chemical']}: {r['total_air_lbs']:,.2f} lbs/yr "
            f"({r['total_air_gs']:.6f} g/s)"
        )

    summary_text = "\n".join(log_lines)
    with open(OUT_LOG, "w") as f:
        f.write(summary_text)

    print("\n" + summary_text)
    print(f"\nSuccess! Saved clean CSV to '{OUT_CSV}' and log to '{OUT_LOG}'.")


if __name__ == "__main__":
    main()

