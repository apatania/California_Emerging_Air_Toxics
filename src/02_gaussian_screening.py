import os
from datetime import datetime
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import Polygon, MultiPolygon
import matplotlib
matplotlib.use("Agg")  # Non-interactive backend for contour extraction
import matplotlib.pyplot as plt
import meteostat as ms

# ==========================================
# CONFIGURATION & CONSTANTS
# ==========================================
IN_CSV = os.path.join("data", "processed", "ca_eto_clean.csv")
OUT_CONTOURS = os.path.join("data", "processed", "eto_risk_contours.geojson")
OUT_RECEPTORS = os.path.join("data", "processed", "eto_top_facility_grid.csv")

# OEHHA Inhalation Cancer Unit Risk Factor for Ethylene Oxide: 8.8e-5 (ug/m^3)^-1
ETO_URF = 8.8e-5
CANCER_RISK_LEVELS = [1.0, 10.0, 25.0, 50.0, 100.0]  # Excess cancer risk per million

# Grid settings: 5 km x 5 km (+/- 2,500 m around each facility) at 100m spacing
HALF_GRID_M = 2500
GRID_STEP_M = 100


def get_wind_rose(lat, lon, year=2023):
    """
    Fetch 1 year of hourly wind speed (m/s) and direction (deg) from nearest airport station
    via Meteostat v2, and bin into 16 compass sectors with stability classes.
    """
    try:
        point = ms.Point(lat, lon)
        stations = ms.stations.nearby(point, limit=5)
        if stations is None or stations.empty:
            raise ValueError("No nearby Meteostat stations found.")

        station_id = str(stations.index[0])
        station_name = str(stations.iloc[0]["name"])
        print(f"  -> Pulling hourly meteorology from station: {station_name} (ID: {station_id})")

        start = datetime(year, 1, 1)
        end = datetime(year, 12, 31, 23, 59)
        ts = ms.hourly(station_id, start, end)
        data = ts.fetch()

        if data is None or data.empty or "wdir" not in data.columns or "wspd" not in data.columns:
            raise ValueError("No wind observations returned for station.")

        wind_df = data[["wdir", "wspd"]].dropna().copy()
        if len(wind_df) < 1000:
            raise ValueError("Insufficient valid wind hours returned.")

        # Convert wind speed from km/h (Meteostat default) to m/s; enforce calm floor of 0.5 m/s
        wind_df["u_ms"] = np.maximum(wind_df["wspd"] / 3.6, 0.5)

        # Assign simplified Pasquill-Gifford stability class based on wind speed & hour of day
        hours = wind_df.index.hour
        is_day = (hours >= 7) & (hours <= 18)
        u = wind_df["u_ms"]

        conditions = [
            is_day & (u < 2.0),
            is_day & (u < 3.5),
            is_day & (u >= 3.5),
            (~is_day) & (u < 2.5),
            (~is_day) & (u >= 2.5)
        ]
        # B=Moderately Unstable, C=Slightly Unstable, D=Neutral, E=Slightly Stable, F=Moderately Stable
        choices = ["B", "C", "D", "F", "E"]
        wind_df["stability"] = np.select(conditions, choices, default="D")

        # Bin wind direction (direction wind is blowing FROM) into 16 sectors (22.5 deg each)
        wind_df["sector"] = (((wind_df["wdir"] + 11.25) % 360) // 22.5).astype(int)

        grouped = (
            wind_df.groupby(["sector", "stability"])
            .agg(count=("u_ms", "count"), mean_u=("u_ms", "mean"))
            .reset_index()
        )
        grouped["freq"] = grouped["count"] / len(wind_df)
        grouped["wind_from_deg"] = grouped["sector"] * 22.5
        return grouped, station_name

    except Exception as e:
        print(f"  -> Meteostat lookup fallback triggered ({e}). Using representative SoCal onshore wind rose.")
        sectors = np.arange(16)
        weights = np.array([
            0.03, 0.02, 0.02, 0.03,
            0.04, 0.03, 0.03, 0.04,
            0.05, 0.07, 0.12, 0.18,
            0.16, 0.09, 0.05, 0.04
        ])
        weights /= weights.sum()
        fallback = pd.DataFrame({
            "sector": sectors,
            "stability": ["D"] * 16,
            "mean_u": [2.8] * 16,
            "freq": weights,
            "wind_from_deg": sectors * 22.5
        })
        return fallback, "Climatological Onshore Fallback"



def briggs_urban_sigmas(x_m, stability):
    """
    Calculate horizontal (sigma_y) and vertical (sigma_z) dispersion coefficients (meters)
    using standard Briggs (1973) urban formulas for downwind distance x_m > 0.
    """
    x = np.maximum(x_m, 1.0)
    if stability in ["A", "B"]:
        sy = 0.32 * x * (1.0 + 0.0004 * x) ** (-0.5)
        sz = 0.24 * x * (1.0 + 0.001 * x) ** 0.5
    elif stability == "C":
        sy = 0.22 * x * (1.0 + 0.0004 * x) ** (-0.5)
        sz = 0.20 * x
    elif stability == "D":
        sy = 0.16 * x * (1.0 + 0.0004 * x) ** (-0.5)
        sz = 0.14 * x * (1.0 + 0.0003 * x) ** (-0.5)
    else:  # E or F (stable)
        sy = 0.11 * x * (1.0 + 0.0004 * x) ** (-0.5)
        sz = 0.08 * x * (1.0 + 0.0015 * x) ** (-0.5)
    return sy, sz


def model_facility_grid(row, wind_rose):
    """
    Compute annual average ground-level concentration (ug/m^3) and excess cancer risk
    on a 5 km x 5 km grid centered on the facility in EPSG:3310 (meters).
    """
    Q_ug_s = row["total_air_gs"] * 1e6  # Convert g/s -> ug/s
    H = row["assumed_stack_height_m"]

    # Create local receptor offsets (-2500m to +2500m)
    offsets = np.arange(-HALF_GRID_M, HALF_GRID_M + GRID_STEP_M, GRID_STEP_M)
    dx, dy = np.meshgrid(offsets, offsets)  # dx = Easting offset, dy = Northing offset

    annual_conc = np.zeros_like(dx, dtype=float)

    for _, w in wind_rose.iterrows():
        # Wind blowing FROM wind_from_deg blows TOWARD (wind_from_deg + 180)
        flow_toward_rad = np.deg2rad((w["wind_from_deg"] + 180.0) % 360.0)
        # Convert meteorological angle (0=North, clockwise) to math vector (East, North)
        ux = np.sin(flow_toward_rad)
        uy = np.cos(flow_toward_rad)

        # Project receptor offsets onto downwind (x) and crosswind (y) axes
        x_downwind = dx * ux + dy * uy
        y_crosswind = -dx * uy + dy * ux

        mask = x_downwind > 10.0  # Evaluate receptors at least 10m downwind of release
        if not np.any(mask):
            continue

        x_val = x_downwind[mask]
        y_val = y_crosswind[mask]
        sy, sz = briggs_urban_sigmas(x_val, w["stability"])

        # Steady-state Gaussian plume equation at ground level (z = 0)
        # Reflection term simplifies to 2 * exp(-H^2 / (2 * sz^2)) when z = 0
        c_sector = (
            (Q_ug_s / (2.0 * np.pi * w["mean_u"] * sy * sz))
            * np.exp(-0.5 * (y_val / sy) ** 2)
            * 2.0 * np.exp(-0.5 * (H / sz) ** 2)
        )
        annual_conc[mask] += w["freq"] * c_sector

    # Convert ug/m^3 to Excess Cancer Risk per Million
    cancer_risk_per_million = annual_conc * ETO_URF * 1e6
    return dx, dy, annual_conc, cancer_risk_per_million


def extract_contour_polygons(X_m, Y_m, risk_grid, levels, facility_row, station_name):
    """Extract matplotlib filled contour paths into GeoPandas polygons (reprojected to EPSG:4326)."""
    fig, ax = plt.subplots()
    max_risk = float(np.nanmax(risk_grid))
    valid_levels = [lvl for lvl in levels if lvl < max_risk]
    if not valid_levels:
        plt.close(fig)
        return gpd.GeoDataFrame()

    # Add upper bound so contourf creates closed bands
    plot_levels = valid_levels + [max_risk * 1.05]
    cs = ax.contourf(X_m, Y_m, risk_grid, levels=plot_levels)

    records = []
    # Modern matplotlib (>=3.8) uses get_paths() on ContourSet
    for i, path in enumerate(cs.get_paths()):
        level_val = valid_levels[i]
        polys = []
        for poly_coords in path.to_polygons():
            if len(poly_coords) >= 4:
                polys.append(Polygon(poly_coords))
        if polys:
            geom = MultiPolygon(polys) if len(polys) > 1 else polys[0]
            records.append({
                "facility": facility_row["facility"],
                "city": facility_row["city"],
                "county": facility_row["county"],
                "total_air_lbs": facility_row["total_air_lbs"],
                "met_station": station_name,
                "risk_threshold_per_million": level_val,
                "risk_label": f">= {int(level_val)} in a million",
                "geometry": geom
            })

    plt.close(fig)
    if not records:
        return gpd.GeoDataFrame()

    gdf_3310 = gpd.GeoDataFrame(records, crs="EPSG:3310")
    return gdf_3310.to_crs("EPSG:4326")


def main():
    os.makedirs(os.path.dirname(OUT_CONTOURS), exist_ok=True)

    df = pd.read_csv(IN_CSV)
    # Filter specifically for Ethylene Oxide (carcinogen with OEHHA URF) and pick Top 3
    eto_df = (
        df[df["target_chemical"] == "Ethylene Oxide"]
        .sort_values(by="total_air_lbs", ascending=False)
        .head(3)
        .copy()
    )

    print(f"Running Gaussian Plume Dispersion Screening for Top {len(eto_df)} EtO Facilities...\n")

    # Project facility points to California Albers (EPSG:3310, units = meters)
    fac_gdf = gpd.GeoDataFrame(
        eto_df,
        geometry=gpd.points_from_xy(eto_df["lon"], eto_df["lat"]),
        crs="EPSG:4326"
    ).to_crs("EPSG:3310")

    all_contours = []

    for rank, (_, row) in enumerate(fac_gdf.iterrows(), start=1):
        print(f"[{rank}/3] Modeling {row['facility']} ({row['city']}) - {row['total_air_lbs']:.2f} lbs/yr EtO")
        wind_rose, station_name = get_wind_rose(row["lat"], row["lon"])
        dx, dy, conc_grid, risk_grid = model_facility_grid(row, wind_rose)

        X_m = row.geometry.x + dx
        Y_m = row.geometry.y + dy

        peak_conc = np.max(conc_grid)
        peak_risk = np.max(risk_grid)
        print(f"  -> Peak Off-Site Screening Concentration: {peak_conc:.4f} ug/m^3")
        print(f"  -> Peak Screening Excess Cancer Risk: {peak_risk:.1f} per million\n")

        # Save detailed receptor CSV ONLY for the #1 EtO facility
        if rank == 1:
            grid_gdf = gpd.GeoDataFrame(
                {
                    "conc_ug_m3": conc_grid.ravel(),
                    "cancer_risk_per_million": risk_grid.ravel()
                },
                geometry=gpd.points_from_xy(X_m.ravel(), Y_m.ravel()),
                crs="EPSG:3310"
            ).to_crs("EPSG:4326")
            grid_gdf["lat"] = grid_gdf.geometry.y
            grid_gdf["lon"] = grid_gdf.geometry.x
            grid_gdf.drop(columns=["geometry"]).to_csv(OUT_RECEPTORS, index=False)

        # Extract and append contours INSIDE the loop for all 3 facilities
        contours_gdf = extract_contour_polygons(X_m, Y_m, risk_grid, CANCER_RISK_LEVELS, row, station_name)
        if not contours_gdf.empty:
            all_contours.append(contours_gdf)

    if all_contours:
        combined_contours = gpd.GeoDataFrame(pd.concat(all_contours, ignore_index=True), crs="EPSG:4326")
        combined_contours.to_file(OUT_CONTOURS, driver="GeoJSON")
        print(f"Success! Exported {len(combined_contours)} risk contour polygons to '{OUT_CONTOURS}'.")
    else:
        print("Modeling finished, but concentrations remained below the 1-in-a-million contour threshold.")


if __name__ == "__main__":
    main()
