import os
import pandas as pd
import geopandas as gpd
import folium
from folium.plugins import Fullscreen, MeasureControl
import pygris
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# ==========================================
# CONFIGURATION & PATHS
# ==========================================
CLEAN_CSV = os.path.join("data", "processed", "ca_eto_clean.csv")
CONTOURS_GEOJSON = os.path.join("data", "processed", "eto_risk_contours.geojson")
OUT_HTML = "index.html"  # Root index.html deploys automatically on GitHub Pages
CHART_COUNTY = os.path.join("outputs", "charts", "county_emissions_summary.png")
CHART_TOP_FAC = os.path.join("outputs", "charts", "top_eto_facilities_risk.png")

# County FIPS codes for our Top 3 modeled EtO facilities (San Bernardino, Orange, San Diego)
TARGET_COUNTY_FIPS = {
    "SAN BERNARDINO": "071",
    "ORANGE": "059",
    "SAN DIEGO": "073"
}

# Risk contour color palette (Yellow -> Orange -> Red -> Dark Crimson)
RISK_COLORS = {
    1.0: "#fee08b",
    10.0: "#fc8d59",
    25.0: "#d73027",
    50.0: "#7f0000",
    100.0: "#400000"
}


def build_summary_charts(df, contours_gdf):
    """Export publication-quality bar charts comparing county emissions and top facility risks."""
    os.makedirs(os.path.dirname(CHART_COUNTY), exist_ok=True)
    sns.set_theme(style="whitegrid")

    # 1. County-Level Total Air Emissions (EtO + Acrolein)
    county_summary = (
        df.groupby(["county", "target_chemical"], as_index=False)["total_air_lbs"]
        .sum()
        .sort_values(by="total_air_lbs", ascending=False)
    )

    plt.figure(figsize=(10, 5.5))
    ax = sns.barplot(
        data=county_summary,
        x="total_air_lbs",
        y="county",
        hue="target_chemical",
        palette={"Ethylene Oxide": "#d95f02", "Acrolein": "#1b9e77"}
    )
    ax.set_title("2024 California Reported Air Releases by County (TRI)", fontsize=13, fontweight="bold", pad=12)
    ax.set_xlabel("Total Air Emissions (lbs/year)", fontsize=11)
    ax.set_ylabel("California County", fontsize=11)
    ax.legend(title="Target Air Toxic", loc="lower right")
    plt.tight_layout()
    plt.savefig(CHART_COUNTY, dpi=300)
    plt.close()
    print(f"Saved county chart -> {CHART_COUNTY}")

    # 2. Top 3 Modeled EtO Facilities: Emissions vs. Peak Screening Cancer Risk
    if not contours_gdf.empty:
        fac_risk = (
            contours_gdf.groupby(["facility", "city", "total_air_lbs"], as_index=False)["risk_threshold_per_million"]
            .max()
            .sort_values(by="total_air_lbs", ascending=False)
        )
        plt.figure(figsize=(9, 4.5))
        ax2 = sns.barplot(
            data=fac_risk,
            x="total_air_lbs",
            y="facility",
            color="#e34a33"
        )
        ax2.set_title("Top 3 California Ethylene Oxide Emitters (2024 TRI)", fontsize=13, fontweight="bold", pad=12)
        ax2.set_xlabel("Annual EtO Air Releases (lbs/year)", fontsize=11)
        ax2.set_ylabel("")
        for i, r in enumerate(fac_risk.itertuples()):
            ax2.text(r.total_air_lbs + 12, i, f"{r.total_air_lbs:.1f} lbs/yr ({r.city})", va="center", fontsize=9.5)
        ax2.set_xlim(0, fac_risk["total_air_lbs"].max() * 1.32)
        plt.tight_layout()
        plt.savefig(CHART_TOP_FAC, dpi=300)
        plt.close()
        print(f"Saved top EtO chart -> {CHART_TOP_FAC}")


def fetch_census_tracts():
    """Download 2022 TIGER/Line Census Tracts for the modeled counties via pygris."""
    print("Fetching US Census Tracts for San Bernardino, Orange, and San Diego counties via pygris...")
    tracts = pygris.tracts(
        state="CA",
        county=list(TARGET_COUNTY_FIPS.values()),
        year=2022,
        cb=True  # Cartographic boundary (simplified geometry -> fast web map rendering)
    )
    tracts = tracts.to_crs("EPSG:4326")
    # Keep only essential columns to keep HTML file size small
    keep_cols = [c for c in ["GEOID", "NAMELSAD", "COUNTYFP", "ALAND", "geometry"] if c in tracts.columns]
    return tracts[keep_cols].copy()


def build_interactive_map(df, contours_gdf, tracts_gdf):
    """Build Folium interactive web portal with Census Tracts, risk contours, and facility popups."""
    # Center map over Southern California where top EtO facilities are clustered
    m = folium.Map(
        location=[33.55, -117.55],
        zoom_start=8,
        tiles="OpenStreetMap",
        control_scale=True
    )

    # Add dark mode basemap option for contrast with glowing risk plumes
    folium.TileLayer(
        tiles="https://arcgisonline.com{z}/{y}/{x}",
        attr="Esri",
        name="Esri Satellite Imagery"
    ).add_to(m)

    # 1. Census Tracts Overlay Layer
    if tracts_gdf is not None and not tracts_gdf.empty:
        tract_layer = folium.FeatureGroup(name="US Census Tracts (Modeled Counties)", show=True)
        folium.GeoJson(
            tracts_gdf,
            style_function=lambda feature: {
                "fillColor": "#3182bd",
                "color": "#6baed6",
                "weight": 0.6,
                "fillOpacity": 0.06
            },
            highlight_function=lambda feature: {
                "weight": 2,
                "color": "#08519c",
                "fillOpacity": 0.20
            },
            tooltip=folium.GeoJsonTooltip(
                fields=["NAMELSAD", "GEOID"],
                aliases=["Census Tract:", "FIPS GEOID:"],
                sticky=True
            )
        ).add_to(tract_layer)
        tract_layer.add_to(m)

    # 2. Gaussian Plume Excess Cancer Risk Contours Layer
    if not contours_gdf.empty:
        # Sort ascending so smaller, higher-risk inner rings render on top of outer rings
        contours_sorted = contours_gdf.sort_values(by="risk_threshold_per_million", ascending=True)
        contour_layer = folium.FeatureGroup(name="EtO Screening Cancer Risk Contours", show=True)

        folium.GeoJson(
            contours_sorted,
            style_function=lambda feature: {
                "fillColor": RISK_COLORS.get(feature["properties"]["risk_threshold_per_million"], "#fc8d59"),
                "color": RISK_COLORS.get(feature["properties"]["risk_threshold_per_million"], "#d73027"),
                "weight": 1.2,
                "fillOpacity": 0.45
            },
            tooltip=folium.GeoJsonTooltip(
                fields=["facility", "risk_label", "met_station"],
                aliases=["Source Facility:", "Excess Cancer Risk:", "Met Station:"],
                sticky=True
            )
        ).add_to(contour_layer)
        contour_layer.add_to(m)

    # 3. Facility Locations Layer with Detailed Popups
    fac_layer = folium.FeatureGroup(name="California TRI Facilities (EtO & Acrolein)", show=True)

    for _, row in df.iterrows():
        is_eto = row["target_chemical"] == "Ethylene Oxide"
        marker_color = "red" if is_eto else "green"
        icon_name = "industry" if is_eto else "leaf"

        popup_html = f"""
        <div style="font-family: Arial, sans-serif; width: 270px; font-size: 12px;">
            <h4 style="margin: 0 0 6px 0; color: #1a1a1a;">{row['facility']}</h4>
            <p style="margin: 2px 0;"><b>Location:</b> {row['city']}, {row['county']} County</p>
            <p style="margin: 2px 0;"><b>TRI ID:</b> {row['trifd']}</p>
            <hr style="margin: 6px 0;">
            <p style="margin: 2px 0;"><b>Target Chemical:</b> {row['target_chemical']}</p>
            <p style="margin: 2px 0;"><b>Stack Air:</b> {row['stack_lbs']:,.2f} lbs/yr</p>
            <p style="margin: 2px 0;"><b>Fugitive Air:</b> {row['fugitive_lbs']:,.2f} lbs/yr</p>
            <p style="margin: 2px 0;"><b>Total Air Rate:</b> {row['total_air_lbs']:,.2f} lbs/yr ({row['total_air_gs']:.6f} g/s)</p>
            <p style="margin: 2px 0;"><b>Assumed Release Height:</b> {row['assumed_stack_height_m']:.0f} m</p>
            <hr style="margin: 6px 0;">
            <p style="margin: 2px 0; color: #555;"><b>QA/QC Audit:</b> {row['qa_qc_flag']}</p>
        </div>
        """

        folium.Marker(
            location=[row["lat"], row["lon"]],
            popup=folium.Popup(popup_html, max_width=300),
            tooltip=f"{row['facility']} ({row['target_chemical']}: {row['total_air_lbs']:,.1f} lbs/yr)",
            icon=folium.Icon(color=marker_color, icon=icon_name, prefix="fa")
        ).add_to(fac_layer)

    fac_layer.add_to(m)

       # 4. Title Box & Risk Legend Overlay
    legend_html = """
    <div style="position: fixed; bottom: 30px; left: 30px; z-index: 9999;
                background-color: rgba(255, 255, 255, 0.94); padding: 12px 15px;
                border-radius: 6px; box-shadow: 0 2px 8px rgba(0,0,0,0.25);
                font-family: Arial, sans-serif; font-size: 12px; max-width: 260px;">
        <div style="font-weight: bold; font-size: 13px; margin-bottom: 6px;">
            CA Emerging Air Toxics Screening
        </div>
        <div style="color: #444; margin-bottom: 8px; font-size: 11px;">
            Gaussian Plume EtO Excess Cancer Risk (OEHHA URF = 8.8e-5)
        </div>
        <div><span style="background:#fee08b; width:12px; height:12px; display:inline-block; margin-right:6px; border:1px solid #999;"></span> &ge; 1 in a million</div>
        <div><span style="background:#fc8d59; width:12px; height:12px; display:inline-block; margin-right:6px; border:1px solid #999;"></span> &ge; 10 in a million (CA Notification)</div>
        <div><span style="background:#d73027; width:12px; height:12px; display:inline-block; margin-right:6px; border:1px solid #999;"></span> &ge; 25 in a million</div>
        <div><span style="background:#7f0000; width:12px; height:12px; display:inline-block; margin-right:6px; border:1px solid #999;"></span> &ge; 50 in a million</div>
        <hr style="margin: 8px 0;">
        <div><b style="color: #d95f02;">&#9679; Red Marker:</b> Ethylene Oxide Facility</div>
        <div><b style="color: #1b9e77;">&#9679; Green Marker:</b> Acrolein Facility</div>
    </div>
    """
    m.get_root().html.add_child(folium.Element(legend_html))

    # Add interactive controls
    Fullscreen().add_to(m)
    MeasureControl(primary_length_unit="kilometers").add_to(m)
    folium.LayerControl(collapsed=False).add_to(m)

    m.save(OUT_HTML)
    print(f"Success! Saved interactive web portal -> {OUT_HTML}")


def main():
    df = pd.read_csv(CLEAN_CSV)
    contours_gdf = gpd.read_file(CONTOURS_GEOJSON) if os.path.exists(CONTOURS_GEOJSON) else gpd.GeoDataFrame()

    build_summary_charts(df, contours_gdf)

    try:
        tracts_gdf = fetch_census_tracts()
    except Exception as e:
        print(f"Warning: Could not download Census Tracts ({e}). Building map without tract layer.")
        tracts_gdf = None

    build_interactive_map(df, contours_gdf, tracts_gdf)


if __name__ == "__main__":
    main()

