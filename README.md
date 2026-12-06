# California Emerging Air Toxics (EtO & Acrolein) Screening & Mapping Pipeline

An end-to-end environmental data engineering and regulatory air dispersion screening pipeline analyzing **Ethylene Oxide (EtO)** and **Acrolein** emissions across California using 2024 US EPA Toxics Release Inventory (TRI) data, airport surface meteorology, and steady-state Gaussian plume modeling.

🔗 **[Launch Live Interactive Risk Map (GitHub Pages)](https://apatania.github.io/California_Emerging_Air_Toxics/)**

---

## 1. Objective
Identify top stationary emitters of Ethylene Oxide (CAS: `75-21-8`) and Acrolein (CAS: `107-02-8`) in California, perform automated geospatial QA/QC, and estimate screening-level off-site excess cancer risks around major EtO sterilization facilities relative to California's **10-in-a-million** cancer risk notification threshold.

---

## 2. Data Sources & QA/QC Methodology (`01_qa_qc_emissions.py`)
* **Emissions Inventory:** 2024 US EPA Toxics Release Inventory (TRI) California Basic Data File (`2024_ca.csv`).
* **Unit Standardization:** Separated fugitive (`5.1_FUGITIVE_AIR`) and point/stack (`5.2_STACK_AIR`) releases and converted annual mass (`lbs/yr`) into continuous emission rates (`g/s`).
* **Geospatial & Parameter Auditing:**
  * Verified coordinates against California's bounding box (`EPSG:4326`) and flagged missing physical stack heights (inherent to TRI reporting) with conservative regulatory screening defaults (`10 m` for stack releases; `3 m` for fugitive ground releases).
  * Logged full audit metrics to `logs/qa_qc_summary_log.txt`.

### Top 5 California Air Emitters Identified (2024 TRI)

| Rank | Facility Name | City, County | Target Chemical | Total Air Releases | Emission Rate |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | **GFP Ethanol LLC (Calgren Renewable Fuels)** | Pixley, Tulare | Acrolein | 767.34 lbs/yr | 0.011037 g/s |
| 2 | **Sterigenics-Ontario Facility** | Ontario, San Bernardino | Ethylene Oxide | 612.00 lbs/yr | 0.008803 g/s |
| 3 | **Applied Medical Resources Corp** | Irvine, Orange | Ethylene Oxide | 143.24 lbs/yr | 0.002060 g/s |
| 4 | **STERIS Isomedix Services** | San Diego, San Diego | Ethylene Oxide | 69.40 lbs/yr | 0.000998 g/s |
| 5 | **Sterigenics US LLC LA 50th** | Los Angeles, Los Angeles | Ethylene Oxide | 43.00 lbs/yr | 0.000618 g/s |

---

## 3. Gaussian Plume Dispersion Screening (`02_gaussian_screening.py`)
* **Coordinate Projection:** Projected facility coordinates into **California Albers (`EPSG:3310`)** to evaluate a 5 km × 5 km receptor grid (`100 m` spacing) in true meters.
* **Meteorology & Stability:** Retrieved hourly surface wind speed and direction from nearest airport weather stations via Meteostat (Ontario Intl Airport `8RXA6`, San Diego/Bandini `KSDM0`, and climatological onshore wind rose for Irvine) and classified hourly Pasquill-Gifford stability classes (`B`–`F`).
* **Dispersion & Cancer Risk:** Calculated annual sector-averaged ground-level concentrations ($\mu g/m^3$) using Briggs urban dispersion coefficients and multiplied by the **OEHHA EtO Inhalation Cancer Unit Risk Factor ($8.8 \times 10^{-5}\ (\mu g/m^3)^{-1}$)**.

### Screening Results (Top 3 EtO Facilities)

| Facility | Met Station | Peak Off-Site Conc. | Peak Excess Cancer Risk |
| :--- | :--- | :--- | :--- |
| **Sterigenics-Ontario** | Ontario Intl Airport (`8RXA6`) | 0.6323 $\mu g/m^3$ | **55.6 per million** |
| **STERIS Isomedix (San Diego)** | San Diego / Bandini (`KSDM0`) | 0.3715 $\mu g/m^3$ | **32.7 per million** |
| **Applied Medical (Irvine)** | SoCal Onshore Climatology | 0.1409 $\mu g/m^3$ | **12.4 per million** |

*Key Technical Insight:* Although STERIS Isomedix (San Diego) reports lower annual EtO emissions than Applied Medical (Irvine), its higher proportion of near-ground fugitive releases (`H = 3 m` vs. `10 m`) produces a higher peak ground-level concentration and cancer risk near the fenceline.

### Emissions & Risk Summary Charts
![County Emissions Summary](outputs/charts/county_emissions_summary.png)
![Top EtO Facilities Risk](outputs/charts/top_eto_facilities_risk.png)

---

## 4. Model Limitations & Regulatory Next Steps
* **Screening Assumptions:** Steady-state Gaussian modeling assumes flat terrain, spatially uniform wind fields, and no atmospheric chemical decay or building downwash.
* **Transition to Regulatory Refinement:** Priority facilities exceeding the 10-in-a-million threshold should be evaluated in **US EPA AERMOD** incorporating USGS National Elevation Dataset (NED) terrain heights, BPIPPRM building wake downwash, and site-specific stack parameters from CARB/Air District Title V permits.
