# Mangrove Degradation and Climate–Productivity Drivers in Sarawak, Malaysian Borneo

This repository hosts the code and workflows for a manuscript on mangrove degradation dynamics and their climatic, productivity, and anthropogenic drivers in Sarawak, Malaysian Borneo. The study links multi-decadal Landsat time series with climate, net primary productivity (NPP), and accessibility covariates to diagnose where, when, and why mangrove canopies are most vulnerable to disturbance.

---

## 1. Overview

Mangrove forests deliver essential ecosystem services, including coastal protection, fisheries support, and long-term blue-carbon storage. Yet, mangroves in Southeast Asia face ongoing degradation driven by land-use change and climate variability.

This project:

- Maps disturbance events in Sarawak’s mangroves for 1990–2023 using Landsat time-series segmentation (LandTrendr) on disturbance-sensitive indices (e.g. NBR, NDMI).
- Quantifies the relative importance of climatic anomalies, productivity anomalies, and anthropogenic accessibility for disturbance probability using a stratified logistic regression framework.
- Relates interannual climate variability to canopy greenness (kNDVI) and NPP via pixel-wise ridge regression and spatial GAMs, producing climate-driven vulnerability surfaces.
- Identifies spatial “hotspots” where mangrove greenness and productivity are disproportionately sensitive to climate forcing and anthropogenic access.

The overarching goal is to provide an operational and transferable framework for diagnosing mangrove vulnerability to guide restoration, conservation zoning, and early-warning surveillance.

---

## 2. Study Area

The analysis focuses on the mangrove belt of Sarawak, along the South China Sea coast of Malaysian Borneo (approximately 1.5–5.0° N, 109.6–114.4° E). The coastline comprises tide-influenced estuaries and deltas set in low-relief coastal plains with fine alluvium and peat-rich substrates.

Key features:

- Dominant vegetation: *Rhizophora–Bruguiera* stands, with *Avicennia*, *Sonneratia* and *Nypa fruticans* along salinity and inundation gradients.
- Climate: equatorial–monsoonal, with strong seasonal variability in rainfall, cloudiness, shortwave radiation, and vapour pressure deficit.
- Human pressure: mixture of protected areas, state land, coastal settlements and expanding road/waterway networks that mediate disturbance risk.

All analyses are restricted to the Global Mangrove Watch (GMW v3.0, 2020 epoch) mangrove mask and resampled to a common 30-m WGS-84 grid.

---

## 3. Data

### 3.1 Optical Time Series

- Landsat Collection-2 Surface Reflectance (TM, ETM+, OLI, OLI-2), 1990–2023  
- Annual cloud- and water-screened robust-median composites for the main growing season (e.g. 20 June–20 September)  
- Spectral indices:
  - kNDVI
  - NDMI
  - NBR

### 3.2 Productivity

- MODIS MOD17A3HGF NPP (500 m, 2000–2023)  
- Quality-filtered and resampled to 30 m to match the Landsat grid

### 3.3 Climate

- TerraClimate variables (e.g. SRAD, TMAX, TMIN, precipitation, VPD, vapour pressure, water deficit)
- ERA5-Land 10 m wind speed
- Growing-season means (sums for precipitation/deficit) converted to standardised anomalies (z-scores) relative to 1990–2023

### 3.4 Anthropogenic Covariates

- Built-up and population density products
- Euclidean distances to:
  - Roads
  - Open water
  - Mangrove edge  
- Distances transformed as `ln(1 + distance)` to stabilise gradients

---

## 4. Methods

### 4.1 Disturbance Mapping (Landsat–LandTrendr)

1. Generate annual growing-season composites of NDMI and NBR after cloud, shadow and water masking.
2. Apply LandTrendr temporal segmentation with parameters tuned for tidally influenced mangroves.
3. Extract, for each pixel:
   - Year of disturbance (YOD)
   - Magnitude and duration of disturbance
   - Pre-event spectral index level
4. Classify pixels as “degraded” based on:
   - Joint NDMI/NBR declines
   - Minimum disturbance duration
   - Incomplete recovery within a fixed post-disturbance window
5. Apply connected-component filtering (e.g. 8-neighbour) and a minimum mapping unit (~1 ha).
6. Derive annual patch-level metrics:
   - Disturbed area share
   - Patch density
   - Mean patch size
   - Time-since-disturbance (TSD) classes

### 4.2 Drivers of Disturbance

1. Draw a balanced sample of disturbed and stable pixels, stratified by disturbance timing (e.g. pre-2010, 2010–2012, 2013–2016, 2017–2019, 2020–2023).
2. For each sampled pixel, extract event-year anomalies for:
   - Climate: ΔSRAD, ΔTMAX, ΔTMIN, ΔPR, ΔVPD, ΔVAP, ΔDEF, etc.
   - Productivity: ΔkNDVI, ΔNPP
   - Anthropogenic metrics: built-up intensity, ln-distance to roads/water/edge
3. Fit logistic regression models with bin fixed effects and standardised predictors.
4. Evaluate performance using stratified and spatial block cross-validation:
   - Area Under the ROC Curve (AUC)
   - Brier score
   - Calibration diagnostics
5. Convert model coefficients to odds ratios and aggregate β·x contributions by driver group (Climate, Productivity, Anthropogenic) to identify locally dominant disturbance drivers.

### 4.3 Climate–Productivity Responses and Vulnerability

1. Standardise kNDVI and NPP anomalies per pixel.
2. Fit pixel-wise ridge regression models relating productivity anomalies to climate anomalies.
3. Use cross-validation to select the ridge penalty and derive spatial coefficient (elasticity) surfaces.
4. Fit complementary spatial Generalised Additive Models (GAMs) on a stratified pixel × year panel to diagnose non-linear effects and thresholds, with smooth spatial terms `s(x, y)` to absorb broad spatial structure.
5. Construct greenness and NPP vulnerability indices by:
   - Aggregating elasticities in the “harmful” direction
   - Scaling indices to [0, 1]
6. Map dominant climate controls (by absolute elasticity and sign) and identify high-vulnerability hotspots (e.g. Q90).

---

## 5. Main Findings (Summary)

- Disturbance activity intensifies markedly after ~2010, with increasing disturbed area and patch density but typically small patch sizes (~1–3 ha), indicating dispersed, fragmentary degradation.
- Negative canopy greenness anomalies (kNDVI) in the event year strongly increase disturbance odds, while positive NPP anomalies are associated with elevated disturbance probability in some strata.
- Brighter, relatively drier years (higher SRAD and “drier-than-average” precipitation anomalies) raise disturbance risk, whereas cooler night-time conditions tend to be protective.
- Accessibility, especially proximity to roads, exerts a strong influence on disturbance probability even after controlling for climate and productivity; built-up intensity is comparatively weaker once distance effects are included.
- Greenness vulnerability is concentrated in climatically exposed mangroves where SRAD, VPD and TMIN dominate, while NPP vulnerability is more broadly energy-limited and largely controlled by SRAD across the footprint.
- Combined disturbance chronologies, dominant-driver maps and vulnerability surfaces provide a spatially explicit basis for prioritising restoration, access management and climate-adaptation measures.

---

## 6. Repository Structure (Planned)

```text
.
├── data/                   # Instructions and small helper layers (no raw satellite data)
├── scripts/
│   ├── 01_preprocessing/   # Landsat compositing, masking, index generation
│   ├── 02_landtrendr/      # LandTrendr configuration, disturbance extraction, patch metrics
│   ├── 03_drivers_logistic/# Sampling, covariate extraction, logistic models, diagnostics
│   ├── 04_climate_productivity/  # Ridge + GAM models, vulnerability index construction
│   └── 05_figures_tables/  # Reproducible code for figures and tables in the manuscript
├── notebooks/              # Optional exploratory analyses and QA/QC checks
├── outputs/                # Scripts to regenerate summary rasters, tables and maps
└── misc/                   # Shared helper functions and utilities


How to Cite

Once the manuscript is accepted, please cite the published article. A provisional citation format is:

[Author(s)], Year. Diagnosing mangrove degradation and climate–productivity vulnerability in Sarawak, Malaysian Borneo. [Journal], [volume], [pages].

A BibTeX entry and DOI will be added here after publication.

Contact

For questions about the methods, data processing pipeline or reuse of the analysis workflow, please contact the corresponding author(s) listed in the manuscript.
