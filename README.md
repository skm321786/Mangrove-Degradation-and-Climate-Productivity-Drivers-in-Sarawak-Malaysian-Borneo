# Mangrove-Degradation-Malaysian-Borneo

Mangrove Degradation and Climate–Productivity Drivers in Sarawak, Malaysian Borneo

This repository hosts the code and workflows associated with a manuscript on mangrove degradation dynamics and their climatic, productivity, and anthropogenic drivers in Sarawak, Malaysian Borneo. The study links multi‐decadal Landsat time series with high-resolution climate, net primary productivity (NPP), and accessibility covariates to diagnose where, when, and why mangrove canopies are most vulnerable to disturbance. 

Overview

Mangrove forests deliver critical ecosystem services, including coastal protection, fisheries support, and substantial blue-carbon storage. Yet, mangroves in Southeast Asia continue to experience cumulative degradation driven by both land-use conversion and climate variability. This project:

Maps disturbance events in Sarawak’s mangroves from 1990–2023 using Landsat time-series segmentation (LandTrendr) applied to structure- and moisture-sensitive indices (NBR, NDMI).

Quantifies the relative importance of climatic anomalies, productivity anomalies, and anthropogenic accessibility in explaining disturbance probability using a bin-stratified logistic regression framework.

Relates interannual climate variability to canopy greenness (kNDVI) and NPP through pixel-wise ridge regression and spatial GAMs to derive climate-driven vulnerability surfaces.

Identifies spatial “hotspots” where mangrove greenness and productivity are disproportionately sensitive to interannual climate forcing.

The overarching goal is to provide an operational, transferable framework for diagnosing mangrove vulnerability that can inform restoration, protection zoning, and early-warning surveillance.

Study Area

The analyses focus on the mangrove belt of Sarawak, along the South China Sea coast of Malaysian Borneo (approximately 1.5–5.0° N, 109.6–114.4° E). The coastline comprises tide-influenced estuaries and deltas (e.g. Rajang–Igan–Saribas, Baram) set in low-relief coastal plains with fine alluvium and peat-rich substrates. These conditions support mosaics of Rhizophora–Bruguiera forest, with Avicennia, Sonneratia and Nypa fruticans along fluvial and brackish gradients.

Sarawak is climatically equatorial–monsoonal with strong seasonal variability in cloudiness, rainfall, shortwave radiation and atmospheric dryness (VPD). Human pressure is spatially heterogeneous, with mixtures of protected areas, state land, coastal settlements, and expanding road and waterway networks that structure accessibility and disturbance risk.

Data and Sources

All analyses are conducted on a common 30-m WGS-84 grid restricted to the Global Mangrove Watch (GMW v3.0, 2020 epoch) mangrove mask.

Main inputs:

Optical time series

Landsat Collection-2 Surface Reflectance (TM, ETM+, OLI, OLI-2), 1990–2023

Annual robust-median composites for the main growing season (20 June–20 September)

Spectral indices: kNDVI, NDMI, NBR

Productivity

MODIS MOD17A3HGF NPP (500 m, 2000–2023), quality filtered and resampled to 30 m

Climate

TerraClimate: SRAD, TMAX, TMIN, PR, VPD, VAP, water deficit (DEF)

ERA5-Land: 10 m wind speed (VS)

Growing-season means (sums for PR/DEF) converted to standardised anomalies (z-scores) relative to 1990–2023

Anthropogenic covariates

GHSL built-up and population products

Euclidean distances to roads, open water and mangrove edge derived from OpenStreetMap and coastline datasets, transformed as ln(1 + distance)

Methods Summary
1. Disturbance Mapping (Landsat–LandTrendr)

Generate annual, cloud- and water-screened growing-season composites of NDMI and NBR.

Apply LandTrendr temporal segmentation with a parameter set tuned for tidally influenced mangroves.

Extract, per pixel, the year of disturbance (YOD), magnitude, duration, and pre-event index level.

Classify pixels as “degraded” based on joint NDMI/NBR thresholds, disturbance duration and a minimum persistence condition (incomplete recovery within 3 years).

Enforce minimum mapping unit (~1 ha) via 8-neighbour connected component filtering.

Derive annual patch metrics: disturbed area share, patch density, and mean patch size; summarise pre- vs post-2010 trajectories and compute time-since-disturbance (TSD) classes.

2. Drivers of Disturbance

Compile a balanced sample of disturbed vs. stable pixels, stratified by disturbance timing (pre-2010, 2010–2012, 2013–2016, 2017–2019, 2020–2023).

For each pixel, extract event-year anomalies for climate and productivity variables (ΔPR, ΔSRAD, ΔTMAX, ΔTMIN, ΔVPD, ΔVAP, ΔDEF, ΔkNDVI, ΔNPP).

Fit a logistic regression with bin fixed effects and standardised predictors:

Climate anomalies

Productivity anomalies (ΔkNDVI, ΔNPP)

Built-up intensity and ln-transformed distances to roads, water and edges

Evaluate skill with stratified and spatial block cross-validation (AUC, Brier score, calibration).

Convert coefficients to odds ratios and aggregate β·x contributions by group (Climate, Productivity, Anthropogenic) to identify the locally dominant driver of disturbance.

3. Climate–Productivity Responses and Vulnerability

Standardise kNDVI and NPP anomalies per pixel and fit ridge regression models relating interannual productivity variability to the full set of climate anomalies.

Use cross-validation to select the ridge penalty and derive spatial coefficient surfaces (elasticities).

Fit complementary spatial GAMs on a stratified pixel × year panel to diagnose non-linear and threshold behaviours, with s(x, y) terms absorbing broad spatial structure.

Construct greenness and NPP vulnerability indices by aggregating ridge elasticities in the “harm” direction and scaling to [0, 1].

Map dominant climate controls (by absolute elasticity and sign) and derive Q90 vulnerability hotspots.

Key Findings (Manuscript Summary)

Disturbance activity intensified sharply after 2010, with cumulative disturbed area and patch density rising while typical patch size remained small (~1–3 ha), indicating fragmented, dispersed degradation rather than a few large clearances.

Event-year canopy metrics provide the strongest proximate signal of disturbance: negative greenness anomalies strongly reduce disturbance odds, whereas positive NPP anomalies increase them.

Brighter, drier years (positive SRAD, “drier-than-average” precipitation anomalies) elevate disturbance risk, while cooler night-time temperatures are protective.

Accessibility, especially proximity to roads, substantially modulates disturbance probability, whereas built-up intensity is comparatively weak once distances are controlled.

Greenness is moderately vulnerable and primarily constrained by SRAD, VPD and TMIN in a subset of climatically exposed mangroves, while NPP is more broadly energy-limited, with SRAD dominating sensitivity across much of the footprint.

The resulting disturbance chronologies, dominant-driver maps and vulnerability surfaces together provide a spatially explicit basis for triaging restoration, access control and climate-adaptation measures.

Repository Structure (planned)

The repository will be organised into the following main components:

data/ – Instructions and scripts for accessing and preparing external datasets (no raw data storage).

scripts/

01_preprocessing/ – Landsat compositing, masking, and index generation

02_landtrendr/ – LandTrendr configuration, disturbance extraction, patch metrics

03_drivers_logistic/ – Sampling, covariate extraction, logistic modelling and diagnostics

04_climate_productivity/ – Ridge and GAM fitting, vulnerability index construction

05_figures_tables/ – Reproducible code for manuscript figures and tables

notebooks/ – Optional exploratory notebooks for intermediate analysis and visual inspection.

outputs/ – Scripts to generate summary rasters, maps and statistics (users are expected to re-compute from data).

misc/ – Utility functions and helpers shared across scripts.

The exact folder layout and script names will be finalised in line with journal reproducibility requirements.

How to Cite

Once the manuscript is accepted, please cite the published article. A provisional citation format is:

[Author(s)], Year. Diagnosing mangrove degradation and climate–productivity vulnerability in Sarawak, Malaysian Borneo. [Journal], [volume], [pages].

A BibTeX entry and DOI will be added here after publication.

Contact

For questions about the methods, data processing pipeline or reuse of the analysis workflow, please contact the corresponding author(s) listed in the manuscript.
