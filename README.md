# STS3409 — Johor Climate Analytics (GA1 & GA2)

Repository for STS3409: Computational Statistics, containing deliverables for Group Assignment 1 (GA1)** and Group Assignment 2 (GA2) using Northern Johor climate data.

## Repository Structure
- `app.R` — GA2 interactive ShinyR application (hypothesis testing, ANOVA, GLM, and anomaly detection).
- `johor_climate.csv` — Climate dataset loaded via a relative path.
- `STS3409_N_JOHOR.R` — GA1 analysis script.
- `renv.lock` & `.Rprofile` — Shared `renv` dependency snapshot and project auto-loader.
- `.gitignore` — Excludes local R/cache artifacts (including `renv/library/`).

## Data Source & Summary
- **Source:** [Approved portal name, e.g., NASA Earthdata / World Bank Climate Change Indicators]
- **Coverage & Variables:** [Add time span, record count, and key climate variables]

## Environment Setup (`renv`)
1. Clone or download this repository and open the folder in RStudio.
2. Restore the package environment:
   ```r
   renv::restore()
