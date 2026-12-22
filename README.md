# STS3409 — Northern Johor Climate Analytics (GA1 & GA2)

Reproducible R repository for **STS3409: Computational Statistics**, containing **Group Assignment 1 (GA1)** and **Group Assignment 2 (GA2)** for Northern Johor climate analysis.

## Repository Contents
- `app.R` — Interactive ShinyR application for GA2.
- `STS3409_N_JOHOR.R` — Analysis script for GA1.
- `johor_climate.csv` — Climate dataset loaded using a relative path.
- `renv.lock` — Shared `renv` package snapshot for reproducing the environment.
- `.Rprofile` & `.gitignore` — Project configuration and ignored local/cache files (when present).

## How to Run GA1 & GA2 (Graders / Reviewers)
1. Download and extract the repository ZIP so `app.R`, `STS3409_N_JOHOR.R`, `johor_climate.csv`, and `renv.lock` are in the same folder.
2. Open R or RStudio and run the commands below (if `renv` is not installed yet, run `install.packages("renv")` first; if prompted to activate the project, enter `1`):

```r
setwd("path/to/STS3409_N_Johor_Shiny")
renv::restore(prompt = FALSE)

# Run GA2 (ShinyR App)
shiny::runApp("app.R")

# Run GA1 (R Script)
source("STS3409_N_JOHOR.R")
