library(shiny)
library(bslib)
library(ggplot2)
library(lubridate)
library(plotly)
library(DT)
library(MASS)
library(dplyr)

has_car        <- requireNamespace("car", quietly = TRUE)
has_robustbase <- requireNamespace("robustbase", quietly = TRUE)
has_fsa        <- requireNamespace("FSA", quietly = TRUE)

# -------------------------------------------------------------------------
# 1. Data dictionary (sidebar modal) & historical climate context reference
# -------------------------------------------------------------------------
data_dictionary <- data.frame(
  Column = c(
    "Date", "Year", "DOY", "Temperature", "Precipitation",
    "WindSpeed", "Humidity", "Month", "Decade", "Season", "HeavyRainDay"
  ),
  Type = c(
    "Date", "integer", "integer", "numeric", "numeric",
    "numeric", "numeric", "ordered factor", "character", "factor", "integer"
  ),
  Units = c(
    "YYYY-MM-DD", "year", "1-366", "°C", "mm/day",
    "m/s", "%", "Jan-Dec", "e.g. 2000s", "Monsoon class", "0/1"
  ),
  Rule = c(
    "Derived from YEAR + DOY; deduplicated and sorted ascending",
    "Calendar year",
    "Day of year",
    "Out of [-5, 50] set to NA",
    "Negative values set to NA; zeros retained for rainfall models",
    "Negative values set to NA",
    "Outside [0, 100] set to NA",
    "Derived from Date",
    "Derived from Year",
    "Northeast (11-3), Southwest (5-9), Inter-monsoon (4, 10)",
    "1 if Precipitation >= 95th percentile (non-NA)"
  ),
  stringsAsFactors = FALSE
)

climate_events_ref <- data.frame(
  Year = c(1997, 1998, 2006, 2007, 2010, 2015, 2016, 2019, 2020, 2023),
  Months = c(
    "6,7,8,9,10,11,12", "1,2,3,4,5", "12", "1", "1,2,11,12",
    "7,8,9,10,11", "1,2,3,4", "8,9,10", "11,12", "7,8,9,10,11"
  ),
  Event_Context = c(
    "Strong El Niño (dry/hot anomaly)",
    "Strong El Niño decay / heat stress",
    "2006/2007 Johor flood episode (onset)",
    "2006/2007 Johor flood episode (peak)",
    "La Niña / wet monsoon conditions",
    "Strong El Niño (drought & haze risk)",
    "El Niño decay / warm anomaly",
    "Positive IOD / dry & warm spell",
    "La Niña / NE monsoon rainfall",
    "El Niño / dry & elevated temp"
  ),
  stringsAsFactors = FALSE
)

match_climate_context <- function(dates, years) {
  months_num <- as.integer(lubridate::month(dates))
  vapply(seq_along(dates), function(i) {
    yr <- years[i]
    mo <- months_num[i]
    hits <- climate_events_ref %>%
      dplyr::filter(Year == yr) %>%
      dplyr::filter(vapply(Months, function(m_str) {
        ms <- suppressWarnings(as.integer(trimws(strsplit(m_str, ",")[[1]])))
        mo %in% ms
      }, logical(1)))
    if (nrow(hits) > 0) {
      paste(unique(hits$Event_Context), collapse = "; ")
    } else {
      yr_hits <- climate_events_ref %>% dplyr::filter(Year == yr)
      if (nrow(yr_hits) > 0) {
        paste0("Same year ref: ", paste(unique(yr_hits$Event_Context), collapse = "; "))
      } else {
        "No historical ref tagged"
      }
    }
  }, character(1))
}

# -------------------------------------------------------------------------
# 2. Data cleaning & audit (run once on startup)
# -------------------------------------------------------------------------
clean_johor_climate <- function(
    input_csv = "johor_climate.csv",
    output_rds = "climate_clean.rds",
    output_audit = "cleaning_audit.csv"
) {
  raw <- read.csv(input_csv, skip = 12, na.strings = c("-999", "-999.0", ""))
  
  df <- raw %>%
    dplyr::rename(
      Year          = YEAR,
      Temperature   = T2M,
      Precipitation = PRECTOTCORR,
      WindSpeed     = WS10M,
      Humidity      = RH2M
    ) %>%
    dplyr::mutate(
      Date = as.Date(paste0(Year, "-01-01")) + DOY - 1,
      Temperature   = ifelse(is.finite(Temperature) & Temperature >= -5 & Temperature <= 50, Temperature, NA_real_),
      Precipitation = ifelse(is.finite(Precipitation) & Precipitation >= 0, Precipitation, NA_real_),
      WindSpeed     = ifelse(is.finite(WindSpeed) & WindSpeed >= 0, WindSpeed, NA_real_),
      Humidity      = ifelse(is.finite(Humidity) & Humidity >= 0 & Humidity <= 100, Humidity, NA_real_)
    ) %>%
    dplyr::arrange(Date)
  
  n_before  <- nrow(df)
  dup_dates <- sum(duplicated(df$Date))
  df <- df %>% dplyr::distinct(Date, .keep_all = TRUE)
  
  expected_days <- as.integer(max(df$Date) - min(df$Date)) + 1L
  missing_calendar_days <- expected_days - nrow(df)
  
  df <- df %>%
    dplyr::mutate(
      Month  = lubridate::month(Date, label = TRUE),
      Decade = paste0(floor(Year / 10) * 10, "s"),
      Season = factor(
        dplyr::case_when(
          lubridate::month(Date) %in% c(11, 12, 1, 2, 3) ~ "Northeast Monsoon",
          lubridate::month(Date) %in% 5:9                ~ "Southwest Monsoon",
          TRUE                                           ~ "Inter-monsoon"
        ),
        levels = c("Northeast Monsoon", "Southwest Monsoon", "Inter-monsoon")
      ),
      HeavyRainDay = as.integer(
        !is.na(Precipitation) &
          Precipitation >= stats::quantile(Precipitation, 0.95, na.rm = TRUE)
      )
    )
  
  audit <- data.frame(
    rows_raw = n_before,
    rows_after_dedup = nrow(df),
    duplicate_dates_removed = dup_dates,
    missing_calendar_days = missing_calendar_days,
    na_Temperature = sum(is.na(df$Temperature)),
    na_Precipitation = sum(is.na(df$Precipitation)),
    na_WindSpeed = sum(is.na(df$WindSpeed)),
    na_Humidity = sum(is.na(df$Humidity)),
    date_min = min(df$Date),
    date_max = max(df$Date)
  )
  
  saveRDS(df, output_rds)
  write.csv(audit, output_audit, row.names = FALSE)
  list(data = df, audit = audit)
}

prep <- if (file.exists("climate_clean.rds") && file.exists("cleaning_audit.csv")) {
  list(data = readRDS("climate_clean.rds"), audit = read.csv("cleaning_audit.csv"))
} else {
  clean_johor_climate()
}
climate <- prep$data
cleaning_audit <- prep$audit

climate_vars <- c("Temperature", "Precipitation", "WindSpeed", "Humidity")
var_labels <- c(
  Temperature   = "Temperature (°C)",
  Precipitation = "Precipitation (mm/day)",
  WindSpeed     = "Wind speed (m/s)",
  Humidity      = "Relative humidity (%)"
)
climate_colours <- c(
  Temperature   = "#D97706",
  Precipitation = "#0284C7",
  WindSpeed     = "#0F766E",
  Humidity      = "#6D28D9"
)

# -------------------------------------------------------------------------
# 3. Multivariate & univariate outlier detection engine
# -------------------------------------------------------------------------
compute_anomaly_flags <- function(df, primary_var, method, baseline_mode, quantile_prob,
                                  multivar_vars = climate_vars) {
  sub_idx <- which(stats::complete.cases(df[, unique(c(multivar_vars, "Month"))]))
  out <- df
  out$score <- NA_real_
  out$flagged <- FALSE
  
  calc_group_scores <- function(mat_df) {
    if (method == "mahalanobis_mv") {
      X <- as.matrix(mat_df[, multivar_vars, drop = FALSE])
      if (nrow(X) <= ncol(X) + 2) {
        return(list(score = rep(NA_real_, nrow(X)), flag = rep(FALSE, nrow(X)), label = "Insufficient rows"))
      }
      mu <- colMeans(X)
      S  <- stats::cov(X)
      d2 <- tryCatch(
        stats::mahalanobis(X, center = mu, cov = S),
        error = function(e) stats::mahalanobis(X, center = mu, cov = S + diag(1e-6, ncol(X)))
      )
      thresh <- stats::qchisq(quantile_prob, df = ncol(X))
      list(score = as.numeric(d2), flag = as.numeric(d2) > thresh, label = sprintf("D² > %.2f", thresh))
    } else if (method == "robust_mcd") {
      X <- as.matrix(mat_df[, multivar_vars, drop = FALSE])
      if (has_robustbase && nrow(X) > ncol(X) * 2) {
        mcd <- tryCatch(robustbase::covMcd(X), error = function(e) NULL)
        if (!is.null(mcd)) {
          d2 <- stats::mahalanobis(X, center = mcd$center, cov = mcd$cov)
          thresh <- stats::qchisq(quantile_prob, df = ncol(X))
          return(list(score = as.numeric(d2), flag = as.numeric(d2) > thresh, label = sprintf("Robust D² > %.2f", thresh)))
        }
      }
      med    <- apply(X, 2, stats::median)
      mad_v  <- pmax(apply(X, 2, stats::mad), 1e-6)
      d2     <- rowSums(sweep(sweep(X, 2, med, "-"), 2, mad_v, "/")^2)
      thresh <- stats::qchisq(quantile_prob, df = ncol(X))
      list(score = as.numeric(d2), flag = as.numeric(d2) > thresh, label = sprintf("MAD D² > %.2f", thresh))
    } else if (method == "zscore") {
      x <- mat_df[[primary_var]]
      z <- abs((x - mean(x)) / max(stats::sd(x), 1e-9))
      thresh <- stats::qnorm(0.5 + quantile_prob / 2)
      list(score = z, flag = z > thresh, label = sprintf("|Z| > %.2f", thresh))
    } else if (method == "mod_zscore") {
      x  <- mat_df[[primary_var]]
      mz <- abs(0.6745 * (x - stats::median(x)) / max(stats::mad(x), 1e-9))
      list(score = mz, flag = mz > 3.5, label = "|M| > 3.5")
    } else {
      x <- mat_df[[primary_var]]
      q1 <- stats::quantile(x, 0.25); q3 <- stats::quantile(x, 0.75); iqr_v <- stats::IQR(x)
      lo <- q1 - 1.5 * iqr_v; hi <- q3 + 1.5 * iqr_v
      dist_fence <- pmax(lo - x, x - hi, 0) / max(iqr_v, 1e-9)
      list(score = dist_fence, flag = (x < lo) | (x > hi), label = "1.5×IQR fence")
    }
  }
  
  sub_df <- df[sub_idx, , drop = FALSE]
  thresh_lbl <- ""
  if (baseline_mode == "monthly") {
    scores_vec <- rep(NA_real_, nrow(sub_df))
    flags_vec  <- rep(FALSE, nrow(sub_df))
    for (m in levels(sub_df$Month)) {
      idx_m <- which(sub_df$Month == m)
      if (length(idx_m) > 5) {
        res_m <- calc_group_scores(sub_df[idx_m, , drop = FALSE])
        scores_vec[idx_m] <- res_m$score
        flags_vec[idx_m]  <- res_m$flag
        thresh_lbl <- res_m$label
      }
    }
    out$score[sub_idx]   <- scores_vec
    out$flagged[sub_idx] <- flags_vec
  } else {
    res <- calc_group_scores(sub_df)
    out$score[sub_idx]   <- res$score
    out$flagged[sub_idx] <- res$flag
    thresh_lbl <- res$label
  }
  
  attr(out, "threshold_label") <- thresh_lbl
  out
}

# -------------------------------------------------------------------------
# 4. UI (GA1 theme + 4 GA2 tabs)
# -------------------------------------------------------------------------
ui <- page_navbar(
  title = "Johor Climate | GA2",
  fillable = FALSE,
  theme = bs_theme(
    version = 5, bootswatch = "flatly",
    primary = "#0F5266", secondary = "#0F766E",
    bg = "#F1F5F9", fg = "#0F172A"
  ),
  header = tags$head(tags$style(HTML("
    .navbar { background: linear-gradient(100deg,#0C4A6E,#0F766E) !important; }
    .navbar .nav-link, .navbar-brand { color: #FFFFFF !important; font-weight: 500; }
    .navbar .nav-link.active { color: #A7F3D0 !important; border-bottom: 2px solid #A7F3D0; }
    .sidebar { background: #0E4A5C !important; color: #E2E8F0 !important; }
    .sidebar .form-label, .sidebar .help-block, .sidebar label { color: #E2E8F0 !important; }
    .card { background: #FFFFFF; border: 1px solid #E2E8F0; border-radius: 12px; box-shadow: 0 2px 8px rgba(15,23,42,.05); flex-shrink: 0; }
    .card-header { background: #F8FAFC; color: #0F172A; font-weight: 600; border-bottom: 1px solid #E2E8F0; }
    .status-banner { background: #E0F2FE; border: 1px solid #7DD3FC; color: #0369A1; border-radius: 10px; padding: 10px 14px; font-size: 0.92rem; margin-bottom: 12px; }
    .note-box { background: rgba(255,255,255,0.12); border-radius: 8px; padding: 10px; font-size: 0.82rem; color: #E2E8F0; margin-top: 8px; }
    h3, h4 { color: #0C4A6E; font-weight: 700; }
  "))),
  sidebar = sidebar(
    width = 270,
    title = "Analysis Controls",
    selectInput(
      "variable", "Climate Indicator / X-axis",
      choices = stats::setNames(climate_vars, unname(var_labels[climate_vars])),
      selected = "WindSpeed"
    ),
    selectInput(
      "outlier_method", "Outlier Detection Method",
      choices = c(
        "Mahalanobis distance (4 variables)" = "mahalanobis_mv",
        "Robust MCD Mahalanobis"             = "robust_mcd",
        "Univariate Z-score"                 = "zscore",
        "Modified Z-score (MAD)"             = "mod_zscore",
        "IQR (1.5× fence)"                   = "iqr"
      ),
      selected = "mahalanobis_mv"
    ),
    radioButtons(
      "baseline_mode", "Reference Distribution",
      choices = c("Monthly" = "monthly", "Pooled" = "pooled"),
      selected = "monthly"
    ),
    selectInput(
      "quantile_prob", "Chi-square / Threshold Quantile",
      choices = c("95%" = "0.95", "97.5%" = "0.975", "99%" = "0.99"),
      selected = "0.99"
    ),
    selectInput(
      "scatter_y", "Scatterplot Y-axis",
      choices = stats::setNames(climate_vars, unname(var_labels[climate_vars])),
      selected = "Precipitation"
    ),
    selectInput(
      "season_filter", "Season Filter (Inference / GLM)",
      choices = c("All", "Northeast Monsoon", "Southwest Monsoon", "Inter-monsoon"),
      selected = "All"
    ),
    div(
      class = "note-box",
      HTML("<strong>Johor Schema:</strong> T2M (°C), PRECTOTCORR (mm/d), WS10M (m/s), RH2M (%). Bounds &amp; -999 &rarr; NA audited in <code>climate_clean.rds</code>."),
      actionLink("open_dict_modal", "View data dictionary", class = "d-block mt-1 text-white text-decoration-underline")
    ),
    downloadButton("download_flagged", "Download Flagged Dates", class = "btn btn-success w-100 mt-2")
  ),
  nav_panel(
    "1. Data Explorer",
    h3("Johor Climate Dataset Overview"),
    layout_columns(
      value_box("DAILY OBSERVATIONS", textOutput("kpi_obs"), theme = "primary"),
      value_box("CLIMATE VARIABLES", length(climate_vars), theme = value_box_theme(bg = "#0F766E", fg = "white")),
      value_box("YEARS COVERED", textOutput("kpi_years"), theme = value_box_theme(bg = "#475569", fg = "white"))
    ),
    card(card_header("Cleaning Audit Log"), tableOutput("cleaning_audit_table")),
    card(card_header("Descriptive Statistics"), tableOutput("desc_table")),
    layout_columns(
      card(card_header("Histogram"), plotlyOutput("explorer_hist", height = "320px")),
      card(card_header("Daily Time Series"), plotlyOutput("explorer_ts", height = "320px"))
    ),
    card(card_header("Dataset Preview"), DTOutput("data_table"))
  ),
  nav_panel(
    "2. Inference & ANOVA",
    h3("Hypothesis Testing & ANOVA Engine"),
    layout_columns(
      card(
        card_header("ANOVA Settings & Assumptions"),
        selectInput("anova_group", "Grouping Factor", choices = c("Season", "Decade", "Month"), selected = "Season"),
        verbatimTextOutput("anova_summary"),
        verbatimTextOutput("welch_summary"),
        tableOutput("assumption_table")
      ),
      card(
        card_header("Post-Hoc (Tukey HSD) & Non-Parametric Check"),
        verbatimTextOutput("nonparam_summary"),
        DTOutput("tukey_table")
      )
    ),
    card(card_header("Group Comparison Plot"), plotlyOutput("anova_plot", height = "360px"))
  ),
  nav_panel(
    "3. GLM & Regression",
    h3("Generalized Linear Models (GLM) & Diagnostics"),
    layout_columns(
      card(
        card_header("Model Specification"),
        selectInput("glm_response", "Response Variable", choices = climate_vars, selected = "Precipitation"),
        checkboxGroupInput(
          "glm_predictors", "Predictors",
          choices = c("Humidity", "WindSpeed", "Precipitation", "Temperature", "Season", "Year"),
          selected = c("Humidity", "WindSpeed", "Season")
        ),
        selectInput(
          "glm_family", "Family & Link Function",
          choices = c(
            "Gaussian (identity)"              = "gaussian_id",
            "Gamma (log link)"                 = "gamma_log",
            "Quasi-Poisson (log HeavyRainDay)" = "quasipoisson_log",
            "Negative Binomial (log count)"    = "negbin_log"
          ),
          selected = "gamma_log"
        ),
        verbatimTextOutput("glm_fit_info")
      ),
      card(
        card_header("Coefficients, SE & Model Fit"),
        DTOutput("glm_coef_table"),
        tableOutput("glm_gof_table")
      )
    ),
    card(card_header("GLM Diagnostic Plots"), plotOutput("glm_diag_plot", height = "520px")),
    card(card_header("Top Influential Observations (Cook's Distance)"), DTOutput("cooks_table"))
  ),
  nav_panel(
    "4. Anomaly Detection",
    h3("Daily Climate Anomaly Screening"),
    layout_columns(
      value_box("DAILY OBSERVATIONS", textOutput("kpi_n"), theme = "primary"),
      value_box("FLAGGED OBSERVATIONS", textOutput("kpi_flagged"), theme = "danger"),
      value_box("PERCENTAGE FLAGGED", textOutput("kpi_pct"), theme = "warning")
    ),
    div(class = "status-banner", textOutput("anomaly_banner")),
    card(card_header("Daily Timeline with Flagged Observations"), plotlyOutput("anomaly_timeline", height = "380px")),
    layout_columns(
      card(card_header("Monthly Boxplots & Flags"), plotlyOutput("anomaly_box", height = "330px")),
      card(
        card_header("Interactive Scatterplot — Drag to Select"),
        plotlyOutput("anomaly_scatter", height = "330px"),
        verbatimTextOutput("brush_summary")
      )
    ),
    card(card_header("Flagged Anomaly Records (with Historical Context)"), DTOutput("flagged_table"))
  )
)

# -------------------------------------------------------------------------
# 5. Server
# -------------------------------------------------------------------------
server <- function(input, output, session) {
  observeEvent(input$open_dict_modal, {
    showModal(modalDialog(
      title = "Johor Climate Data Dictionary",
      size = "l",
      easyClose = TRUE,
      renderTable(data_dictionary, striped = TRUE, bordered = TRUE)
    ))
  })
  
  observeEvent(input$variable, {
    if (input$scatter_y == input$variable) {
      alt <- setdiff(climate_vars, input$variable)[1]
      updateSelectInput(session, "scatter_y", selected = alt)
    }
  }, ignoreInit = TRUE)
  
  filtered_climate <- reactive({
    if (input$season_filter == "All") climate else dplyr::filter(climate, Season == input$season_filter)
  })
  
  anomaly_df <- reactive({
    compute_anomaly_flags(
      df = climate,
      primary_var = input$variable,
      method = input$outlier_method,
      baseline_mode = input$baseline_mode,
      quantile_prob = as.numeric(input$quantile_prob),
      multivar_vars = climate_vars
    )
  })
  
  anova_res <- reactive({
    sub_df <- filtered_climate() %>%
      dplyr::filter(is.finite(.data[[input$variable]]), !is.na(.data[[input$anova_group]]))
    validate(need(dplyr::n_distinct(sub_df[[input$anova_group]]) >= 2, "Need at least 2 groups under current filter."))
    
    form  <- stats::as.formula(paste(input$variable, "~", input$anova_group))
    fit   <- stats::aov(form, data = sub_df)
    welch <- stats::oneway.test(form, data = sub_df, var.equal = FALSE)
    
    r <- stats::residuals(fit)
    sw <- stats::shapiro.test(if (length(r) > 5000) sample(r, 5000) else r)
    var_test <- if (has_car) {
      lt <- car::leveneTest(form, data = sub_df)
      data.frame(Test = "Levene", Statistic = unname(lt$`F value`[1]), p_value = unname(lt$`Pr(>F)`[1]))
    } else {
      bt <- stats::bartlett.test(form, data = sub_df)
      data.frame(Test = "Bartlett", Statistic = unname(bt$statistic), p_value = bt$p.value)
    }
    assumptions <- rbind(
      data.frame(Test = "Shapiro-Wilk (n<=5000)", Statistic = unname(sw$statistic), p_value = sw$p.value),
      var_test
    )
    
    kw <- stats::kruskal.test(form, data = sub_df)
    dunn_df <- if (has_fsa && dplyr::n_distinct(sub_df[[input$anova_group]]) <= 12) {
      utils::head(FSA::dunnTest(form, data = sub_df, method = "bh")$res, 10)
    } else NULL
    
    th <- stats::TukeyHSD(fit)[[1]]
    tukey_df <- as.data.frame(th)
    tukey_df$Comparison <- rownames(tukey_df)
    rownames(tukey_df) <- NULL
    tukey_df <- tukey_df[, c("Comparison", "diff", "lwr", "upr", "p adj")]
    
    list(df = sub_df, fit = fit, welch = welch, assumptions = assumptions, kruskal = kw, dunn = dunn_df, tukey = tukey_df)
  })
  
  glm_res <- reactive({
    preds <- setdiff(input$glm_predictors, input$glm_response)
    validate(need(length(preds) >= 1, "Select at least one predictor different from the response."))
    
    work_df <- filtered_climate()
    if (input$glm_family == "quasipoisson_log") {
      form <- stats::as.formula(paste("HeavyRainDay ~", paste(preds, collapse = " + ")))
      mod  <- stats::glm(form, data = work_df, family = stats::quasipoisson(link = "log"))
      resp_col <- "HeavyRainDay"
    } else if (input$glm_family == "gamma_log") {
      work_df <- work_df %>% dplyr::filter(.data[[input$glm_response]] > 0)
      form <- stats::as.formula(paste(input$glm_response, "~", paste(preds, collapse = " + ")))
      mod  <- stats::glm(form, data = work_df, family = stats::Gamma(link = "log"))
      resp_col <- input$glm_response
    } else if (input$glm_family == "negbin_log") {
      count_df <- work_df %>%
        dplyr::group_by(Year, Season) %>%
        dplyr::summarise(
          ExtremeDays   = sum(HeavyRainDay, na.rm = TRUE),
          Temperature   = mean(Temperature, na.rm = TRUE),
          Humidity      = mean(Humidity, na.rm = TRUE),
          WindSpeed     = mean(WindSpeed, na.rm = TRUE),
          Precipitation = mean(Precipitation, na.rm = TRUE),
          .groups = "drop"
        )
      nb_preds <- intersect(preds, c("Humidity", "WindSpeed", "Precipitation", "Temperature", "Season"))
      validate(need(length(nb_preds) >= 1, "Negative Binomial uses annual-season counts; pick Humidity/WindSpeed/Precipitation/Temperature/Season."))
      form <- stats::as.formula(paste("ExtremeDays ~", paste(nb_preds, collapse = " + ")))
      mod  <- tryCatch(
        MASS::glm.nb(form, data = count_df),
        error = function(e) stats::glm(form, data = count_df, family = stats::quasipoisson(link = "log"))
      )
      work_df <- count_df
      resp_col <- "ExtremeDays"
    } else {
      form <- stats::as.formula(paste(input$glm_response, "~", paste(preds, collapse = " + ")))
      mod  <- stats::glm(form, data = work_df, family = stats::gaussian(link = "identity"))
      resp_col <- input$glm_response
    }
    
    coef_df <- as.data.frame(summary(mod)$coefficients)
    coef_df$Term <- rownames(coef_df)
    rownames(coef_df) <- NULL
    coef_df <- dplyr::mutate(coef_df, dplyr::across(where(is.numeric), ~ round(.x, 5)))
    
    aic_val <- tryCatch(stats::AIC(mod), error = function(e) NA_real_)
    gof_df <- data.frame(
      Null_Deviance = mod$null.deviance,
      Residual_Deviance = mod$deviance,
      Dispersion = summary(mod)$dispersion,
      AIC = aic_val
    )
    
    id_col <- if ("Date" %in% names(work_df)) as.character(work_df$Date) else paste(work_df$Year, work_df$Season)
    cooks_df <- data.frame(
      Observation = id_col,
      Cooks_D = round(as.numeric(stats::cooks.distance(mod)), 5),
      Leverage = round(as.numeric(stats::hatvalues(mod)), 5),
      Response = round(work_df[[resp_col]], 3)
    ) %>% dplyr::arrange(dplyr::desc(Cooks_D)) %>% utils::head(25)
    
    list(model = mod, formula = form, coef = coef_df, gof = gof_df, cooks = cooks_df, aic = aic_val)
  })
  
  # Tab 1
  output$kpi_obs <- renderText({ format(nrow(climate), big.mark = ",") })
  output$kpi_years <- renderText({ length(unique(climate$Year)) })
  output$cleaning_audit_table <- renderTable(cleaning_audit)
  output$desc_table <- renderTable({
    do.call(rbind, lapply(climate_vars, function(v) {
      x <- climate[[v]]
      data.frame(
        Variable = var_labels[v], N_valid = sum(!is.na(x)), N_NA = sum(is.na(x)),
        Mean = mean(x, na.rm = TRUE), SD = stats::sd(x, na.rm = TRUE),
        Median = stats::median(x, na.rm = TRUE), IQR = stats::IQR(x, na.rm = TRUE),
        check.names = FALSE
      )
    }))
  }, digits = 3)
  output$explorer_hist <- renderPlotly({
    ggplotly(
      ggplot(climate, aes(x = .data[[input$variable]])) +
        geom_histogram(bins = 40, fill = climate_colours[input$variable], color = "white") +
        labs(x = var_labels[input$variable], y = "Count") +
        theme_minimal()
    )
  })
  output$explorer_ts <- renderPlotly({
    ggplotly(
      ggplot(climate, aes(x = Date, y = .data[[input$variable]])) +
        geom_line(color = climate_colours[input$variable], linewidth = 0.4) +
        labs(x = "Date", y = var_labels[input$variable]) +
        theme_minimal()
    )
  })
  output$data_table <- renderDT(datatable(utils::head(climate, 2000), options = list(pageLength = 10, scrollX = TRUE)))
  
  # Tab 2
  output$anova_summary <- renderPrint({ summary(anova_res()$fit) })
  output$welch_summary <- renderPrint({ print(anova_res()$welch) })
  output$assumption_table <- renderTable({ anova_res()$assumptions }, digits = 4)
  output$nonparam_summary <- renderPrint({
    print(anova_res()$kruskal)
    if (!is.null(anova_res()$dunn)) print(anova_res()$dunn)
  })
  output$tukey_table <- renderDT(datatable(anova_res()$tukey, options = list(pageLength = 6, scrollX = TRUE)))
  output$anova_plot <- renderPlotly({
    res <- anova_res()
    ggplotly(
      ggplot(res$df, aes(x = .data[[input$anova_group]], y = .data[[input$variable]], fill = .data[[input$anova_group]])) +
        geom_boxplot(outlier.alpha = 0.25) +
        scale_fill_viridis_d(option = "viridis") +
        labs(x = input$anova_group, y = var_labels[input$variable]) +
        theme_minimal() +
        theme(legend.position = "none")
    )
  })
  
  # Tab 3
  output$glm_fit_info <- renderPrint({
    r <- glm_res()
    cat(
      "Formula:", deparse(r$formula),
      "\nDeviance:", round(stats::deviance(r$model), 2), "on", stats::df.residual(r$model), "df",
      "\nAIC:", ifelse(is.na(r$aic), "N/A (quasi)", round(r$aic, 2)), "\n"
    )
  })
  output$glm_coef_table <- renderDT(datatable(glm_res()$coef, options = list(pageLength = 8, scrollX = TRUE)))
  output$glm_gof_table <- renderTable({ glm_res()$gof }, digits = 3)
  output$glm_diag_plot <- renderPlot({ par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1)); plot(glm_res()$model) })
  output$cooks_table <- renderDT(datatable(glm_res()$cooks, options = list(pageLength = 8, scrollX = TRUE)))
  
  # Tab 4
  output$kpi_n <- renderText({ format(nrow(climate), big.mark = ",") })
  output$kpi_flagged <- renderText({ format(sum(anomaly_df()$flagged, na.rm = TRUE), big.mark = ",") })
  output$kpi_pct <- renderText({ sprintf("%.2f%%", 100 * mean(anomaly_df()$flagged, na.rm = TRUE)) })
  output$anomaly_banner <- renderText({
    df <- anomaly_df()
    sprintf(
      "%s | %s baseline | %s of %s daily observations flagged (%.2f%%).",
      attr(df, "threshold_label"),
      tools::toTitleCase(input$baseline_mode),
      format(sum(df$flagged, na.rm = TRUE), big.mark = ","),
      format(nrow(df), big.mark = ","),
      100 * mean(df$flagged, na.rm = TRUE)
    )
  })
  output$anomaly_timeline <- renderPlotly({
    df <- anomaly_df(); flagged_pts <- dplyr::filter(df, flagged)
    plot_ly() %>%
      add_lines(data = df, x = ~Date, y = ~.data[[input$variable]], name = "Series", line = list(color = "#64748B", width = 0.8)) %>%
      add_markers(
        data = flagged_pts, x = ~Date, y = ~.data[[input$variable]], name = "Flagged",
        marker = list(color = "#EA580C", size = 5),
        text = ~paste0("Date: ", Date, "<br>Value: ", round(.data[[input$variable]], 4), "<br>Status: Flagged"),
        hoverinfo = "text"
      ) %>%
      layout(yaxis = list(title = var_labels[input$variable]), xaxis = list(title = "Date"), legend = list(orientation = "h", x = 0.45, y = -0.15))
  })
  output$anomaly_box <- renderPlotly({
    df <- anomaly_df()
    ggplotly(
      ggplot(df, aes(x = Month, y = .data[[input$variable]])) +
        geom_boxplot(fill = "#CBD5E1", color = "#334155", outlier.shape = NA) +
        geom_point(data = dplyr::filter(df, flagged), aes(x = Month, y = .data[[input$variable]]), color = "#EA580C", size = 1.3, alpha = 0.75) +
        labs(x = "Month", y = var_labels[input$variable]) +
        theme_minimal()
    )
  })
  output$anomaly_scatter <- renderPlotly({
    df <- anomaly_df() %>% dplyr::mutate(Status = ifelse(flagged, "Flagged", "Normal"))
    plot_ly(
      data = df, x = ~.data[[input$variable]], y = ~.data[[input$scatter_y]],
      color = ~Status, colors = c("Normal" = "#0284C7", "Flagged" = "#EA580C"),
      type = "scatter", mode = "markers", marker = list(size = 4, opacity = 0.65),
      source = "scatter_brush"
    ) %>%
      layout(dragmode = "select", xaxis = list(title = var_labels[input$variable]), yaxis = list(title = var_labels[input$scatter_y]))
  })
  output$brush_summary <- renderText({
    sel <- event_data("plotly_selected", source = "scatter_brush")
    if (is.null(sel) || nrow(sel) == 0) "Drag a box on the scatterplot to inspect selected points." else sprintf("Selected %d points in brush region.", nrow(sel))
  })
  output$flagged_table <- renderDT({
    df <- anomaly_df() %>%
      dplyr::filter(flagged) %>%
      dplyr::mutate(
        Context = match_climate_context(Date, Year),
        score = round(score, 3)
      ) %>%
      dplyr::select(Date, Year, Season, dplyr::all_of(climate_vars), score, Context) %>%
      dplyr::arrange(dplyr::desc(score))
    datatable(df, options = list(pageLength = 8, scrollX = TRUE))
  })
  output$download_flagged <- downloadHandler(
    filename = function() sprintf("johor_flagged_%s_%s.csv", input$outlier_method, Sys.Date()),
    content = function(file) {
      df <- anomaly_df() %>%
        dplyr::filter(flagged) %>%
        dplyr::mutate(Context = match_climate_context(Date, Year)) %>%
        dplyr::select(Date, Year, Month, Season, dplyr::all_of(climate_vars), score, Context)
      write.csv(df, file, row.names = FALSE)
    }
  )
}

shinyApp(ui, server)