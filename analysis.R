# Functional disability in ten ageing cohorts
# Usage: Rscript analysis.R <input_directory> <output_directory> [stage]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(lme4)
})

# Study variables

cohort_country <- c(
  CHARLS = "China", HRS = "USA", ELSA = "England", ELSI = "Brazil",
  MARS = "Malaysia", LASI = "India", SHARE = NA_character_, MHAS = "Mexico",
  KLoSA = "South Korea", TILDA = "Ireland"
)
categorical <- c("age_group3", "gender", "education", "wealth_quartile",
                 "marital_status", "employment", "smoking", "drinking",
                 "physical_activity", "depression")
indicators <- c("gdp_per_capita", "gini", "urban_population_rate",
                "population_density", "gdi", "life_expectancy_total")
macro_terms <- paste0(indicators, "_std")
risk_formula <- as.formula(paste(
  "any_disability_binary ~", paste(c(categorical, "bmi_std", macro_terms), collapse = " + "),
  "+ (1 | Country) + (1 | year2) + (1 | Country:year2)"
))

share_regions <- list(
  "Central Europe"  = c("Austria", "Belgium", "France", "Germany", "Netherlands",
                        "Switzerland", "Luxembourg"),
  "Northern Europe" = c("Denmark", "Sweden", "Finland"),
  "Southern Europe" = c("Spain", "Italy", "Greece", "Portugal", "Cyprus", "Malta"),
  "Eastern Europe"  = c("Bulgaria", "Croatia", "Czech Republic", "Estonia", "Hungary",
                        "Latvia", "Lithuania", "Poland", "Romania", "Slovak Republic", "Slovenia"),
  "Israel"          = c("Israel")
)
country_to_region <- tibble(
  Country = unlist(share_regions),
  region  = rep(names(share_regions), sapply(share_regions, length))
)

# Cohort pooling and country indicators

fill_macro_missing <- function(data) {

  numeric_vars <- names(data)[sapply(data, is.numeric)]
  numeric_vars <- setdiff(numeric_vars, c("year"))

  data_filled <- data %>%
    group_by(Country) %>%
    arrange(year) %>%
    mutate(
      across(
        all_of(numeric_vars),
        ~ {
          filled <- zoo::na.approx(., x = year, na.rm = FALSE, rule = 2)
          filled <- zoo::na.locf(filled, na.rm = FALSE)
          filled <- zoo::na.locf(filled, fromLast = TRUE, na.rm = FALSE)
          filled[is.na(filled)] <- mean(., na.rm = TRUE)
          filled
        }
      )
    ) %>%
    ungroup()

  return(data_filled)
}

read_cohort <- function(cohort) {
  path <- file.path(input_dir, cohort, paste0(tolower(cohort), "_cleaned_complete.csv"))
  d <- read_csv(path, show_col_types = FALSE)
  d <- filter(d, !is.na(age), age >= 50)
  if (cohort == "SHARE") {
    d <- d %>% filter(Country != "Ireland") %>% mutate(
      Country = recode(Country, Czech_Republic = "Czech Republic", Slovakia = "Slovak Republic"),
      wealth_quartile = recode(wealth_quartile, "Q1 (lowest)" = "Q1", "Q4 (highest)" = "Q4"),
      multimorbidity = recode(as.character(multimorbidity), "0" = "no", "1" = "no", "2+" = "yes"))
  } else {
    d$Country <- unname(cohort_country[cohort])
  }
  if (cohort == "TILDA") d <- filter(d, wave != 2)
  if (cohort == "MARS") {
    d$disability_cat <- recode(d$disability_cat, "Mild (IADL only)" = "Mild",
                               "Moderate-to-severe (any ADL)" = "Moderate-to-severe")
  }
  if (cohort == "MHAS") {
    d$education <- recode(d$education, "less than upper secondary" = "less than lower secondary",
                          "upper secondary and vocational" = "upper secondary & vocational")
  }
  d %>% mutate(
    cohort = .env$cohort,
    smoking = recode(smoking, "never smoker" = "never", "current smoker" = "current",
                     "ever smoker" = "ever", "former smoker" = "ever"),
    physical_activity = case_when(
      physical_activity %in% c("Active", "active", "1") ~ "Active",
      physical_activity %in% c("Inactive", "inactive", "0") ~ "Inactive",
      TRUE ~ as.character(physical_activity)
    )
  ) %>% select(Country, cohort, ID, any_of(c("Hhid", "PN")), year, wave, age, gender,
               education, wealth_quartile, marital_status, employment, smoking,
               drinking, physical_activity, bmi, depression, weight, disability_cat,
               any_disability, ADL_any, IADL_any, stroke, cancer, heart_disease, lung_disease,
               chronic_disease_count) %>%
    mutate(across(any_of(c("ID", "Hhid", "PN")), as.character))
}

prepare <- function() {
  pooled_data <- bind_rows(lapply(names(cohort_country), read_cohort))
  macro <- read_csv(file.path(input_dir, "inputs", "country_level_six.csv"), show_col_types = FALSE) %>%
    select(Country = country, year, all_of(indicators)) %>%
    mutate(Country = recode(Country, "United States" = "USA", "United Kingdom" = "England"))
  stopifnot(!anyDuplicated(macro[c("Country", "year")]))
  macro <- fill_macro_missing(macro) %>% group_by(year) %>%
    mutate(across(all_of(indicators), ~ if_else(is.na(.x), mean(.x, na.rm = TRUE), .x))) %>%
    ungroup()
  scale_params <- setNames(lapply(indicators, function(v) {
    list(mean = mean(macro[[v]], na.rm = TRUE), sd = sd(macro[[v]], na.rm = TRUE))
  }), indicators)
  macro <- mutate(macro, across(all_of(indicators), ~ as.numeric(scale(.x)), .names = "{.col}_std"))
  pooled_data <- pooled_data %>%
    left_join(macro, by = c("Country", "year"), relationship = "many-to-one") %>%
    group_by(Country, year) %>% mutate(
      weight_glmm = if_else(weight > 0, weight / mean(weight[weight > 0], na.rm = TRUE), NA_real_)
    ) %>% ungroup() %>% mutate(
      age_group3 = cut(age, c(50, 65, 80, Inf), c("50-64", "65-79", "80+"), right = FALSE),
      year2 = year - min(year, na.rm = TRUE), bmi_std = as.numeric(scale(bmi))
    )
  pooled_data <- pooled_data %>%
    mutate(
      any_disability_binary = ifelse(any_disability == "Yes", 1L, 0L),
      age_group3      = relevel(factor(age_group3), ref = "50-64"),
      gender          = relevel(factor(gender), ref = "man"),
      education       = relevel(factor(education), ref = "less than lower secondary"),
      wealth_quartile = relevel(factor(wealth_quartile), ref = "Q1"),
      marital_status  = relevel(factor(marital_status), ref = "married"),
      employment      = relevel(factor(employment), ref = "full time employed"),
      smoking         = relevel(factor(smoking), ref = "never"),
      drinking        = relevel(factor(drinking), ref = "no"),
      physical_activity = factor(ifelse(physical_activity == "Inactive", "No", "Yes"),
                                 levels = c("No", "Yes")),
      depression      = relevel(factor(depression), ref = "no"),
      Country         = factor(Country)
    )
  d <- pooled_data %>% filter(is.finite(weight_glmm), weight_glmm > 0) %>%
    drop_na(all_of(c("any_disability_binary", categorical, "bmi_std", macro_terms, "Country", "year2")))
  stopifnot(n_distinct(d$Country) == 37, n_distinct(d$cohort) == 10,
            nrow(d) == sum(is.finite(pooled_data$weight) & pooled_data$weight > 0))
  saveRDS(d, file.path(output_dir, "analysis_sample.rds"))
  saveRDS(scale_params, file.path(output_dir, "scale_params.rds"))
}

# Sample characteristics and missing data

sample_data <- function() readRDS(file.path(output_dir, "analysis_sample.rds"))

describe <- function() {
  d <- sample_data()
  summarise_group <- function(x) summarise(x, first_year = min(year), last_year = max(year),
    waves = n_distinct(wave), person_waves = n(), median_age = median(age),
    age_q1 = quantile(age, .25), age_q3 = quantile(age, .75),
    women_pct = 100 * mean(gender == "woman"), disability_cases = sum(any_disability_binary),
    .groups = "drop")
  tab <- bind_rows(mutate(summarise_group(d), Country = "All"),
                   summarise_group(group_by(d, Country))) %>% relocate(Country)
  write_csv(tab, file.path(output_dir, "study_characteristics.csv"))

  by_sex <- bind_rows(mutate(d, group = "Overall"), mutate(d, group = as.character(gender))) %>%
    mutate(chronic_conditions = case_when(chronic_disease_count >= 2 ~ "2+",
                                          TRUE ~ as.character(chronic_disease_count)))
  variables <- c(setdiff(categorical, "gender"), "chronic_conditions", "any_disability")
  counts <- lapply(variables, function(v) {
    by_sex %>% count(group, level = as.character(.data[[v]]), name = "n") %>%
      group_by(group) %>% mutate(variable = v, percent = 100 * n / sum(n)) %>% ungroup()
  })
  write_csv(bind_rows(counts), file.path(output_dir, "characteristics_by_sex.csv"))
  bmi <- by_sex %>% group_by(group) %>% summarise(mean = mean(bmi), sd = sd(bmi), .groups = "drop")
  write_csv(bmi, file.path(output_dir, "bmi_by_sex.csv"))

  country_data <- lapply(c("any_disability_binary", "ADL_any", "IADL_any"), function(v) {
    d %>% filter(!is.na(.data[[v]])) %>% group_by(Country) %>%
      summarise(outcome = v, n = n(), prevalence_percent = 100 * mean(.data[[v]]),
                across(all_of(macro_terms), mean), .groups = "drop")
  })
  write_csv(bind_rows(country_data), file.path(output_dir, "country_scatter_data.csv"))
}

missingness <- function() {
  keys <- select(sample_data(), cohort, ID, Hhid, PN, wave)
  vars <- c("age", "gender", "education", "wealth_raw", "marital_status", "employment",
            "smoking", "drinking", "physical_activity", "bmi", "depression")
  rows <- lapply(names(cohort_country), function(study) {
    path <- file.path(input_dir, "cleaned", paste0(study, "_preimp.csv"))
    id_columns <- intersect(c("ID", "Hhid", "PN"), names(read_csv(path, n_max = 0, show_col_types = FALSE)))
    parsers <- do.call(cols, setNames(lapply(id_columns, function(x) col_character()), id_columns))
    d <- read_csv(path, col_types = parsers, show_col_types = FALSE)
    by <- if (study == "LASI") c("Hhid", "PN", "wave") else c("ID", "wave")
    study_keys <- filter(keys, cohort == study) %>% select(all_of(by))
    stopifnot(!anyDuplicated(d[by]), !anyDuplicated(study_keys))
    d <- semi_join(d, study_keys, by = by)
    stopifnot(nrow(d) == nrow(study_keys))
    missing <- vapply(vars, function(v) if (v %in% names(d)) sum(is.na(d[[v]])) else nrow(d), integer(1))
    tibble(cohort = study, variable = vars, n_total = nrow(d), n_missing = missing,
           pct_missing = 100 * missing / nrow(d))
  })
  write_csv(bind_rows(rows), file.path(output_dir, "missingness.csv"))
}

# Weighted and age- and sex-standardized prevalence

kish_neff <- function(w, max_deff = 10) {
  n <- length(w)
  n_eff_raw <- sum(w, na.rm = TRUE)^2 / sum(w^2, na.rm = TRUE)
  max(n_eff_raw, n / max_deff)
}

calc_weighted_prev_ci <- function(outcome, weights) {
  ok <- !is.na(outcome) & !is.na(weights) & weights > 0
  y <- outcome[ok]; w <- weights[ok]
  if (length(y) == 0) return(tibble(prev = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                                    n_obs = 0L, n_eff = NA_real_))
  p <- sum(y * w) / sum(w)
  n_eff <- kish_neff(w, max_deff = 10)
  se <- sqrt(p * (1 - p) / n_eff)
  tibble(prev     = p * 100,
         ci_lower = max(0, (p - 1.96 * se)) * 100,
         ci_upper = min(1, (p + 1.96 * se)) * 100,
         n_obs    = length(y),
         n_eff    = round(n_eff, 0))
}

calc_std_prev_ci <- function(data, std_pop, age_var, outcome_var = "any_disability_bin") {
  age_sex <- data %>%
    filter(!is.na(.data[[outcome_var]]), !is.na(weight), weight > 0,
           !is.na(.data[[age_var]]), !is.na(gender)) %>%
    group_by(age_group = .data[[age_var]], gender) %>%
    summarise(
      n_obs  = n(),
      sum_w  = sum(weight, na.rm = TRUE),
      sum_yw = sum(.data[[outcome_var]] * weight, na.rm = TRUE),
      sum_w2 = sum(weight^2, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      prev     = sum_yw / sum_w,
      n_eff    = pmax(sum_w^2 / sum_w2, n_obs / 10),
      var_prev = prev * (1 - prev) / n_eff
    )

  merged <- age_sex %>%
    inner_join(std_pop %>% select(age_group, gender, std_proportion),
               by = c("age_group", "gender"))

  if (nrow(merged) == 0) return(tibble(std_prev = NA_real_, std_ci_lower = NA_real_,
                                       std_ci_upper = NA_real_,
                                       n_strata = 0L, total_n = 0L))

  merged <- merged %>% mutate(std_proportion = std_proportion / sum(std_proportion))

  std_prev_prop <- sum(merged$std_proportion * merged$prev, na.rm = TRUE)
  std_var  <- sum(merged$std_proportion^2 * merged$var_prev, na.rm = TRUE)
  std_se   <- sqrt(std_var)

  ci_lo <- max(0, std_prev_prop - 1.96 * std_se)
  ci_hi <- min(1, std_prev_prop + 1.96 * std_se)

  tibble(std_prev     = std_prev_prop * 100,
         std_ci_lower = ci_lo * 100,
         std_ci_upper = ci_hi * 100,
         n_strata     = nrow(merged),
         total_n      = sum(merged$n_obs))
}

calc_share_region_pooled <- function(pooled_data, region_name, yr,
                                     std_pop, age_var,
                                     outcome_var = "any_disability_bin") {

  countries_in_region <- pooled_data %>%
    filter(analysis_group == paste0("SHARE - ", region_name), year == yr) %>%
    pull(Country) %>% unique()

  null_crude <- tibble(prev = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                       n_obs = 0L, n_eff = NA_real_)
  null_std   <- tibble(std_prev = NA_real_, std_ci_lower = NA_real_, std_ci_upper = NA_real_,
                       n_strata = 0L, total_n = 0L)

  if (length(countries_in_region) == 0) return(list(crude = null_crude, std = null_std))

  country_crude <- list()
  country_std   <- list()

  for (cty in countries_in_region) {
    d_cty <- pooled_data %>% filter(Country == cty, year == yr)
    cr <- calc_weighted_prev_ci(d_cty[[outcome_var]], d_cty$weight)
    sr <- calc_std_prev_ci(d_cty, std_pop, age_var, outcome_var)
    country_crude <- c(country_crude, list(cr))
    country_std   <- c(country_std, list(sr))
  }

  crude_all <- bind_rows(country_crude) %>% filter(!is.na(prev))
  std_all   <- bind_rows(country_std) %>% filter(!is.na(std_prev))

  pool_iv <- function(est_vec, ci_lo_vec, ci_up_vec) {
    se_vec <- (ci_up_vec - ci_lo_vec) / (2 * 1.96)
    se_vec[se_vec <= 0] <- 0.01
    w <- 1 / se_vec^2
    pooled <- sum(w * est_vec) / sum(w)
    pooled_se <- sqrt(1 / sum(w))
    c(est = pooled,
      lo  = max(0, pooled - 1.96 * pooled_se),
      up  = min(100, pooled + 1.96 * pooled_se))
  }

  if (nrow(crude_all) > 0) {
    p <- pool_iv(crude_all$prev, crude_all$ci_lower, crude_all$ci_upper)
    pooled_crude <- tibble(prev = p["est"], ci_lower = p["lo"], ci_upper = p["up"],
                           n_obs = sum(crude_all$n_obs), n_eff = NA_real_)
  } else pooled_crude <- null_crude

  if (nrow(std_all) > 0) {
    p <- pool_iv(std_all$std_prev, std_all$std_ci_lower, std_all$std_ci_upper)
    pooled_std <- tibble(std_prev = p["est"], std_ci_lower = p["lo"], std_ci_upper = p["up"],
                         n_strata = sum(std_all$n_strata), total_n = sum(std_all$total_n))
  } else pooled_std <- null_std

  list(crude = pooled_crude, std = pooled_std)
}

prevalence <- function() {
  pooled_all <- sample_data()
  pooled_all <- pooled_all %>%
    left_join(country_to_region, by = "Country") %>%
    mutate(
      analysis_group = case_when(
        cohort == "SHARE" & !is.na(region) ~ paste0("SHARE - ", region),
        TRUE ~ cohort
      )
    )
  age_var <- "age_group3"

  standard_pop <- pooled_all %>%
    filter(!is.na(.data[[age_var]]), !is.na(gender), !is.na(weight), weight > 0) %>%
    group_by(.data[[age_var]], gender) %>%
    summarise(total_weight = sum(weight, na.rm = TRUE), .groups = "drop") %>%
    mutate(std_proportion = total_weight / sum(total_weight)) %>%
    rename(age_group = 1)
  outcome_vars <- c("ADL_any", "IADL_any", "any_disability_binary")
  outcome_labels <- c("Any ADL", "Any IADL", "Any disability")

  all_results <- list()

  for (oi in seq_along(outcome_vars)) {
    ovar   <- outcome_vars[oi]
    olabel <- outcome_labels[oi]

    results_crude <- list()
    results_std   <- list()

    for (grp in unique(pooled_all$analysis_group)) {
      d_grp <- pooled_all %>% filter(analysis_group == grp)
      is_share_region <- grepl("^SHARE - ", grp)
      region_name <- sub("^SHARE - ", "", grp)

      for (yr in sort(unique(d_grp$year))) {
        if (is_share_region) {
          pooled <- calc_share_region_pooled(pooled_all, region_name, yr,
                                             standard_pop, age_var, ovar)
          cr <- pooled$crude
          sr <- pooled$std
        } else {
          d_yr <- d_grp %>% filter(year == yr)
          cr <- calc_weighted_prev_ci(d_yr[[ovar]], d_yr$weight)
          sr <- calc_std_prev_ci(d_yr, standard_pop, age_var, ovar)
        }
        cr$year <- yr; cr$cohort <- grp; cr$outcome <- olabel
        sr$year <- yr; sr$cohort <- grp; sr$outcome <- olabel
        results_crude <- c(results_crude, list(cr))
        results_std   <- c(results_std, list(sr))
      }
    }

    crude_df <- bind_rows(results_crude) %>%
      rename(crude_prev = prev, crude_ci_lower = ci_lower, crude_ci_upper = ci_upper) %>%
      select(cohort, year, outcome, crude_prev, crude_ci_lower, crude_ci_upper, n_obs, n_eff)

    std_df <- bind_rows(results_std) %>%
      select(cohort, year, outcome, std_prev, std_ci_lower, std_ci_upper, n_strata, total_n)

    all_results[[oi]] <- crude_df %>%
      full_join(std_df, by = c("cohort", "year", "outcome")) %>%
      arrange(cohort, year)
  }

  prev_all_full <- bind_rows(all_results)
  write_csv(prev_all_full, file.path(output_dir, "prevalence.csv"))
  write_csv(standard_pop, file.path(output_dir, "standard_population.csv"))
}

# Temporal trends

trends <- function() {
  d <- sample_data() %>% mutate(year_c = year - min(year))
  fit <- glmer(any_disability_binary ~ year_c + age_group3 + gender + (1 | Country),
               data = d, weights = weight_glmm, family = binomial(), nAGQ = 1,
               control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000)))
  write_csv(broom.mixed::tidy(fit, effects = "fixed", exponentiate = TRUE, conf.int = TRUE),
            file.path(output_dir, "trend_overall.csv"))
  d <- left_join(d, country_to_region, by = "Country") %>%
    mutate(unit = coalesce(region, as.character(Country))) %>%
    group_by(unit) %>% filter(n_distinct(year) > 1) %>%
    mutate(year_c = year - min(year)) %>% ungroup()
  results <- lapply(split(d, d$unit), function(sub) {
    fit <- glm(any_disability_binary ~ year_c + age_group3 + gender, data = sub,
               weights = weight_glmm, family = binomial())
    b <- coef(summary(fit))
    tibble(unit = sub$unit[1], term = rownames(b), OR = exp(b[, 1]),
           CI_lower = exp(b[, 1] - 1.96 * b[, 2]), CI_upper = exp(b[, 1] + 1.96 * b[, 2]),
           p.value = b[, 4], observations = nobs(fit))
  })
  write_csv(bind_rows(results), file.path(output_dir, "trends_by_setting.csv"))
}

# Individual- and country-level associations

exact_categorical_ame <- function(model, variable, newdata=NULL) {
  tt <- delete.response(terms(lme4::nobars(formula(model))))
  if(any(attr(tt,"order")!=1L)) stop("Exact AME helper requires additive fixed effects.")
  model_X <- lme4::getME(model,"X")
  X <- if(is.null(newdata)) model_X else model.matrix(tt,newdata,contrasts.arg=attr(model_X,"contrasts"))
  b <- lme4::fixef(model)
  V <- as.matrix(vcov(model))
  frame <- if(is.null(newdata)) model.frame(model) else newdata
  lev <- levels(frame[[variable]])
  if(length(lev)<2L) stop("Expected a factor with at least two levels.")
  term_no <- match(variable,attr(tt,"term.labels"))
  cols <- which(attr(X,"assign")==term_no)
  if(length(cols)!=length(lev)-1L) stop("Unsupported factor contrast coding.")
  probe <- frame[rep(1L,length(lev)),,drop=FALSE]
  probe[[variable]] <- factor(lev,levels=lev)
  C <- model.matrix(tt,probe,contrasts.arg=attr(X,"contrasts"))[,cols,drop=FALSE]
  if(!isTRUE(all.equal(unname(C),rbind(rep(0,length(cols)),diag(length(cols))),check.attributes=FALSE)))
    stop("Exact AME helper requires treatment coding with first-level reference.")
  eta0 <- as.numeric(X %*% b - X[,cols,drop=FALSE] %*% b[cols])
  p0 <- plogis(eta0);w0 <- p0*(1-p0)
  n <- nrow(X)
  out <- lapply(seq_along(cols),function(j) {
    p1 <- plogis(eta0+b[cols[j]]);w1 <- p1*(1-p1)
    estimate <- mean(p1-p0)
    grad <- colSums(X*(w1-w0))/n
    grad[cols] <- 0
    grad[cols[j]] <- mean(w1)
    se <- sqrt(as.numeric(t(grad) %*% V %*% grad))
    z <- estimate/se
    data.frame(term=variable,contrast=paste(lev[j+1L],lev[1L],sep=" - "),
      estimate=estimate,std.error=se,statistic=z,p.value=2*pnorm(-abs(z)),
      conf.low=estimate-qnorm(.975)*se,conf.high=estimate+qnorm(.975)*se)
  })
  do.call(rbind,out)
}

fit_risk_model <- function(d, response = "any_disability_binary") {
  formula <- update(risk_formula, paste(response, "~ ."))
  glmer(formula, data = d, family = binomial(), weights = weight_glmm, nAGQ = 1,
        control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1000000)))
}

write_effects <- function(model, label, differences = TRUE) {
  b <- fixef(model)
  se <- sqrt(diag(vcov(model)))
  z <- qnorm(.975)
  effects <- tibble(term = names(b), OR = exp(b), CI_lower = exp(b - z * se),
                    CI_upper = exp(b + z * se), p.value = 2 * pnorm(-abs(b / se)))
  write_csv(effects, file.path(output_dir, paste0(label, "_odds_ratios.csv")))
  if (!differences) return(invisible(NULL))
  discrete <- lapply(categorical, function(v) {
    a <- exact_categorical_ame(model, v)
    tibble(term = v, contrast = a$contrast, difference = 100 * a$estimate,
           lower = 100 * a$conf.low, upper = 100 * a$conf.high)
  })
  # Continuous contrasts use mean p(1-p) and the coefficient standard error.
  vars <- c("bmi_std", macro_terms)
  p <- fitted(model)
  slope <- 100 * mean(p * (1 - p))
  continuous <- tibble(term = vars, contrast = "+1 SD", difference = slope * b[vars],
                       lower = slope * (b[vars] - 1.96 * se[vars]),
                       upper = slope * (b[vars] + 1.96 * se[vars]))
  write_csv(bind_rows(bind_rows(discrete), continuous),
            file.path(output_dir, paste0(label, "_absolute_differences.csv")))
}

primary <- function() {
  fit <- fit_risk_model(sample_data())
  saveRDS(fit, file.path(output_dir, "primary_model.rds"))
  write_effects(fit, "primary")
}

domains <- function() {
  d <- sample_data()
  for (v in c("ADL_any", "IADL_any")) {
    sub <- filter(d, !is.na(.data[[v]]))
    stopifnot(all(sub[[v]] %in% 0:1))
    write_effects(fit_risk_model(sub, v), v)
  }
}

sensitivity <- function() {
  d <- sample_data()
  diseases <- c("stroke", "cancer", "heart_disease", "lung_disease")
  sub <- d %>% filter(!if_any(all_of(diseases), ~ coalesce(tolower(.x) == "yes", FALSE)),
                      Country != "Ireland" | (wave == 1 & if_all(all_of(diseases), ~ tolower(.x) == "no")))
  write_effects(fit_risk_model(sub), "disease_free", differences = FALSE)

  # In LASI, a member number identifies a person only within a household.
  d <- d %>% mutate(person = case_when(
    cohort == "LASI" & !is.na(Hhid) & !is.na(PN) ~ paste(Country, cohort, Hhid, PN, sep = "_"),
    cohort != "LASI" & !is.na(ID) ~ paste(Country, cohort, ID, sep = "_"),
    TRUE ~ NA_character_
  ))
  stopifnot(!anyNA(d$person))
  set.seed(123)
  sub <- d %>% group_by(Country, person = factor(person)) %>%
    slice_sample(n = 1) %>% ungroup() %>% droplevels()
  write_effects(fit_risk_model(sub), "one_wave")
}

# Marginal standardization

get_fixed_beta <- function(model) {
  lme4::fixef(model)
}

get_fixed_vcov <- function(model, beta_names) {
  V <- as.matrix(vcov(model))
  V[beta_names, beta_names, drop = FALSE]
}

marginal_PR_glmm <- function(
    model,
    variable,
    exposed,
    reference,
    standardization_weights = NULL,
    conf_level = 0.95
) {
  dat <- model.frame(model)

  if (!variable %in% names(dat)) {
    stop(variable, " is not found in model.frame(model).")
  }

  dat1 <- dat
  dat0 <- dat

  if (is.factor(dat[[variable]])) {
    lev <- levels(dat[[variable]])

    if (!as.character(exposed) %in% lev) {
      stop(exposed, " is not a level of ", variable,
           ". Levels: ", paste(lev, collapse = ", "))
    }

    if (!as.character(reference) %in% lev) {
      stop(reference, " is not a level of ", variable,
           ". Levels: ", paste(lev, collapse = ", "))
    }

    dat1[[variable]] <- factor(exposed, levels = lev)
    dat0[[variable]] <- factor(reference, levels = lev)
  } else {
    dat1[[variable]] <- exposed
    dat0[[variable]] <- reference
  }

  fixed_formula <- lme4::nobars(formula(model))
  tt <- delete.response(terms(fixed_formula))

  X1 <- model.matrix(tt, data = dat1)
  X0 <- model.matrix(tt, data = dat0)

  beta <- get_fixed_beta(model)

  X1 <- X1[, names(beta), drop = FALSE]
  X0 <- X0[, names(beta), drop = FALSE]

  eta1 <- as.vector(X1 %*% beta)
  eta0 <- as.vector(X0 %*% beta)

  p1 <- plogis(eta1)
  p0 <- plogis(eta0)

  dp1 <- p1 * (1 - p1)
  dp0 <- p0 * (1 - p0)

  n <- nrow(dat)
  if (is.null(standardization_weights)) {
    w <- rep(1 / n, n)
  } else {
    if (length(standardization_weights) != n) {
      stop("Weight length does not match model sample size.")
    }
    w <- as.numeric(standardization_weights)
    if (any(!is.finite(w)) || any(w < 0)) {
      stop("Weights contain missing, infinite, or negative values.")
    }
    w <- w / sum(w)
  }

  P1 <- sum(w * p1)
  P0 <- sum(w * p0)

  PR <- P1 / P0
  PD <- P1 - P0

  grad_P1 <- colSums(X1 * as.numeric(w * dp1))
  grad_P0 <- colSums(X0 * as.numeric(w * dp0))

  V <- get_fixed_vcov(model, names(beta))

  grad_logPR <- grad_P1 / P1 - grad_P0 / P0
  var_logPR <- as.numeric(t(grad_logPR) %*% V %*% grad_logPR)
  se_logPR <- sqrt(var_logPR)

  grad_PD <- grad_P1 - grad_P0
  var_PD <- as.numeric(t(grad_PD) %*% V %*% grad_PD)
  se_PD <- sqrt(var_PD)

  z <- qnorm(1 - (1 - conf_level) / 2)

  PR_low <- exp(log(PR) - z * se_logPR)
  PR_high <- exp(log(PR) + z * se_logPR)

  PD_low <- PD - z * se_PD
  PD_high <- PD + z * se_PD

  z_PR <- log(PR) / se_logPR
  p_value <- 2 * pnorm(abs(z_PR), lower.tail = FALSE)

  data.frame(
    variable = variable,
    exposed = as.character(exposed),
    reference = as.character(reference),
    prevalence_exposed = P1,
    prevalence_reference = P0,
    RR = PR,
    RR_lower = PR_low,
    RR_upper = PR_high,
    absolute_difference = PD,
    absolute_difference_lower = PD_low,
    absolute_difference_upper = PD_high,
    se_logRR = se_logPR,
    se_absolute_difference = se_PD,
    p.value = p_value,
    stringsAsFactors = FALSE
  )
}

get_factor_PR <- function(model, variable, weights = NULL) {
  dat <- model.frame(model)
  lev <- levels(dat[[variable]])

  if (is.null(lev)) {
    stop(variable, " is not a factor.")
  }

  reference <- lev[1]

  results <- lapply(lev[-1], function(x) {
    marginal_PR_glmm(
      model = model,
      variable = variable,
      exposed = x,
      reference = reference,
      standardization_weights = weights
    )
  })

  bind_rows(results)
}

marginal_PR_increment <- function(
    model,
    variable,
    increment = 1,
    exposure_label = NULL,
    standardization_weights = NULL,
    conf_level = 0.95
) {
  dat <- model.frame(model)

  if (!variable %in% names(dat)) {
    stop(variable, " is not found in model.frame(model).")
  }

  if (!is.numeric(dat[[variable]])) {
    stop(variable, " must be numeric.")
  }

  dat0 <- dat
  dat1 <- dat
  dat1[[variable]] <- dat[[variable]] + increment

  fixed_formula <- lme4::nobars(formula(model))
  tt <- delete.response(terms(fixed_formula))

  X1 <- model.matrix(tt, data = dat1)
  X0 <- model.matrix(tt, data = dat0)

  beta <- get_fixed_beta(model)

  X1 <- X1[, names(beta), drop = FALSE]
  X0 <- X0[, names(beta), drop = FALSE]

  eta1 <- as.vector(X1 %*% beta)
  eta0 <- as.vector(X0 %*% beta)

  p1 <- plogis(eta1)
  p0 <- plogis(eta0)

  dp1 <- p1 * (1 - p1)
  dp0 <- p0 * (1 - p0)

  n <- nrow(dat)
  if (is.null(standardization_weights)) {
    w <- rep(1 / n, n)
  } else {
    if (length(standardization_weights) != n) {
      stop("Weight length does not match model sample size.")
    }
    w <- as.numeric(standardization_weights)
    if (any(!is.finite(w)) || any(w < 0)) {
      stop("Weights contain missing, infinite, or negative values.")
    }
    w <- w / sum(w)
  }

  P1 <- sum(w * p1)
  P0 <- sum(w * p0)

  PR <- P1 / P0
  PD <- P1 - P0

  grad_P1 <- colSums(X1 * as.numeric(w * dp1))
  grad_P0 <- colSums(X0 * as.numeric(w * dp0))

  V <- get_fixed_vcov(model, names(beta))

  grad_logPR <- grad_P1 / P1 - grad_P0 / P0
  var_logPR <- as.numeric(t(grad_logPR) %*% V %*% grad_logPR)
  se_logPR <- sqrt(var_logPR)

  grad_PD <- grad_P1 - grad_P0
  var_PD <- as.numeric(t(grad_PD) %*% V %*% grad_PD)
  se_PD <- sqrt(var_PD)

  z <- qnorm(1 - (1 - conf_level) / 2)

  PR_low <- exp(log(PR) - z * se_logPR)
  PR_high <- exp(log(PR) + z * se_logPR)

  PD_low <- PD - z * se_PD
  PD_high <- PD + z * se_PD

  z_PR <- log(PR) / se_logPR
  p_value <- 2 * pnorm(abs(z_PR), lower.tail = FALSE)

  if (is.null(exposure_label)) {
    exposure_label <- paste0("+", increment, " unit")
  }

  data.frame(
    variable = variable,
    exposed = exposure_label,
    reference = "Observed value",
    prevalence_exposed = P1,
    prevalence_reference = P0,
    RR = PR,
    RR_lower = PR_low,
    RR_upper = PR_high,
    absolute_difference = PD,
    absolute_difference_lower = PD_low,
    absolute_difference_upper = PD_high,
    se_logRR = se_logPR,
    se_absolute_difference = se_PD,
    p.value = p_value,
    stringsAsFactors = FALSE
  )
}

risk_ratios <- function() {
  model_primary_for_rr <- readRDS(file.path(output_dir, "primary_model.rds"))
  model_dat <- model.frame(model_primary_for_rr)
  w_model <- weights(model_primary_for_rr)
  categorical_vars <- intersect(categorical, names(model_dat))

  categorical_results <- purrr::map_dfr(categorical_vars, function(v) {
    get_factor_PR(
      model = model_primary_for_rr,
      variable = v,
      weights = w_model
    )
  })

  continuous_results <- list()

  if ("bmi_std" %in% names(model_dat)) {
    continuous_results[["bmi_std"]] <- marginal_PR_increment(
      model = model_primary_for_rr,
      variable = "bmi_std",
      increment = 1,
      exposure_label = "+1 SD",
      standardization_weights = w_model
    )
  }

  macro_results <- purrr::map_dfr(intersect(macro_terms, names(model_dat)), function(v) {
    marginal_PR_increment(
      model = model_primary_for_rr,
      variable = v,
      increment = 1,
      exposure_label = "+1 SD",
      standardization_weights = w_model
    )
  })

  all_rr_results <- bind_rows(
    categorical_results,
    bind_rows(continuous_results),
    macro_results
  ) 
  write_csv(all_rr_results, file.path(output_dir, "marginal_risk_ratios.csv"))
}

# Projections through 2040

projections <- function() {
  set.seed(123)
  glmm_data <- sample_data()
  final_model <- readRDS(file.path(output_dir, "primary_model.rds"))
  scale_params <- readRDS(file.path(output_dir, "scale_params.rds"))
  future_file <- file.path(input_dir, "inputs", "future_data2020-2040.csv")
  country_name_map <- c(
    "USA"     = "United States",
    "England" = "United Kingdom"
  )

  glmm_data <- glmm_data %>%
    mutate(Country = recode(Country, !!!country_name_map))

  ordinal_levels <- list(
    education = c("less than lower secondary",
                  "upper secondary & vocational",
                  "tertiary")
  )

  apply_ordinal_order <- function(df, level_map) {
    for (v in names(level_map)) {
      if (!v %in% names(df)) { warning(sprintf("Missing projection variable: %s", v)); next }
      want <- level_map[[v]]
      have <- levels(factor(df[[v]]))
      if (length(setdiff(have, want)) > 0 || length(setdiff(want, have)) > 0) {
        stop(sprintf("Unexpected levels for %s: [%s]",
                     v, paste(have, collapse = ", ")))
      }
      df[[v]] <- factor(as.character(df[[v]]), levels = want)  # unordered, reordered
    }
    df
  }

  glmm_data <- apply_ordinal_order(glmm_data, ordinal_levels)

  vars_macro_raw <- indicators
  vars_macro_std <- paste0(vars_macro_raw, "_std")

  age_cols <- c("50-64", "65-79", "80+")

  vars_cat_trend  <- c(
    "education", "marital_status",
    "employment", "smoking", "drinking",
    "physical_activity", "depression"
  )

  vars_nominal <- c("smoking")

  vars_cont_trend <- c("bmi_std")   # already standardized in glmm_data

  country_start_year <- c("Mexico" = 2021, "South Korea" = 2023, "Ireland" = 2021)

  target_countries <- unique(glmm_data$Country)

  normalise_agegroup <- function(x) {
    str_trim(str_remove(as.character(x), "^Age\\s?"))
  }

  get_ref_levels <- function(x) {
    if (is.factor(x))                  return(levels(x))
    if (is.numeric(x) || is.integer(x)) return(as.character(sort(unique(x[!is.na(x)]))))
    sort(unique(as.character(x[!is.na(x)])))
  }

  weighted_category_probs <- function(x, w, levs) {
    x <- factor(as.character(x), levels = levs)
    w <- ifelse(is.na(w) | w <= 0, 0, w)
    tab <- tapply(w, x, sum, na.rm = TRUE)
    p <- setNames(rep(0, length(levs)), levs)
    if (!is.null(tab)) p[names(tab)] <- as.numeric(tab)
    if (sum(p, na.rm = TRUE) <= 0) p[] <- 1 / length(levs) else p <- p / sum(p, na.rm = TRUE)
    p
  }

  restore_factor_class <- function(vals, model_obj) {
    if (isTRUE(model_obj$final_ordered)) {
      ordered(vals, levels = model_obj$levels)
    } else {
      factor(vals, levels = model_obj$levels)
    }
  }

  coerce_probs_to_matrix <- function(probs, n, levs, fallback_probs) {
    if (is.null(probs)) {
      probs <- matrix(fallback_probs, nrow = n, ncol = length(levs), byrow = TRUE)
      colnames(probs) <- levs
      return(probs)
    }
    if (is.null(dim(probs))) probs <- matrix(probs, nrow = 1)
    probs <- as.matrix(probs)
    if (is.null(colnames(probs)) && ncol(probs) == length(levs)) colnames(probs) <- levs

    full <- matrix(0, nrow = nrow(probs), ncol = length(levs))
    colnames(full) <- levs
    common <- intersect(colnames(probs), levs)
    if (length(common) > 0) {
      full[, common] <- probs[, common, drop = FALSE]
    } else if (ncol(probs) == length(levs)) {
      full <- probs; colnames(full) <- levs
    }
    full <- pmax(full, 0)
    row_sum <- rowSums(full, na.rm = TRUE)
    bad <- !is.finite(row_sum) | row_sum <= 0
    if (any(bad)) {
      full[bad, ] <- matrix(fallback_probs, nrow = sum(bad), ncol = length(levs), byrow = TRUE)
    }
    row_sum <- rowSums(full, na.rm = TRUE)
    full <- full / row_sum
    full
  }

  draw_from_prob_matrix <- function(prob_mat, levs) {
    apply(prob_mat, 1, function(p) {
      p <- p / sum(p, na.rm = TRUE)
      sample(levs, size = 1, replace = TRUE, prob = p)
    })
  }

  fit_cat_projection_models <- function(df, vars_cat, vars_nominal, target_countries) {

    models <- list()

    df_model <- df %>%
      filter(Country %in% target_countries) %>%
      mutate(
        Country    = factor(Country),
        age_group3 = normalise_agegroup(age_group3),
        year       = as.numeric(year)
      )

    age_levels <- sort(unique(df_model$age_group3[!is.na(df_model$age_group3)]))
    df_model   <- df_model %>% mutate(age_group3 = factor(age_group3, levels = age_levels))
    country_levels <- levels(df_model$Country)

    for (v in vars_cat) {

      message("Fitting categorical projection model for: ", v)

      levs <- get_ref_levels(df_model[[v]])
      if (length(levs) < 2) { warning("Fewer than two levels for ", v); next }

      tmp <- df_model %>%
        filter(!is.na(.data[[v]]), !is.na(year), !is.na(Country), !is.na(age_group3))
      if (nrow(tmp) == 0) { warning("No complete observations for ", v); next }

      tmp <- tmp %>%
        mutate(
          .w = if ("weight_glmm" %in% names(tmp)) weight_glmm else 1,
          .w = ifelse(is.na(.w) | .w <= 0, 1, .w)
        )
      tmp[[v]] <- factor(as.character(tmp[[v]]), levels = levs)

      fallback_probs <- weighted_category_probs(tmp[[v]], tmp$.w, levs)
      final_ordered  <- is.ordered(df[[v]])

      # Binary model: logistic
      if (length(levs) == 2) {
        tmp$.y <- as.integer(as.character(tmp[[v]]) == levs[2])
        fit <- tryCatch(
          glm(.y ~ year + Country + age_group3, data = tmp,
              family = binomial(), weights = .w),
          error = function(e) { warning(paste("Logistic failed for", v, ":", e$message)); NULL })
        models[[v]] <- list(
          type = ifelse(is.null(fit), "empirical", "binary"), fit = fit, levels = levs,
          fallback_probs = fallback_probs, country_levels = country_levels,
          age_levels = age_levels, final_ordered = final_ordered)
        next
      }

      # Nominal model: multinomial
      if (v %in% vars_nominal) {
        tmp[[v]] <- factor(as.character(tmp[[v]]), levels = levs)
        form <- stats::reformulate(c("year", "Country", "age_group3"), response = v)
        fit <- tryCatch(
          nnet::multinom(form, data = tmp, weights = tmp$.w, trace = FALSE, MaxNWts = 10000),
          error = function(e) { warning(paste("Multinomial failed for", v, ":", e$message)); NULL })
        models[[v]] <- list(
          type = ifelse(is.null(fit), "empirical", "multinomial"), fit = fit, levels = levs,
          fallback_probs = fallback_probs, country_levels = country_levels,
          age_levels = age_levels, final_ordered = final_ordered)
        next
      }

      # Ordinal model: proportional odds (fallback: multinomial, then empirical)
      tmp[[v]] <- ordered(as.character(tmp[[v]]), levels = levs)
      form <- stats::reformulate(c("year", "Country", "age_group3"), response = v)
      fit <- tryCatch(
        MASS::polr(form, data = tmp, weights = tmp$.w, method = "logistic", Hess = TRUE),
        error = function(e) { warning(paste("Ordinal failed for", v, ":", e$message)); NULL })

      if (is.null(fit)) {
        tmp[[v]] <- factor(as.character(tmp[[v]]), levels = levs)
        fit2 <- tryCatch(
          nnet::multinom(form, data = tmp, weights = tmp$.w, trace = FALSE, MaxNWts = 10000),
          error = function(e) { warning(paste("Fallback multinomial failed for", v, ":", e$message)); NULL })
        models[[v]] <- list(
          type = ifelse(is.null(fit2), "empirical", "multinomial"), fit = fit2, levels = levs,
          fallback_probs = fallback_probs, country_levels = country_levels,
          age_levels = age_levels, final_ordered = final_ordered)
      } else {
        models[[v]] <- list(
          type = "ordinal", fit = fit, levels = levs,
          fallback_probs = fallback_probs, country_levels = country_levels,
          age_levels = age_levels, final_ordered = final_ordered)
      }
    }

    models
  }

  draw_categorical_values <- function(model_obj, newdata) {

    levs <- model_obj$levels
    n <- nrow(newdata)

    nd <- newdata %>%
      mutate(
        year       = as.numeric(year),
        Country    = factor(Country, levels = model_obj$country_levels),
        age_group3 = factor(normalise_agegroup(age_group3), levels = model_obj$age_levels)
      )

    if (model_obj$type == "empirical" || is.null(model_obj$fit)) {
      out <- sample(levs, size = n, replace = TRUE, prob = model_obj$fallback_probs)
      return(restore_factor_class(out, model_obj))
    }

    if (model_obj$type == "binary") {
      p <- tryCatch(as.numeric(predict(model_obj$fit, newdata = nd, type = "response")),
                    error = function(e) rep(NA_real_, n))
      p[!is.finite(p)] <- model_obj$fallback_probs[levs[2]]
      p <- pmin(pmax(p, 0), 1)
      out <- ifelse(runif(n) < p, levs[2], levs[1])
      return(restore_factor_class(out, model_obj))
    }

    if (model_obj$type %in% c("ordinal", "multinomial")) {
      probs <- tryCatch(predict(model_obj$fit, newdata = nd, type = "probs"),
                        error = function(e) NULL)
      prob_mat <- coerce_probs_to_matrix(probs, n, levs, model_obj$fallback_probs)
      out <- draw_from_prob_matrix(prob_mat, levs)
      return(restore_factor_class(out, model_obj))
    }
  }

  future_data_raw <- read_csv(future_file, show_col_types = FALSE)

  future_data_clean <- future_data_raw %>%
    rename(
      Country                              = country,
      life_expectancy_total                = life_expectancy
    ) %>%
    filter(sex == "Total") %>%
    filter(Country %in% target_countries) %>%
    distinct(Country, year, .keep_all = TRUE) %>%
    mutate(across(all_of(vars_macro_raw), as.numeric)) %>%
    mutate(across(matches("^\\d"), ~ as.numeric(.) * 1000)) %>%
    mutate(
      `50-64` = `50-54` + `55-59` + `60-64`,
      `65-79` = `65-69` + `70-74` + `75-79`,
      `80+`   = `80-84` + `85-89` + `90-94` + `95-99` + `100+`
    ) %>%
    arrange(Country, year) %>%
    mutate(across(
      all_of(vars_macro_raw),
      ~ (. - scale_params[[cur_column()]]$mean) / scale_params[[cur_column()]]$sd,
      .names = "{.col}_std"
    ))

  stopifnot(!anyNA(future_data_clean[,c(vars_macro_raw, age_cols)]),
            all(target_countries %in% future_data_clean$Country))
  for (cc in target_countries) stopifnot(all(2020:2040 %in% future_data_clean$year[future_data_clean$Country == cc]))

  # Calibrate each country to its last observed survey wave.
  df_seed <- glmm_data %>%
    filter(Country %in% target_countries, !is.na(any_disability_binary)) %>%
    group_by(Country) %>%
    filter(year == max(year)) %>%
    ungroup() %>%
    mutate(seed_year = year)

  Baseline_Observed <- df_seed %>%
    group_by(Country) %>%
    summarise(
      Rate_Observed_Seed = weighted.mean(any_disability_binary,
                                         w = weight_glmm, na.rm = TRUE),
      .groups = "drop"
    )

  df_seed$pred_seed <- predict(
    final_model, newdata = df_seed,
    type = "response", re.form = ~(1 | Country), allow.new.levels = TRUE
  )

  Baseline_Model <- df_seed %>%
    group_by(Country) %>%
    summarise(
      Rate_Model_Seed = weighted.mean(pred_seed, w = weight_glmm, na.rm = TRUE),
      .groups = "drop"
    )

  std_pop <- glmm_data %>%
    filter(!is.na(age_group3), !is.na(gender),
           !is.na(weight_glmm), weight_glmm > 0) %>%
    group_by(age_group3, gender) %>%
    summarise(total_weight = sum(weight_glmm, na.rm = TRUE), .groups = "drop") %>%
    mutate(std_proportion = total_weight / sum(total_weight))

  calc_std_rate <- function(df, pred_col, weight_col, std_pop_df) {
    cell_rates <- df %>%
      filter(!is.na(.data[[pred_col]]), !is.na(.data[[weight_col]])) %>%
      group_by(age_group3, gender) %>%
      summarise(
        cell_rate = weighted.mean(.data[[pred_col]], w = .data[[weight_col]], na.rm = TRUE),
        .groups = "drop"
      )
    merged <- cell_rates %>%
      inner_join(std_pop_df, by = c("age_group3", "gender")) %>%
      mutate(std_proportion = std_proportion / sum(std_proportion))
    sum(merged$cell_rate * merged$std_proportion, na.rm = TRUE)
  }

  Baseline_Std_Obs <- df_seed %>%
    group_by(Country) %>%
    group_modify(~ tibble(
      Rate_Std_Obs_Seed = calc_std_rate(.x, "any_disability_binary", "weight_glmm", std_pop)
    )) %>%
    ungroup()

  Baseline_Std_Model <- df_seed %>%
    group_by(Country) %>%
    group_modify(~ tibble(
      Rate_Std_Model_Seed = calc_std_rate(.x, "pred_seed", "weight_glmm", std_pop)
    )) %>%
    ungroup()

  future_data <- future_data_clean %>%
    filter(year >= 2020, year <= 2040) %>% arrange(match(Country, target_countries), year)
  stopifnot(!anyDuplicated(future_data[c("Country", "year")]))

  run_scenario_1 <- function(seed_data, future_data, model, std_pop_df,
                             start_year = 2020, end_year = 2040) {
    results_list <- list()

    df_fixed <- seed_data %>% select(-seed_year)
    df_fixed$pred_fixed <- predict(
      model, newdata = df_fixed,
      type = "response", re.form = ~(1 | Country), allow.new.levels = TRUE
    )

    for (cntry in unique(seed_data$Country)) {
      start <- ifelse(cntry %in% names(country_start_year),
                      country_start_year[cntry], start_year)

      for (yr in start:end_year) {
        macro_pop <- future_data %>% filter(Country == cntry, year == yr)
        if (nrow(macro_pop) == 0) next

        pop_long <- macro_pop %>%
          select(Country, all_of(age_cols)) %>%
          pivot_longer(-Country, names_to = "age_group3", values_to = "Target_Pop")

        df_curr <- df_fixed %>%
          filter(Country == cntry) %>%
          left_join(pop_long, by = c("Country", "age_group3"))

        wt_sums <- df_curr %>%
          group_by(Country, age_group3) %>%
          summarise(Sum_W = sum(weight_glmm, na.rm = TRUE), .groups = "drop")

        df_curr <- df_curr %>%
          left_join(wt_sums, by = c("Country", "age_group3")) %>%
          mutate(weight_new = weight_glmm * (Target_Pop / Sum_W))

        Total_Pop <- sum(pop_long$Target_Pop, na.rm = TRUE)

        Rate_Std <- calc_std_rate(df_curr, "pred_fixed", "weight_glmm", std_pop_df)

        results_list[[paste0(cntry, "_", yr)]] <- df_curr %>%
          group_by(Country) %>%
          summarise(
            Rate_Model_Target = weighted.mean(pred_fixed, w = weight_new, na.rm = TRUE),
            Rate_Std_Target   = Rate_Std,
            Total_Pop_Real    = Total_Pop,
            year              = yr,
            .groups           = "drop"
          )
      }
    }
    bind_rows(results_list)
  }

  S1_Raw <- run_scenario_1(df_seed, future_data, final_model, std_pop)

  Final_S1 <- S1_Raw %>%
    left_join(Baseline_Model,     by = "Country") %>%
    left_join(Baseline_Observed,  by = "Country") %>%
    left_join(Baseline_Std_Model, by = "Country") %>%
    left_join(Baseline_Std_Obs,   by = "Country") %>%
    left_join(df_seed %>% distinct(Country, seed_year), by = "Country") %>%
    mutate(
      # Crude prevalence (population-weighted, reflects demographic aging)
      Delta       = Rate_Model_Target - Rate_Model_Seed,
      Rate_Final  = pmin(pmax(Rate_Observed_Seed + Delta, 0), 1),
      Count_Final = Rate_Final * Total_Pop_Real,
      # Age-sex standardized prevalence (fixed standard population)
      Delta_Std      = Rate_Std_Target - Rate_Std_Model_Seed,
      Rate_Std_Final = pmin(pmax(Rate_Std_Obs_Seed + Delta_Std, 0), 1),
      Scenario    = "S1_Demographic_Only"
    )

  write_csv(Final_S1, file.path(output_dir, "Final_S1_Forecast.csv"))

  run_scenario_2 <- function(seed_data, future_data, model,
                             vars_macro_std, std_pop_df, end_year = 2040) {
    results_list <- list()

    df_base <- seed_data %>% select(-any_of(vars_macro_std), -seed_year)

    for (cntry in unique(seed_data$Country)) {
      start_year <- ifelse(cntry %in% names(country_start_year),
                           country_start_year[cntry], 2020)

      for (yr in start_year:end_year) {
        macro_curr <- future_data %>% filter(Country == cntry, year == yr)
        if (nrow(macro_curr) == 0) next

        df_curr <- df_base %>%
          filter(Country == cntry) %>%
          inner_join(
            macro_curr %>% select(Country, all_of(vars_macro_std)),
            by = "Country"
          )

        pop_long <- macro_curr %>%
          select(Country, all_of(age_cols)) %>%
          pivot_longer(-Country, names_to = "age_group3", values_to = "Target_Pop")

        wt_sums <- df_curr %>%
          group_by(Country, age_group3) %>%
          summarise(Sum_W = sum(weight_glmm, na.rm = TRUE), .groups = "drop")

        df_curr <- df_curr %>%
          left_join(wt_sums,  by = c("Country", "age_group3")) %>%
          left_join(pop_long, by = c("Country", "age_group3")) %>%
          mutate(weight_new = weight_glmm * (Target_Pop / Sum_W))

        df_curr$pred_new <- predict(
          model, newdata = df_curr,
          type = "response", re.form = ~(1 | Country), allow.new.levels = TRUE
        )

        Total_Pop <- sum(pop_long$Target_Pop, na.rm = TRUE)

        Rate_Std <- calc_std_rate(df_curr, "pred_new", "weight_glmm", std_pop_df)

        results_list[[paste0(cntry, "_", yr)]] <- df_curr %>%
          group_by(Country) %>%
          summarise(
            Rate_Model_Target = weighted.mean(pred_new, w = weight_new, na.rm = TRUE),
            Rate_Std_Target   = Rate_Std,
            Total_Pop_Real    = Total_Pop,
            year              = yr,
            .groups           = "drop"
          )
      }
    }
    bind_rows(results_list)
  }

  S2_Raw <- run_scenario_2(df_seed, future_data, final_model,
                           vars_macro_std, std_pop)

  Final_S2 <- S2_Raw %>%
    left_join(Baseline_Model,     by = "Country") %>%
    left_join(Baseline_Observed,  by = "Country") %>%
    left_join(Baseline_Std_Model, by = "Country") %>%
    left_join(Baseline_Std_Obs,   by = "Country") %>%
    mutate(
      Delta       = Rate_Model_Target - Rate_Model_Seed,
      Rate_Final  = pmin(pmax(Rate_Observed_Seed + Delta, 0), 1),
      Count_Final = Rate_Final * Total_Pop_Real,
      Delta_Std      = Rate_Std_Target - Rate_Std_Model_Seed,
      Rate_Std_Final = pmin(pmax(Rate_Std_Obs_Seed + Delta_Std, 0), 1),
      Scenario    = "S2_Demographic_Macro"
    )

  write_csv(Final_S2, file.path(output_dir, "Final_S2_Forecast.csv"))

  # Individual risk factors vary over time in the full dynamic scenario.
  df_trend_calc <- glmm_data %>%
    filter(Country %in% target_countries) %>%
    mutate(across(all_of(vars_cont_trend), ~ as.numeric(.)))

  calc_global_slope_fe <- function(df, col_name) {
    if (n_distinct(df$year) < 2) return(0)
    tryCatch({
      fm <- lm(as.formula(paste0(col_name, " ~ year + Country")), data = df)
      coef(fm)["year"]
    }, error = function(e) {
      message("  Trend computation failed for: ", col_name)
      0
    })
  }

  vars_to_trend <- vars_cont_trend
  global_slopes <- setNames(
    lapply(vars_to_trend, calc_global_slope_fe, df = df_trend_calc),
    vars_to_trend
  )

  Trend_Table <- data.frame(Country = target_countries)
  for (v in vars_to_trend) Trend_Table[[v]] <- global_slopes[[v]]

  cat_models <- fit_cat_projection_models(
    df               = glmm_data,
    vars_cat         = vars_cat_trend,
    vars_nominal     = vars_nominal,
    target_countries = target_countries
  )

  run_scenario_3 <- function(seed, future, trend_indiv, model, cat_models,
                             v_cat, v_cont, v_macro_std, std_pop_df, end = 2040) {
    results_list <- list()

    df_base <- seed
    for (v in v_cat) {
      if (v %in% names(cat_models)) {
        df_base[[v]] <- restore_factor_class(as.character(df_base[[v]]), cat_models[[v]])
      }
    }

    trend_slopes <- trend_indiv %>%
      rename_with(~ paste0(., "_slope"), .cols = -Country)

    set.seed(123)

    for (cntry in unique(seed$Country)) {
      start_year <- ifelse(cntry %in% names(country_start_year),
                           country_start_year[cntry], 2020)

      # The seeded simulation includes a pre-baseline draw for South Korea.
      # Retaining it preserves subsequent draws across countries and years.
      first_draw <- if (cntry == "South Korea") start_year - 1L else start_year
      for (yr in first_draw:end) {
        macro_curr <- future %>% filter(Country == cntry, year == yr)
        if (nrow(macro_curr) == 0) next

        df_curr <- df_base %>%
          filter(Country == cntry) %>%
          select(-any_of(v_macro_std)) %>%
          inner_join(
            macro_curr %>% select(Country, all_of(v_macro_std)),
            by = "Country"
          ) %>%
          left_join(trend_slopes, by = "Country")

        df_curr$year <- yr

        delta <- yr - df_curr$seed_year   # years since baseline

        for (v in v_cont) {
          slp            <- df_curr[[paste0(v, "_slope")]]; slp[is.na(slp)] <- 0
          df_curr[[v]]   <- df_curr[[v]] + delta * slp
          if (v == "bmi_std") df_curr[[v]] <- pmax(df_curr[[v]], -3)
        }

        for (v in v_cat) {
          if (v %in% names(cat_models)) {
            df_curr[[v]] <- draw_categorical_values(cat_models[[v]], df_curr)
          } else {
            warning(paste("No categorical projection model for", v,
                          "- keeping baseline value."))
          }
        }

        pop_long <- macro_curr %>%
          select(Country, all_of(age_cols)) %>%
          pivot_longer(-Country, names_to = "age_group3", values_to = "Pop_Target")

        wt_sums <- df_curr %>%
          group_by(Country, age_group3) %>%
          summarise(Sum_W = sum(weight_glmm, na.rm = TRUE), .groups = "drop")

        df_curr <- df_curr %>%
          left_join(wt_sums,  by = c("Country", "age_group3")) %>%
          left_join(pop_long, by = c("Country", "age_group3")) %>%
          mutate(weight_new = weight_glmm * (Pop_Target / Sum_W))

        df_curr$pred <- predict(
          model, newdata = df_curr,
          type = "response", re.form = ~(1 | Country), allow.new.levels = TRUE
        )

        Total_Pop <- pop_long %>%
          group_by(Country) %>%
          summarise(Total_Pop = sum(Pop_Target, na.rm = TRUE), .groups = "drop")

        Rate_Std <- calc_std_rate(df_curr, "pred", "weight_glmm", std_pop_df)

        results_list[[paste0(cntry, "_", yr)]] <- df_curr %>%
          group_by(Country) %>%
          summarise(
            Rate_S3         = weighted.mean(pred, w = weight_new, na.rm = TRUE),
            Rate_Std_Target = Rate_Std,
            year            = yr,
            .groups         = "drop"
          ) %>%
          left_join(Total_Pop, by = "Country")
      }
    }
    bind_rows(results_list)
  }

  S3_Raw <- run_scenario_3(
    seed         = df_seed,
    future       = future_data,
    trend_indiv  = Trend_Table,
    model        = final_model,
    cat_models   = cat_models,
    v_cat        = vars_cat_trend,
    v_cont       = vars_cont_trend,
    v_macro_std  = vars_macro_std,
    std_pop_df   = std_pop,
    end          = 2040
  )

  Final_S3 <- S3_Raw %>%
    filter(Country != "South Korea" | year >= country_start_year[["South Korea"]]) %>%
    left_join(Baseline_Model,     by = "Country") %>%
    left_join(Baseline_Observed,  by = "Country") %>%
    left_join(Baseline_Std_Model, by = "Country") %>%
    left_join(Baseline_Std_Obs,   by = "Country") %>%
    mutate(
      # Crude prevalence (population-weighted, reflects demographic aging)
      Delta       = Rate_S3 - Rate_Model_Seed,
      Rate_Final  = pmin(pmax(Rate_Observed_Seed + Delta, 0), 1),
      Count_Final = Rate_Final * Total_Pop,
      # Age-sex standardized prevalence (fixed standard population)
      Delta_Std      = Rate_Std_Target - Rate_Std_Model_Seed,
      Rate_Std_Final = pmin(pmax(Rate_Std_Obs_Seed + Delta_Std, 0), 1),
      Scenario    = "S3_Full_Dynamic"
    )

  write_csv(Final_S3, file.path(output_dir, "Final_S3_Forecast.csv"))

  endpoints <- bind_rows(Final_S1, Final_S2, Final_S3) %>%
    arrange(Scenario, Country, year) %>% group_by(Scenario, Country) %>%
    summarise(baseline_year = first(year), end_year = last(year),
              baseline_prevalence_pct = 100 * first(Rate_Std_Final),
              end_prevalence_pct = 100 * last(Rate_Std_Final),
              baseline_cases = first(Count_Final), end_cases = last(Count_Final),
              change_cases = end_cases - baseline_cases,
              change_cases_pct = 100 * change_cases / baseline_cases, .groups = "drop")
  write_csv(endpoints, file.path(output_dir, "projection_endpoints.csv"))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stages <- list(prepare = prepare, describe = describe, missingness = missingness,
                 prevalence = prevalence, trends = trends, primary = primary,
                 domains = domains, sensitivity = sensitivity, risk_ratios = risk_ratios,
                 projections = projections)
  if (length(args) < 2 || length(args) > 3)
    stop("Usage: Rscript analysis.R <input_directory> <output_directory> [stage]", call. = FALSE)
  selected <- if (length(args) == 3) args[3] else "all"
  if (!selected %in% c("all", names(stages))) stop("Unknown stage: ", selected)
  input_dir <- normalizePath(args[1], mustWork = TRUE)
  dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
  output_dir <- normalizePath(args[2], mustWork = TRUE)
  if (identical(input_dir, output_dir)) stop("Choose a separate output directory.")
  Sys.setlocale("LC_COLLATE", "C")
  for (name in if (selected == "all") names(stages) else selected) {
    message("Running ", name)
    stages[[name]]()
    gc()
  }
}
