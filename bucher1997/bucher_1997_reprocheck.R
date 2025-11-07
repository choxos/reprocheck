################################################################################
# COMPLETE REPRODUCIBILITY ANALYSIS OF BUCHER ET AL. (1997)
# 'THE RESULTS OF DIRECT AND INDIRECT TREATMENT COMPARISONS'
# This script examines whether the landmark indirect comparison paper is 
# fully reproducible by:
# 1. Checking individual study ORs against published values
# 2. Replicating meta-analyses using Mantel-Haenszel fixed-effects
# 3. Recalculating indirect comparison using Table 2 published estimates
# 4. Comparing with modern network meta-analysis
# 5. Documenting all discrepancies
################################################################################

# Clear environment
rm(list = ls())

# Main path
main_path = "~/Documents/GitHub/reprocheck/bucher1997"

# Load data
bucher_data = read.csv(paste0(main_path, "/data/Bucher_1997_data_wide.csv"), stringsAsFactors = FALSE)

# Taking a look at the data
bucher_data

################################################################################
# SECTION 1: VERIFY INDIVIDUAL STUDY ODDS RATIOS
################################################################################

# Function to calculate OR with 0.5 continuity correction
calculate_or = function(a, b, c, d) {
  # a=events treatment, b=non-events treatment, c=events control, d=non-events control
  # Add 0.5 if any cell is zero
  if (any(c(a, b, c, d) == 0)) {
    a = a + 0.5
    b = b + 0.5
    c = c + 0.5
    d = d + 0.5
  }
  
  # Calculating OR, logOR, SElogOR, and CI
  or = (a * d) / (b * c) # OR
  log_or = log(or) # Log OR
  se_log_or = sqrt(1/a + 1/b + 1/c + 1/d) # SE of log OR
  
  ci_lower = exp(log_or - qnorm(0.975) * se_log_or) # 95% CI lower
  ci_upper = exp(log_or + qnorm(0.975) * se_log_or) # 95% CI upper
  
  return(list(or = or, ci_lower = ci_lower, ci_upper = ci_upper,
              log_or = log_or, se = se_log_or))
}

# Parse published OR string
parse_published_or = function(or_string) {
  or_val = as.numeric(sub(" \\(.*", "", or_string))
  ci_part = sub(".*\\((.*)\\).*", "\\1", or_string)
  ci_vals = as.numeric(strsplit(ci_part, "-")[[1]])
  return(list(or = or_val, ci_lower = ci_vals[1], ci_upper = ci_vals[2]))
}

# Check each study
cat("Checking if published ORs match our calculations:\n\n")

or_check_results = data.frame(
  Study = character(),
  Comparison = character(),
  Published_OR = numeric(),
  Calculated_OR = numeric(),
  Pub_CI_Lower = numeric(),
  Calc_CI_Lower = numeric(),
  Pub_CI_Upper = numeric(),
  Calc_CI_Upper = numeric(),
  OR_Diff_Pct = numeric(),
  Match = character(),
  stringsAsFactors = FALSE
)

mismatches = 0

for (i in 1:nrow(bucher_data)) {
  row = bucher_data[i, ]
  
  # Determine comparison type and extract events
  if (!is.na(row$event_tmp) && !is.na(row$event_ap) && is.na(row$event_dp)) {
    # TMP-SMX vs AP
    events_t = row$event_tmp
    n_t = row$n_tmp
    events_c = row$event_ap
    n_c = row$n_ap
    comp = "TMP-SMX vs AP"
  } else if (is.na(row$event_tmp) && !is.na(row$event_dp) && !is.na(row$event_ap)) {
    # D/P vs AP
    events_t = row$event_dp
    n_t = row$n_dp
    events_c = row$event_ap
    n_c = row$n_ap
    comp = "D/P vs AP"
  } else if (!is.na(row$event_tmp) && !is.na(row$event_dp)) {
    # TMP-SMX vs D/P direct
    events_t = row$event_tmp
    n_t = row$n_tmp
    events_c = row$event_dp
    n_c = row$n_dp
    comp = "TMP-SMX vs D/P"
  } else {
    next  # Skip rows we can't classify
  }
  
  # Calculate OR
  non_events_t = n_t - events_t
  non_events_c = n_c - events_c
  calc = calculate_or(events_t, non_events_t, events_c, non_events_c)
  
  # Parse published
  pub = parse_published_or(row$OR)
  
  # Calculate difference
  or_diff_pct = ((calc$or - pub$or) / pub$or) * 100
  
  # Determine match status
  if (abs(or_diff_pct) < 5) {
    match_status = "Good"
  } else if (abs(or_diff_pct) < 15) {
    match_status = "Fair"
  } else {
    match_status = "Poor"
    mismatches = mismatches + 1
    cat(sprintf("  Mismatch: %s %d (%s)\n", row$author, row$year, comp))
    cat(sprintf("    Published: OR=%.2f (%.2f-%.2f)\n", 
                pub$or, pub$ci_lower, pub$ci_upper))
    cat(sprintf("    Calculated: OR=%.2f (%.2f-%.2f)\n",
                calc$or, calc$ci_lower, calc$ci_upper))
    cat(sprintf("    Difference: %.1f%%\n\n", or_diff_pct))
  }
  
  or_check_results = rbind(or_check_results, data.frame(
    Study = paste(row$author, row$year),
    Comparison = comp,
    Published_OR = pub$or,
    Calculated_OR = round(calc$or, 2),
    Pub_CI_Lower = pub$ci_lower,
    Calc_CI_Lower = round(calc$ci_lower, 2),
    Pub_CI_Upper = pub$ci_upper,
    Calc_CI_Upper = round(calc$ci_upper, 2),
    OR_Diff_Pct = round(or_diff_pct, 1),
    Match = match_status,
    stringsAsFactors = FALSE
  ))
}

cat(sprintf("Summary: %d studies checked\n  Good matches (< 5%% diff): %d\n  Fair matches (5-15%% diff): %d\n  Poor matches (> 15%% diff): %d\n",
            nrow(or_check_results),
            sum(or_check_results$Match == "Good"),
            sum(or_check_results$Match == "Fair"),
            sum(or_check_results$Match == "Poor")))

write.csv(or_check_results, paste0(main_path, "/results/individual_study_odds_ratio_verification.csv"),
          row.names = FALSE)

################################################################################
# SECTION 2: MANTEL-HAENSZEL FIXED-EFFECTS META-ANALYSIS
################################################################################

# This replicates the exact methodology used in Bucher et al. (1997)
# Alternatively, we can use readily-available meta and metafor packages

# Mantel-Haenszel pooled OR function
mh_meta_analysis = function(events_e, n_e, events_c, n_c) {
  k = length(events_e)
  
  # Calculate cells
  a = events_e
  b = n_e - events_e
  c = events_c  
  d = n_c - events_c
  N = n_e + n_c
  
  # Mantel-Haenszel OR
  R = sum((a * d) / N)
  S = sum((b * c) / N)
  or_mh = R / S
  log_or_mh = log(or_mh)
  
  # Variance using Robins, Breslow, Greenland method
  P = sum(((a + d) * a * d) / (N^2))
  Q = sum(((a + d) * b * c) / (N^2))
  R_var = sum(((b + c) * a * d) / (N^2))
  S_var = sum(((b + c) * b * c) / (N^2))
  
  var_log_or = (P / (2 * R^2)) + ((Q + R_var) / (2 * R * S)) + (S_var / (2 * S^2))
  se_log_or = sqrt(var_log_or)
  
  # Confidence intervals
  ci_lower = exp(log_or_mh - qnorm(0.975) * se_log_or)
  ci_upper = exp(log_or_mh + qnorm(0.975) * se_log_or)
  
  # Heterogeneity test (Cochran's Q)
  # Calculate individual log ORs with weights
  log_ors = numeric(k)
  weights = numeric(k)
  
  for (i in 1:k) {
    ai = a[i]; bi = b[i]; ci = c[i]; di = d[i]
    if (any(c(ai, bi, ci, di) == 0)) {
      ai = ai + 0.5; bi = bi + 0.5; ci = ci + 0.5; di = di + 0.5
    }
    log_ors[i] = log((ai * di) / (bi * ci))
    weights[i] = 1 / (1/ai + 1/bi + 1/ci + 1/di)
  }
  
  log_or_pooled_iv = sum(weights * log_ors) / sum(weights)
  Q = sum(weights * (log_ors - log_or_pooled_iv)^2)
  df = k - 1
  p_het = 1 - pchisq(Q, df = df)
  I2 = max(0, 100 * (Q - df) / Q)
  
  return(list(
    or = or_mh,
    log_or = log_or_mh,
    se_log_or = se_log_or,
    var_log_or = var_log_or,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    Q = Q,
    df = df,
    p_het = p_het,
    I2 = I2,
    n_studies = k
  ))
}



################################################################################
###################### Analysis 1: TMP-SMX vs AP ###############################
################################################################################

tmp_ap_data = bucher_data[!is.na(bucher_data$event_tmp) & !is.na(bucher_data$event_ap), ]

# Studies included:
tmp_ap_data

# Conducting meta-analysis using our script
ma_tmp_ap = mh_meta_analysis(
  events_e = tmp_ap_data$event_tmp,
  n_e = tmp_ap_data$n_tmp,
  events_c = tmp_ap_data$event_ap,
  n_c = tmp_ap_data$n_ap
)

unlist(ma_tmp_ap)

# Conducting meta-analysis using meta package for verification
library(meta)

meta_tmp_ap = metabin(
  event.e = event_tmp,
  n.e = n_tmp,
  event.c = event_ap,
  n.c = n_ap,
  data = tmp_ap_data,
  studlab = paste(author, year),
  sm = "OR",
  method = "MH", # Mantel-Haenszel method
  common = TRUE,
  random = TRUE,
  MH.exact = TRUE,
  title = "TMP-SMX vs Aerosolized Pentamidine"
)

summary(meta_tmp_ap)

# Conducting meta-analysis using metafor package for verification
library(metafor)

metafor_tmp_ap = rma.mh(
  measure = "OR",
  ai = event_tmp,
  n1i = n_tmp,
  ci = event_ap,
  n2i = n_ap,
  data = tmp_ap_data,
  slab = paste(author, year)
)

metafor_tmp_ap

# Compare results
cat(sprintf("\nPublished (Table 2): OR=0.48 (0.36-0.65), p_het=0.98, n=13\nOur calculation:     OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\nMeta package:        OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\nMetafor package:     OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\n",
            ma_tmp_ap$or, ma_tmp_ap$ci_lower, ma_tmp_ap$ci_upper, ma_tmp_ap$p_het, ma_tmp_ap$n_studies,
            exp(meta_tmp_ap$TE.fixed), exp(meta_tmp_ap$lower.fixed), exp(meta_tmp_ap$upper.fixed), meta_tmp_ap$pval.Q, meta_tmp_ap$k,
            exp(metafor_tmp_ap$b), exp(metafor_tmp_ap$ci.lb), exp(metafor_tmp_ap$ci.ub), metafor_tmp_ap$QEp, metafor_tmp_ap$k))


#### Forest plot
# Forest plot 1: TMP-SMX vs AP
png(file.path(main_path, "/results/figures/forest_plot_tmp_vs_ap.png"), width = 10, height = 5.3, units = "in", res = 300)
forest(meta_tmp_ap,
       sortvar = year,
       prediction = TRUE,
       print.tau2 = TRUE,
       label.e = "TMP-SMX",
       label.c = "AP",
       xlab = "Odds Ratio (TMP-SMX vs AP)",
       smlab = "",
       weight.study = "common",
       col.diamond = "blue",
       col.predict = "red",
       print.I2 = TRUE,
       digits = 2)

dev.off()

################################################################################
###################### Analysis 2: D/P or D vs AP ##############################
################################################################################

dp_ap_data = bucher_data[!is.na(bucher_data$event_dp) & !is.na(bucher_data$event_ap), ]

# Studies included:
dp_ap_data

# Conducting meta-analysis using our script
ma_dp_ap = mh_meta_analysis(
  events_e = dp_ap_data$event_dp,
  n_e = dp_ap_data$n_dp,
  events_c = dp_ap_data$event_ap,
  n_c = dp_ap_data$n_ap
)

unlist(ma_dp_ap)

# Conducting meta-analysis using meta package for verification
meta_dp_ap = metabin(
  event.e = event_dp,
  n.e = n_dp,
  event.c = event_ap,
  n.c = n_ap,
  data = dp_ap_data,
  studlab = paste(author, year),
  sm = "OR",
  method = "MH", # Mantel-Haenszel method
  common = TRUE,
  random = TRUE,
  MH.exact = TRUE,
  title = "Dapsone/Pyrimethamine vs Aerosolized Pentamidine"
)

summary(meta_dp_ap)

# Conducting meta-analysis using metafor package for verification
metafor_dp_ap = rma.mh(
  measure = "OR",
  ai = event_dp,
  n1i = n_dp,
  ci = event_ap,
  n2i = n_ap,
  data = dp_ap_data,
  slab = paste(author, year)
)

metafor_dp_ap

# Compare results
cat(sprintf("\nPublished (Table 2): OR=0.89 (0.68-1.17), p_het=0.27, n=9\nOur calculation:     OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\nMeta package:        OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\nMetafor package:     OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\n",
            ma_dp_ap$or, ma_dp_ap$ci_lower, ma_dp_ap$ci_upper, ma_dp_ap$p_het, ma_dp_ap$n_studies,
            exp(meta_dp_ap$TE.fixed), exp(meta_dp_ap$lower.fixed), exp(meta_dp_ap$upper.fixed), meta_dp_ap$pval.Q, meta_dp_ap$k,
            exp(metafor_dp_ap$b), exp(metafor_dp_ap$ci.lb), exp(metafor_dp_ap$ci.ub), metafor_dp_ap$QEp, metafor_dp_ap$k))


#### Forest plot
# Forest plot 2: D/P vs AP
png(file.path(main_path, "/results/figures/forest_plot_dp_vs_ap.png"), width = 10, height = 4.4, units = "in", res = 300)
forest(meta_dp_ap,
       sortvar = year,
       prediction = TRUE,
       print.tau2 = TRUE,
       label.e = "D/P",
       label.c = "AP",
       xlab = "Odds Ratio (D/P vs AP)",
       smlab = "",
       weight.study = "common",
       col.diamond = "blue",
       col.predict = "red",
       print.I2 = TRUE,
       digits = 2)
dev.off()


################################################################################
################ Analysis 3: TMP-SMX vs D/P or D (Direct) ######################
################################################################################

tmp_dp_data = bucher_data[!is.na(bucher_data$event_tmp) & !is.na(bucher_data$event_dp), ]

# Studies included:
tmp_dp_data

# Conducting meta-analysis using our script
ma_tmp_dp_direct = mh_meta_analysis(
  events_e = tmp_dp_data$event_tmp,
  n_e = tmp_dp_data$n_tmp,
  events_c = tmp_dp_data$event_dp,
  n_c = tmp_dp_data$n_dp
)

unlist(ma_tmp_dp_direct)

# Conducting meta-analysis using meta package for verification
meta_tmp_dp_direct = metabin(
  event.e = event_tmp,
  n.e = n_tmp,
  event.c = event_dp,
  n.c = n_dp,
  data = tmp_dp_data,
  studlab = paste(author, year),
  sm = "OR",
  method = "MH", # Mantel-Haenszel method
  common = TRUE,
  random = TRUE,
  MH.exact = TRUE,
  title = "TMP-SMX vs Dapsone/Pyrimethamine"
)

summary(meta_tmp_dp_direct)

# Conducting meta-analysis using metafor package for verification
metafor_tmp_dp_direct = rma.mh(
  measure = "OR",
  ai = event_tmp,
  n1i = n_tmp,
  ci = event_dp,
  n2i = n_dp,
  data = tmp_dp_data,
  slab = paste(author, year)
)

metafor_tmp_dp_direct

# Compare results
cat(sprintf("\nPublished (Table 2): OR=0.64 (0.45-0.90), p_het=0.41, n=8\nOur calculation:     OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\nMeta package:        OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\nMetafor package:     OR=%.2f (%.2f-%.2f), p_het=%.2f, n=%d\n",
            ma_tmp_dp_direct$or, ma_tmp_dp_direct$ci_lower, ma_tmp_dp_direct$ci_upper, ma_tmp_dp_direct$p_het, ma_tmp_dp_direct$n_studies,
            exp(meta_tmp_dp_direct$TE.fixed), exp(meta_tmp_dp_direct$lower.fixed), exp(meta_tmp_dp_direct$upper.fixed), meta_tmp_dp_direct$pval.Q, meta_tmp_dp_direct$k,
            exp(metafor_tmp_dp_direct$b), exp(metafor_tmp_dp_direct$ci.lb), exp(metafor_tmp_dp_direct$ci.ub), metafor_tmp_dp_direct$QEp, metafor_tmp_dp_direct$k))


#### Forest plot
# Forest plot 3: TMP-SMX vs D/P
png(file.path(main_path, "/results/figures/forest_plot_tmp_vs_dp.png"), width = 10, height = 4.3, units = "in", res = 300)
forest(meta_tmp_dp_direct,
       sortvar = year,
       prediction = TRUE,
       print.tau2 = TRUE,
       label.e = "TMP-SMX",
       label.c = "D/P",
       xlab = "Odds Ratio (TMP-SMX vs D/P)",
       smlab = "",
       weight.study = "common",
       col.diamond = "blue",
       col.predict = "red",
       print.I2 = TRUE,
       digits = 2)
dev.off()



################################################################################
# SECTION 3: INDIRECT COMPARISON USING OUR META-ANALYSIS
################################################################################

# Bucher method: log(OR_AC) = log(OR_AB) - log(OR_CB)
log_or_indirect_ours = ma_tmp_ap$log_or - ma_dp_ap$log_or
var_log_or_indirect_ours = ma_tmp_ap$var_log_or + ma_dp_ap$var_log_or
se_log_or_indirect_ours = sqrt(var_log_or_indirect_ours)

# Calculate OR and CI
or_indirect_ours = exp(log_or_indirect_ours)
ci_lower_indirect_ours = exp(log_or_indirect_ours - qnorm(0.975) * se_log_or_indirect_ours)
ci_upper_indirect_ours = exp(log_or_indirect_ours + qnorm(0.975) * se_log_or_indirect_ours)

# Display results
cat(sprintf("  TMP-SMX vs AP: log OR = %.4f (SE = %.4f)\n  D/P vs AP:     log OR = %.4f (SE = %.4f)\n  Difference:    log OR = %.4f (SE = %.4f)\n\nIndirect comparison (TMP-SMX vs D/P):\n  OR: %.2f (95%% CI: %.2f to %.2f)\n",
            ma_tmp_ap$log_or, ma_tmp_ap$se_log_or,
            ma_dp_ap$log_or, ma_dp_ap$se_log_or,
            log_or_indirect_ours, se_log_or_indirect_ours,
            or_indirect_ours, ci_lower_indirect_ours, ci_upper_indirect_ours))


################### Forest plot for indirect comparison ########################
# Using forestplot package to show indirect comparison from both our analysis and the paper
library(forestplot)

# Prepare data
tabletext = cbind(
    c("Comparison", "TMP-SMX vs AP", "D/P vs AP", "Direct: TMP-SMX vs D/P", 
      "Indirect: TMP-SMX vs D/P", "Indirect: Published"),
    c("Odds Ratio (95% CI)",
      sprintf("%.2f (%.2f-%.2f)", ma_tmp_ap$or, ma_tmp_ap$ci_lower, ma_tmp_ap$ci_upper),
      sprintf("%.2f (%.2f-%.2f)", ma_dp_ap$or, ma_dp_ap$ci_lower, ma_dp_ap$ci_upper),
      sprintf("%.2f (%.2f-%.2f)", ma_tmp_dp_direct$or, ma_tmp_dp_direct$ci_lower, ma_tmp_dp_direct$ci_upper),
      sprintf("%.2f (%.2f-%.2f)", or_indirect_ours, ci_lower_indirect_ours, ci_upper_indirect_ours),
      "0.37 (0.21-0.65)")
)

# Values in original scale (not log-transformed)
mean_values = c(NA, ma_tmp_ap$or, ma_dp_ap$or, ma_tmp_dp_direct$or, 
                 or_indirect_ours, 0.37)

lower_values = c(NA, ma_tmp_ap$ci_lower, ma_dp_ap$ci_lower, 
                  ma_tmp_dp_direct$ci_lower, ci_lower_indirect_ours, 0.21)

upper_values = c(NA, ma_tmp_ap$ci_upper, ma_dp_ap$ci_upper, 
                  ma_tmp_dp_direct$ci_upper, ci_upper_indirect_ours, 0.65)

# Create professional forest plot
png(file.path(main_path, "/results/figures/indirect_comparison_forest_plot.png"), 
    width = 6.8, height = 3, units = "in", res = 300)

forestplot(labeltext = tabletext,
           mean = mean_values,
           lower = lower_values,
           upper = upper_values,
           is.summary = c(TRUE, rep(FALSE, 5)),  # First row is header
           zero = 1,
           xlog = TRUE,
           col = fpColors(box = "royalblue",
                          line = "darkblue",
                          summary = "black"),
           vertices = TRUE,
           xlab = "Odds Ratio (log scale)",
           txt_gp = fpTxtGp(label = gpar(cex = 0.9),
                            ticks = gpar(cex = 0.8),
                            xlab = gpar(cex = 0.9)),
           lwd.zero = 2,
           lwd.ci = 2,
           lwd.xaxis = 1,
           boxsize = 0.3,
           lineheight = unit(8, "mm"),
           colgap = unit(5, "mm"),
           graphwidth = unit(60, "mm"),
           xticks = c(0.2, 0.5, 1, 2),
           clip = c(0.15, 2.5),
           grid = structure(c(1), 
                            gp = gpar(lty = 2, col = "gray70")),
           title = "Indirect Comparison: TMP-SMX vs D/P or D",
           new_page = FALSE)

dev.off()



################################################################################
# SECTION 4: CRITICAL TEST - INDIRECT COMPARISON USING TABLE 2 ESTIMATES
################################################################################

# This is the key reproducibility test:
# Using the PUBLISHED estimates from Table 2, can we reproduce their
# published indirect comparison result?

# Published values from Table 2
or_tmp_ap_pub = 0.48
ci_tmp_ap_pub_lower = 0.36
ci_tmp_ap_pub_upper = 0.65

or_dp_ap_pub = 0.89
ci_dp_ap_pub_lower = 0.68
ci_dp_ap_pub_upper = 1.17

# Calculate log OR and SE from published CI
log_or_tmp_ap_pub = log(or_tmp_ap_pub)
se_log_or_tmp_ap_pub = (log(ci_tmp_ap_pub_upper) - log(ci_tmp_ap_pub_lower)) / (2 * qnorm(0.975))

log_or_dp_ap_pub = log(or_dp_ap_pub)
se_log_or_dp_ap_pub = (log(ci_dp_ap_pub_upper) - log(ci_dp_ap_pub_lower)) / (2 * qnorm(0.975))

# Calculate indirect comparison
log_or_indirect_from_table2 = log_or_tmp_ap_pub - log_or_dp_ap_pub
var_log_or_indirect_from_table2 = se_log_or_tmp_ap_pub^2 + se_log_or_dp_ap_pub^2
se_log_or_indirect_from_table2 = sqrt(var_log_or_indirect_from_table2)

or_indirect_from_table2 = exp(log_or_indirect_from_table2)
ci_lower_indirect_from_table2 = exp(log_or_indirect_from_table2 - qnorm(0.975) * se_log_or_indirect_from_table2)
ci_upper_indirect_from_table2 = exp(log_or_indirect_from_table2 + qnorm(0.975) * se_log_or_indirect_from_table2)

cat(sprintf("Published values from Table 2:\n  TMP-SMX vs AP: OR = 0.48 (0.36-0.65)\n    Implied log OR = %.4f (SE = %.4f)\n  D/P vs AP:     OR = 0.89 (0.68-1.17)\n    Implied log OR = %.4f (SE = %.4f)\n\nOUR calculation of indirect comparison from Table 2 values:\n  OR: %.2f (95%% CI: %.2f to %.2f)\n\nPUBLISHED indirect comparison (Table 2):\n  OR: 0.37 (95%% CI: 0.21 to 0.65)\n\n*** DISCREPANCY DETECTED ***\nOur calculation from Table 2: %.2f (%.2f-%.2f)\nPublished in Table 2:         0.37 (0.21-0.65)\nDifference: %.2f (%.1f%% higher than published)\n",
            log_or_tmp_ap_pub, se_log_or_tmp_ap_pub,
            log_or_dp_ap_pub, se_log_or_dp_ap_pub,
            or_indirect_from_table2, ci_lower_indirect_from_table2, ci_upper_indirect_from_table2,
            or_indirect_from_table2, ci_lower_indirect_from_table2, ci_upper_indirect_from_table2,
            or_indirect_from_table2 - 0.37,
            ((or_indirect_from_table2 - 0.37) / 0.37) * 100))

################################################################################
# SECTION 5: COMPARISON OF DIRECT VS INDIRECT
################################################################################

# Test 1: Our direct vs our indirect
diff_log_or_1 = ma_tmp_dp_direct$log_or - log_or_indirect_ours
se_diff_1 = sqrt(ma_tmp_dp_direct$var_log_or + var_log_or_indirect_ours)
z_1 = diff_log_or_1 / se_diff_1
p_1 = 2 * (1 - pnorm(abs(z_1)))

cat(sprintf("Test 1: Our direct estimate vs our indirect estimate\n  Direct:   OR = %.2f (%.2f-%.2f)\n  Indirect: OR = %.2f (%.2f-%.2f)\n  Z = %.2f, p = %.3f\n\n",
            ma_tmp_dp_direct$or, ma_tmp_dp_direct$ci_lower, ma_tmp_dp_direct$ci_upper,
            or_indirect_ours, ci_lower_indirect_ours, ci_upper_indirect_ours,
            z_1, p_1))

# Test 2: Published direct vs calculated indirect from Table 2
or_direct_pub = 0.64
ci_direct_pub_lower = 0.45
ci_direct_pub_upper = 0.90
log_or_direct_pub = log(or_direct_pub)
se_log_or_direct_pub = (log(ci_direct_pub_upper) - log(ci_direct_pub_lower)) / (2 * qnorm(0.975))

diff_log_or_2 = log_or_direct_pub - log_or_indirect_from_table2
se_diff_2 = sqrt(se_log_or_direct_pub^2 + var_log_or_indirect_from_table2)
z_2 = diff_log_or_2 / se_diff_2
p_2 = 2 * (1 - pnorm(abs(z_2)))

cat(sprintf("Test 2: Published direct vs our indirect from Table 2\n  Direct (published):          OR = 0.64 (0.45-0.90)\n  Indirect (from Table 2):     OR = %.2f (%.2f-%.2f)\n  Z = %.2f, p = %.3f\n\nPublished comparison (as reported in paper):\n  Direct:   OR = 0.64 (0.45-0.90)\n  Indirect: OR = 0.37 (0.21-0.65)\n  p-value = 0.11\n",
            or_indirect_from_table2, ci_lower_indirect_from_table2, ci_upper_indirect_from_table2,
            z_2, p_2))

################################################################################
# SECTION 6: NETWORK META-ANALYSIS
################################################################################

library(netmeta)

# ============================================================================
# 6.1 Prepare network data
# ============================================================================

# Initialize empty list to collect comparisons
comparison_list = list()

# Loop through each study and extract pairwise comparisons
for (i in 1:nrow(bucher_data)) {
  row = bucher_data[i, ]
  studlab = paste(row$author, row$year)
  
  # Extract TMP-SMX vs AP comparison if available
  if (!is.na(row$event_tmp) && !is.na(row$event_ap)) {
    comparison_list[[length(comparison_list) + 1]] = data.frame(
      studlab = studlab, 
      treat1 = "TMP-SMX", 
      treat2 = "AP",
      event1 = row$event_tmp, 
      n1 = row$n_tmp,
      event2 = row$event_ap, 
      n2 = row$n_ap
    )
  }
  
  # Extract D/P vs AP comparison if available
  if (!is.na(row$event_dp) && !is.na(row$event_ap)) {
    comparison_list[[length(comparison_list) + 1]] = data.frame(
      studlab = studlab, 
      treat1 = "DP", 
      treat2 = "AP",
      event1 = row$event_dp, 
      n1 = row$n_dp,
      event2 = row$event_ap, 
      n2 = row$n_ap
    )
  }
  
  # Extract TMP-SMX vs D/P direct comparison if available
  if (!is.na(row$event_tmp) && !is.na(row$event_dp)) {
    comparison_list[[length(comparison_list) + 1]] = data.frame(
      studlab = studlab, 
      treat1 = "TMP-SMX", 
      treat2 = "DP",
      event1 = row$event_tmp, 
      n1 = row$n_tmp,
      event2 = row$event_dp, 
      n2 = row$n_dp
    )
  }
}

# Combine all comparisons into single dataframe
nma_data = do.call(rbind, comparison_list)

cat(sprintf("Network includes %d comparisons from %d studies\n\n",
            nrow(nma_data), length(unique(nma_data$studlab))))

# ============================================================================
# 6.2 Run network meta-analysis
# ============================================================================

nma = netmetabin(
  event1 = event1, 
  n1 = n1, 
  event2 = event2, 
  n2 = n2,
  studlab = studlab, 
  treat1 = treat1, 
  treat2 = treat2,
  data = nma_data, 
  sm = "OR", 
  common = TRUE, 
  random = FALSE,
  reference.group = "AP"
)

# ============================================================================
# 6.3 Extract results for TMP-SMX vs AP
# ============================================================================

# Log odds ratio and standard error
log_or_tmp_ap_nma = nma$TE.fixed["TMP-SMX", "AP"]
se_log_or_tmp_ap_nma = nma$seTE.fixed["TMP-SMX", "AP"]

# Convert to odds ratio scale
or_tmp_ap_nma = exp(log_or_tmp_ap_nma)

# Calculate 95% CI
z_critical = qnorm(0.975)
ci_lower_tmp_ap_nma = exp(log_or_tmp_ap_nma - z_critical * se_log_or_tmp_ap_nma)
ci_upper_tmp_ap_nma = exp(log_or_tmp_ap_nma + z_critical * se_log_or_tmp_ap_nma)

# ============================================================================
# 6.4 Extract results for D/P vs AP
# ============================================================================

# Log odds ratio and standard error
log_or_dp_ap_nma = nma$TE.fixed["DP", "AP"]
se_log_or_dp_ap_nma = nma$seTE.fixed["DP", "AP"]

# Convert to odds ratio scale
or_dp_ap_nma = exp(log_or_dp_ap_nma)

# Calculate 95% CI
ci_lower_dp_ap_nma = exp(log_or_dp_ap_nma - z_critical * se_log_or_dp_ap_nma)
ci_upper_dp_ap_nma = exp(log_or_dp_ap_nma + z_critical * se_log_or_dp_ap_nma)

# ============================================================================
# 6.5 Calculate indirect comparison: TMP-SMX vs D/P
# ============================================================================

# Difference in log ORs
log_or_tmp_dp_nma = log_or_tmp_ap_nma - log_or_dp_ap_nma

# Standard error of difference (assuming independence)
se_log_or_tmp_dp_nma = sqrt(se_log_or_tmp_ap_nma^2 + se_log_or_dp_ap_nma^2)

# Convert to odds ratio scale
or_tmp_dp_nma = exp(log_or_tmp_dp_nma)

# Calculate 95% CI
ci_lower_tmp_dp_nma = exp(log_or_tmp_dp_nma - z_critical * se_log_or_tmp_dp_nma)
ci_upper_tmp_dp_nma = exp(log_or_tmp_dp_nma + z_critical * se_log_or_tmp_dp_nma)

# ============================================================================
# 6.6 Display results
# ============================================================================

cat(sprintf("Network meta-analysis results (vs Aerosolized Pentamidine):\n  TMP-SMX vs AP: OR = %.2f (%.2f-%.2f)\n  D/P vs AP:     OR = %.2f (%.2f-%.2f)\n\nTMP-SMX vs D/P (indirect): OR = %.2f (%.2f-%.2f)\n\n",
            or_tmp_ap_nma, ci_lower_tmp_ap_nma, ci_upper_tmp_ap_nma,
            or_dp_ap_nma, ci_lower_dp_ap_nma, ci_upper_dp_ap_nma,
            or_tmp_dp_nma, ci_lower_tmp_dp_nma, ci_upper_tmp_dp_nma))

# ============================================================================
# 6.7 Generate forest plot
# ============================================================================

# Perform network splitting analysis
ns1 = netsplit(nma, order = c("TMP-SMX", "DP", "AP"))

# Create and save forest plot
png(paste0(main_path, "/results/figures/nma_forest_plot.png"), 
    width = 6.4, height = 4.3, units = "in", res = 300)
forest(ns1, 
       show = "all",
       leftcols = c("studlab", "k"), 
       leftlabs = c("Comparison", "Studies"),
       rightcols = c("effect", "ci"), 
       rightlabs = c("OR", "95% CI"),
       digits = 2, 
       test.overall = TRUE, 
       col.diamond = "darkblue",
       smlab = "", 
       xlab = "Odds Ratio")
dev.off()

# ============================================================================
# 6.8 Generate network plot
# ============================================================================

# Create and save network graph
png(paste0(main_path, "/results/figures/nma_network_plot.png"), 
    width = 8, height = 8, units = "in", res = 300)
netgraph(nma, 
         col = "black", 
         cex.points = 3, 
         thickness = "se.common",
         labels = c("AP" = "Aerosolized\nPentamidine",
                    "TMP-SMX" = "TMP-SMX",
                    "DP" = "Dapsone/\nPyrimethamine"))
dev.off()



################################################################################
# SECTION 7: COMPREHENSIVE SUMMARY TABLE
################################################################################

summary_df = data.frame(
  Analysis = c(
    "TMP-SMX vs AP (Our MA)",
    "TMP-SMX vs AP (Published)",
    "",
    "D/P vs AP (Our MA)",
    "D/P vs AP (Published)",
    "",
    "TMP-SMX vs D/P - Direct (Our MA)",
    "TMP-SMX vs D/P - Direct (Published)",
    "TMP-SMX vs D/P - Direct (NMA)",
    "",
    "TMP-SMX vs D/P - Indirect (Our MA)",
    "TMP-SMX vs D/P - Indirect (From Table 2)",
    "TMP-SMX vs D/P - Indirect (Published)",
    "TMP-SMX vs D/P - Indirect (NMA)",
    "",
    "TMP-SMX vs D/P - Network (NMA)"
  ),
  N_Studies = c(
    ma_tmp_ap$n_studies,
    "13",
    "",
    ma_dp_ap$n_studies,
    "9",
    "",
    ma_tmp_dp_direct$n_studies,
    "8",
    sprintf("%d", ns1$k[1]),
    "",
    "-",
    "-",
    "14",
    "-",
    "",
    "22"
  ),
  OR = c(
    sprintf("%.2f", ma_tmp_ap$or),
    "0.48",
    "",
    sprintf("%.2f", ma_dp_ap$or),
    "0.89",
    "",
    sprintf("%.2f", ma_tmp_dp_direct$or),
    "0.64",
    sprintf("%.2f", exp(ns1$direct.fixed$TE[1])),
    "",
    sprintf("%.2f", or_indirect_ours),
    sprintf("%.2f", or_indirect_from_table2),
    "0.37",
    sprintf("%.2f", exp(ns1$indirect.fixed$TE[1])),
    "",
    sprintf("%.2f", or_tmp_dp_nma)
  ),
  CI_Lower = c(
    sprintf("%.2f", ma_tmp_ap$ci_lower),
    "0.36",
    "",
    sprintf("%.2f", ma_dp_ap$ci_lower),
    "0.68",
    "",
    sprintf("%.2f", ma_tmp_dp_direct$ci_lower),
    "0.45",
    sprintf("%.2f", exp(ns1$direct.fixed$lower[1])),
    "",
    sprintf("%.2f", ci_lower_indirect_ours),
    sprintf("%.2f", ci_lower_indirect_from_table2),
    "0.21",
    sprintf("%.2f", exp(ns1$indirect.fixed$lower[1])),
    "",
    sprintf("%.2f", ci_lower_tmp_dp_nma)
  ),
  CI_Upper = c(
    sprintf("%.2f", ma_tmp_ap$ci_upper),
    "0.65",
    "",
    sprintf("%.2f", ma_dp_ap$ci_upper),
    "1.17",
    "",
    sprintf("%.2f", ma_tmp_dp_direct$ci_upper),
    "0.90",
    sprintf("%.2f", exp(ns1$direct.fixed$upper[1])),
    "",
    sprintf("%.2f", ci_upper_indirect_ours),
    sprintf("%.2f", ci_upper_indirect_from_table2),
    "0.65",
    sprintf("%.2f", exp(ns1$indirect.fixed$upper[1])),
    "",
    sprintf("%.2f", ci_upper_tmp_dp_nma)
  ),
  stringsAsFactors = FALSE
)

print(summary_df, row.names = FALSE)

# Save summary table
write.csv(summary_df, paste0(main_path, "/results/summary_table.csv"), row.names = FALSE)


################################################################################
# FINAL SUMMARY
################################################################################

cat("
================================================================================
KEY FINDINGS:

1. INDIVIDUAL STUDY ORs:
   - ", sum(or_check_results$Match == "Good"), "/", nrow(or_check_results), " studies had ORs matching published values (< 5% difference)
", 
    if (mismatches > 0) paste0("   - WARNING: ", mismatches, " studies had >15% discrepancy\n") else "",
    "
2. DIRECT COMPARISONS (Meta-Analysis):
   - TMP-SMX vs AP: Our OR=", sprintf("%.2f", ma_tmp_ap$or), " vs Published OR=0.48 (", sprintf("%.1f", abs((ma_tmp_ap$or - 0.48)/0.48)*100), "% diff)
   - D/P vs AP: Our OR=", sprintf("%.2f", ma_dp_ap$or), " vs Published OR=0.89 (", sprintf("%.1f", abs((ma_dp_ap$or - 0.89)/0.89)*100), "% diff)
   - TMP-SMX vs D/P: Our OR=", sprintf("%.2f", ma_tmp_dp_direct$or), " vs Published OR=0.64 (", sprintf("%.1f", abs((ma_tmp_dp_direct$or - 0.64)/0.64)*100), "% diff)

3. INDIRECT COMPARISON - CRITICAL DISCREPANCY:
   - Using Table 2 values: Our calculation gives OR=", sprintf("%.2f", or_indirect_from_table2), "
   - Published indirect OR: 0.37
   - Discrepancy: ", sprintf("%.2f", or_indirect_from_table2 - 0.37), " (", sprintf("%.1f", abs((or_indirect_from_table2 - 0.37)/0.37)*100), "% difference)
   - CONCLUSION: Published indirect comparison CANNOT be reproduced
                 even using their own Table 2 estimates!
",
    if (netmeta_available) paste0("
4. NETWORK META-ANALYSIS:
   - Modern NMA estimate: OR=", sprintf("%.2f", or_tmp_dp_nma), " (", sprintf("%.2f", ci_lower_tmp_dp_nma), "-", sprintf("%.2f", ci_upper_tmp_dp_nma), ")
   - Closest to direct comparison OR=", sprintf("%.2f", ma_tmp_dp_direct$or), "\n") else "",
    "
All results saved to ~/Downloads/
================================================================================
", sep = "")

