require('tidyverse')
install.packages("TwoSampleMR", repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
install.packages('R.utils')
install.packages("devtools")
devtools::install_github("rondolab/MR-PRESSO")

library(R.utils)
library(TwoSampleMR)
library(ieugwasr)
library(data.table)
library(MRPRESSO)
library(janitor)
library(tidyr)
library(dplyr)

#Exposure
#Input BMI Instrument
sumStatsBMI <- fread("/project/damrauer_scratch/Users/saleemsa/bmi.giant-ukbb.meta-analysis.combined.23May2018.txt.gz")

#Filter for genome wide significance
sumStatsBMI <- sumStatsBMI[P < 5e-8]

#LD clumping
sumStatsBMI$ID <- "BMI"

sumStatsBMI$SNP_clean <- sub(":.*", "", sumStatsBMI$SNP)

list_clump <- ld_clump(
  dplyr::tibble(rsid = sumStatsBMI$SNP_clean, pval = sumStatsBMI$P, id = sumStatsBMI$ID),
  plink_bin = genetics.binaRies::get_plink_binary(),
  bfile = "/project/voltron/Resources/1000-Genomes-Phase3/MRC-IEU/EUR"
)
exposure_dat <- sumStatsBMI[sumStatsBMI$SNP_clean %in% list_clump$rsid, ]


#Outcome
sumStatsCAD <- fread("/project/damrauer_scratch/Users/saleemsa/CAD_UKBIOBANK.gz")

#Leave outcomes with matching IDs as exposure data
outcome_dat <- sumStatsCAD[sumStatsCAD$oldID %in% exposure_dat$SNP_clean, ]


#Harmonize
#Format datatables
# Rename and add required columns
exposure_dat <- exposure_dat %>%
  dplyr::rename(
    longSNP = SNP, 
    SNP = SNP_clean,
    beta.exposure = BETA,
    se.exposure = SE,
    effect_allele.exposure = Tested_Allele,
    other_allele.exposure = Other_Allele,
    eaf.exposure = Freq_Tested_Allele,
    pval.exposure = P
  ) %>%
  dplyr::mutate(
    exposure = "BMI",
    id.exposure = "BMI"
  )
outcome_dat <- outcome_dat %>%
  dplyr::rename(
    SNP = oldID,
    beta.outcome = beta,
    se.outcome = se,
    effect_allele.outcome = a1,
    other_allele.outcome = a2,
    pval.outcome = pval,
    eaf.outcome = af
  ) %>%
  mutate(
    id.outcome = "CAD",
    outcome = "CAD"
  )

#Merge and do MR
dat <- harmonise_data(exposure_dat, outcome_dat)

res <- mr(dat)

#Graph
mr_scatter_plot(res, dat)

#Odds Ratio Plot
library(ggplot2)

overall_res <- res[res$method == "Inverse variance weighted", ]

bmi_effect <- overall_res$b     
bmi_se <- overall_res$se

# Calculate CI on log scale
lower_ci <- bmi_effect - 1.96 * bmi_se
upper_ci <- bmi_effect + 1.96 * bmi_se

# Create a data frame for plotting
df <- data.frame(
  exposure = "BMI",
  estimate = bmi_effect,
  lower = lower_ci,
  upper = upper_ci
)

ggplot(df, aes(x = estimate, y = exposure)) +
  geom_point(size = 4) +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2) +  # horizontal error bar
  geom_vline(xintercept = 0, linetype = "dashed", color = "red") + # zero effect reference line on log scale
  scale_x_continuous(limits = c(-1.5, 1.5), breaks = seq(-1.5, 1.5, 0.5)) +
  xlab("Log Odds Ratio (95% CI)") +
  ylab("") +
  ggtitle("MR Estimate of BMI on CAD") +
  theme_minimal()

res_single <- mr_singlesnp(dat)
top_snps <- res_single %>% 
  arrange(p) %>% 
  slice(1:20)

# Now plot only those
p_forest_top <- mr_forest_plot(top_snps)[[1]]
p_forest_top

# More analysis
# Heterogeneity tests
heterogeneity <- mr_heterogeneity(dat)

# MR-Egger intercept test (for directional pleiotropy)
pleiotropy <- mr_pleiotropy_test(dat)

# MR-PRESSO requires a formatted dataset
# Ensure correct column names: SNP, beta.exposure, beta.outcome, se.exposure, se.outcome

mr_presso_result <- mr_presso(
  BetaOutcome = "beta.outcome",
  BetaExposure = "beta.exposure",
  SdOutcome = "se.outcome",
  SdExposure = "se.exposure",
  OUTLIERtest = TRUE,
  DISTORTIONtest = TRUE,
  data = dat,
  NbDistribution = 1000,
  SignifThreshold = 0.05
)

presso_main <- janitor::clean_names(mr_presso_result$Main)

library(dplyr)

presso_main_clean <- presso_main %>%
  dplyr :: rename(
    method = "mr_analysis",
    b = "causal_estimate",
    se = "sd",
    pval = "p_value"
  ) %>%
  mutate(
    source = ifelse(method == "Raw", "Before MR-PRESSO", "After MR-PRESSO")
  ) %>%
  select(source, b, se, pval)


ggplot(presso_main_clean, aes(x = source, y = b)) +
  geom_point(size = 4, color = "#377eb8") +
  geom_errorbar(aes(ymin = b - se, ymax = b + se), width = 0.1, color = "#377eb8") +
  labs(title = "MR Estimate Before and After MR-PRESSO",
       y = "Causal Estimate (β)",
       x = "") +
  theme_minimal()




#Full MR-PRESSO

# 1. Extract main causal estimates table (before and after outlier removal)
main_df <- janitor::clean_names(mr_presso_result$Main) %>%
  dplyr :: rename(
    method = "mr_analysis",
    b = "causal_estimate",
    se = "sd",
    pval = "p_value"
  ) %>%
  mutate(step = ifelse(method == "Raw", "Before PRESSO", "After PRESSO")) %>%
  select(step, method, b, se, pval)

# 2. Extract global test results (RSSobs and p-value)
global_test <- mr_presso_result$`MR-PRESSO results`$`Global Test` %>%
  as.data.frame() %>%
  mutate(test = "Global Test") %>%
  select(test, everything())

# 3. Extract outlier test results (RSSobs and p-value)
outlier_test <- mr_presso_result$`MR-PRESSO results`$`Outlier Test` %>%
  as.data.frame() %>%
  mutate(test = "Outlier Test") %>%
  select(test, everything())

# 4. Extract distortion test result (p-value)
distortion_test <- mr_presso_result$`MR-PRESSO results`$`Distortion Test` %>%
  as.data.frame() %>%
  mutate(test = "Distortion Test") %>%
  select(test, everything())

# 5. Combine all test results into one df

"/project/damrauer_scratch/Users/saleemsa/PAD_Signals/PAD_meta_METAL.txt"

global_test$Pvalue <- as.numeric(as.character(global_test$Pvalue))
outlier_test$Pvalue <- as.numeric(as.character(outlier_test$Pvalue))
distortion_test$Pvalue <- as.numeric(as.character(distortion_test$Pvalue))

tests_df <- bind_rows(global_test, outlier_test, distortion_test) %>%
  select(test, everything())


# 7. Final combined list (main estimates + tests + outliers)
final_results <- list(
  main_estimates = main_df,
  test_statistics = tests_df
)

write.csv(final_df, "mr_presso_results_summary.csv", row.names = FALSE)


