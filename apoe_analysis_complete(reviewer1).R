# Genotypes:
# Group 1 = 2/3
# Group 2 = 3/3
# Group 3 = 3/4
# Group 4 = 4/4
# Primary reference genotype = 3/3


library(tidyverse)
library(readxl)
library(janitor)
library(rstatix)
library(car)
library(effectsize)
library(emmeans)
library(broom)
library(performance)
library(ggpubr)
library(patchwork)
library(lavaan)

set.seed(20261106)

# 2. IMPORT DATA

# Manually select the Excel file
file_path <- file.choose()

# Import the first worksheet
raw_data <- read_excel(
  file_path,
  sheet = 1
)

# Keep the first four columns
data <- raw_data[, 1:4]

names(data) <- c(
  "Subject_ID",
  "Genotype_Code",
  "Amyloid",
  "Tau"
)

# Inspect original data
head(data)
str(data)
summary(data)

# RECODE VARIABLES
data <- data %>%
  mutate(
    Subject_ID = as.character(Subject_ID),
    
    Amyloid = as.numeric(Amyloid),
    Tau = as.numeric(Tau),
    
    # Display order follows the original group coding
    Genotype = factor(
      Genotype_Code,
      levels = c(1, 2, 3, 4),
      labels = c(
        "2/3",
        "3/3",
        "3/4",
        "4/4"
      )
    ),
    
    # APOE4 dosage
    # Note: 2/3 and 3/3 both contain zero APOE4 alleles,
    # but they should not automatically be considered equivalent.
    APOE4_Dosage_All = case_when(
      Genotype %in% c("2/3", "3/3") ~ 0,
      Genotype == "3/4" ~ 1,
      Genotype == "4/4" ~ 2,
      TRUE ~ NA_real_
    ),
    
    # APOE4 carrier status across the full dataset
    APOE4_Status_All = factor(
      if_else(
        Genotype %in% c("3/4", "4/4"),
        "APOE4 carrier",
        "Non-carrier"
      ),
      levels = c(
        "Non-carrier",
        "APOE4 carrier"
      )
    ),
    
    # APOE2 carrier status
    APOE2_Status = factor(
      if_else(
        Genotype == "2/3",
        "APOE2 carrier",
        "Not APOE2 carrier"
      )
    )
  ) %>%
  drop_na(
    Subject_ID,
    Genotype,
    Amyloid,
    Tau
  )

# Create a separate model variable with 3/3 as reference
data$Genotype_Model <- relevel(
  data$Genotype,
  ref = "3/3"
)

# Verify coding
table(data$Genotype)
table(data$Genotype_Model)
table(data$APOE4_Dosage_All)
table(data$APOE4_Status_All)

head(data)

# FIGURE CUSTOMIZATION
genotype_colors <- c(
  "2/3" = "#72B7B2",
  "3/3" = "#4C78A8",
  "3/4" = "#F2CF5B",
  "4/4" = "#E45756"
)

dosage_colors <- c(
  "0" = "#4C78A8",
  "1" = "#F2CF5B",
  "2" = "#E45756"
)

carrier_colors <- c(
  "Non-carrier" = "#4C78A8",
  "APOE4 carrier" = "#E45756"
)

base_font_size <- 14
axis_title_size <- 15
axis_text_size <- 12
plot_title_size <- 16

point_size <- 2.8
point_alpha <- 0.75
jitter_width <- 0.10
errorbar_width <- 0.15
line_width <- 0.9

theme_publication <- function() {
  theme_classic(
    base_size = base_font_size
  ) +
    theme(
      plot.title = element_text(
        size = plot_title_size,
        face = "bold",
        hjust = 0
      ),
      
      plot.subtitle = element_text(
        size = base_font_size,
        hjust = 0
      ),
      
      axis.title = element_text(
        size = axis_title_size,
        face = "bold"
      ),
      
      axis.text = element_text(
        size = axis_text_size
      ),
      
      legend.title = element_text(
        face = "bold"
      ),
      
      legend.position = "right",
      
      plot.margin = ggplot2::margin(
        10,
        15,
        10,
        10
      )
    )
}

# Annotation text for the dosage figures: coefficient, SE, 95% CI, R2, p
dosage_label <- function(fit) {
  ct <- summary(fit)$coefficients["APOE4_Dosage", ]
  ci <- confint(fit)["APOE4_Dosage", ]
  paste0(
    "\u03b2 = ", sprintf("%.3f", ct["Estimate"]),
    " (SE ", sprintf("%.3f", ct["Std. Error"]), ")",
    "\n95% CI ", sprintf("%.3f", ci[1]), " to ", sprintf("%.3f", ci[2]),
    "\nR\u00b2 = ", sprintf("%.3f", summary(fit)$r.squared),
    "\np (unadjusted) = ", format.pval(ct["Pr(>|t|)"], digits = 3)
  )
}

# ------------------------------------------------------------------
# STANDARDIZED Y-AXIS HELPERS
# ------------------------------------------------------------------

scale_y_amyloid <- function() {
  scale_y_continuous(
    breaks = seq(1.2, 2.2, by = 0.1)
  )
}

scale_y_tau <- function() {
  scale_y_continuous(
    breaks = seq(0.8, 1.6, by = 0.1)
  )
}

output_folder <- "APOE_Publication_Results"

if (!dir.exists(output_folder)) {
  dir.create(output_folder)
}

# DATA QUALITY CHECKS
missing_summary <- data %>%
  summarise(
    Missing_Subject_ID = sum(is.na(Subject_ID)),
    Missing_Genotype = sum(is.na(Genotype)),
    Missing_Amyloid = sum(is.na(Amyloid)),
    Missing_Tau = sum(is.na(Tau))
  )

missing_summary

sample_sizes <- data %>%
  count(Genotype) %>%
  rename(
    N = n
  )

sample_sizes

figure_sample_size <- sample_sizes %>%
  ggplot(
    aes(
      x = Genotype,
      y = N,
      fill = Genotype
    )
  ) +
  geom_col(
    width = 0.70,
    colour = "black",
    linewidth = 0.5
  ) +
  geom_text(
    aes(label = N),
    vjust = -0.4,
    size = 4.5,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = genotype_colors
  ) +
  expand_limits(
    y = max(sample_sizes$N) * 1.15
  ) +
  labs(
    title = "Sample Size by APOE Genotype",
    x = "APOE genotype",
    y = "Number of subjects"
  ) +
  theme_publication() +
  theme(
    legend.position = "none"
  )

figure_sample_size

# DESCRIPTIVE STATISTICS
descriptive_statistics <- data %>%
  group_by(Genotype) %>%
  summarise(
    N = n(),
    
    Amyloid_Mean = mean(
      Amyloid,
      na.rm = TRUE
    ),
    
    Amyloid_SD = sd(
      Amyloid,
      na.rm = TRUE
    ),
    
    Amyloid_SE = Amyloid_SD / sqrt(N),
    
    Amyloid_Median = median(
      Amyloid,
      na.rm = TRUE
    ),
    
    Amyloid_IQR = IQR(
      Amyloid,
      na.rm = TRUE
    ),
    
    Amyloid_Min = min(
      Amyloid,
      na.rm = TRUE
    ),
    
    Amyloid_Max = max(
      Amyloid,
      na.rm = TRUE
    ),
    
    Tau_Mean = mean(
      Tau,
      na.rm = TRUE
    ),
    
    Tau_SD = sd(
      Tau,
      na.rm = TRUE
    ),
    
    Tau_SE = Tau_SD / sqrt(N),
    
    Tau_Median = median(
      Tau,
      na.rm = TRUE
    ),
    
    Tau_IQR = IQR(
      Tau,
      na.rm = TRUE
    ),
    
    Tau_Min = min(
      Tau,
      na.rm = TRUE
    ),
    
    Tau_Max = max(
      Tau,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

descriptive_statistics

# DISTRIBUTION FIGURES
figure_amyloid_distribution <- ggplot(
  data,
  aes(
    x = Genotype,
    y = Amyloid,
    fill = Genotype
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.30,
    colour = NA
  ) +
  geom_boxplot(
    width = 0.22,
    alpha = 0.65,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.6
  ) +
  geom_jitter(
    aes(
      colour = Genotype
    ),
    width = jitter_width,
    size = point_size,
    alpha = point_alpha
  ) +
  scale_fill_manual(
    values = genotype_colors
  ) +
  scale_colour_manual(
    values = genotype_colors
  ) +
  scale_y_amyloid() +
  labs(
    title = "Amyloid Burden Across APOE Genotypes",
    x = "APOE genotype",
    y = "Amyloid score"
  ) +
  theme_publication() +
  theme(
    legend.position = "none"
  )

figure_amyloid_distribution

figure_tau_distribution <- ggplot(
  data,
  aes(
    x = Genotype,
    y = Tau,
    fill = Genotype
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.30,
    colour = NA
  ) +
  geom_boxplot(
    width = 0.22,
    alpha = 0.65,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.6
  ) +
  geom_jitter(
    aes(
      colour = Genotype
    ),
    width = jitter_width,
    size = point_size,
    alpha = point_alpha
  ) +
  scale_fill_manual(
    values = genotype_colors
  ) +
  scale_colour_manual(
    values = genotype_colors
  ) +
  scale_y_tau() +
  labs(
    title = "Tau Burden Across APOE Genotypes",
    x = "APOE genotype",
    y = "Tau tangle score"
  ) +
  theme_publication() +
  theme(
    legend.position = "none"
  )

figure_tau_distribution

figure_distributions_combined <-
  figure_amyloid_distribution +
  figure_tau_distribution +
  plot_annotation(
    tag_levels = "A"
  )

figure_distributions_combined

#OUTLIER SCREENING
amyloid_outliers <- data %>%
  group_by(Genotype) %>%
  identify_outliers(Amyloid)

tau_outliers <- data %>%
  group_by(Genotype) %>%
  identify_outliers(Tau)

amyloid_outliers
tau_outliers

# ANOVA
amyloid_anova_model <- aov(
  Amyloid ~ Genotype,
  data = data
)

tau_anova_model <- aov(
  Tau ~ Genotype,
  data = data
)

summary(amyloid_anova_model)
summary(tau_anova_model)

#ANOVA ASSUMPTION CHECKS
# Residual normality
shapiro_amyloid <- shapiro.test(
  residuals(amyloid_anova_model)
)

shapiro_tau <- shapiro.test(
  residuals(tau_anova_model)
)

shapiro_amyloid
shapiro_tau

# Homogeneity of variance
levene_amyloid <- car::leveneTest(
  Amyloid ~ Genotype,
  data = data,
  center = median
)

levene_tau <- car::leveneTest(
  Tau ~ Genotype,
  data = data,
  center = median
)

levene_amyloid
levene_tau

# ONE-WAY ANOVA: AMYLOID

amyloid_anova_results <- data %>%
  anova_test(
    Amyloid ~ Genotype
  )

amyloid_anova_results

tau_anova_results <- data %>%
  anova_test(
    Tau ~ Genotype
  )

tau_anova_results

# CATEGORICAL REGRESSION
# 3/3 IS THE REFERENCE GROUP

amyloid_genotype_model <- lm(
  Amyloid ~ Genotype_Model,
  data = data
)

tau_genotype_model <- lm(
  Tau ~ Genotype_Model,
  data = data
)

summary(amyloid_genotype_model)
summary(tau_genotype_model)

confint(amyloid_genotype_model)
confint(tau_genotype_model)

amyloid_genotype_results <- broom::tidy(
  amyloid_genotype_model,
  conf.int = TRUE
)

tau_genotype_results <- broom::tidy(
  tau_genotype_model,
  conf.int = TRUE
)

amyloid_genotype_results
tau_genotype_results

# CLEAN APOE4 DOSAGE DATASET
apoe4_dosage_data <- data %>%
  filter(
    Genotype %in% c(
      "3/3",
      "3/4",
      "4/4"
    )
  ) %>%
  mutate(
    APOE4_Dosage = case_when(
      Genotype == "3/3" ~ 0,
      Genotype == "3/4" ~ 1,
      Genotype == "4/4" ~ 2,
      TRUE ~ NA_real_
    ),
    
    Genotype_Dosage = factor(
      Genotype,
      levels = c(
        "3/3",
        "3/4",
        "4/4"
      )
    )
  )

table(
  apoe4_dosage_data$Genotype_Dosage
)

#APOE4 DOSAGE REGRESSION: AMYLOID
amyloid_dosage_model <- lm(
  Amyloid ~ APOE4_Dosage,
  data = apoe4_dosage_data
)

summary(amyloid_dosage_model)
confint(amyloid_dosage_model)

amyloid_dosage_results <- broom::tidy(
  amyloid_dosage_model,
  conf.int = TRUE
)

amyloid_dosage_results

effectsize::standardize_parameters(
  amyloid_dosage_model,
  ci = 0.95
)

# APOE4 DOSAGE REGRESSION: TAU

tau_dosage_model <- lm(
  Tau ~ APOE4_Dosage,
  data = apoe4_dosage_data
)

summary(tau_dosage_model)
confint(tau_dosage_model)

tau_dosage_results <- broom::tidy(
  tau_dosage_model,
  conf.int = TRUE
)

tau_dosage_results

effectsize::standardize_parameters(
  tau_dosage_model,
  ci = 0.95
)

amyloid_dosage_summary <- summary(
  amyloid_dosage_model
)

tau_dosage_summary <- summary(
  tau_dosage_model
)

amyloid_beta <- coef(
  amyloid_dosage_model
)["APOE4_Dosage"]

amyloid_p <- coef(
  amyloid_dosage_summary
)[
  "APOE4_Dosage",
  "Pr(>|t|)"
]

amyloid_r2 <- amyloid_dosage_summary$r.squared

tau_beta <- coef(
  tau_dosage_model
)["APOE4_Dosage"]

tau_p <- coef(
  tau_dosage_summary
)[
  "APOE4_Dosage",
  "Pr(>|t|)"
]

tau_r2 <- tau_dosage_summary$r.squared

figure_amyloid_dosage <- ggplot(
  apoe4_dosage_data,
  aes(
    x = APOE4_Dosage,
    y = Amyloid
  )
) +
  geom_jitter(
    aes(
      colour = factor(
        APOE4_Dosage
      )
    ),
    width = 0.08,
    height = 0,
    size = point_size,
    alpha = point_alpha
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    colour = "black",
    fill = "grey75",
    linewidth = 1
  ) +
  scale_colour_manual(
    values = dosage_colors,
    name = "APOE-\u03b54 copies"
  ) +
  scale_x_continuous(
    breaks = c(
      0,
      1,
      2
    ),
    labels = c(
      "0\n(3/3)",
      "1\n(3/4)",
      "2\n(4/4)"
    )
  ) +
  scale_y_amyloid() +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    hjust = 1.1,
    vjust = 1.4,
    label = dosage_label(amyloid_dosage_model),
    size = 4.2
  ) +
  labs(
    title = "APOE-\u03b54 Allele Dosage and Amyloid Burden",
    subtitle = paste(
      "Dose-response analysis includes",
      "3/3, 3/4, and 4/4 genotypes"
    ),
    x = "Number of APOE-\u03b54 alleles",
    y = "Amyloid score"
  ) +
  theme_publication()

figure_amyloid_dosage

figure_tau_dosage <- ggplot(
  apoe4_dosage_data,
  aes(
    x = APOE4_Dosage,
    y = Tau
  )
) +
  geom_jitter(
    aes(
      colour = factor(
        APOE4_Dosage
      )
    ),
    width = 0.08,
    height = 0,
    size = point_size,
    alpha = point_alpha
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    colour = "black",
    fill = "grey75",
    linewidth = 1
  ) +
  scale_colour_manual(
    values = dosage_colors,
    name = "APOE-\u03b54 copies"
  ) +
  scale_x_continuous(
    breaks = c(
      0,
      1,
      2
    ),
    labels = c(
      "0\n(3/3)",
      "1\n(3/4)",
      "2\n(4/4)"
    )
  ) +
  scale_y_tau() +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    hjust = 1.1,
    vjust = 1.4,
    label = dosage_label(tau_dosage_model),
    size = 4.2
  ) +
  labs(
    title = "APOE-\u03b54 Allele Dosage and Tau Burden",
    subtitle = paste(
      "Dose-response analysis includes",
      "3/3, 3/4, and 4/4 genotypes"
    ),
    x = "Number of APOE-\u03b54 alleles",
    y = "Tau tangle score"
  ) +
  theme_publication()

figure_tau_dosage

# Combined dosage figure with matched y-axis tick spacing
figure_dosage_combined <-
  figure_amyloid_dosage +
  figure_tau_dosage +
  plot_annotation(
    tag_levels = "A"
  )

figure_dosage_combined

# 21. TEST LINEAR DOSAGE ASSUMPTION

amyloid_linear_model <- lm(
  Amyloid ~ APOE4_Dosage,
  data = apoe4_dosage_data
)

amyloid_dosage_factor_model <- lm(
  Amyloid ~ factor(APOE4_Dosage),
  data = apoe4_dosage_data
)

anova(
  amyloid_linear_model,
  amyloid_dosage_factor_model
)

tau_linear_model <- lm(
  Tau ~ APOE4_Dosage,
  data = apoe4_dosage_data
)

tau_dosage_factor_model <- lm(
  Tau ~ factor(APOE4_Dosage),
  data = apoe4_dosage_data
)

anova(
  tau_linear_model,
  tau_dosage_factor_model
)

# 22. MANOVA
manova_model <- manova(
  cbind(
    Amyloid,
    Tau
  ) ~ Genotype,
  data = data
)

manova_results <- summary(
  manova_model,
  test = "Pillai"
)

manova_results

genotype_centroids <- data %>%
  group_by(Genotype) %>%
  summarise(
    Mean_Amyloid = mean(
      Amyloid,
      na.rm = TRUE
    ),
    
    Mean_Tau = mean(
      Tau,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )
figure_manova_profile <- ggplot(
  data,
  aes(
    x = Amyloid,
    y = Tau,
    colour = Genotype,
    fill = Genotype
  )
) +
  stat_ellipse(
    geom = "polygon",
    type = "norm",
    level = 0.68,
    alpha = 0.12,
    colour = NA
  ) +
  geom_point(
    size = point_size,
    alpha = point_alpha
  ) +
  geom_point(
    data = genotype_centroids,
    aes(
      x = Mean_Amyloid,
      y = Mean_Tau,
      colour = Genotype
    ),
    inherit.aes = FALSE,
    shape = 4,
    stroke = 2,
    size = 5
  ) +
  scale_colour_manual(
    values = genotype_colors
  ) +
  scale_fill_manual(
    values = genotype_colors
  ) +
  labs(
    title = "Joint Amyloid and Tau Profiles by APOE Genotype",
    subtitle = paste(
      "Crosses indicate genotype centroids;",
      "ellipses show approximately 68% regions"
    ),
    x = "Amyloid score",
    y = "Tau tangle score",
    colour = "APOE genotype",
    fill = "APOE genotype"
  ) +
  theme_publication()

figure_manova_profile

# OVERALL AMYLOID-TAU CORRELATION

overall_pearson <- cor.test(
  data$Amyloid,
  data$Tau,
  method = "pearson"
)

overall_spearman <- cor.test(
  data$Amyloid,
  data$Tau,
  method = "spearman",
  exact = FALSE
)

overall_pearson
overall_spearman

overall_r <- unname(
  overall_pearson$estimate
)

overall_p <- overall_pearson$p.value

figure_overall_correlation <- ggplot(
  data,
  aes(
    x = Amyloid,
    y = Tau
  )
) +
  geom_point(
    aes(
      colour = Genotype
    ),
    size = point_size,
    alpha = point_alpha
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    colour = "black",
    fill = "grey75",
    linewidth = 1
  ) +
  scale_colour_manual(
    values = genotype_colors
  ) +
  annotate(
    "text",
    x = Inf,
    y = -Inf,
    hjust = 1.1,
    vjust = -0.8,
    label = paste0(
      "Pearson r = ",
      round(
        overall_r,
        3
      ),
      "\np = ",
      format.pval(
        overall_p,
        digits = 3
      )
    ),
    size = 4.2
  ) +
  labs(
    title = "Association Between Amyloid and Tau Burden",
    subtitle = "Regression line represents the full sample",
    x = "Amyloid score",
    y = "Tau tangle score",
    colour = "APOE genotype"
  ) +
  theme_publication()

figure_overall_correlation

# Within-genotype correlations (descriptive here; the single multiplicity
# correction across all tests is applied in the reporting block at the end)
genotype_correlations <- data %>%
  group_by(Genotype) %>%
  cor_test(
    Amyloid,
    Tau,
    method = "pearson"
  )

genotype_correlations

figure_genotype_correlations <- ggplot(
  data,
  aes(
    x = Amyloid,
    y = Tau,
    colour = Genotype,
    fill = Genotype
  )
) +
  geom_point(
    size = point_size,
    alpha = point_alpha
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 0.9,
    alpha = 0.15
  ) +
  scale_colour_manual(
    values = genotype_colors
  ) +
  scale_fill_manual(
    values = genotype_colors
  ) +
  labs(
    title = "Amyloid-Tau Associations by APOE Genotype",
    x = "Amyloid score",
    y = "Tau tangle score",
    colour = "APOE genotype",
    fill = "APOE genotype"
  ) +
  theme_publication()

figure_genotype_correlations

figure_genotype_correlations_faceted <- ggplot(
  data,
  aes(
    x = Amyloid,
    y = Tau
  )
) +
  geom_point(
    aes(
      colour = Genotype
    ),
    size = point_size,
    alpha = point_alpha
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    colour = "black",
    fill = "grey75",
    linewidth = 0.9
  ) +
  facet_wrap(
    ~ Genotype
    # scales = "free" removed: with fixed (shared) scales, every
    # genotype panel uses the SAME x-axis range/ticks and the SAME
    # y-axis range/ticks, so tick marks line up at identical values
    # and identical physical spacing across all four panels.
  ) +
  scale_x_continuous(
    breaks = seq(1.2, 2.2, by = 0.2)
  ) +
  scale_y_continuous(
    breaks = seq(0.8, 1.6, by = 0.1)
  ) +
  scale_colour_manual(
    values = genotype_colors
  ) +
  labs(
    title = "Amyloid-Tau Association Within Each APOE Genotype",
    x = "Amyloid score",
    y = "Tau tangle score"
  ) +
  theme_publication() +
  theme(
    legend.position = "none"
  )

figure_genotype_correlations_faceted

# 25. AMYLOID BY GENOTYPE INTERACTION
interaction_model <- lm(
  Tau ~ Amyloid * Genotype_Model,
  data = data
)

summary(interaction_model)

# 28. APOE2 ANALYSIS: 2/3 VS 3/3
# NOTE: in the t-test / Cohen's d output below, R reports FIRST factor
# level MINUS SECOND factor level (here 3/3 minus 2/3). Report the
# direction-labelled table from the reporting block at the end instead.
apoe2_analysis_data <- data %>%
  filter(
    Genotype %in% c(
      "2/3",
      "3/3"
    )
  ) %>%
  mutate(
    APOE2_Group = factor(
      Genotype,
      levels = c(
        "3/3",
        "2/3"
      ),
      labels = c(
        "3/3 control",
        "2/3 APOE2 carrier"
      )
    )
  )
apoe2_amyloid_test <- t.test(
  Amyloid ~ APOE2_Group,
  data = apoe2_analysis_data,
  var.equal = FALSE
)

apoe2_amyloid_effect <- effectsize::cohens_d(
  Amyloid ~ APOE2_Group,
  data = apoe2_analysis_data,
  pooled_sd = FALSE,
  ci = 0.95
)

apoe2_amyloid_test
apoe2_amyloid_effect

apoe2_tau_test <- t.test(
  Tau ~ APOE2_Group,
  data = apoe2_analysis_data,
  var.equal = FALSE
)

apoe2_tau_effect <- effectsize::cohens_d(
  Tau ~ APOE2_Group,
  data = apoe2_analysis_data,
  pooled_sd = FALSE,
  ci = 0.95
)

apoe2_tau_test
apoe2_tau_effect

# APOE4 CARRIER VS 3/3 CONTROL
# NOTE: same direction caveat as above (here non-carrier minus carrier).
carrier_analysis_data <- data %>%
  filter(
    Genotype != "2/3"
  ) %>%
  mutate(
    APOE4_Status = factor(
      if_else(
        Genotype == "3/3",
        "Non-carrier",
        "APOE4 carrier"
      ),
      levels = c(
        "Non-carrier",
        "APOE4 carrier"
      )
    )
  )

carrier_amyloid_test <- t.test(
  Amyloid ~ APOE4_Status,
  data = carrier_analysis_data,
  var.equal = FALSE
)

carrier_amyloid_effect <- effectsize::cohens_d(
  Amyloid ~ APOE4_Status,
  data = carrier_analysis_data,
  pooled_sd = FALSE,
  ci = 0.95
)

carrier_amyloid_test
carrier_amyloid_effect

carrier_tau_test <- t.test(
  Tau ~ APOE4_Status,
  data = carrier_analysis_data,
  var.equal = FALSE
)

carrier_tau_effect <- effectsize::cohens_d(
  Tau ~ APOE4_Status,
  data = carrier_analysis_data,
  pooled_sd = FALSE,
  ci = 0.95
)

carrier_tau_test
carrier_tau_effect

figure_carrier_amyloid <- ggplot(
  carrier_analysis_data,
  aes(
    x = APOE4_Status,
    y = Amyloid,
    fill = APOE4_Status
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.30,
    colour = NA
  ) +
  geom_boxplot(
    width = 0.22,
    alpha = 0.65,
    outlier.shape = NA
  ) +
  geom_jitter(
    aes(
      colour = APOE4_Status
    ),
    width = jitter_width,
    size = point_size,
    alpha = point_alpha
  ) +
  scale_fill_manual(
    values = carrier_colors
  ) +
  scale_colour_manual(
    values = carrier_colors
  ) +
  scale_y_amyloid() +
  labs(
    title = "Amyloid Burden by APOE-\u03b54 Carrier Status",
    subtitle = "The non-carrier reference group contains only 3/3 subjects",
    x = NULL,
    y = "Amyloid score"
  ) +
  theme_publication() +
  theme(
    legend.position = "none"
  )

figure_carrier_amyloid

figure_carrier_tau <- ggplot(
  carrier_analysis_data,
  aes(
    x = APOE4_Status,
    y = Tau,
    fill = APOE4_Status
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.30,
    colour = NA
  ) +
  geom_boxplot(
    width = 0.22,
    alpha = 0.65,
    outlier.shape = NA
  ) +
  geom_jitter(
    aes(
      colour = APOE4_Status
    ),
    width = jitter_width,
    size = point_size,
    alpha = point_alpha
  ) +
  scale_fill_manual(
    values = carrier_colors
  ) +
  scale_colour_manual(
    values = carrier_colors
  ) +
  scale_y_tau() +
  labs(
    title = "Tau Burden by APOE-\u03b54 Carrier Status",
    subtitle = "The non-carrier reference group contains only 3/3 subjects",
    x = NULL,
    y = "Tau tangle score"
  ) +
  theme_publication() +
  theme(
    legend.position = "none"
  )

figure_carrier_tau

# Combined carrier-status figure with matched y-axis tick spacing
figure_carrier_combined <-
  figure_carrier_amyloid +
  figure_carrier_tau +
  plot_annotation(
    tag_levels = "A"
  )

figure_carrier_combined

# ----------------------------------------------------------------------------
# SETTINGS
# ----------------------------------------------------------------------------
CONF_LEVEL        <- 0.95
ALPHA             <- 1 - CONF_LEVEL
CORRECTION_METHOD <- "holm"          # one method, one family, whole paper
OUTCOMES          <- c("Amyloid", "Tau")

# Direction conventions (written into every table row)
DIR_GENO     <- "Difference = genotype minus 3/3 reference"
DIR_DOSE_LIN <- "Slope = change in outcome per +1 APOE4 allele"
DIR_DOSE_CAT <- "Difference = genotype minus 3/3 reference (0 alleles)"
DIR_CARRIER  <- "Difference = APOE4 carrier minus non-carrier"
DIR_APOE2    <- "Difference = 2/3 minus 3/3"
DIR_CORR     <- "r > 0 = higher amyloid goes with higher tau"
DIR_NONE     <- "Omnibus (no direction)"

geno_labels <- c("Genotype_Model2/3" = "2/3 - 3/3 (reference)",
                 "Genotype_Model3/4" = "3/4 - 3/3 (reference)",
                 "Genotype_Model4/4" = "4/4 - 3/3 (reference)")
dosage_cat_labels <- c("Genotype_Dosage3/4" = "3/4 - 3/3 (reference)",
                       "Genotype_Dosage4/4" = "4/4 - 3/3 (reference)")
int_labels <- c(
  "Amyloid"                   = "Tau-amyloid slope in 3/3 (reference)",
  "Amyloid:Genotype_Model2/3" = "Slope difference 2/3 - 3/3",
  "Amyloid:Genotype_Model3/4" = "Slope difference 3/4 - 3/3",
  "Amyloid:Genotype_Model4/4" = "Slope difference 4/4 - 3/3")

# ----------------------------------------------------------------------------
# HELPERS
# ----------------------------------------------------------------------------
coef_table <- function(fit) {
  cf <- summary(fit)$coefficients
  ci <- confint(fit, level = CONF_LEVEL)[rownames(cf), , drop = FALSE]
  data.frame(term = rownames(cf), estimate = cf[, "Estimate"],
             se = cf[, "Std. Error"], df = fit$df.residual,
             ci_lower = ci[, 1], ci_upper = ci[, 2],
             statistic = cf[, "t value"], p_value = cf[, "Pr(>|t|)"],
             row.names = NULL, stringsAsFactors = FALSE)
}

mk <- function(outcome, analysis, estimate_type, contrast, direction, role, n,
               estimate = NA_real_, se = NA_real_, df = NA_real_,
               df_den = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
               statistic = NA_real_, p_value = NA_real_) {
  data.frame(outcome = outcome, analysis = analysis,
             estimate_type = estimate_type, contrast = contrast,
             direction = direction, role = role, n = n,
             estimate = estimate, se = se, df = df, df_den = df_den,
             ci_lower = ci_lower, ci_upper = ci_upper,
             statistic = statistic, p_value = p_value,
             stringsAsFactors = FALSE)
}

lm_rows <- function(outcome, fit, labels, analysis, estimate_type, direction,
                    role = "primary") {
  ct <- coef_table(fit)
  ct <- ct[ct$term %in% names(labels), , drop = FALSE]
  if (nrow(ct) == 0) return(NULL)
  mk(outcome, analysis, estimate_type, unname(labels[ct$term]), direction,
     role, nobs(fit), estimate = ct$estimate, se = ct$se, df = ct$df,
     ci_lower = ct$ci_lower, ci_upper = ct$ci_upper,
     statistic = ct$statistic, p_value = ct$p_value)
}

# F test + partial eta-squared with a TWO-SIDED 95% CI
f_rows <- function(outcome, analysis, contrast, f, df1, df2, p, n,
                   role = "primary") {
  out <- mk(outcome, paste(analysis, "- F test"), "F test", contrast,
            DIR_NONE, role, n, statistic = f, df = df1, df_den = df2,
            p_value = p)
  es <- tryCatch(
    effectsize::F_to_eta2(f, df1, df2, ci = CONF_LEVEL,
                          alternative = "two.sided"),
    error = function(e) NULL)
  if (!is.null(es)) {
    out <- rbind(out,
      mk(outcome, paste(analysis, "- effect size"), "Partial eta squared",
         contrast, DIR_NONE, "effect size", n, estimate = es$Eta2_partial,
         ci_lower = es$CI_low, ci_upper = es$CI_high))
  }
  out
}

# Two-group comparison, direction ALWAYS x minus y (explicit vectors)
two_group_rows <- function(outcome, x, y, analysis, contrast, direction,
                           role = "sensitivity") {
  nn <- length(x) + length(y)
  tt <- t.test(x, y, var.equal = FALSE, conf.level = CONF_LEVEL)
  hg <- effectsize::hedges_g(x, y, pooled_sd = FALSE, ci = CONF_LEVEL)
  rbind(
    mk(outcome, paste(analysis, "- Welch t-test"), "Mean difference",
       contrast, direction, role, nn,
       estimate = mean(x) - mean(y),
       se = sqrt(var(x) / length(x) + var(y) / length(y)),
       df = unname(tt$parameter), ci_lower = tt$conf.int[1],
       ci_upper = tt$conf.int[2], statistic = unname(tt$statistic),
       p_value = tt$p.value),
    mk(outcome, paste(analysis, "- standardized effect"),
       "Hedges g (unpooled SD)", contrast,
       "g > 0 = first-named group higher", "effect size", nn,
       estimate = hg$Hedges_g, ci_lower = hg$CI_low, ci_upper = hg$CI_high))
}

rows <- list()
res_add <- function(x) if (!is.null(x)) rows[[length(rows) + 1L]] <<- x

# ----------------------------------------------------------------------------
# MODELS (one pass per outcome)
# ----------------------------------------------------------------------------
for (outcome in OUTCOMES) {

  # --- genotype model: coefficients vs 3/3 + omnibus ANOVA ---
  fit_g <- lm(reformulate("Genotype_Model", response = outcome), data = data)
  res_add(lm_rows(outcome, fit_g, geno_labels, "Genotype model",
                  "Mean difference", DIR_GENO))
  tab_g <- car::Anova(fit_g, type = 2)
  res_add(f_rows(outcome, "Genotype ANOVA", "Overall genotype effect",
                 tab_g["Genotype_Model", "F value"], tab_g["Genotype_Model", "Df"],
                 tab_g["Residuals", "Df"], tab_g["Genotype_Model", "Pr(>F)"],
                 nobs(fit_g)))

  # --- linear dosage model (3/3, 3/4, 4/4) ---
  fit_lin <- lm(reformulate("APOE4_Dosage", response = outcome),
                data = apoe4_dosage_data)
  res_add(lm_rows(outcome, fit_lin,
                  c(APOE4_Dosage = "Per additional APOE4 allele (0, 1, 2)"),
                  "Linear dosage model", "Slope (per allele)", DIR_DOSE_LIN))

  # --- categorical dosage model (3/3, 3/4, 4/4): included in the corrected
  #     family so that every dosage model has an adjusted p-value ---
  fit_cat <- lm(reformulate("Genotype_Dosage", response = outcome),
                data = apoe4_dosage_data)
  res_add(lm_rows(outcome, fit_cat, dosage_cat_labels,
                  "Categorical dosage model", "Mean difference", DIR_DOSE_CAT))

  # --- linearity check (diagnostic, not a hypothesis test of interest) ---
  an_lin <- anova(fit_lin, fit_cat)
  res_add(mk(outcome, "Linearity of dosage (linear vs categorical)",
             "F test (model comparison)", "Departure from linear dosage",
             DIR_NONE, "diagnostic", nobs(fit_cat),
             statistic = an_lin[2, "F"], df = an_lin[2, "Df"],
             df_den = an_lin[2, "Res.Df"], p_value = an_lin[2, "Pr(>F)"]))

  # --- APOE4 carrier vs 3/3 (2/3 excluded, as in your script) ---
  fit_car <- lm(reformulate("APOE4_Status", response = outcome),
                data = carrier_analysis_data)
  res_add(lm_rows(outcome, fit_car,
                  c("APOE4_StatusAPOE4 carrier" =
                      "APOE4 carrier - 3/3 non-carrier"),
                  "APOE4 carrier model", "Mean difference", DIR_CARRIER))
  xc <- carrier_analysis_data[[outcome]][carrier_analysis_data$APOE4_Status == "APOE4 carrier"]
  yc <- carrier_analysis_data[[outcome]][carrier_analysis_data$APOE4_Status == "Non-carrier"]
  res_add(two_group_rows(outcome, xc, yc, "APOE4 carrier vs 3/3",
                         "APOE4 carrier - 3/3 non-carrier", DIR_CARRIER))

  # --- sensitivity: non-carriers = 3/3 and 2/3 combined ---
  fit_car_all <- lm(reformulate("APOE4_Status_All", response = outcome),
                    data = data)
  res_add(lm_rows(outcome, fit_car_all,
                  c("APOE4_Status_AllAPOE4 carrier" =
                      "APOE4 carrier - non-carrier (3/3 and 2/3 combined)"),
                  "APOE4 carrier model, all non-carriers",
                  "Mean difference", DIR_CARRIER, role = "sensitivity"))

  # --- APOE2 (2/3 vs 3/3): sensitivity, same hypothesis as the genotype
  #     contrast for 2/3 ---
  x2 <- data[[outcome]][data$Genotype == "2/3"]
  y2 <- data[[outcome]][data$Genotype == "3/3"]
  res_add(two_group_rows(outcome, x2, y2, "APOE2 (2/3 vs 3/3)",
                         "2/3 - 3/3", DIR_APOE2))
}

# --- MANOVA (joint amyloid + tau, one omnibus test) ---
mv <- manova_results$stats["Genotype", ]
res_add(mk("Amyloid and Tau (joint)", "MANOVA genotype effect (Pillai)",
           "Pillai trace", "Overall genotype effect", DIR_NONE, "primary",
           nrow(data), estimate = unname(mv["Pillai"]),
           statistic = unname(mv["approx F"]), df = unname(mv["num Df"]),
           df_den = unname(mv["den Df"]), p_value = unname(mv["Pr(>F)"])))

# --- amyloid x genotype interaction on tau ---
fit_red  <- lm(Tau ~ Amyloid + Genotype_Model, data = data)
fit_full <- lm(Tau ~ Amyloid * Genotype_Model, data = data)
an_int <- anova(fit_red, fit_full)
res_add(f_rows("Tau", "Amyloid x genotype interaction",
               "Slope of tau on amyloid differs by genotype",
               an_int[2, "F"], an_int[2, "Df"], an_int[2, "Res.Df"],
               an_int[2, "Pr(>F)"], nobs(fit_full)))
res_add(lm_rows("Tau", fit_full, int_labels,
                "Amyloid x genotype model coefficients",
                "Slope or slope difference",
                "Tau per +1 amyloid; differences = genotype minus 3/3",
                role = "supplementary"))

# --- amyloid-tau correlations: overall, then within each genotype ---
cor_row <- function(label, analysis, x, y, role, method = "pearson") {
  if (method == "pearson") {
    ct <- cor.test(x, y, method = "pearson", conf.level = CONF_LEVEL)
    mk("Amyloid vs Tau", analysis, "Pearson r", label, DIR_CORR, role,
       length(x), estimate = unname(ct$estimate), df = unname(ct$parameter),
       ci_lower = ct$conf.int[1], ci_upper = ct$conf.int[2],
       statistic = unname(ct$statistic), p_value = ct$p.value)
  } else {
    ct <- cor.test(x, y, method = "spearman", exact = FALSE)
    mk("Amyloid vs Tau", analysis, "Spearman rho", label, DIR_CORR, role,
       length(x), estimate = unname(ct$estimate),
       statistic = unname(ct$statistic), p_value = ct$p.value)
  }
}
res_add(cor_row("Whole sample", "Pearson correlation, whole sample",
                data$Amyloid, data$Tau, "primary"))
res_add(cor_row("Whole sample", "Spearman correlation, whole sample",
                data$Amyloid, data$Tau, "sensitivity", method = "spearman"))
for (g in levels(data$Genotype)) {
  keep <- data$Genotype == g
  if (sum(keep) >= 4) {
    res_add(cor_row(paste("Genotype", g),
                    paste("Pearson correlation, genotype", g),
                    data$Amyloid[keep], data$Tau[keep], "primary"))
  }
}

# ----------------------------------------------------------------------------
# ONE CORRECTION ACROSS ALL PRIMARY TESTS
# ----------------------------------------------------------------------------
master  <- do.call(rbind, rows)
primary <- master$role == "primary" & !is.na(master$p_value)
m       <- sum(primary)

master$p_adjusted <- NA_real_
master$p_fdr_bh   <- NA_real_
master$p_adjusted[primary] <- p.adjust(master$p_value[primary],
                                       method = CORRECTION_METHOD)
master$p_fdr_bh[primary]   <- p.adjust(master$p_value[primary], method = "BH")
master$significant_after_correction <- master$p_adjusted < ALPHA

# Bonferroni-adjusted CIs (level 1 - alpha/m) for t-based estimates
can_ci <- primary & !is.na(master$se) & !is.na(master$df) & is.na(master$df_den)
tc <- qt(1 - ALPHA / (2 * m), master$df)
master$ci_lower_bonf <- ifelse(can_ci, master$estimate - tc * master$se, NA_real_)
master$ci_upper_bonf <- ifelse(can_ci, master$estimate + tc * master$se, NA_real_)

# ----------------------------------------------------------------------------
# EXPORT
# ----------------------------------------------------------------------------
write.csv(master, file.path(output_folder, "results_all_models.csv"),
          row.names = FALSE)

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001",
                                                 sprintf("%.3f", p)))
dos <- master[master$analysis %in% c("Linear dosage model",
                                     "Categorical dosage model"), ]
dosage_report <- data.frame(
  Outcome     = dos$outcome,
  Model       = dos$analysis,
  Contrast    = dos$contrast,
  Coefficient = sprintf("%.4f", dos$estimate),
  SE          = sprintf("%.4f", dos$se),
  CI_95       = sprintf("%.4f to %.4f", dos$ci_lower, dos$ci_upper),
  p           = fmt_p(dos$p_value),
  p_adjusted  = fmt_p(dos$p_adjusted),
  Direction   = dos$direction,
  stringsAsFactors = FALSE)
write.csv(dosage_report, file.path(output_folder, "dosage_models_table.csv"),
          row.names = FALSE)

writeLines(c(
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  R.version.string,
  "Random seed: 20261106 (plot jitter only)",
  paste0("Multiplicity: ", CORRECTION_METHOD, " correction over one family of ",
         m, " primary tests (genotype ANOVA and contrasts, linear and ",
         "categorical dosage, APOE4 carrier, MANOVA, interaction, and ",
         "amyloid-tau correlations overall and within genotype, both outcomes)."),
  "Welch t-tests, Spearman, APOE2 (2/3 vs 3/3) and the all-non-carrier model are sensitivity analyses outside the family.",
  paste0("CIs: unadjusted ", 100 * CONF_LEVEL, "% in ci_lower/ci_upper; ",
         "Bonferroni-adjusted in ci_lower_bonf/ci_upper_bonf."),
  "Direction: see the 'contrast' and 'direction' columns."),
  file.path(output_folder, "analysis_notes.txt"))
writeLines(capture.output(sessionInfo()),
           file.path(output_folder, "session_info.txt"))

show <- master
num  <- sapply(show, is.numeric)
show[num] <- lapply(show[num], signif, 4)
print(show[show$role == "primary",
           c("outcome", "analysis", "contrast", "n", "estimate", "se",
             "ci_lower", "ci_upper", "p_value", "p_adjusted")],
      row.names = FALSE)
cat("\nPrimary tests in the correction family:", m, "\n")
print(dosage_report[, c("Outcome", "Model", "Contrast", "Coefficient", "SE",
                        "CI_95", "p")], row.names = FALSE)
