# Emma-Zheng-APOE-SUVR-paper-code-availability
Original scripts run prior to manuscript edits are in the "machine_learning" and "association_analyses" files. Scripts made with adjustments following request of reviewer are appended with "(reviewer1)". 
- association_analysis: runs ANOVA, MANOVA, Shapiro-Wilk test, Levene's test, linear regression, nested model comparison, Spearman's correlation, Welch's t-tests, and Cohen's d.
- machine_learning: runs multinomial logistic regression, linear discriminant analysis, support vector machine, and random forest.
# Reviewer request scripts
- merge_amyloid_tau_apoe(reviewer1): merges four data sets (UC Berkeley amyloid, tau, APOE genotype, and participant information) by patient ID and excludes participants not included in all 4 of these sets.
- merge_amyloid_tau_apoe_demographics(reviewer1): creates a spreadsheet used exclusively in the "apoe_adjusted_analysis", which adjusts tests for covariates. This test adds the covariates for sex, age, and education.
- merge_wm_hypointensities(reviewer1): also creates a spreadsheet used exclusively in the "apoe_adjusted_analysis"; appends scan date and ratio between white volume hypointensity and cerebral white matter volume.
- apoe_analysis_complete(reviewer1): edited version of "association_analyses" following manuscript review 1.
- apoe_adjusted_analysis(reviewer1): version of "apoe_analysis_complete" that accounts for covariates.
- apoe_ml_nested_cv(reviewer1): edited version of "machine_learning" following manuscript review 2.
- apoe_ml_kappa_addon(reviewer1): add-on to "apoe_ml_nested_cv" that computes kappa values.
