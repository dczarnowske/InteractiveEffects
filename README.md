# InteractiveEffects
 
An R package for estimating linear panel regression models with interactive fixed effects (IFE) in balanced and unbalanced panels. The package implements the IFE estimator of Bai (2009) and extends it to unbalanced panels under conditionally random attrition following Czarnowske and Stammann (2020). Bias correction procedures are provided to account for asymptotic bias due to heteroscedasticity of the idiosyncratic error term and due to predetermined regressors, as well as routines for estimating the number of factors.
 
## References
 
- Bai, J. (2009). Panel data models with interactive fixed effects. Econometrica, 77(4), 1229–1279.
- Czarnowske, D. & Stammann, A. (2020). Inference in unbalanced panel data models with interactive fixed effects. arXiv:2004.03414.
- Moon, H. R., & Weidner, M. (2017). Dynamic linear panel regression models with interactive fixed effects. Econometric Theory, 33(1), 158-195.
 
## Installation
 
The package can be installed from GitHub using the `pak` package:
 
```r
# install.packages("pak")
pak::pak("dczarnowske/InteractiveEffects")
```
 
## Example
 
The following toy example illustrates the main workflow: generating synthetic unbalanced data, estimating an IFE model, and applying bias correction.
 
```r
# Load package
library(InteractiveEffects)

# Generate a synthetic unbalanced panel data set; 20% share of missing observations
df <- synthetic_data(125, 30, 4711, rho = 0.7, psi = 0.2)

# Create a panel data object
pd <- panel_data(df, "id", "time")

# Inspect the panel data object
pd

# Estimate a linear model with interactive fixed effects (r = 1 factor) using default setting
#
# Default setting for unbalanced panels:
#
# - Regularized matrix completion algorithm with debiasing (see Algorithm 2)
# - \nu selected via plug-in approach (see Remark 3)
reg_rd1 <- lm_ie(y ~ y_lag, pd, r = 1)

# Apply bias correction for heteroscedasticity and predetermined regressors
reg_rd1_bc <- bias_correction(reg_rd1, L = 5, xs_het = TRUE, ts_het = TRUE)

# Inspect the debiased results
summary(reg_rd1_bc)

# Re-estimate the model using Algorithm 2 with \nu selected via cross-validation
reg_rd2 <- lm_ie(y ~ y_lag, pd, r = 1, nu = NULL, nu_selection = "cv")
reg_rd2_bc <- bias_correction(reg_rd2, L = 5, xs_het = TRUE, ts_het = TRUE)

# Re-estimate the model using EM matrix completion (see Algorithm 1)
reg_em <- lm_ie(y ~ y_lag, pd, r = 1, nu = 0)
reg_em_bc <- bias_correction(reg_em, L = 5, xs_het = TRUE, ts_het = TRUE)

# Compare with other matrix completion approach
res <- rbind(coef(reg_rd1_bc), coef(reg_rd2_bc), coef(reg_em_bc))
colnames(res) <- "estimate"
rownames(res) <- paste0("rho_", c("pi", "cv", "em"))
res
```
