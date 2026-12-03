## Update package
Maintenance release (2.3.2):
* Imports nobars() and findbars() from reformulas instead of the deprecated lme4 re-exports.
* Removes the MuMIn and multcomp dependencies (AICc is now computed internally). This also
  fixes a conflict that caused car::Anova() to fail on nlme models after piecewiseSEM was loaded.
* Fixes several bugs in coefs(), tests of directed separation and LLchisq() (standardized
  coefficients with categorical predictors, factor and cbind() binomial responses,
  models without a log-likelihood).
  
## R CMD check results
There were no ERRORS or WARNINGS.

There were no NOTES.

## Notes
Fixed leading zero in version number

## Test environments
* local: Windows 11 install, R 4.6.2
* win-builder: R-devel