# Changes to the replication package

## Updated December 31, 2026

The bundled `persuasio` commands are now version 0.2.3, which corrects dates and
wording only. No results change.

## Updated December 29, 2026

The following changes are relative to the original Harvard Dataverse V1
deposit. All five analysis datasets remain unchanged.

### Local persuasion bounds

The bundled `persuasio` commands implement the corrected upper bound for the
local persuasion rate when outcome and exposure marginals are available
separately. Corresponding help files clarify zero-effect cases, outcome-only
inputs, and input requirements. The bundled commands are version 0.2.2 of the
[Stata package](https://github.com/persuasio/persuasio-stata).

The affected Table 1 local upper bounds change from 100.0 to 66.2 percent for
the Green–Gerber youth-call entry and from 100.0 to 5.5 percent for the Gentzkow
entry. Table 1's script is unchanged and uses the corrected command returns.

Table D1 uses the ratio of weighted integrals in the corrected equation (D7),
retaining the original fitted models and weights. The two reported intervals
are [0.117, 0.819] and [0.375, 0.959].

### Chen and Yang baseline means

In `table2.do`, nine records identified by
`treatment_vpnnl == 1 & info_foreign_website_w1_p == 1` are excluded from the
baseline means for `info_foreign_website_w1_p` and
`info_freq_website_for_w1_p`. The script checks the record count and the
corresponding second-variable pattern. The sample size for each of these
baseline means changes from 490 to 481.

The two affected DK entries in Table 2, column (1), change from 35.5 to 34.8
and from 168.5 to 165.4. The follow-up regressions, first stage, and persuasion
estimators retain their original samples and specifications.

### Gerber Karlan and Bergan standard error

In `table4.do`, the nonbinary calculation takes its standard error from
`multi_lower_bound_avar` rather than `lower_bound_avar`, the covariance for
the binary calculation. The point estimate remains 0.0975; the standard error
changes from 0.0498 to 0.0687, and the lower confidence limit under the existing
procedure changes from 0.0554 to 0.0394. This corrects the number reported in
the empirical paragraph on page 2056 of the article.

Outcome coding, component-specific estimation samples, and the confidence-limit
procedure are unchanged. The README clarifies the retained available-case
samples of 701 and 700 observations.

### APR covariance computation

For `aprub` without covariates, the redundant covariance system is replaced by
the direct scalar sandwich variance for the same point estimator. The point
formula, sample, unit-cluster finite-sample adjustment, and percentile-bootstrap
method are unchanged. The covariate implementation is unchanged. The help file
documents boundary cases and unsupported inputs.

### Execution and documentation

The bundled Stata commands are placed in `scripts/libraries/`, matching the
loader path. The master script and the R figure script accept a package-root
argument, avoiding machine-specific paths. The master also accepts the Table 2
bootstrap count; the original default and random seed are retained. In `tableH1.do`, the
second column label is corrected from "Voting for Unity" to "Voting for OVR";
the estimates are unchanged.

The README gives the complete replication instructions, including the external
table-formatting dependency and separate Table D2 and Figure D1 steps. The
original NTV coding and statistical programs are unchanged.
