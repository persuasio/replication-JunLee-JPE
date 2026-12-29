# Replication files for Identifying the Effect of Persuasion

Sung Jae Jun and Sokbae Lee. 2023. "Identifying the Effect of Persuasion."
*Journal of Political Economy* 131 (8): 2032–2058.

Updated December 29, 2026.

## Overview

This package contains the data and programs for the empirical applications in
the article and its online appendix. It incorporates the
[corrections to Jun and Lee (2023)](https://github.com/persuasio/corrections-JunLee-JPE);
the changes are listed in [CHANGELOG.md](CHANGELOG.md).

The original replication data were deposited as Jun, Sung Jae, and Sokbae Lee
(2022), "Replication Data for: Identifying the Effect of Persuasion," Harvard
Dataverse, [doi:10.7910/DVN/YUHGD5](https://doi.org/10.7910/DVN/YUHGD5), V1.
The original files are also available as
[release v1.0](https://github.com/persuasio/replication-JunLee-JPE/releases/tag/v1.0).

## Replication folder structure

The following diagram summarizes the organization of the replication files.

```
replication-JunLee-JPE          # Replication files for Jun and Lee (2023)
    ├── data                    #   Datasets
    |   ├── ChenYang2019                        #   Chen and Yang (2019)
    |   ├── DellaVignaKaplan2007                #   DellaVigna and Kaplan (2007)
    |   ├── DellaVignaListMalmendier2012        #   DellaVigna, List, and Malmendier (2012)
    |   ├── EnikolopovPetrovaZhuravskaya2011    #   Enikolopov, Petrova, and Zhuravskaya (2011)
    |   └── GerberKarlanBergan2009              #   Gerber, Karlan, and Bergan (2009)
    ├── scripts                 #   Replication scripts
    |   ├── libraries           #       Stata module "persuasio" (version 0.2.2)
    |   ├── logs                #       Stata log files (created by run.do)
    |   ├── table1.do           #       Make Table 1
    |   ├── table2.do           #       Make Table 2
    |   ├── table3.do           #       Make Tables 3a and 3b
    |   ├── table4.do           #       Make Table 4
    |   ├── tableD1.do          #       Make Table D1
    |   ├── tableD2.do          #       Make Table D2 (run separately)
    |   ├── figureD1input.do    #       Prepare input for Figure D1
    |   ├── figureD1.R          #       Make Figure D1 (run separately)
    |   ├── tableE1.do          #       Make Table E1
    |   ├── tableE2.do          #       Make Table E2
    |   ├── tableH1.do          #       Make Table H1
    |   └── CY19_data.do        #       Prepare input for Table 2 (already done)
    ├── results                 #   Tables and Figure D1 (created by run.do)
    ├── run.do                  #   Master script
    ├── CHANGELOG.md            #   Changes from the original version
    └── LICENSE                 #   License
```

`ChenYang2019.dta` was created by `scripts/CY19_data.do` from the replication
files of [Chen and Yang (2019)](https://www.aeaweb.org/articles?id=10.1257/aer.20171765).
It is included here, so this step does not need to be repeated.

## Software, memory, and runtime requirements

The Stata analysis requires Stata 16 or higher. The `persuasio` commands
([version 0.2.2](https://github.com/persuasio/persuasio-stata/releases/tag/v0.2.2)) and
their help files are included in `scripts/libraries/` and are loaded by
`run.do`. Table generation also requires `frmttable`, distributed with the
external Stata module `outreg`. If it is not installed, run:

```stata
ssc install outreg
```

Figure D1 requires R and the `readxl` package. If needed, install `readxl`
in R before running the figure script:

```r
install.packages("readxl")
```

The software environment used for package preparation is Stata/MP 16.1,
`outreg` 4.32 (`frmttable` 1.32), R 4.5.2, and `readxl` 1.6.0.
The programs do not install dependencies automatically.

The original runtime benchmark for the Stata workflow is approximately three
hours on an iMac (M1, 2021) with 10,000 bootstrap repetitions. Memory requirements
are modest; runtime varies with hardware and software.

## Instructions

First, [download this repository](https://github.com/persuasio/replication-JunLee-JPE/archive/main.zip),
extract it, and set Stata's working directory to the package root (the folder
that contains `run.do`).
To use the paper's specification of 10,000 bootstrap repetitions for Table 2,
run:

```stata
do run.do "." 10000
```

The first argument specifies the package root, and the second specifies the
number of bootstrap repetitions for Table 2. An absolute path may be supplied
as the first argument. The random seed is `987975`. If the second argument is
omitted, only 10 repetitions are used, which is suitable only for checking that
the programs run.

The master script generates Tables 1, 2, 3a, 3b, 4, D1, E1, E2, and H1, together
with the input for Figure D1. Table D2 is generated separately. After the
master finishes, run the following in the same Stata session:

```stata
do "$Persuasion/scripts/tableD2.do"
```

To generate Figure D1, run the following from a terminal with its working
directory set to the package root:

```sh
Rscript --vanilla scripts/figureD1.R .
```

## Outputs

Generated files are written to `results/`; the master Stata log is written to
`scripts/logs/`. These directories are created by `run.do`.

| Exhibit | Program in `scripts/` | Output in `results/` |
|---|---|---|
| Table 1 | `table1.do` | `table1.tex` |
| Table 2 | `table2.do` | `table2.tex` |
| Tables 3a and 3b | `table3.do` | `table3a.tex`, `table3b.tex` |
| Table 4 | `table4.do` | `table4.tex` |
| Table D1 | `tableD1.do` | `tableD1.tex` |
| Table D2 | `tableD2.do` | `tableD2.tex`, `tableD2.xlsx` |
| Figure D1 input | `figureD1input.do` | `figureD1input.tex`, `figureD1input.xlsx` |
| Figure D1 | `figureD1.R` | `figureD1.pdf` |
| Table E1 | `tableE1.do` | `tableE1.tex` |
| Table E2 | `tableE2.do` | `tableE2.tex` |
| Table H1 | `tableH1.do` | `tableH1.tex` |

## GKB estimation samples

In `table4.do`, each component probability is estimated using observations
with nonmissing values of the variables required for that regression. The
target-outcome regression uses 701 observations (415 control and 286 treatment),
whereas the outside-option regression uses 700 (414 control and 286 treatment).
One control observation has `voteddem_all = 0` and missing self-reported turnout,
`voted`. It contributes to the target-outcome regression but not to the
outside-option regression. No turnout value is imputed and no common-sample
restriction is imposed. The regressions are combined using `suest` with
unit-level clustered covariance; `nlcom` uses that joint covariance for the
delta-method calculation.

## Acknowledgment

The organization of the replication files follows the
[Illinois Workplace Wellness Study public-use data repository](https://github.com/reifjulian/illinois-wellness-data).
