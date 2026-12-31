/***

Title
-----

{phang}{cmd:calc4persuasio} {hline 2} Calculate persuasion bounds from summary probabilities

Syntax
------

> {cmd:calc4persuasio} _y1_ _y0_ [_e1_ _e0_]

Description
-----------

__calc4persuasio__ reports bounds on the average persuasion rate (APR) and
local persuasion rate (LPR) under the binary-outcome monotone-treatment-response
(MTR) model in Jun and Lee (2023), with the corrections described below.

Inputs are numeric literals or names of numeric scalars, in the order _y1_,
_y0_, optionally _e1_, _e0_. They denote Pr(y=1|z=1), Pr(y=1|z=0),
Pr(t=1|z=1), and Pr(t=1|z=0). Supply exactly two or four finite inputs.
Require 0 <= _y0_ <= _y1_ <= 1 and _y0_ < 1. With exposure inputs also require
0 <= _e0_ < _e1_ <= 1 and _y1_ - _y0_ <= _e1_ - _e0_.
The valid boundaries _y1_=1, _e0_=0, and _e1_=1 are allowed.

Define Delta = _y1_ - _y0_ and c = _e1_ - _e0_.

With all four inputs:

- APR lower endpoint: Delta/(1 - _y0_).
- APR upper endpoint: {min(1, _y1_ + 1 - _e1_) - max(0, _y0_ - _e0_)}/{1 - max(0, _y0_ - _e0_)}.
- LPR lower endpoint: max{Delta/(1 - _y0_), Delta/c}.
- For Delta > 0, LPR upper endpoint: Delta/max{Delta, c - _y0_}.
- For Delta = 0, LPR endpoints are [0,0], meaning zero whenever the local
  persuasion rate is well-defined. Definedness is guaranteed when c > _y0_;
  otherwise these summaries do not establish that its conditioning event has
  positive probability. APR retains its own interval, not necessarily zero.

With only the two outcome inputs:

- For Delta > 0, APR and LPR both have [Delta/(1 - _y0_), 1].
- For 0 < _y0_ = _y1_ < 1, APR has [0,1]; LPR is zero whenever well-defined.
- For _y0_ = _y1_ = 0, APR has [0,1) and LPR is defined and zero under the
  model's strict positive first stage. The returned APR upper value one is the
  supremum/closure endpoint, not an attained value.

Remarks
-------

The local conditioning event is guaranteed to have positive probability when
Delta > 0; with zero effect and known exposures when c > _y0_; and with
outcome-only zero probabilities under the strict first stage. Otherwise a
zero-effect local result is conditional on well-definedness, not a claim that
the rate is undefined.

Inputs are checked without clipping, projection or instrument reversal.
Only the comparison of the outcome and exposure differences allows for rounding
(up to 1e-10). Missing values, including extended missings, incomplete
exposure pairs, extra arguments and invalid summaries produce error 198.
These checks do not certify unobserved model assumptions and do not implement
the no-MTR bounds of Theorem 3.

These are summary-input calculations, not an inference procedure. A zero
sample estimate or bootstrap draw does not justify a degenerate confidence
interval in a data-based command.

Examples
--------

A corrected local upper endpoint below one:

        . calc4persuasio .711 .660 .737 0

A zero local effect with guaranteed definedness, while APR need not be zero:

        . calc4persuasio .2 .2 .8 .1

A conditional-zero local result:

        . calc4persuasio .6 .6 .6 .2

The outcome-only open APR endpoint:

        . calc4persuasio 0 0

Named scalars retain the same meaning as numeric literals:

        . scalar y1 = .711
        . scalar y0 = .660
        . scalar e1 = .737
        . scalar e0 = 0
        . calc4persuasio y1 y0 e1 e0

Stored results
--------------

### Scalars

> __r(apr_lb)__: APR lower endpoint
> __r(apr_ub)__: APR upper endpoint or supremum when not attained
> __r(lpr_lb)__: LPR lower endpoint, qualified by r(lpr_status)
> __r(lpr_ub)__: LPR upper endpoint, qualified by r(lpr_status)
> __r(apr_ub_attained)__: 1 if the APR upper endpoint is attained; 0 for outcome-only zero probabilities

### Macros

> __r(lpr_status)__: "defined" if the model and summaries guarantee well-definedness; "conditional" for local zero whenever well-defined when summaries do not guarantee it

Authors
-------

Sung Jae Jun, Penn State University, <sjun@psu.edu>

Sokbae Lee, Columbia University, <sl3841@columbia.edu>

License
-------

GPL-3

References
----------

Sung Jae Jun and Sokbae Lee (2023),
Identifying the Effect of Persuasion,
Journal of Political Economy 131(8), 2032-2058,
[doi:10.1086/724114](https://doi.org/10.1086/724114).
Corrections: [https://github.com/persuasio/corrections-JunLee-JPE](https://github.com/persuasio/corrections-JunLee-JPE)

Version
-------

0.2.3 December 31, 2026

***/
capture program drop calc4persuasio
program calc4persuasio, rclass
    version 16.1
    return clear
    local nargs : word count `0'
    if !inlist(`nargs', 2, 4) {
        display as error "Supply exactly two outcomes or two outcomes and two exposure rates."
        exit 198
    }

    tempname p1 p0 e1 e0 value delta c lb ub llb lub
    local destinations "`p1' `p0' `e1' `e0'"
    forvalues j = 1/`nargs' {
        local input : word `j' of `0'
        local destination : word `j' of `destinations'
        capture confirm number `input'
        if !_rc {
            capture scalar `value' = (`input') + 0
        }
        else {
            capture confirm scalar `input'
            if _rc {
                display as error "Input `j' must be a numeric literal or numeric scalar name."
                exit 198
            }
            * Explicit scalar() avoids ambiguity with a variable of the same name.
            capture scalar `value' = scalar(`input') + 0
        }
        if _rc {
            display as error "Input `j' must be numeric."
            exit 198
        }
        if missing(`value') {
            display as error "Input `j' must be finite and nonmissing."
            exit 198
        }
        scalar `destination' = `value'
    }

    if `p0' < 0 | `p0' >= 1 | `p1' < `p0' | `p1' > 1 {
        display as error "Require 0 <= y0 <= y1 <= 1 and y0 < 1 under MTR."
        exit 198
    }
    scalar `delta' = `p1' - `p0'
    if `nargs' == 4 {
        if `e0' < 0 | `e1' > 1 | `e0' >= `e1' {
            display as error "Require 0 <= e0 < e1 <= 1."
            exit 198
        }
        scalar `c' = `e1' - `e0'
        * Allow for floating-point rounding when the two differences are equal.
        if `delta' > `c' + 1e-10 {
            display as error "The outcome difference must not exceed the exposure difference under MTR."
            exit 198
        }
        scalar `c' = max(`c', `delta')
    }

    scalar `lb' = `delta' / (1 - `p0')
    scalar `ub' = 1
    scalar `llb' = `lb'
    scalar `lub' = 1
    local lpr_status "defined"
    local apr_ub_attained = 1

    if `nargs' == 4 {
        * Preserve the existing APR formula.
        scalar `ub' = (min(1, `p1' + 1 - `e1') - max(0, `p0' - `e0')) ///
            / (1 - max(0, `p0' - `e0'))
        scalar `llb' = max(`lb', `delta' / `c')
        if `delta' > 0 {
            scalar `lub' = `delta' / max(`delta', `c' - `p0')
        }
        else {
            scalar `llb' = 0
            scalar `lub' = 0
            if `c' <= `p0' local lpr_status "conditional"
        }
    }
    else if `delta' == 0 {
        scalar `llb' = 0
        scalar `lub' = 0
        if `p0' > 0 local lpr_status "conditional"
        else local apr_ub_attained = 0
    }

    display as text " "
    display as text "{hline 62}"
    display as text "{bf:calc4persuasio:} Persuasion bounds from summary probabilities"
    display as text "{hline 25}{c TT}{hline 37}"
    display as text %24s "Parameter" " {c |}" ///
        _col(26) " Lower Bound " _col(45) " Upper Bound "
    display as text "{hline 25}{c +}{hline 37}"
    display as text %24s "Average Persuasion Rate" " {c |}" ///
        as result _col(28) %8.0g `lb' _col(47) %8.0g `ub'
    display as text %24s "Local Persuasion Rate" " {c |}" ///
        as result _col(28) %8.0g `llb' _col(47) %8.0g `lub'
    display as text "{hline 25}{c BT}{hline 37}"
    if `nargs' == 2 {
        display as text "Note: Exposure rates are not supplied; the model assumes a strict positive first stage."
    }
    if `delta' == 0 {
        display as text "Note: The local persuasion rate is zero whenever it is well-defined."
    }
    if "`lpr_status'" == "conditional" {
        display as text "Note: These summaries do not guarantee local well-definedness."
    }
    else {
        display as text "Note: The model and these summaries guarantee local well-definedness."
    }
    if !`apr_ub_attained' {
        display as text "Note: APR identified set is [0,1); upper value 1 is a supremum, not attained."
    }
    display as text " "

    return scalar apr_lb = `lb'
    return scalar apr_ub = `ub'
    return scalar lpr_lb = `llb'
    return scalar lpr_ub = `lub'
    return scalar apr_ub_attained = `apr_ub_attained'
    return local lpr_status "`lpr_status'"
end
