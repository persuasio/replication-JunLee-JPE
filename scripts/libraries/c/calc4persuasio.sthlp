{smcl}

{title:Title}

{phang}{cmd:calc4persuasio} {hline 2} Calculate persuasion bounds from summary probabilities

{title:Syntax}

{p 8 8 2}{cmd:calc4persuasio} {it:y1} {it:y0} [{it:e1} {it:e0}]

{title:Description}

{pstd}
Reports APR and LPR bounds under the binary-outcome monotone-treatment-response
(MTR) model in Jun and Lee (2023), with the corrections described below.
Inputs are numeric literals or names of numeric scalars in the order
Pr(y=1|z=1), Pr(y=1|z=0), optionally Pr(t=1|z=1), Pr(t=1|z=0).

{pstd}
Supply exactly two or four finite inputs. Require
0 <= {it:y0} <= {it:y1} <= 1 and {it:y0} < 1. With exposures also require
0 <= {it:e0} < {it:e1} <= 1 and {it:y1} - {it:y0} <= {it:e1} - {it:e0}.
The valid boundaries {it:y1}=1, {it:e0}=0 and {it:e1}=1 are allowed.
Define Delta = {it:y1} - {it:y0} and c = {it:e1} - {it:e0}.

{pstd}With all four inputs:

{phang}APR lower endpoint: Delta/(1 - {it:y0}).

{phang}APR upper endpoint:
[min(1, {it:y1} + 1 - {it:e1}) - max(0, {it:y0} - {it:e0})]/
[1 - max(0, {it:y0} - {it:e0})].

{phang}LPR lower endpoint: max(Delta/(1 - {it:y0}), Delta/c).

{phang}For Delta > 0, LPR upper endpoint: Delta/max(Delta, c - {it:y0}).

{phang}For Delta = 0, LPR endpoints are [0,0], meaning zero whenever the local
persuasion rate is well-defined. Definedness is guaranteed when c > {it:y0};
otherwise these summaries do not establish that its conditioning event has
positive probability. APR retains its own interval, not necessarily zero.

{pstd}With only the two outcome inputs:

{phang}For Delta > 0, APR and LPR both have [Delta/(1 - {it:y0}), 1].

{phang}For 0 < {it:y0} = {it:y1} < 1, APR has [0,1]; LPR is zero whenever well-defined.

{phang}For {it:y0} = {it:y1} = 0, APR has [0,1) and LPR is defined and zero
under the strict positive first stage. The returned APR upper value one is the
supremum/closure endpoint, not an attained value.

{title:Remarks}

{pstd}
The local conditioning event is guaranteed to have positive probability when
Delta > 0; with zero effect and known exposures when c > {it:y0}; and with
outcome-only zero probabilities under the strict first stage. Otherwise a
zero-effect local result is conditional on well-definedness, not a claim that
the rate is undefined.

{pstd}
Inputs are checked without clipping, projection or instrument reversal.
Only the comparison of the outcome and exposure differences allows for rounding
(up to 1e-10). Missing values, including extended missings, incomplete
exposure pairs, extra arguments and invalid summaries produce error 198.
These checks do not certify unobserved model assumptions and do not implement
the no-MTR bounds of Theorem 3.

{pstd}
These are summary-input calculations, not an inference procedure. A zero sample
estimate or bootstrap draw does not justify a degenerate confidence interval in
a data-based command.

{title:Examples}

{phang}A local upper endpoint below one:

{p 8 8 2}{cmd:. calc4persuasio .711 .660 .737 0}

{phang}Guaranteed local definedness at zero effect, while APR need not be zero:

{p 8 8 2}{cmd:. calc4persuasio .2 .2 .8 .1}

{phang}A conditional-zero local result:

{p 8 8 2}{cmd:. calc4persuasio .6 .6 .6 .2}

{phang}Outcome-only open APR endpoint:

{p 8 8 2}{cmd:. calc4persuasio 0 0}

{phang}Named scalars retain the same meaning as numeric literals:

{p 8 8 2}{cmd:. scalar y1 = .711}

{p 8 8 2}{cmd:. scalar y0 = .660}

{p 8 8 2}{cmd:. scalar e1 = .737}

{p 8 8 2}{cmd:. scalar e0 = 0}

{p 8 8 2}{cmd:. calc4persuasio y1 y0 e1 e0}

{title:Stored results}

{pstd}{bf:Scalars}

{phang}{cmd:r(apr_lb)}: APR lower endpoint.

{phang}{cmd:r(apr_ub)}: APR upper endpoint or supremum when not attained.

{phang}{cmd:r(lpr_lb)}: LPR lower endpoint, qualified by {cmd:r(lpr_status)}.

{phang}{cmd:r(lpr_ub)}: LPR upper endpoint, qualified by {cmd:r(lpr_status)}.

{phang}{cmd:r(apr_ub_attained)}: 1 if the APR upper endpoint is attained;
0 for outcome-only zero probabilities.

{pstd}{bf:Macros}

{phang}{cmd:r(lpr_status)}: {cmd:defined} if the model and summaries guarantee
well-definedness; {cmd:conditional} for local zero whenever well-defined when
summaries do not guarantee it.

{title:Authors}

{pstd}Sung Jae Jun, Penn State University, <sjun@psu.edu>

{pstd}Sokbae Lee, Columbia University, <sl3841@columbia.edu>

{title:License}

{pstd}GPL-3

{title:References}

{pstd}Sung Jae Jun and Sokbae Lee (2023), Identifying the Effect of Persuasion,
Journal of Political Economy 131(8), 2032-2058,
{browse "https://doi.org/10.1086/724114":doi:10.1086/724114}.
Corrections: {browse "https://github.com/persuasio/corrections-JunLee-JPE"}

{title:Version}

{pstd}0.2.3 December 31, 2026

