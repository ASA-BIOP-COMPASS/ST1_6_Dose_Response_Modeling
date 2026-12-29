# Method reference

Full methodological overview for *Dose-Response Modeling in Early Phase Dose-Ranging Trials: One-Step and Two-Step Approaches*. The [README](../README.md) gives a short summary; this document gives the details.

**Contents:** [Dose-response models](#dose-response-models) · [Handling model uncertainty](#handling-model-uncertainty) · [Adding the time dimension](#adding-the-time-dimension) · [Choosing between one-step and two-step](#choosing-between-one-step-and-two-step) · [Design considerations](#design-considerations) · [From curve to dose decision](#from-curve-to-dose-decision) · [References](#references)

## Dose-response models

Let $\mu(d)$ denote the mean response at dose $d$, with placebo at $d = 0$. Commonly used parametric models, in the parameterizations of `DoseFinding`, are:

| Model | $\mu(d)$ | Parameters | Shape |
|---|---|---|---|
| Linear | $E_0 + \delta d$ | 2 | Constant slope |
| Emax | $E_0 + E_{\max}\, d / (ED_{50} + d)$ | 3 | Monotone, saturating |
| Sigmoid Emax | $E_0 + E_{\max}\, d^h / (ED_{50}^h + d^h)$ | 4 | Monotone, steeper or flatter than Emax |
| Exponential | $E_0 + E_1 \{\exp(d/\delta) - 1\}$ | 3 | Convex, effect concentrated at high doses |
| Logistic | $E_0 + E_{\max} / [1 + \exp\{(ED_{50} - d)/\delta\}]$ | 4 | Monotone, S-shaped |
| Quadratic | $E_0 + \beta_1 d + \beta_2 d^2$ | 3 | Allows a downturn |
| Beta | $E_0 + E_{\max}\, B(\delta_1, \delta_2)\, (d/s)^{\delta_1} (1 - d/s)^{\delta_2}$ | 4 (scale $s$ fixed) | Umbrella-shaped |

Here $E_0$ is the placebo response, $E_{\max}$ the maximum effect over placebo (approached asymptotically in the Emax and sigmoid Emax models), and $ED_{50}$ the dose giving half of $E_{\max}$; the remaining parameters control the shape of the curve. In the logistic model, $E_0$ is the lower asymptote rather than the response at $d = 0$.

A fitted curve gives the quantities needed for dose selection: the effect over placebo at any dose within the studied range, and the target dose that achieves a clinically relevant effect $\Delta$ over placebo. Extrapolation beyond the highest dose studied is generally not supported by the data. Nonlinear parameters such as $ED_{50}$ are usually estimated within bounds; these should be the same across fitting, selection, and averaging, and an estimate that sits on a bound signals weak identifiability.

## Handling model uncertainty

The true shape is unknown at the design stage, and models that fit the observed means similarly well can still give quite different target-dose estimates. The candidate set should reflect pharmacology: when a monotone dose-response is expected, non-monotone shapes such as the quadratic or beta model invite spurious downturns at high doses. Three broad strategies are used.

**MCP-Mod.** At the design stage, a set of candidate shapes is specified, each with guesstimates of its nonlinear parameters. The MCP step tests for a dose-response signal with a multiple contrast test built from the optimal contrasts for the candidate shapes, controlling the family-wise error rate. The Mod step then fits the candidate models with significant contrasts and either selects one or averages over them to estimate the curve and target doses (Bretz et al., 2005).

**Model selection versus averaging.** Selecting a single model by an information criterion yields one easily communicated curve, but it ignores the uncertainty of the selection, so intervals tend to under-cover. Averaging combines the candidate fits with weights derived from the criterion, for example $w_m \propto \exp(-\text{AIC}_m/2)$. In a large simulation study of Phase 2 settings, Schorning et al. (2016) found that model averaging outperformed model selection consistently across designs, sample sizes, and true models. The gains were modest for the dose-response curve and larger for the target dose.

**Bayesian model averaging.** Each candidate model is fitted with priors on its parameters, and the fits are combined using posterior model probabilities. The result is a full posterior distribution for derived quantities, such as effects over placebo, target-dose ranges, and predictions for future trials, without hypothesis testing or multiplicity adjustment (Gould, 2019). The `dreamer` package implements this approach.

## Adding the time dimension

Dose-ranging trials usually record the endpoint at several visits $t_1, \ldots, t_J$, while dose selection rests on the response at a target time point $t^{\ast}$, typically the end of treatment or a time point relevant for Phase 3.

### One-step: longitudinal dose-response models

A one-step model describes the mean response as a joint function of dose and time and fits it to all observations from all participants. A common structure is separable:

$$
\mu(d, t) = \alpha + g(d)\, h(t), \qquad h(t^{\ast}) = 1,
$$

where $g$ is one of the dose-response models above, so that $g(d)$ is the dose-response at the target time, and $h$ describes the time course, for example linear or an exponential approach to a plateau. Payne, Ray and Thomann (2024) proposed a class of such models for Bayesian model averaging over both dose-response and time-course shapes, including a time-course model for non-monotone profiles; these are implemented in `dreamer`. When doses are reached through preplanned titration, the time course also depends on the titration schedule, and Qu et al. (2019) proposed a parametric model for that setting.

When the separable structure holds, a one-step model borrows information across visits and doses: participants who have not yet reached $t^{\ast}$ still inform $g$ through $h$. This is most valuable at interim analyses and whenever follow-up is incomplete. The cost is a stronger assumption. Separability implies that every dose follows the same time course up to a scale factor, and that the dose-response shape is the same at every visit. It fails, for example, when higher doses take longer to reach their plateau, and it can be checked by comparing the fitted trajectories with unstructured per-dose, per-visit means. The candidate set also grows, because every combination of a dose-response shape and a time-course shape is a separate model.

### Two-step: per-dose estimates, then dose-response

The two-step approach (Rettiganti, 2025) handles the two dimensions separately.

**Step 1** fits a model with dose as a categorical factor, such as an MMRM with separate means for each dose and visit, and returns the per-dose mean responses at $t^{\ast}$, $\hat{\boldsymbol\mu} = (\hat\mu_1, \ldots, \hat\mu_K)'$ with placebo included, together with their covariance matrix $\hat{\mathbf S}$. The estimand (ICH E9(R1)), intercurrent events, covariates, and missing data are all handled here with standard methods.

**Step 2** fits the dose-response models to $(\hat{\boldsymbol\mu}, \hat{\mathbf S})$ alone, either by generalized least squares,

$$
\hat\Psi(\boldsymbol\theta) = \big(\hat{\boldsymbol\mu} - \mathbf f(\mathbf d, \boldsymbol\theta)\big)'\, \hat{\mathbf S}^{-1}\, \big(\hat{\boldsymbol\mu} - \mathbf f(\mathbf d, \boldsymbol\theta)\big),
$$

or by Bayesian methods using the same summary. Bayesian software that accepts summary data may use only the per-dose variances; when the off-diagonal elements of $\hat{\mathbf S}$ are not negligible, the analysis should state how they are handled. Any of the model-uncertainty strategies above applies unchanged, with candidate models compared by $\text{gAIC} = \hat\Psi(\hat{\boldsymbol\theta}) + 2\dim(\boldsymbol\theta)$ or by posterior model probabilities.

Pinheiro et al. (2014) provide the theoretical basis for Step 2. If $\hat{\boldsymbol\mu}$ is asymptotically normal, the GLS estimator is consistent and asymptotically normal. For normal homoscedastic data it equals the maximum likelihood estimate of the same dose-response model fitted to individual-level data at $t^{\ast}$, and for generalized linear models the two have the same large-sample variance. This equivalence is with a dose-response fit at a single time point, not with a one-step longitudinal model. In small samples, asymptotic intervals for nonlinear models can under-cover, and a parametric bootstrap that resamples from $N(\hat{\boldsymbol\mu}, \hat{\mathbf S})$ and refits Step 2 is a practical alternative.

The choice of Step 1 model depends on the endpoint and on where $t^{\ast}$ lies relative to the observed follow-up:

| Situation | Step 1 approach | What to watch |
|---|---|---|
| Continuous endpoint that plateaus within follow-up | MMRM or ANCOVA at the target visit | Shared covariate effects correlate the per-dose estimates slightly; use the full $\hat{\mathbf S}$ |
| $t^{\ast}$ beyond the observed follow-up | Parametric longitudinal model, predicting at $t^{\ast}$ | The extrapolation is a model assumption, and its uncertainty must enter $\hat{\mathbf S}$ |
| Preplanned dose titration | Longitudinal model that encodes the titration schedule | Per-dose estimates are no longer close to independent |
| Binary, count, or time-to-event endpoint | GLM or GLMM, negative binomial, or Cox model | Fit Step 2 on the link scale; a Cox model gives placebo-adjusted estimates |

With a Bayesian Step 1, the mean and covariance of the posterior draws take the place of $(\hat{\boldsymbol\mu}, \hat{\mathbf S})$.

## Choosing between one-step and two-step

| | One-step | Two-step |
|---|---|---|
| Assumption about time | Dose and time modeled jointly, usually separable | None in Step 1 unless extrapolating; the dose-response is modeled at $t^{\ast}$ only |
| Incomplete follow-up | Informs the dose-response through the time-course model | MMRM uses all visits through within-participant correlation, under its missing-data assumption |
| Efficiency | Higher when the joint model is correct | Somewhat lower when the joint model is correct; more robust when it is not |
| Estimand and intercurrent events | Must be built into the longitudinal model | Handled in Step 1 with standard methods |
| Model uncertainty | Dose-response × time-course combinations | Dose-response shapes only |
| Computation | Nonlinear mixed models or MCMC on individual data | Step 2 works on $K$ numbers, cheap enough for simulation |

Neither approach dominates. The two-step approach is a robust choice when the time course may differ across doses, as with titration or delayed onset at higher doses, when intercurrent events must be handled under a specific estimand strategy, or when the analysis has to be repeated many times, as in trial simulation and probability-of-success calculations. One-step models are attractive when separability is supported by prior data or pharmacology, at interim analyses with many incomplete participants, or when the response must be projected beyond follow-up through a well-supported time-course model.

## Design considerations

How well the dose-response can be estimated is largely settled at the design stage.

- **Dose range and spacing.** The data support the curve only over the range studied. A wide range, from doses with little effect up to the expected plateau, with roughly log-spaced doses, helps distinguish candidate shapes and locate the target dose.
- **Number of doses and allocation.** The EMA qualification opinion calls for at least four distinct doses, including placebo, for the modeling step (CHMP, 2014), and each candidate model needs fewer parameters than there are dose levels. Allocation can be optimized for a chosen criterion, such as the precision of the target-dose estimate (TD-optimality) or of the model parameters overall (D-optimality). Such designs are locally optimal: they depend on the guesstimated parameters and, taken literally, tend to concentrate participants on a few doses (for TD-optimality, placebo and doses near the expected target dose), which leaves little information for checking the model. In practice the criterion is averaged over the candidate models with prior weights, combined with other criteria, or constrained to a minimum allocation per arm, and the result is used as a guide rather than a recipe; `DoseFinding` provides functions for this.
- **Sample size.** A common approach is to compute the power of the MCP step under each candidate shape and choose the sample size so that the smallest of these powers meets the target, which protects against not knowing the shape. Detecting a dose-response signal, however, usually requires considerably fewer participants than estimating the target dose precisely, so a trial sized for MCP power may still give a wide interval for the target dose. The final sample size therefore often reflects other considerations as well, such as the precision of effects at the doses likely to be carried forward, the probability of a correct dose-selection decision assessed by simulation, safety exposure, and dropout. All of these calculations depend on the assumed effect size and variability.
- **Visit schedule and follow-up.** For longitudinal endpoints, the length of follow-up relative to $t^{\ast}$ determines whether extrapolation will be needed, and the visit schedule determines how well the time course, and for one-step models separability, can be assessed.

## From curve to dose decision

A fitted curve is an input to the dose decision, not the decision itself.

- **Target doses are uncertain.** Target-dose estimates are often much less precise than the curve itself, particularly where the curve is flat. Report intervals for target doses, for example by bootstrap, as well as for the effect at each candidate dose.
- **State the decision rule on the curve.** Criteria can be written directly in terms of the fitted relationship, for example the lowest dose with $\Pr\{\mu(d) - \mu(0) > \Delta \mid \text{data}\}$ above a pre-specified threshold. Bayesian analyses give such probabilities directly.

## References

- Bornkamp B, Pinheiro J, Bretz F, Sandig L, Thomas M, Sabanés Bové D. *DoseFinding: Planning and Analyzing Dose Finding Experiments*. R package. https://doi.org/10.32614/CRAN.package.DoseFinding
- Bretz F, Pinheiro JC, Branson M (2005). Combining multiple comparisons and modeling techniques in dose-response studies. *Biometrics*, 61(3), 738–748. https://doi.org/10.1111/j.1541-0420.2005.00344.x
- CHMP, European Medicines Agency (2014). *Qualification opinion of MCP-Mod as an efficient statistical methodology for model-based design and analysis of Phase II dose finding studies under model uncertainty*. EMA/CHMP/SAWP/757052/2013.
- Gould AL (2019). BMA-Mod: A Bayesian model averaging strategy for determining dose-response relationships in the presence of model uncertainty. *Biometrical Journal*, 61(5), 1141–1159. https://doi.org/10.1002/bimj.201700211
- ICH (1994). *E4 Dose-Response Information to Support Drug Registration*. International Council for Harmonisation.
- ICH (2019). *E9(R1) Addendum on Estimands and Sensitivity Analysis in Clinical Trials to the Guideline on Statistical Principles for Clinical Trials*. International Council for Harmonisation.
- Payne RD. *dreamer: Dose Response Models for Bayesian Model Averaging*. R package. https://CRAN.R-project.org/package=dreamer
- Payne RD, Ray P, Thomann MA (2024). Bayesian model averaging of longitudinal dose-response models. *Journal of Biopharmaceutical Statistics*, 34(3), 349–365. https://doi.org/10.1080/10543406.2023.2292214
- Pinheiro J, Bornkamp B, Glimm E, Bretz F (2014). Model-based dose finding under model uncertainty using general parametric models. *Statistics in Medicine*, 33(10), 1646–1661. https://doi.org/10.1002/sim.6052
- Qu Y, Liu Z, Fu H, Sethuraman S, Kulkarni PM (2019). Modeling the impact of preplanned dose titration on delayed response. *Journal of Biopharmaceutical Statistics*, 29(2), 287–305. https://doi.org/10.1080/10543406.2018.1535499
- Rettiganti M (2025). Implementing a two-step approach for dose response modeling in early phase clinical trials. 48th Annual Midwest Biopharmaceutical Statistics Workshop (MBSW), Carmel, IN, May 20, 2025.
- Schorning K, Bornkamp B, Bretz F, Dette H (2016). Model selection versus model averaging in dose finding studies. *Statistics in Medicine*, 35(22), 4021–4040. https://doi.org/10.1002/sim.6991
- US Food and Drug Administration (2016). *Fit-for-purpose determination for MCP-Mod*. Drug Development Tools: Fit-for-Purpose Initiative. https://www.fda.gov/media/99296/download
