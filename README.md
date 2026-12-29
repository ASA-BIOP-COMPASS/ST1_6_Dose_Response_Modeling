# Dose-Response Modeling in Early Phase Dose-Ranging Trials: One-Step and Two-Step Approaches

Estimating dose-response relationships from longitudinal dose-ranging data, from design to dose decision.

## Scientific motivation

Early phase dose-ranging trials are where the dose-response relationship is characterized, so that one or more doses can be carried into confirmatory trials (ICH E4, 1994). Modeling the response as a function of dose, rather than comparing each dose with placebo, supports inference about doses between those studied, at the price of having to choose a model. MCP-Mod (Bretz et al., 2005), which addresses this model uncertainty explicitly, received a qualification opinion from the EMA in 2014 and a fit-for-purpose determination from the FDA in 2016.

Most dose-ranging trials also measure the endpoint repeatedly. The time dimension can be modeled jointly with dose in a single longitudinal model (**one-step**), or the response at each dose can first be estimated at the target time point and then modeled (**two-step**). This repository introduces both and compares their assumptions, efficiency, and alignment with the estimand.

## What this project covers

The focus is randomized, placebo-controlled, parallel-group dose-ranging trials with an efficacy endpoint. The repository covers:

- dose-response models and approaches to model uncertainty (MCP-Mod, model selection, and model averaging);
- one-step and two-step approaches to the time dimension, and how to choose between them;
- design considerations and the step from a fitted curve to a dose decision;
- planned R implementations based on `DoseFinding` and `dreamer`.

The full methodological overview is in [`docs/method_reference.md`](docs/method_reference.md).

## One-step and two-step at a glance

Doses are judged by the response at a target time point $t^{\ast}$, but the endpoint is usually measured at several visits.

**One-step.** A longitudinal dose-response model describes the mean response as a joint function of dose and time, commonly in the separable form $\mu(d, t) = \alpha + g(d)\,h(t)$, and is fitted to all observations (Payne, Ray and Thomann, 2024). It borrows information across visits when its assumptions hold, but it assumes that every dose follows the same time course up to a scale factor.

**Two-step.** Step 1 estimates the mean response at each dose at $t^{\ast}$, treating dose as a categorical factor (for example, in an MMRM), together with the covariance matrix of these estimates. Step 2 fits dose-response models to that summary alone (Rettiganti, 2025). For normal homoscedastic data, fitting the summary by generalized least squares gives the same estimate as maximum likelihood on individual-level data at $t^{\ast}$ (Pinheiro et al., 2014).

| | One-step | Two-step |
|---|---|---|
| Assumption about time | Joint, usually separable | None, unless extrapolating beyond follow-up |
| Efficiency | Higher when the joint model is correct | More robust when it is not |
| Estimand and intercurrent events | Built into the longitudinal model | Handled in Step 1 with standard methods |
| Model uncertainty | Dose-response × time-course shapes | Dose-response shapes only |
| Computation | Individual-level nonlinear or MCMC fits | Step 2 works on $K$ summary values |

Either approach can be combined with MCP-Mod, model selection, or frequentist or Bayesian model averaging.

## Repository structure (planned)

The structure will follow the ST-1 conventions as code is added.

```text
.
├── README.md
├── DESCRIPTION              # dependency record (not an installable package)
├── CITATION.cff
├── LICENSE
├── R/                       # one-step, two-step, and design wrappers
├── scripts/                 # 00_helpers, 01_two_step, 02_one_step, 03_compare, 04_design, 05_plot_results
├── data/                    # simulated or publicly available example data only
├── outputs/
│   ├── tables/
│   └── figures/
├── tests/
│   └── smoke_test.R
├── docs/
│   ├── method_reference.md  # full methodological overview (available now)
│   └── implementation_notes.md
└── .github/workflows/r-check.yml
```

## Implementation and validation status

This release contains the methodological overview only: this README and [`docs/method_reference.md`](docs/method_reference.md). Planned additions:

1. two-step analysis with a frequentist (`DoseFinding`) or Bayesian (`dreamer`) Step 2, including handling of between-dose covariance;
2. one-step longitudinal analysis with Bayesian model averaging (`dreamer`);
3. design tools for MCP-Mod power and dose allocation (`DoseFinding`);
4. a worked example on simulated data, analyzed both ways;
5. a project website and agent skill, following COMPASS conventions.

<!--
## Authors and acknowledgments

Authors: *to be confirmed.*

The two-step approach described here follows Rettiganti (2025).
-->

## Citation

For the methods described here, please cite the original publications. A `CITATION.cff` file will be added with the first code release.

## Key references

The full reference list is in [`docs/method_reference.md`](docs/method_reference.md#references).

- Bretz F, Pinheiro JC, Branson M (2005). Combining multiple comparisons and modeling techniques in dose-response studies. *Biometrics*, 61(3), 738–748. https://doi.org/10.1111/j.1541-0420.2005.00344.x
- CHMP, European Medicines Agency (2014). *Qualification opinion of MCP-Mod as an efficient statistical methodology for model-based design and analysis of Phase II dose finding studies under model uncertainty*. EMA/CHMP/SAWP/757052/2013.
- ICH (1994). *E4 Dose-Response Information to Support Drug Registration*. International Council for Harmonisation.
- Payne RD, Ray P, Thomann MA (2024). Bayesian model averaging of longitudinal dose-response models. *Journal of Biopharmaceutical Statistics*, 34(3), 349–365. https://doi.org/10.1080/10543406.2023.2292214
- Pinheiro J, Bornkamp B, Glimm E, Bretz F (2014). Model-based dose finding under model uncertainty using general parametric models. *Statistics in Medicine*, 33(10), 1646–1661. https://doi.org/10.1002/sim.6052
- Rettiganti M (2025). Implementing a two-step approach for dose response modeling in early phase clinical trials. 48th Annual Midwest Biopharmaceutical Statistics Workshop (MBSW), Carmel, IN, May 20, 2025.
- US Food and Drug Administration (2016). *Fit-for-purpose determination for MCP-Mod*. Drug Development Tools: Fit-for-Purpose Initiative. https://www.fda.gov/media/99296/download

## License

*To be added.*
