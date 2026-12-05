# How often does the Earth shake? A Bayesian Poisson–Gamma model for large earthquakes, with an application to catastrophe bonds

MSc Machine Learning (LUISS), group assignment 2026. Group 15: Edoardo Amadio, Cesare Chessari, Lorna Vukojević.

A catastrophe bond loses part or all of its principal if a pre-defined disaster happens. When the trigger is parametric, its price depends first of all on one number: how many qualifying events to expect in a year. This project estimates that number for earthquakes of magnitude 7 or more, and turns the estimate into trigger probabilities for a stylised bond.

## Question and model

- **Data:** USGS Earthquake Catalog (ComCat), all earthquakes of magnitude ≥ 7 worldwide, 1900–2025 (1,607 events, downloaded on 16 November 2026). The model uses the yearly counts of 1990–2025 (n = 36 years, 541 events). The years before 1990 are used only to build the prior.
- **Model:** yearly counts X₁,…,Xₙ | θ ~ Poisson(θ), with θ ~ Gamma(α, β) (shape α, rate β), where θ is the long-run average number of large earthquakes per year.
- **Prior:** Gamma(15.588, 1.316), built from the 1900–1989 catalogue. It counts as 1.3 prior years against 36 observed years, a weight of about 3.5%.

## What the code does

`Group15.R` is organised in sections that follow the assignment questions:

| section | content |
|---|---|
| Q3 | Reads the raw catalogue, builds yearly counts, checks of the Poisson assumption |
| Q4 | Builds the prior from the pre-1990 data |
| Q1 | Exact posterior (Gamma conjugacy), compared with prior and likelihood |
| Q2 | Behaviour of the posterior mean as the number of years grows |
| Q5 | Importance sampling with the prior as proposal, compared with the exact posterior |
| Q6 | Gibbs sampler for an extended hierarchical model in which the prior rate β is unknown |
| Extra | Posterior predictive distribution of next year's count and cat-bond trigger probabilities |

## Main results

- **Posterior:** θ | data ~ Gamma(556.588, 37.316), mean **14.9** earthquakes per year, 95% credible interval **[13.7, 16.2]**. The prior is weak and not influential.
- **Importance sampling** with the prior as proposal reproduces the exact posterior, but only once the draws are weighted by the likelihood.
- **Gibbs sampler** (unknown prior rate): the conclusions on θ are robust.
- **Cat bond.** For a stylised bond that loses its whole principal if the 2026 count is at least k, the probability of the trigger is:

| | P(X₂₀₂₆ ≥ 20) | P(X₂₀₂₆ ≥ 25) |
|---|---|---|
| Plug-in Poisson(14.916), parameter treated as known | 0.1201 | 0.0105 |
| Exact negative binomial (posterior predictive) | 0.1231 | 0.0115 |
| Gibbs simulation | 0.1294 | 0.0131 |
| Empirical frequency 1990–2025 | 0.0833 | 0 |

Ignoring the uncertainty on θ understates the risk, and more so in the tail: the exact predictive is about 2.4% above the plug-in at k = 20 and about 9% above at k = 25. The empirical frequency gives probability zero to a year with 25 or more events only because none occurred in 1990–2025.

**Limitations.** The example is stylised: real parametric bonds use triggers on the location and magnitude of single events. The model also ignores clustering of aftershocks within a year, and the pre-1990 catalogue is overdispersed (variance/mean 1.35), so the probabilities are central estimates, not conservative ones.

## How to run

Requirements: R and the package `ggplot2` (installed by the script if missing).

1. Keep `Group15.R` and `Dati_grezzi.csv` in the same folder and set it as the working directory.
2. Run `source("Group15.R")`. The seed is fixed (`set.seed(23112026)`), and the figures are written to `figures/`.

If `Dati_grezzi.csv` is missing, the script downloads the catalogue from the USGS service. The file is included so that the results do not depend on later revisions of the catalogue.

## Files

- `Group15_report.pdf`: the written report (16 pages) with the derivations, figures and tables
- `Group15.R`: the complete analysis
- `Dati_grezzi.csv`: raw USGS catalogue (one row per earthquake, M ≥ 7, 1900–2025)

Data source: U.S. Geological Survey, Earthquake Catalog (ComCat), https://earthquake.usgs.gov/fdsnws/event/1/
