# Edoardo Amadio — Economics Portfolio

Projects in applied economics and public policy, written in Python, Matlab and R. I study at LUISS Guido Carli in Rome.

Each project has its own folder and its own README with the data, the method, how to run the code and the main
results.

## Projects

### [How Often Does the Earth Shake? Bayesian Model for Large Earthquakes and Catastrophe Bonds](earthquake_cat_bonds/)
Bayesian Poisson–Gamma model for the yearly number of magnitude 7+ earthquakes worldwide (USGS, 1990–2025), with
closed-form posterior, importance sampling and a Gibbs sampler, applied to the trigger probability of a stylised
catastrophe bond. MSc Machine Learning, LUISS (group project).
*Tools: R (ggplot2).*

### [Fed Reaction to Stock Markets: a Replication of Rigobon & Sack (2003)](rigobon_sack_replication/)
Replication in Matlab of how the Federal Reserve reacts to stock market movements, identified through
heteroskedasticity (changes in the covariance of rate and stock-return residuals across volatility regimes),
extended from 1999 to 2026 with 3-month and 2-year rates and a split by monetary-policy regime. An independent
Python implementation checks the Matlab results. MSc Advanced Financial Economics, LUISS.
*Tools: Matlab (base, no toolboxes), Python (pandas).*

### [Moving the Cliff: Raising Italy's Flat-Tax Threshold](flat_tax_threshold/)
Policy evaluation of raising the revenue limit of Italy's flat-tax regime for the self-employed from
EUR 85,000 to EUR 100,000, with VAT still due from EUR 85,000. Bunching estimation, difference-in-bunching,
panel difference-in-differences and a fiscal microsimulation on a calibrated synthetic panel.
*Tools: Python (pandas, statsmodels, scipy), LaTeX.*

### [Eurozone Macroeconomic Analysis, 2000–2023](eurozone_analysis/)
GDP growth, unemployment and inflation in Italy, Germany, France, Spain and Greece, with a focus on the
2008–2013 financial and sovereign debt crises. World Bank data.
*Tools: Python (pandas, matplotlib), Jupyter.*
