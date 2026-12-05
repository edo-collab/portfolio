############################################################
# Machine Learning - Assignment 2026 (LUISS)
# Group 15: Cesare Chessari, Edoardo Amadio, Lorna Vukojevic.
#
# Topic: Bayesian analysis of the annual number of earthquakes
#        of magnitude >= 7 worldwide (USGS catalog, 1990-2025),
#        as a model for the frequency of a catastrophe bond trigger.
#
# Model:   X_1, ..., X_n conditionally independent and identically
#          distributed given theta, with X_i | theta ~ Pois(theta)
#          theta ~ Gamma(alpha, beta)   (shape alpha, RATE beta:
#                                        E[theta] = alpha/beta)
#
# Structure of the script (order of the logic, not of the numbering):
#   Q3  Data                      -> we need the data first
#   Q4  Prior                     -> we need alpha, beta to compute the posterior
#   Q1  Analytical posterior      -> benchmark for the simulation methods
#   Q2  Behaviour for n -> infinity
#   Q5  Importance sampling       -> compared with the benchmark
#   Q6  Gibbs sampling            -> beta unknown (hierarchical model)
#       Predictive distribution   -> link with the cat bond
#
############################################################

#### 0. SETUP ####

rm(list = ls())
while (!is.null(dev.list())) dev.off()

if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(ggplot2)
set.seed(23112026)

getwd()
if (!dir.exists("figures")) dir.create("figures")

#### Q3. DATA ####

# ---- Q3.1 Download and read the raw data ----------------------------------

# Source: USGS Earthquake Catalog (ComCat), FDSN web service
# Filters: magnitude >= 7, whole world, 1900-01-01 to 2025-12-31 (UTC).
# The service returns ONE ROW PER EARTHQUAKE (1607 events in 1900-2025).
# We download the whole 1900-2025 catalog: the window 1990-2025 is the one
# used in the model; the years 1900-1989 are NOT part of the model and will
# only be used in Q4 as external information for the prior.
# Downloaded on 16/11/2026; the file is included in the submission, so the
# results do not depend on later revisions of the catalog.

url_usgs <- paste0("https://earthquake.usgs.gov/fdsnws/event/1/query.csv?",
                   "starttime=1900-01-01&endtime=2025-12-31",
                   "&minmagnitude=7&orderby=time-asc")
file_raw <- "Dati_grezzi.csv"

# Download if the file is not already in the folder
if (!file.exists(file_raw)) {
  download.file(url_usgs, destfile = file_raw, mode = "wb")
}
quakes <- read.csv(file_raw)

dim(quakes)                                   
head(quakes[, c("time", "latitude", "longitude", "depth",
                "mag", "magType", "place", "type")])

# ---- Q3.2 Build the annual counts ----------------------

# Year of each event: first 4 characters of the "time" column
quakes$year <- as.integer(substr(quakes$time, 1, 4))

# Events of the model window 1990-2025
years        <- 1990:2025
quakes_model <- quakes[quakes$year %in% years, ]

# Homogeneity of the magnitude scale in the window: share of events with
# a moment magnitude (mww, mwc, mw, mwb). 
table(quakes_model$magType)
mean(quakes_model$magType %in% c("mww", "mwc", "mw", "mwb"))
summary(quakes_model$mag)                     

# X_i = number of events in calendar year i.
# Build the dataset: one count per year
x   <- as.integer(table(factor(quakes_model$year, levels = years)))
dat <- data.frame(year = years, count = x)
head(dat)

# Quantities used in all the following questions
n     <- length(x)        # number of years
sum_x <- sum(x)           # S = sum x_i
xbar  <- mean(x)          # sample mean

# ---- Q3.3 Descriptive statistics --------------------

# For a Poisson, E[X] = Var[X] (equidispersion). 
#Ratio var/mean close to 1
tab_descr <- data.frame(
  Statistic = c("n", "Sum of the counts", "Sample mean",
                "Sample variance", "Variance / mean"),
  Value     = round(c(n, sum_x, xbar, var(x), var(x) / xbar), 2)
)
tab_descr

# ---- Q3.4 Test of Poisson Model ----------------------------------

# Two assumptions of X_i | theta ~ iid Pois(theta) are tested; the third one
# is looked at graphically:
#   (a) mean = variance            -> Monte Carlo comparison of var/mean
#   (b) same theta in every year   -> Poisson regression on the year
#   independence between years     -> ACF, in Figure 2 
# In (a) and (b) H0 = "the assumption holds": a large p-value means that we
# do NOT reject H0. It is not a proof, and with n = 36 the tests have limited
# power. What annual counts cannot show is whether the events within a year
# occur one at a time and independently (aftershocks): this is a limitation of the model

# (a) If the data were Poisson with mean xbar, how often would a sample of
#     n = 36 years have a var/mean at least as large as the observed one?
#     We estimate it by simulation

set.seed(23112026)
ratio_obs <- var(x) / xbar
ratio_sim <- replicate(10000, {
  y <- rpois(n, lambda = xbar)       # one simulated dataset of n years
  var(y) / mean(y)                   # its var/mean
})
p_a <- mean(ratio_sim >= ratio_obs)  # H1: overdispersion (var > mean)
cat("(a) var/mean =", round(ratio_obs, 2),
    "| p-value (overdispersion) =", round(p_a, 2), "->",
    ifelse(p_a < 0.05, "reject H0", "do not reject H0"), "\n")

# (b) Poisson regression of the counts on the year:
#     log E[X] = intercept + slope * year.  H0: slope = 0 (constant rate).

fit_trend <- glm(count ~ year, data = dat, family = poisson)
round(summary(fit_trend)$coef["year", ], 4)     # estimate, s.e., z, p-value
p_b <- summary(fit_trend)$coef["year", "Pr(>|z|)"]
cat("(b) slope =", round(coef(fit_trend)["year"], 4),
    "| p-value =", round(p_b, 2), "->",
    ifelse(p_b < 0.05, "reject H0", "do not reject H0"), "\n")

# ---- Q3.5 Figures --------------------------------------------------------

# Figure 1: time series of the annual counts.
#   red dashed = sample mean; grey band = xbar +/- 2*sqrt(xbar), the range
#   where about 95% of the values of a Poisson with this mean should fall.

band <- xbar + c(-2, 2) * sqrt(xbar)
p_ts <- ggplot(dat, aes(x = year, y = count)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = band[1], ymax = band[2],
           fill = "grey80", alpha = 0.5) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.8) +
  geom_hline(yintercept = xbar, color = "red", linetype = "dashed") +
  scale_x_continuous(breaks = seq(1990, 2025, 5)) +
  labs(title = "Annual number of earthquakes of magnitude >= 7",
       x = "Year", y = "Number of earthquakes") +
  theme_minimal(base_size = 12)
print(p_ts)
ggsave("figures/q3_time_series.pdf", p_ts, width = 7, height = 4)

# Figure 2 (two panels): counts vs Poisson pmf, and ACF of the counts.
#   left : histogram with one bar per integer and the pmf
#          of a Poisson with mean = sample mean (blue)
#   right: autocorrelations; dashed lines = 95% bounds under independence

plot_checks <- function() {
  op <- par(mfrow = c(1, 2))
  hist(x, breaks = seq(min(x) - 0.5, max(x) + 0.5, 1), freq = FALSE,
       col = "lightgrey", main = "Counts vs Poisson",
       xlab = "Annual number of earthquakes M >= 7", ylab = "Relative frequency")
  xs <- min(x):max(x)
  lines(xs, dpois(xs, lambda = xbar), type = "h", col = "blue", lwd = 2)
  points(xs, dpois(xs, lambda = xbar), col = "blue", pch = 16)
  acf(x, lag.max = 10, main = "ACF of the annual counts")
  par(op)
}
plot_checks()                                  
pdf("figures/q3_checks.pdf", width = 9, height = 4)
plot_checks()                                  
dev.off()

#### Q4. PRIOR ####

# ---- Q4.1 External information: the years 1900-1989 ----------------------

# These years are NOT part of the model: we use them only to choose the prior.

years_hist <- 1900:1989
x_hist     <- as.integer(table(factor(quakes$year, levels = years_hist)))

n_hist <- length(x_hist)       # number of historical years
m_hist <- mean(x_hist)         # average number of events per year, 1900-1989

round(c(n = n_hist, sum = sum(x_hist), mean = m_hist,
        var = var(x_hist), var_over_mean = var(x_hist) / m_hist), 2)

# ---- Q4.2 From prior mean and standard deviation to alpha and beta -------

# Prior mean m: the average of the historical years (external information)
m_prior <- m_hist

# Prior standard deviation s: this is OUR JUDGEMENT, not an estimate.
# If the 90 historical years were iid Poisson, the sampling error of m_hist
# would be sqrt(m_hist / 90) = 0.36, which would give the prior the weight of
# 90 years of data. But the historical var/mean (1.35) shows more variability
# than a Poisson, and the early catalog is less homogeneous, so we use a much
# larger s: a weak prior, checked with a sensitivity analysis in Q4.4.
s_prior <- 3
v_prior <- s_prior^2

# Moment matching: alpha/beta = m and alpha/beta^2 = v
#   dividing the two equations:  beta = m / v,   and then alpha = m * beta = m^2 / v
beta  <- m_prior / v_prior
alpha <- m_prior^2 / v_prior

round(c(m = m_prior, s = s_prior, alpha = alpha, beta = beta), 3)

# ---- Q4.3 Prior interval and weight of the prior -------------------------

# 95% prior interval for theta: quantiles 2.5% and 97.5% of Gamma(alpha, beta).
prior_int <- qgamma(c(0.025, 0.975), shape = alpha, rate = beta)

# Weight of the prior in the posterior mean (Q1). 
# Beta/(beta + n) is the weight of the prior mean and n/(beta + n) the
# weight of the data. Beta counts the "fictitious years" of the prior.
w_prior <- beta / (beta + n)

round(c(lower = prior_int[1], upper = prior_int[2], weight_prior = w_prior), 3)

# ---- Q4.4 Sensitivity prior and summary table ------------------------------

# Sensitivity prior: the long-term average published by USGS (about 16 events
# per year since 1900). It is a figure taken from the USGS FAQ, not computed
# by us, and it partly refers to years that are also in our model window:
# for this reason it is used ONLY to check that the results do not depend on
# the prior. Same s as before, so that only the mean changes.
m_s     <- 16
beta_s  <- m_s / s_prior^2
alpha_s <- m_s^2 / s_prior^2

# Summary of the two priors.
# qgamma works on vectors: one row per prior. post_mean = posterior mean under
# each prior: if the two values are close, the results do not depend on the prior.
alpha_all <- c(alpha, alpha_s)
beta_all  <- c(beta, beta_s)

tab_prior <- data.frame(
  Prior  = c("Main (1900-1989)", "Sensitivity (USGS)"),
  m      = c(m_prior, m_s),
  s      = s_prior,
  alpha  = alpha_all,
  beta   = beta_all,
  lower  = qgamma(0.025, shape = alpha_all, rate = beta_all),   # 95% interval
  upper  = qgamma(0.975, shape = alpha_all, rate = beta_all),
  weight = beta_all / (beta_all + n),                           # weight of the prior
  post_mean = (alpha_all + sum_x) / (beta_all + n)              # posterior mean (Q1)
)
tab_prior[, -1] <- round(tab_prior[, -1], 3)
tab_prior

#### Q1. ANALYTICAL POSTERIOR ####

# ---- Q1.1 Parameters, mean, standard deviation and interval --------------

# Conjugacy: theta | x ~ Gamma(alpha + S, beta + n),
# where S = sum x_i = sum_x and n = number of years.
alpha_n <- alpha + sum_x
beta_n  <- beta + n

# Mean and variance of a Gamma(shape, rate): shape/rate and shape/rate^2
post_mean_exact <- alpha_n / beta_n
post_sd_exact   <- sqrt(alpha_n / beta_n^2)

# 95% posterior interval: quantiles 2.5% and 97.5% of the Gamma
post_int <- qgamma(c(0.025, 0.975), shape = alpha_n, rate = beta_n)

round(c(alpha_n = alpha_n, beta_n = beta_n, mean = post_mean_exact,
        sd = post_sd_exact, lower = post_int[1], upper = post_int[2]), 3)

# ---- Q1.2 Check and summary table -----------------------------------------

# Check: the posterior mean is a weighted average of the prior mean and the
# sample mean:
#   (alpha + S)/(beta + n) = beta/(beta + n) * (alpha/beta) + n/(beta + n) * xbar
# (w_prior = beta/(beta + n) was computed in Q4.3)
post_mean_check <- w_prior * (alpha / beta) + (1 - w_prior) * xbar
all.equal(post_mean_exact, post_mean_check) 

# Summary: prior vs posterior.
# One row per distribution: shape and rate are vectors, so every formula
# below is computed for both rows at once.
shapes <- c(alpha, alpha_n)
rates  <- c(beta, beta_n)

tab_post <- data.frame(
  Distribution = c("Prior", "Posterior"),
  shape = shapes,
  rate  = rates,
  mean  = shapes / rates,
  sd    = sqrt(shapes) / rates,                                  # sqrt(shape/rate^2)
  lower = qgamma(0.025, shape = shapes, rate = rates),
  upper = qgamma(0.975, shape = shapes, rate = rates)
)
tab_post[, -1] <- round(tab_post[, -1], 3)
tab_post

# ---- Q1.3 Prior, likelihood and posterior -------------------------

# The likelihood L(theta) is proportional to theta^S exp(-n theta), which is
# the kernel of a Gamma(S + 1, n): we plot that Gamma, i.e. the likelihood
# rescaled to have area 1 so that it is comparable with the two densities.

plot_post <- function() {
  # posterior first: it is the highest curve and sets the range of the y axis
  curve(dgamma(x, shape = alpha_n, rate = beta_n), from = 5, to = 25, n = 500,
        lwd = 2, col = "red", xlab = expression(theta), ylab = "density",
        main = "Prior, likelihood and posterior")
  curve(dgamma(x, shape = alpha, rate = beta), add = TRUE, n = 500,
        lwd = 2, col = "black")
  curve(dgamma(x, shape = sum_x + 1, rate = n), add = TRUE, n = 500,
        lwd = 2, lty = 2, col = "blue")
  legend("topright", legend = c("prior", "likelihood (rescaled)", "posterior"),
         col = c("black", "blue", "red"), lwd = 2, lty = c(1, 2, 1), bty = "n")
}
plot_post()                                   
pdf("figures/q1_prior_likelihood_posterior.pdf", width = 7, height = 4)
plot_post()                                   
dev.off()

#### Q2. POSTERIOR MEAN WHEN THE NUMBER OF YEARS GROWS ####

# The real data have only n = 36 years: too few to see a limit. So we simulate
# counts from a Poisson with a KNOWN true value theta0 (these are NOT the
# earthquake data) and see where the posterior goes as the data increase.
set.seed(23112026)
theta0 <- 15
N_sim  <- 2000
x_sim  <- rpois(N_sim, lambda = theta0)

# Posterior after the first k years: Gamma(alpha + sum of the first k counts, beta + k).
# cumsum() gives all the partial sums at once, so we get the posterior for k = 1, ..., N_sim in one go.
k       <- 1:N_sim
alpha_k <- alpha + cumsum(x_sim)
beta_k  <- beta + k

df_conv <- data.frame(
  k     = k,
  mean  = alpha_k / beta_k,                                    
  lower = qgamma(0.025, shape = alpha_k, rate = beta_k),
  upper = qgamma(0.975, shape = alpha_k, rate = beta_k)
)
round(df_conv[c(1, 10, 100, 1000, 2000), ], 3)

# Figure: posterior mean (line) and 95% interval (grey band) against k.
# The red dashed line is the true value theta0. Log scale on k to see
# both the first years and the long run.

p_conv <- ggplot(df_conv, aes(x = k, y = mean)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "gray80", alpha = 0.5) +
  geom_line(color = "black", linewidth = 0.5) +
  geom_hline(yintercept = theta0, color = "red", linetype = "dashed") +
  scale_x_log10() +
  labs(title = "Posterior mean and 95% interval as the number of years grows",
       x = "Number of years k (log scale)", y = "Posterior mean") +
  theme_minimal(base_size = 12)
print(p_conv)
ggsave("figures/q2_convergence.pdf", p_conv, width = 7, height = 4)

#### Q5. IMPORTANCE SAMPLING ####

# ---- Q5.1 Draws from the proposal (= prior) --------------------------------

M <- 10000                         

# theta^(1), ..., theta^(M) iid from the prior Gamma(alpha, beta).
# rgamma wants the RATE: we write rate = beta.

theta_s <- rgamma(M, shape = alpha, rate = beta)

# Check that the draws really come from the prior: sample mean and sd
# must be close to the exact ones, alpha/beta and sqrt(alpha)/beta
round(c(mean = mean(theta_s), sd = sd(theta_s),
        prior_mean = alpha / beta, prior_sd = sqrt(alpha) / beta), 2)

# ---- Q5.2 Importance weights ----------------------------------------------

# With proposal = prior, the weight is the likelihood:
#   w(theta) = L(theta) proportional to theta^S * exp(-n * theta)
# The constant 1 / prod(x_i!) is dropped: it cancels when we normalize.
# We work on the LOG scale: at theta = 15 the weight is about e^925, and R
# cannot represent numbers larger than about e^709 (it returns Inf).
#   log w = S * log(theta) - n * theta

log_w <- sum_x * log(theta_s) - n * theta_s

# Subtracting the maximum before exp() multiplies ALL the weights by the same
# constant, which does not change the normalised weights.
w       <- exp(log_w - max(log_w))         # unnormalised weights, at most 1
w_tilde <- w / sum(w)                      # normalised weights: they sum to 1

max(log_w)                                 # about 925
exp(max(log_w))                            # Inf: the raw weight cannot be computed
sum(w_tilde)                               # 1
max(w_tilde)                               # largest normalised weight

# ---- Q5.3 Estimate, comparison with the exact value and ESS ---------------

# Self-normalised importance sampling estimator of E[theta | x]
# sum of the draws multiplied by their normalised weights

post_mean_is <- sum(w_tilde * theta_s)

# Effective sample size:
#   ESS = 1 / sum(w_tilde^2)
#   - all the weights equal (1/M)  -> ESS = M   (ideal: proposal = target)
#   - one weight equal to 1        -> ESS = 1   (only one draw is used)
# Our M weighted draws are worth about ESS independent draws of the posterior.
ess_is <- function(w) {
  w_tilde <- w / sum(w)
  1 / sum(w_tilde^2)
}
ess <- ess_is(w)

# Comparison with the analytical posterior mean of Q1
round(c(exact = post_mean_exact, IS = post_mean_is,
        abs_diff = abs(post_mean_is - post_mean_exact), ESS = ess), 4)

# ---- Q5.4 Q5c: The unweighted mean ---------------------------

# Unweighted average of the draws. They come from the PRIOR, so by the law of
# large numbers it estimates E[theta] under the prior, alpha/beta, and not the
# posterior mean: the data enter only through the weights.
mean_unweighted <- mean(theta_s)

round(c(prior_mean = alpha / beta, unweighted = mean_unweighted,
        weighted_IS = post_mean_is, exact = post_mean_exact), 3)

# Size of the error. From the decomposition:
#   (alpha + S)/(beta + n) - alpha/beta = n/(beta + n) * (xbar - alpha/beta)
error_theory   <- n / (beta + n) * (xbar - alpha / beta)
error_observed <- post_mean_exact - mean_unweighted
round(c(error_theory = error_theory, error_observed = error_observed), 3)

# ---- Q5.5 Figure and table -------------------------------------------------

# For the figure only: to SEE the posterior that the weighted draws represent,
# we resample the draws with probability proportional to the weights.
# The resampled values behave like draws from the posterior; they are NOT
# used for any estimate above.

theta_res <- sample(theta_s, size = M, replace = TRUE, prob = w_tilde)

# Figure:
#   left : normalised weight of each draw against its value theta
#   right: histogram of the resampled draws with the exact posterior (red);
#          the dashed line is the unweighted mean, far from the posterior
plot_is <- function() {
  op <- par(mfrow = c(1, 2))
  plot(theta_s, w_tilde, pch = 16, cex = 0.3,
       xlab = expression(theta), ylab = "normalised weight",
       main = "Importance weights")
  hist(theta_res, freq = FALSE, breaks = 30, xlim = c(10, 18), col = "lightgrey",
       xlab = expression(theta), main = "Weighted draws vs exact posterior")
  curve(dgamma(x, shape = alpha_n, rate = beta_n), add = TRUE, n = 500,
        lwd = 2, col = "red")
  abline(v = mean_unweighted, lty = 2, lwd = 2)       # unweighted mean (dashed)
  abline(v = post_mean_is, col = "blue", lwd = 2)     # IS weighted mean (blue)
  par(op)
}
plot_is()                                     
pdf("figures/q5_importance_sampling.pdf", width = 9, height = 4)
plot_is()                                      
dev.off()

# Table:
tab_is <- data.frame(
  Quantity = c("Exact posterior mean (Q1)", "Importance sampling estimate",
               "Absolute difference", "ESS (out of M = 10,000)",
               "Unweighted mean (Q5c)"),
  Value    = c(round(post_mean_exact, 3), round(post_mean_is, 3),
               round(abs(post_mean_is - post_mean_exact), 3),
               round(ess), round(mean_unweighted, 3))
)
tab_is

#### Q6. GIBBS SAMPLING ####

# Hierarchical extension of Q1: the prior rate beta is now unknown
#   X_i | theta ~iid Pois(theta),  theta | beta ~ Gamma(alpha, beta),  beta ~ Gamma(a, b)
# alpha is kept fixed at its Q4 value; theta and beta are both unknown.
#
# Full conditionals (Q6a, derived in the report):
#   (1) theta | beta, x ~ Gamma(alpha + sum_x, beta + n)   <- posterior of Q1 with the current beta
#   (2) beta | theta, x ~ Gamma(alpha + a, b + theta)      <- the data enter only through theta

# ---- Q6.1 Hyperparameters a and b ------------------------------------

# E[beta] = a/b and CV[beta] = 1/sqrt(a): b fixes the centre, a the relative uncertainty.
# b = a/beta centres the hyperprior on the beta of Q4 (Q4 is the limit a -> Inf).
a <- 10
b <- a / beta

# Implied prior moments: E[theta] = alpha*b/(a-1) > alpha/beta (Jensen effect),
# finite only for a > 1 (the variance only for a > 2)
round(c(E_beta = a / b, sd_beta = sqrt(a) / b, CV_beta = 1 / sqrt(a),
        E_theta = alpha * b / (a - 1)), 3)

# Implied prior on theta by simulation (beta ~ Gamma(a, b), then theta | beta),
# with M = 10,000 as in Q5, compared with the prior of Q4 (beta fixed)
set.seed(23112026)
beta_pr  <- rgamma(M, shape = a, rate = b)
theta_pr <- rgamma(M, shape = alpha, rate = beta_pr)

round(rbind(Q4_fixed_beta  = qgamma(c(0.025, 0.5, 0.975), shape = alpha, rate = beta),
            Q6_random_beta = quantile(theta_pr, c(0.025, 0.5, 0.975))), 2)

# ---- Q6.2 Gibbs sampler (Q6b) ----------------------------------------

M_gibbs <- 10000   # total number of iterations
B       <- 2000    # burn-in: iterations to discard

# Empty vectors to store the chains (not named 'beta': it would overwrite the Q4 value)
theta_chain <- numeric(M_gibbs)
beta_chain  <- numeric(M_gibbs)

# Initial values: chosen far from the posterior on purpose, to see the burn-in
theta_chain[1] <- 1
beta_chain[1]  <- 10

set.seed(23112026)
for (t in 2:M_gibbs) {
  # (1) theta | beta, x with beta at its CURRENT value beta_chain[t-1]
  theta_chain[t] <- rgamma(1, shape = alpha + sum_x, rate = beta_chain[t - 1] + n)
  # (2) beta | theta, x with the theta JUST drawn, theta_chain[t]
  beta_chain[t]  <- rgamma(1, shape = alpha + a, rate = b + theta_chain[t])
}

# ---- Q6.3 Posterior means and behaviour of the chains (Q6c) ----------

# Discard the burn-in: keep iterations B+1, ..., M_gibbs (8,000 draws)
theta_post <- theta_chain[(B + 1):M_gibbs]
beta_post  <- beta_chain[(B + 1):M_gibbs]

# Posterior summaries = Monte Carlo averages over the retained draws
post_summary <- function(x) {
  c(mean = mean(x), sd = sd(x), q2.5 = unname(quantile(x, 0.025)),
    q97.5 = unname(quantile(x, 0.975)))
}

# Gibbs estimates vs exact posterior of Q1 (beta fixed) and prior of beta
tab_gibbs <- round(rbind(theta_gibbs = post_summary(theta_post),
                         theta_Q1    = c(post_mean_exact, post_sd_exact, post_int),
                         beta_gibbs  = post_summary(beta_post),
                         beta_prior  = c(a / b, sqrt(a) / b,
                                         qgamma(c(0.025, 0.975), shape = a, rate = b))), 3)
tab_gibbs

# Posterior correlation between theta and beta: weak correlation -> fast mixing
cor(theta_post, beta_post)

# ---- Q6.4 Figure and effective sample size ---------------------------

# Traceplots from iteration 2 (iteration 1 is the arbitrary start, shown in the zoom),
# first 30 iterations and ACF of the retained draws
plot_gibbs <- function() {
  op <- par(mfrow = c(3, 2))
  plot(2:M_gibbs, theta_chain[-1], type = "l", xlab = "iteration t", ylab = "theta",
       main = "Traceplot of theta")
  abline(v = B, col = "red", lty = 2)
  plot(2:M_gibbs, beta_chain[-1], type = "l", xlab = "iteration t", ylab = "beta",
       main = "Traceplot of beta")
  abline(v = B, col = "red", lty = 2)
  plot(1:30, theta_chain[1:30], type = "b", pch = 19, cex = 0.6,
       xlab = "iteration t", ylab = "theta", main = "First 30 iterations")
  abline(h = post_mean_exact, col = "blue", lty = 2)   # exact posterior mean of Q1
  plot(1:30, beta_chain[1:30], type = "b", pch = 19, cex = 0.6,
       xlab = "iteration t", ylab = "beta", main = "First 30 iterations")
  acf(theta_post, main = "ACF of theta (after burn-in)")
  acf(beta_post,  main = "ACF of beta (after burn-in)")
  par(op)
}
plot_gibbs()

pdf("figures/q6_gibbs_chains.pdf", width = 9, height = 10)
plot_gibbs()
dev.off()

# Effective sample size: how many independent draws the dependent chain is worth
ess_mcmc <- function(x, max_lag = 1000) {
  rho <- acf(x, lag.max = max_lag, plot = FALSE)$acf[-1]   # autocorrelations, lag 1, 2, ...
  first_neg <- which(rho <= 0)[1]                          # stop at the first non-positive one
  if (!is.na(first_neg)) rho <- rho[seq_len(first_neg - 1)]
  length(x) / (1 + 2 * sum(rho))
}

round(c(kept_draws = length(theta_post), ESS_theta = ess_mcmc(theta_post),
        ESS_beta = ess_mcmc(beta_post)))

#### PREDICTIVE DISTRIBUTION (EXTRA) ####

# Number of M7+ earthquakes next year (2026) given the data 1990-2025:
#   p(x_new | x) = integral of Pois(x_new | theta) * pi(theta | x) d theta
# Simulation: for each retained Gibbs draw theta^(t), draw x_new^(t) ~ Pois(theta^(t)).
# Check: with beta fixed (Q1) the integral is analytical -> Negative Binomial with
#   size = alpha + sum_x, prob = (beta + n) / (beta + n + 1)

# ---- P.1 Predictive distribution ---------------------------------------

x_new <- rpois(length(theta_post), lambda = theta_post)   

# Exact predictive of Q1: mean = alpha_n/beta_n, var = alpha_n/beta_n * (1 + 1/beta_n)
p_nb    <- beta_n / (beta_n + 1)
mean_nb <- alpha_n / beta_n
sd_nb   <- sqrt(alpha_n / beta_n * (1 + 1 / beta_n))

tab_pred <- round(rbind(
  gibbs_sim = c(mean = mean(x_new), sd = sd(x_new), quantile(x_new, c(0.025, 0.975))),
  exact_Q1  = c(mean_nb, sd_nb, qnbinom(c(0.025, 0.975), size = alpha_n, prob = p_nb))), 2)
tab_pred

# ---- P.2 Cat bond trigger probabilities ----------------------------------
# Stylised parametric cat bond: the principal is lost if next year's number of
# M7+ earthquakes is at least k. P(X_new >= k) = probability of trigger
# (= annual expected loss if the whole principal is lost).
k <- c(20, 25)

tab_trigger <- round(rbind(
  gibbs_sim = c(mean(x_new >= k[1]), mean(x_new >= k[2])),       # share of simulated years
  exact_Q1  = 1 - pnbinom(k - 1, size = alpha_n, prob = p_nb),     # P(X >= k) = 1 - P(X <= k-1)
  plug_in   = 1 - ppois(k - 1, lambda = post_mean_exact),          # Pois(theta_hat): ignores uncertainty on theta
  empirical = c(mean(x >= k[1]), mean(x >= k[2]))), 4)             # observed frequency 1990-2025
colnames(tab_trigger) <- c("P(X>=20)", "P(X>=25)")
tab_trigger

# ---- P.3 Figure: predictive distribution and trigger thresholds ----------
plot_pred <- function() {
  op <- par(mfrow = c(1, 1))   # one panel
  support  <- 0:35
  # simulated predictive pmf: share of simulated years with each count
  freq_sim <- as.numeric(table(factor(x_new, levels = support))) / length(x_new)
  plot(support, freq_sim, type = "h", lwd = 6, col = "grey",
       xlab = "number of M7+ earthquakes in 2026", ylab = "probability",
       main = "Posterior predictive distribution")
  points(support, dnbinom(support, size = alpha_n, prob = p_nb),   # exact predictive of Q1
         pch = 19, cex = 0.7, col = "red")
  abline(v = k - 0.5, col = "blue", lty = 2, lwd = 2)              # trigger: X >= 20 and X >= 25
  par(op)
}
plot_pred()

pdf("figures/pred_cat_bond.pdf", width = 8, height = 5)
plot_pred()
dev.off()

