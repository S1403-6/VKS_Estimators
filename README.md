# Statistical Estimation of Weather Dynamics using Markov Models

**Team VKS Estimators** — Snigdha Stp, Valli Gandlur, Khyathi Sri Basireddy
International Institute of Information Technology, Hyderabad (SDET project)

---

## 1. What problem are we solving?

Weather changes continuously, but a day can be summarised by one of a few recognisable **weather states**
(for example *cool & dry*, *hot & dry*, *monsoon*). If we label every day with a state, the day-to-day
behaviour of the weather can be described by a **transition probability matrix** `P`, where

> `p_ij` = probability that tomorrow is in state `j` given that today is in state `i`.

This is a first-order **Markov chain**. The project is not only about *estimating* `P` from data, but about
understanding **how reliable that estimate is**:

| Question | Where it is answered |
|---|---|
| How do we estimate `P` from one observed sequence of states? | Maximum likelihood: `p̂_ij = N_ij / N_i` |
| How large are the bias, variance and MSE, and how do they change with sequence length `T`? | Mid-eval, Track A |
| How close is the estimator to the best possible precision (Fisher information / Cramér–Rao Lower Bound)? | Mid-eval Track A, Phase B §C.8 |
| What happens with rare states and rare transitions? | Phase B §C.5 |
| Can we fix unseen (zero-count) transitions? | Dirichlet smoothing, Phase B §C.6 |
| Does the answer depend on how we discretised the weather (`K`, clustering)? | Phase B §C.7 |
| Is a single, first-order, year-round chain actually a good model of real weather? | Phase B §C.9 (second order), §C.11 (seasons) |

The work is split into two phases. **Mid-eval** uses *synthetic* data only (so the true answer is known).
**Phase B** repeats the same pipeline on *real* ERA5 data for Hyderabad, where there is no ground truth.

---

## 2. Repository contents

| File | Purpose |
|---|---|
| `mid_eval_markov_weather.ipynb` | **Mid-eval notebook** — synthetic data: Track A (known matrix) and Track B (synthetic weather → K-Means → estimate) |
| `phase_b_real_data_markov_weather.ipynb` | **Phase B notebook** — real ERA5 data, 2015–2024, all the extended statistical analysis |
| `Hyderabad(2015-2024).csv` | Real hourly ERA5 data (87,672 rows) used by Phase B |

Plots are produced inline by the notebooks (nothing is saved to disk).

---

## 3. Core method (shared by both notebooks)

1. **Define states.** Standardise the four weather variables (temperature, rain, humidity, wind) and cluster the
   days with **K-Means**. `K` is chosen with the elbow plot and the silhouette score. Clusters are relabelled in
   order of increasing mean temperature so state numbers are reproducible.
2. **Observed sequence.** The day-ordered cluster labels are one observed Markov chain.
3. **Estimate `P`.** Count transitions `N_ij` and use the MLE `p̂_ij = N_ij / N_i`
   (derived with Lagrange multipliers; if a state is never visited its row falls back to uniform).
4. **Judge the estimate.**
   - With a known `P`: bias, variance, MSE, compared with the CRLB `p(1−p)/N_i`.
   - Without a known `P`: held-out prediction, confidence intervals, and statistical tests.

Key theory: given `N_i`, `p̂_ij` is **unbiased** with variance
`p_ij(1−p_ij)/N_i`, which **equals the CRLB**, so the MLE is efficient. Along one chain `N_i ≈ Tπ_i`, so the variance
is `O(1/T)`.

---

## 4. Mid-eval notebook — `mid_eval_markov_weather.ipynb`

Everything here is **synthetic**; the real CSV is not touched.

### Track A — testing the estimator on a known matrix
- A hand-chosen 4×4 matrix `P*` (diagonal-dominant, with one rare transition `p_13 = 0.02`) and its stationary distribution.
- `simulate_markov_chain` generates sequences of length `T` (start drawn from the stationary distribution).
- `estimate_transition_matrix` applies the MLE.
- **Monte Carlo study** (2000 repetitions, `T = 1000`): empirical bias / variance / MSE versus the CRLB.
  Empirical variance is within about ±9 % of the CRLB (ratios 0.94–1.09).
- **Sample-size study** (`T = 50 … 5000`): `T × Var → 0.64`, matching the predicted 0.639; log–log slopes
  −1.03 (common transition) and −1.20 (rare transition) against a theoretical −1.

### Track B — synthetic weather → states → estimate
- **B.1 Generator:** 730 synthetic days of temperature, rain, humidity and wind built from a yearly seasonal wave,
  a monsoon wave and random noise. It is deliberately built around three regimes
  (cool & dry, warm/humid/rainy, hot & dry), with a light-tailed (gamma) rain distribution so that a few extreme-rain
  days do not form a cluster of their own.
- **B.2 K-Means:** `K = 2…8`; the silhouette is highest at **K = 3** (0.443) and the inertia has its elbow there,
  so three states are used.
- **B.3 Estimate `P̂`** from the discretised sequence (no ground truth), shown as a heatmap.

---

## 5. Phase B notebook — `phase_b_real_data_markov_weather.ipynb`

Same pipeline on **real ERA5 data for Hyderabad, 1 Jan 2015 – 31 Dec 2024**.

| Section | What it does |
|---|---|
| **C.1** Load & inspect | Skips the 3-line CSV header, shifts the clock from UTC+8 to Hyderabad time (−2.5 h), aggregates hourly → daily (mean of temp/humidity/wind, sum of rain), drops 2 partial days → **3,652 days**, checks for missing/duplicate data (none) |
| **C.2** Standardise + K-Means | Chooses **K = 4** (silhouette 0.386); states: *cool & mild*, *monsoon*, *humid & windy*, *hot & dry* |
| **C.3** Estimate `P̂` | Counts, MLE matrix, mean dwell times, heatmap |
| **C.4** Validation without ground truth | Train 2015–2022, test 2023–2024; accuracy and negative log-likelihood against persistence, seasonal and majority baselines |
| **C.5** Rare states / transitions | Per-row standard errors; flags transitions seen fewer than 5 times |
| **C.6** Dirichlet smoothing | `p̃_ij = (N_ij + α)/(N_i + Kα)` — removes zero probabilities |
| **C.7** Discretisation sensitivity | Re-runs the pipeline for `K = 3…6`; K-Means restarts compared with the Adjusted Rand Index |
| **C.8** Fisher information, CRLB, confidence intervals | 95 % Wilson intervals for every entry; numeric check that the Fisher-information inverse equals `p(1−p)/N_i` |
| **C.9** Second-order chains | Likelihood-ratio test with a parametric bootstrap, AIC/BIC, a control on data with no second-order memory, held-out comparison |
| **C.10** Sample-size experiment | Error of `P̂` against record length on real data (log–log slope ≈ −0.50, i.e. `1/√N`) |
| **C.11** Season-specific matrices | Chooses season boundaries from the data, bootstrap test that seasons differ (with an odd/even-week placebo), compares the matrices |

### Main results
- **Estimator behaves as theory predicts on real data:** error shrinks like `1/√N` (slope −0.50).
- **Prediction:** the Markov model matches *persistence* as a hard guesser (84.2 % vs 84.4 %), but gives far better
  probabilities (NLL 0.537 vs 1.207 for a model that ignores today).
- **Zero probabilities are a real problem:** the plain MLE gave probability 0 to a transition that later happened
  (monsoon → hot & dry, 11 May 2024), making the log-likelihood −∞; Dirichlet smoothing fixes it.
- **Seasons matter:** one year-round matrix is rejected (`p = 0.002`, placebo `p = 0.33`); a Jun–Sep / rest-of-year split
  is preferred by BIC. Apparent second-order dependence is explained by seasonality (the test rejects 20/20 times on
  synthetic data with seasons but no second-order memory).

---

## 6. How to run

**Requirements:** Python 3.10+, `numpy`, `pandas`, `matplotlib`, `scipy`, `scikit-learn`, `jupyter`.

```bash
pip install numpy pandas matplotlib scipy scikit-learn jupyter
jupyter notebook
```

1. Open `mid_eval_markov_weather.ipynb` and run all cells (a few minutes; the Monte Carlo cells dominate).
2. Open `phase_b_real_data_markov_weather.ipynb` and run all cells. Keep `Hyderabad(2015-2024).csv` in the same folder.
   The bootstrap tests in C.9 and C.11 take a few minutes.

All random seeds are fixed (`default_rng(42)` and `random_state` in K-Means), so results are reproducible.

---

## 7. Known limitations and notes

- Confidence intervals assume one fixed matrix and independent transitions, so the true uncertainty is somewhat larger.
- One location; states come from K-Means, so they depend on the choice of `K`.
- The synthetic-weather control experiment in Phase B §C.9 (`make_synthetic_weather`) uses the *earlier* version of the mid-eval generator, which gave K = 4. The mid-eval notebook now uses the K = 3 generator. The control only needs seasons without second-order memory, so its conclusion is unaffected, but re-run it with the new generator if you want the two to match.
- **Possible extensions:** transition probabilities that depend on covariates (e.g. pressure), and hidden Markov models
  with latent weather states.

## 8. References

- T. W. Anderson and L. A. Goodman, "Statistical inference about Markov chains," *Ann. Math. Statist.*, 28(1), 1957.
- P. Billingsley, "Statistical methods in Markov chains," *Ann. Math. Statist.*, 32(1), 1961.
- R. Durrett, *Probability: Theory and Examples*, 5th ed., 2019.
- S. M. Kay, *Fundamentals of Statistical Signal Processing: Estimation Theory*, Vol. 1, 1993.
- F. Pan et al., "A constrained stochastic weather generator for daily mean air temperature and precipitation," *Atmosphere*, 12(2), 2021.
- scikit-learn developers, "Clustering: K-means."
