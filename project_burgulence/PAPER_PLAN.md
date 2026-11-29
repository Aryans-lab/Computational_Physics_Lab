# What to do about a paper

**Written 13 November 2026.** This is a decision document, not a plan document.
It exists because the previous three rounds of review — the strategist's, mine,
and the critique of mine — were all arguing about *which* ambitious option to
pick, when the run we actually did (`E6`) says something that changes the
answer.

---

## 1. The short version

1. **Do not start a solo paper this semester.** Not because you can't, but
   because a paper without a co-author who can vouch for the numerics will not
   survive refereeing, and because everything below needs a much bigger compute
   campaign than a course deadline allows.
2. **Do this instead, in this order:** finish and defend the DIY project (it is
   already good, and E6 makes it stronger) → send one email to Prof. Basak with
   a *finished result* attached → let the paper grow out of a supervised
   project, not out of a sprint.
3. **The paper that is actually there** is not "Burgulence, but with WENO5". It
   is: *the standard way of measuring Burgulence scaling exponents is biased,
   and here is the exact calibration.* That claim we can already support with
   numbers. Details in §4.

---

## 2. What E6 found (and why it settles the argument)

E6 takes the exact Cole–Hopf solution and pushes it through *the same
estimator* E4 used — same 24 flows, same seeds, same fit window (30–120 grid
points), same `S_p(r) = <|Δu|^p>`.

| p | E4 measured (spectral) | exact solution, same estimator | difference |
|---|------------------------|--------------------------------|------------|
| 1 | 0.924 ± 0.002 | 0.924 ± 0.005 | +0.000 |
| 2 | 0.996 ± 0.001 | 0.996 ± 0.012 | +0.000 |
| 3 | 0.943 ± 0.003 | 0.943 ± 0.019 | +0.000 |
| 4 | 0.918 ± 0.004 | 0.918 ± 0.024 | +0.000 |

Three things follow immediately.

**(a) The solver is not the problem.** The spectral scheme reproduces the
exact solution's exponents to the third decimal, with a relative L2 error of
8.9 × 10⁻⁴. Every difference from the theoretical min(p, 1) is already present
in the exact solution. So E4's "discrepancy with theory" was never a numerical
failure — it is a property of the measurement.

**(b) E4's error bars are 5–7× too small.** The ±0.003 quoted in
`results/e4_zeta.csv` comes from the regression residual of the log–log fit,
which knows nothing about realisation-to-realisation variation. Resampling the
24 realisations (bootstrap, 200 draws, which is what the reviewers kept asking
for) gives ±0.019 at p = 3 and ±0.024 at p = 4. The `window_spread` column was
already pointing at this — it is the same order as the honest error, and ten
times the quoted one.

**(c) The exponents are not converged, and that is the real story.** Holding
the window fixed and varying ν:

| ν | shocks per box | δ (grid pts) | spacing/δ | ζ₃ | ζ₄ |
|---|----------------|--------------|-----------|-----|-----|
| 0.008 | 2.3 | 18.0 | 57 | 1.064 | 1.064 |
| 0.004 | 2.4 | 8.9 | 108 | 0.980 | 0.962 |
| 0.002 | 2.7 | 4.5 | 200 | 0.943 | 0.918 |
| 0.001 | 2.7 | 2.2 | 400 | 0.924 | 0.897 |

ζ₃ moves by **0.14** as the viscosity changes by a factor of eight, in a box
that always contains the same two or three shocks. Whatever "the exponent" is,
this estimator is not measuring it.

**Why the box matters, not the viscosity.** `ic_e4` uses amplitudes a_k = 1/k,
so the k = 1 mode carries about 60% of the energy and the developed flow holds
roughly **2.7 shocks**, separated by ~890 grid points, in a periodic box of
2048. The nominal inertial range is therefore δ ≈ 4.5 dx to ~890 dx, i.e.
2.3 decades. But with only 2.7 shocks per box, ⟨|Δu|³⟩ at any given r is
averaged over 2.7 independent events, and the structure function carries
O(1) sampling noise that no amount of ensemble averaging can remove from the
log–log fit — it corrupts the fit itself.

This is exactly why `window_spread` was 0.010–0.047 while `stat_err` was
0.001–0.004. **The review's prescription (N_ens ≥ 500, bootstrap) fixes the
small error and leaves the large one untouched.** The honest fix is more shocks
per box — a wider box or a flatter input spectrum — not more realisations.

---

## 3. What else the schemes do

Same window, same 24 flows, ν = 0.002:

| scheme | relative L2 error | ν_eff/ν | ζ₃ | ζ₄ |
|---|---|---|---|---|
| exact | 4 × 10⁻¹⁶ | 1.00 | 0.943 | 0.918 |
| spectral | 8.9 × 10⁻⁴ | 1.00 | 0.943 | 0.918 |
| Lax–Wendroff | 2.8 × 10⁻³ | 1.05 | 0.946 | 0.921 |
| upwind, N | 3.6 × 10⁻¹ | 33.0 | 1.016 | 1.037 |
| upwind, N/2 | 8.6 × 10⁻¹ | 70.2 | 0.938 | 0.899 |
| upwind, N/4 | 1.2 | 79.1 | 1.005 | 1.003 |

ν_eff is the viscosity at which the exact solution best matches the scheme's
profiles — one number, fitted to the *field*, used to predict the
*statistics*. It does not predict them. upwind at N and upwind at N/4 have
similar ν_eff (33 vs 79) but ζ₃ of 1.016 vs 1.005, while upwind at N/2 sits at
0.938 — the ζ₃ values scatter by ±0.04 with no monotone trend.

**So the collapse hypothesis — "a scheme is just a more viscous fluid" — is
falsified on the statistics.** That is a negative result, but a clean and
useful one, and it is worth reporting: the profile error and the statistical
error of a shock-capturing scheme are not controlled by a single number. It
also means the "predict a scheme's statistical error from its effective
viscosity" paper idea (my Track B′ from last round) is dead as stated. Better
to know now than in month four.

---

## 4. The paper that is actually there

**Title candidate:** *How many shocks does a Burgulence measurement need? A
calibration of structure-function exponents against the exact solution.*

**Claim:** the scaling exponents of decaying Burgers turbulence are routinely
reported for boxes containing a handful of shocks, with error bars taken from
the regression and windows chosen by convention. Using the exact Cole–Hopf
solution as a controlled input, we show that (i) the estimator reproduces
theoretical exponents only when the box holds many shocks, (ii) in the
few-shock regime the bias at p = 3, 4 is 6–8% and depends on ν at fixed box
size, and (iii) the bias is a property of the estimator, not of the solver —
a spectral code with 10⁻³ relative error shows none of it. We give the
shock-density criterion above which the exponents are meaningful.

**What it needs before submission:**

- Boxes with 10–500 shocks per box: N up to 16384, and a flat input spectrum.
  (E6 already shows the direction: `ic_broad` gives 7.4 shocks and the
  exponents drop further, so the interesting regime is beyond it.)
- A convergence study in shock density, not just in ν.
- M ≥ 256 with bootstrap CIs, and *both* RNG families.
- One shock-capturing scheme with a genuinely nonlinear limiter (WENO5), to
  show the bias is not an artefact of linear schemes.
- The estimator written up precisely enough that someone can reproduce the
  window argument without our code.

**Honest odds:** moderate for a methods journal (*Journal of Computational
Physics* short communication, *Computers & Fluids*, *Physica D*), low for PRE.
Needs a supervisor. 3–4 months of real work.

---

## 5. Three routes, with costs

| route | what it is | venue | time | risk | APC |
|---|---|---|---|---|---|
| **A. Methods note** (§4) | the calibration study above | JCP / C&F / Physica D | 3–4 months, supervised | medium | $0 (subscription) |
| **B. Pedagogical paper** | "two traps in computational Burgulence": ν_eff = ½uΔx(1−C), and the inertial window; both quantified with the exact oracle | Eur. J. Phys. / Am. J. Phys. | 5–6 weeks | low | $0 |
| **C. Software paper** | the benchmark suite itself: 5 solvers, verified FFT, Cole–Hopf oracle, 15 tests, one-command pipeline + Zenodo DOI | JOSE | 2–3 weeks | low–medium | $0 |

**My recommendation: B first, A if Basak is willing.** Reasons:

- B is achievable this academic year without a compute campaign, and it is a
  *real* peer-reviewed paper. Everything it needs is already measured: E6's
  Table in §3 gives the ν_eff relation quantitatively, E5 gives the
  N-dependence, and the Cole–Hopf band-limited interpolation pitfall is
  documented in `LITERATURE.md`.
- B is also the natural seed for A: the referees' reports on B tell you what A
  should argue.
- C is a good fallback and costs almost nothing, but ask the editor whether a
  course benchmark suite is in scope before writing it.

Caveat on B: EJP and AJP both expect a *physics* lesson, not a code review.
The lesson here is real and quantitative — "the grid is more viscous than the
fluid, and here is by how much, and here is what it costs you" — but the
writing has to be aimed at a reader who will never run this code.

---

## 6. What has to be true (kill criteria, unchanged)

1. If the shock-density sweep does not show ζ_p → min(p,1) as shocks per box
   grows, then there is nothing to calibrate and route A dies → route B.
2. If ζ_p is stable to ±0.02 across legitimate windows once the box holds
   ≥ 50 shocks, then the whole "bias" story collapses to "use a bigger box",
   which is not a paper → route B.
3. If Basak says no, route B still works; route A does not.

---

## 7. What to send Prof. Basak

Short, with a result attached, not an idea:

> Sir, for the DIY project on Burgulence I ran an extra check: I solved the
> same 24 random initial conditions exactly (Cole–Hopf) and pushed them through
> the same structure-function estimator. The exact solution gives ζ₃ = 0.943 —
> identical to my numerical value — so the deviation from the theoretical
> min(p,1) is a bias of the measurement and not of the scheme. The bias moves
> by 0.14 when I change ν at fixed box size. I think this is worth writing up
> as a short methods note on how many shocks a box needs before these exponents
> mean anything. Could I discuss it with you? — Aryan

---

## 8. What not to do

- **Don't submit to SciPost.** It is a high-bar general journal; a single-box
  1-D Burgers calibration will be desk-rejected and the rejection will cost
  you six weeks.
- **Don't chase the 4–8 week timeline from the strategist review.** E6 alone
  took twelve minutes of compute and produced a result that killed one of the
  plan's central hypotheses. Real campaigns iterate like that for months.
- **Don't add WENO5 "for completeness" until the box-size question is
  settled.** You will spend a week on a limiter and learn nothing about the
  bias.
- **Don't quote ζ_p = 0.943 ± 0.003 again.** Quote ± 0.019, and say it is a
  bootstrap over realisations. The old number is defensible only as a fit
  error, and a referee will find that out.

---

# Part 2 — after the DIY project was submitted (14 Nov 2026)

The project is presented and graded. The question is now only "is there a paper
here?", so three exploratory sweeps were run against the exact solution. They
do not support the plan in §4, and it is better to say so.

## What was measured

**Sweep 1 — shock density.** N = 2048, ν = 0.002, T = 2, exact solution, flat
input spectrum with n_modes = 2 … 128, M = 12:

| n_modes | shocks/box | ζ₃ | ζ₄ |
|---|---|---|---|
| 2 | 1.9 | 0.896 | 0.861 |
| 4 | 2.7 | 0.855 | 0.804 |
| 8 | 3.9 | 0.958 | 0.970 |
| 16 | 5.7 | 0.874 | 0.801 |
| 32 | 7.3 | 0.855 | 0.775 |
| 64 | 8.4 | 1.026 | 1.064 |
| 128 | 10.2 | 1.063 | 1.041 |

No trend in the number of shocks. §4 assumed the exponents would climb to
min(p,1) as the box fills with shocks; they wander instead.

**Sweep 2 — larger scale separation.** N = 8192, ν = 3 × 10⁻⁴, 12 shocks,
δ = 7.4 dx, spacing = 683 dx (a 1.8-decade inertial range), exact solution:
ζ₃ = 0.952 ± 0.05, ζ₄ = 0.97 ± 0.10. Consistent with min(p,1), but no better
than N = 2048.

**Sweep 3 — bootstrap error per family** (300 resamples, M = 12):

| n_modes | ζ₃ | ζ₄ |
|---|---|---|
| 2 | 0.896 ± 0.012 | 0.861 ± 0.021 |
| 8 | 0.958 ± 0.084 | 0.970 ± 0.147 |
| 32 | 0.855 ± 0.027 | 0.775 ± 0.035 |
| 64 | 1.026 ± 0.072 | 1.064 ± 0.121 |

## What this means

1. **The error on ζ_p is between 0.01 and 0.15**, depending on the initial
   condition — not 0.003, and not even a single number. E4's ±0.003 is wrong
   by one to two orders of magnitude.
2. **Within a single family the bias is real**: n_modes = 2 gives
   ζ₃ = 0.896 ± 0.012, which is eight standard errors from 1, using the *exact*
   solution. That is not noise and it is not the scheme.
3. **The bias depends on the initial condition**, so ζ_p measured this way is
   not a universal number in the finite-ν regimes people actually simulate.
   This is consistent with the spread of exponents reported in the literature,
   and it is a real question — but answering it is a research programme, not an
   afternoon.

## Revised assessment

The §4 paper ("how many shocks does a measurement need") is **not supported**:
there is no shock-density threshold to find. What exists instead is:

- a validated codebase (21 tests, exact oracle, round-off agreement between the
  from-scratch and numpy paths);
- a stable Cole–Hopf formulation that keeps working to ν = 10⁻³, where the
  textbook form underflows (a small but genuine technical contribution);
- a quantified demonstration that the usual estimator is IC-dependent at fixed
  (N, ν, T), computed from the exact solution.

That is a good *foundation*. It is not a paper yet, and no amount of writing
will make it one — the missing piece is a systematic study of the IC
dependence, which is 6–10 weeks of supervised work.

## So what to submit, now

| route | what is ready | what is missing | time |
|---|---|---|---|
| **Software / benchmark paper** (SoftwareX, JOSE) | everything: code, tests, docs, one-command reproduction | a 4-page software description; venue check | 2–4 weeks |
| **Teaching note** (EJP, AJP) | ν_eff measured, the window trap quantified, the underflow fix | a clean narrative for a non-specialist reader | 4–6 weeks |
| **Research paper** (§4, revised) | the question and the instrument | the campaign, and an advisor | 6–10 weeks, supervised |

**Recommendation: write the software paper first.** It is the only one where
the artefacts already exist, it is genuinely peer reviewed, it costs nothing,
it gives the code a citable DOI, and it does not require you to defend a
physical claim you have not yet pinned down. The teaching note follows
naturally, and the research paper follows that — with Basak.
