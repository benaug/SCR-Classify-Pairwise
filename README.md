# SCR-Classify-Pairwise

Latent-identity spatial capture-recapture (SCR) models that use pairwise match scores among observed samples. The models jointly estimate density, abundance, detection parameters, activity centers, sample identities, and the match/nonmatch score distributions in R and NIMBLE.

## Models and files

The filename identifies both the encounter observation model (`obs`) and the pairwise score distribution (`score`). Each combination has a standard and a validation-enabled version. Append ` validate` to a space-separated filename suffix or `.validate` to a dot-separated suffix.

| Observation model | Score distribution | Filename suffix |
|---|---|---|
| Poisson | Poisson | `obsPoisson scorePoisson` |
| Poisson | Categorical | `obsPoisson scoreMultiCat` |
| Bernoulli | Poisson | `obsBernoulli scorePoisson` |
| Bernoulli | Categorical | `obsBernoulli scoreMultiCat` |

Each version has five scripts (40 R model scripts in total). For example, the Bernoulli/Poisson-score version contains:

- `sim.SCR.pairwise.obsBernoulli.scorePoisson.R`: simulate capture histories and scores.
- `init.data.SCR.pairwise.obsBernoulli.scorePoisson.R`: initialize latent identities and encounter histories, membership and activity centers.
- `NimbleModel SCR pairwise obsBernoulli scorePoisson.R`: model and priors.
- `Nimble Functions SCR pairwise obsBernoulli scorePoisson.R`: custom likelihoods and MCMC samplers.
- `testscript SCR pairwise obsBernoulli scorePoisson.R`: simulate, initialize, configure, compile and fit.

Run the desired testscript from the repository root in a fresh R session. Restart R between versions because custom NIMBLE functions use common names. Each version is self-contained within its five scripts, so versions can be modified independently. The posterior test and automated test runner are repository-wide utilities. Requires NIMBLE and coda.

The standard and validation-enabled versions target the same posterior when no validation labels are supplied. Both use the component-based sampler architecture, with singleton components in standard versions. Standard versions reject nonzero validation labels.

## Observation models

Both observation models use a half-normal detection kernel. For Poisson counts, the encounter-rate function is

$$\lambda_{ij}=\lambda_0\exp\left(-\frac{\|s_i-X_j\|^2}{2\sigma^2}\right).$$

Activity centers are uniformly distributed over the rectangular state space. The population model is `N ~ dpois(D*area)`. The original uniform priors for density and spatial scale are retained. For Poisson observations, `lam0` is a baseline encounter rate with a `Uniform(0,5)` prior. For Bernoulli observations, `lam0` is the baseline per-occasion detection probability with a `Uniform(0,1)` prior. The existing variable names `lam0` and `lam` are retained in both models for code compatibility.

Simulation uses a single positive integer `K`, the number of occasions, with every trap operating on every occasion. Fitting allows trap-specific operation as described below. No fractional or greater-than-unit effort adjustment is used.

**Poisson:** At an operating trap-occasion, `y[i,j,k] ~ Poisson(lambda[i,j])`. The fitted likelihood aggregates counts over occasions within each trap, so `y.true` is `M x J` and uses `K1D[j]`, the number of operating occasions at trap `j`, as the multiplier of `lambda[i,j]`. Supply `data$K1D` as a vector of J integers between 0 and K; it defaults to `rep(K,J)`. Captures at traps with zero operating occasions are rejected. The sample-level trap and occasion indices are retained. The combinatorial correction for assigning distinguishable samples to individuals is proportional to the product of individual trap-count factorials; terms involving observed totals and operating occasion counts alone cancel in MH ratios. There is no upper limit of one sample per trap-occasion. The classical CR hurdle-Poisson observation model is not substituted for this original SCR Poisson model.

**Bernoulli:** The conventional half-normal detection probability per operating occasion is

$$p_{ij}=p_0\exp\left(-\frac{\|s_i-X_j\|^2}{2\sigma^2}\right),$$

where `lam0` represents $p_0$ and `lam[i,j]` represents $p_{ij}$. Supply `data$K2D` as a binary J x K matrix: 1 denotes an operating trap-occasion and 0 an inactive cell. It defaults to `matrix(1,J,K)`. At operating cells the detection probability is exactly `p[i,j]`; inactive cells require zero captures and contribute zero log likelihood. This is the conventional probability half-normal, not the hazard half-normal.

An individual may be captured at more than one trap on a given occasion, and at the same trap on different occasions, but cannot be captured twice at the same trap on the same occasion. To preserve this constraint, `y.true` is an `M x J x K` array indexed directly by individual, trap and occasion. The fused `dBernoulliMatrix` likelihood evaluates each individual's complete `J x K` encounter history, and no combinatorial correction for sample assignments is needed.

The latent state contains `ID`, `z`, `N`, `s`, `y.true`, and derived quantities `capcounts` and `n`. For included individuals, `lam` contains the per-trap rate (Poisson) or per-occasion probability (Bernoulli) vector; it is zero for excluded individuals. No sample may be assigned to an excluded individual.

## Pairwise scores

Poisson pairwise scores use separate means `lambda.match[1:2]` for matching and nonmatching identities. These are toy distributions that may not be appropriate for the scores produced by real image-matching algorithms. No score-mean ordering is imposed.

The log likelihood ratio (LLR) is the log density of a score under the match distribution minus its log density under the nonmatch distribution.

The MultiCat versions accommodate multiple classifiers with a common number of categorical outcomes and distinct match/nonmatch categorical probability vectors. At least two classifiers are required by the current NIMBLE implementation. Set `shared.score.pars` to TRUE for fully shared parameters, FALSE for classifier-specific parameters, or explicitly set `score.group` (e.g., `c(1,1,2)` for partial sharing). The simulated distributions can differ from the fitted grouping. In the test scripts, `simulate.classifier.specific` controls the optional three-category simulation example; `shared.score.pars` controls the fitted grouping. Simulation and fitted groupings need not coincide. The supplied test scripts simulate and fit classifier-specific distributions by default.

All observed upper-triangle scores are retained in one fused `dPairScores()` node. Missing scores (including only one classifier's score for a pair) are omitted. Both ID samplers convert their setup copy of the score array to double storage to preserve missing values in compiled NIMBLE. Pairwise scores are assumed conditionally independent given the latent IDs and score parameters. The custom samplers evaluate individual pairwise log densities rather than distribution-specific sufficient statistics, so the implementation can be adapted to other score distributions.

## N-prior data augmentation

These models use unordered-z [N-prior data augmentation](https://github.com/benaug/SCR-N-Prior-Data-Augmentation). Rather than specifying independent Bernoulli priors on population membership indicators (`z`), we place a prior directly on abundance (`N`). A fixed superpopulation of `M` slots is used, with `sum(z)=N`. Conditional on `N`, all valid membership configurations are equally probable, with probability $1/\binom{M}{N}$. Included individuals need not occupy consecutive slots. Custom joint updates of `N` and `z`, including birth-split/death-merge proposals, account for this conditional prior and their proposal probabilities.

The current SCR models use `N ~ dpois(D*area)`. Activity centers remain in the model for all slots, including excluded individuals.

Choose `M` large enough that posterior mass near the augmentation limit is negligible in an ecological analysis. The posterior tests deliberately use a small `M`, with the same truncation in the reference calculation and MCMC.

Under homogeneous nonspatial detection ($M_0$) and a Poisson abundance prior, the number of undetected individuals has a truncated Poisson full conditional with mean $\lambda_N(1-p_y)^K$ before truncation and upper limit `M-n`. This permits a joint Gibbs update of abundance and membership. In SCR, conditional detection probabilities differ across augmented activity centers, so this homogeneous Gibbs update does not apply directly. We retain the more general Metropolis–Hastings (MH) update to facilitate extensions involving individual detection heterogeneity, spatial detection and additional individual-level latent variables.

Alternatively, a semi-complete data likelihood could integrate over the encounter histories and latent individual-level variables of undetected individuals. This removes the need for membership indicators and an abundance augmentation limit, potentially reducing computational cost and improving mixing. However, extensions involving heterogeneity or spatial detection may require numerical integration to calculate the marginal probability of remaining undetected. Data augmentation also provides a fixed-dimensional representation for split–merge proposals involving individual-level latent variables. We retain it for its flexibility.

## Validation-enabled versions

The validation-enabled versions assume error-free human pair labels.

### Simulation and validation design

The validation controls are near the beginning of each test script:

```r
n.validate <- 100
validation.strategy <- "high"
validation.fraction <- NULL
validation.score <- NULL #defaults to rough design parameters
validation.prior <- 0.02
validation.strata <- 5
validation.seed <- NULL
```

`n.validate` specifies the absolute number of pair reviews (not the number of confirmed matches). Set it to zero to disable validation. Alternatively set `n.validate=0` and `validation.fraction` to a number in [0,1]. The fraction is applied to eligible observed-score pairs and rounded to the nearest integer. Budgets exceeding the eligible number of pairs are capped with a warning.

| Strategy | Selection rule |
|---|---|
| `random` | Uniform random sample without replacement. |
| `high` | Poisson: highest raw score. MultiCat: highest summed design LLR across observed classifiers. Random tie breaking. |
| `match-favoring` | Largest approximate match log odds first, based on design score parameters. In MultiCat this gives the same ranking as `high` for a fixed prior; in Poisson it also works when matches have lower scores. |
| `ambiguous` | Approximate match log odds closest to zero (pairwise match probability closest to 0.5). |
| `stratified` | Approximately equal effort across equal-sized strata based on ranked log likelihood ratios; random sampling within strata. |

`validation.score` and `validation.prior` are fixed design inputs, not inferred from the simulation's true identities. For Poisson, supply two means; `NULL` defaults to `c(16,6)`. For MultiCat, supply a shared 2 x n.cat matrix or a classifier x 2 x n.cat array of positive normalized design probabilities, independently of fitted parameter groups. `NULL` (the MultiCat default) constructs rough probabilities favoring category 1 for matches and the last category for nonmatches. MultiCat ranks evidence by the sum of observed classifier LLRs; a pair is eligible if at least one classifier score is observed, and missing classifier scores contribute zero. The `stratified` strategy uses this summed LLR rather than arbitrary category numbers. For the two log-odds strategies the ranking is based on `qlogis(validation.prior) + log f_match(score) - log f_nonmatch(score)`. No strategy uses true labels to choose the pairs. The simulator reveals their true labels only after selection. Bernoulli simulations exclude pairs of samples from the same trap on the same occasion from human review because these pairs are already known nonmatches. Pairs from different traps on the same occasion remain eligible. Pairs with no observed score are not selected by the simulation design; real validation labels may still be supplied for such pairs.

To compare validation strategies or budgets on exactly the same simulated dataset, simulate once and call the simulator's `validate.pairs()` helper again:

```r
data.high <- validate.pairs(data,n.validate=50,validation.strategy="high",validation.seed=123)
data.random <- validate.pairs(data,n.validate=50,validation.strategy="random",validation.seed=123)
data.ambiguous <- validate.pairs(data,n.validate=100,validation.strategy="ambiguous",
                                validation.score=c(16,6),validation.prior=0.02,validation.seed=123)
data.none <- validate.pairs(data,n.validate=0)
```

This helper replaces the validation matrix rather than accumulating previous reviews. It leaves the simulated capture histories, IDs, and scores unchanged. For a real-data analysis, provide the observed validation matrix directly instead of using this simulation helper.

Spatially targeted validation could also be designed using observed trap locations, but is not implemented as an additional simulated strategy here.

### Likelihood and initialization

The `data$validation` matrix has dimensions `n.samples x n.samples`, with 0 or NA for unknown comparisons, 1 for confirmed matches and 2 for confirmed nonmatches. Either triangle can be supplied; conflicting labels are rejected and preprocessing normalizes the matrix to the upper triangle. Validation labels may be supplied even for pairs with missing scores.

`prepare.validation()` constructs transitive connected components of confirmed matches, rejects contradictory labels and propagates cannot-link restrictions across components. For Bernoulli observations, components sharing any trap-occasion cell are incompatible. A confirmed-match component containing two samples in the same trap-occasion cell is rejected. Confirmed matches across traps within an occasion are allowed.

The fused `dPairScores()` distribution retains every observed score exactly once but returns zero probability (negative infinity on the log scale) if any supplied validation label is contradicted. With all scores retained and selection based only on observed scores or other observed data, the selection mechanism is ignorable. No second score likelihood, score truncation correction or inverse-probability weighting is required. This does not imply finite-sample unbiasedness, guarantee identifiability or remove the conditional-independence assumption for scores. Human validation errors would require a different model.

Initialization uses complete-linkage clustering with minimum pairwise score LLRs, spatial weights calculated from component capture centroids, and hard compatibility constraints. The initializer never separates a confirmed-match component. Detected activity centers start at their capture centroids and excluded centers are drawn uniformly. Increase `M` or revise initialization parameters if a compatible starting partition cannot be constructed. `initTrue=TRUE` is available for simulated-data checks, and `cluster=FALSE` starts with each confirmed component as its own detected individual.

## Custom MCMC samplers

### Fixed-N identity updates (`IDSampler`)

The sampler sweeps systematically over confirmed-match components (singleton samples in the absence of confirmed matches). For a component with `m` samples and mean capture location `xbar`, the spatial recipient weights for included individuals are proportional to

$$w_i\propto\exp\left(-\frac{m\|s_i-\bar x\|^2}{2\sigma^2}\right).$$

The normalized spatial distribution is mixed with a small uniform distribution (`id.uniform`, default 0.05) over all included IDs, including the source. A draw of the source is a self-transition. Because membership, activity centers and the focal component are unchanged, the same proposal weights apply for the reverse focal move. The MH ratio includes `log(w[source])-log(w[recipient])` using the actual mixture probabilities. The proposal exploits space without imposing a hard spatial cutoff. The spatial weights correspond to the product of encounter rates at capture locations for Poisson and the product of detection probabilities at capture locations for Bernoulli at operating cells. In both models the full encounter likelihood is used in the MH ratio.

For Poisson observations, a component can be transferred to any compatible included individual. The sampler includes the combinatorial correction for sample assignments. For Bernoulli observations, a component can be transferred if its cells are unoccupied at the recipient, or exchanged with a single overlapping recipient component if both resulting encounter histories are compatible. Overlap at different traps in the same occasion is not a conflict. Exchanges involving multiple overlapping recipient components are currently rejected. Full affected encounter likelihoods and local score differences are used, not merely the spatial proposal weights.

### Abundance updates (`zSampler`)

The N-prior MH add/remove sampler. It updates `N` and one undetected individual's membership simultaneously, recalculates that individual's rate or probability vector and encounter likelihood, and accounts for the N-prior augmentation and proposal corrections. Detected individuals are never deactivated by this sampler. `z.ups` controls the number of proposals.

### Birth-split / death-merge updates (`IDSamplerSM`)

The joint sampler extends the classical CR split-merge algorithm to jointly change sample assignments, population membership, abundance and **both affected activity centers**. It does not rely on a previously excluded individual's arbitrary activity center being close to the relevant captures.

**1. Anchor selection.** Fixed anchor weights are constructed from the observed score evidence plus a spatial contribution to the log proposal weight derived by integrating products of half-normal detection kernels. For two components with sample counts $m_a,m_b$, capture centroids $\bar x_a,\bar x_b$, and $h=m_am_b/(m_a+m_b)$, the spatial contribution to the log proposal weight is

$$\log\left(\frac{A h}{2\pi\sigma_{\mathrm{anchor}}^2}\right)-\frac{h\|\bar x_a-\bar x_b\|^2}{2\sigma_{\mathrm{anchor}}^2}.$$

This approximation comes from integrating products of half-normal kernels over an unbounded plane with uniform AC density $1/A$. It ignores the bounded state space and nondetections and is used only to construct proposals. The score LLR uses fixed `score.init` and the spatial term uses fixed initial `sigma.anchor`. Neither depends on current IDs or current MCMC parameters. `sm.anchor.spatial` controls the contribution of spatial information to the anchor weights. The mixture uses uniform weights and weights favoring probable matches, the latter proportional to `plogis()` of the combined score and spatial log weights. The default mixture probabilities are 0.05 and 0.95, respectively, with a positive uniform component retaining support. Incompatible anchors are excluded; orientations are equiprobable. The selection probabilities cancel conditional on the ordered anchor pair and mixture component.

**2. Split and merge proposals.** If both anchors have the same identity, choose an excluded ID uniformly and propose a split; if none is available, reject. Otherwise propose a merge retaining the first anchor's ID and deactivating the second's. Reject merges that violate any cross-component validation or Bernoulli cell constraint. Allocate non-anchor components in a fixed component order, using their summed score LLRs to the two partial groups plus a spatial contribution calculated from their running capture centroids. For assignment to side `a`, the spatial part of the proposal log weight, up to a common constant, is

$$\log\left(\frac{m_a}{m_a+m_g}\right)-\frac{m_am_g\|\bar x_a-\bar x_g\|^2}{2\sigma^2(m_a+m_g)}.$$

Here `sigma` is the current spatial scale, unchanged during this proposal; `sm.spatial` controls the contribution of this spatial term. The allocation probability is clipped away from 0 and 1. For a merge, the reverse split proposal probability is calculated using the same fixed component order, assigning each component to its original group and accumulating the log probabilities of those assignments. Confirmed-match components are indivisible. The forward/reverse split allocation probabilities use the same score parameters, spatial scale, anchors and partial centroids, independently of the proposed ACs.

**3. Joint activity-center proposals.** Define $g_C(s)$ as a mixture of a rectangular uniform distribution and a bivariate normal distribution centered at the capture centroid of group $C$, independently truncated on each coordinate to the rectangular state space. Its normal-component SD is `sm.ac.scale*sigma/sqrt(number of samples)` with a small positive minimum allowed value. The uniform component `sm.ac.uniform` (default 0.1) preserves support throughout the state space. Both the normal truncation constants and the mixture density are included in the proposal probabilities.

For a split, propose new activity centers independently from $g_a$ and $g_b$ for the two proposed groups. The reverse merge would propose the pooled center from $g_{a\cup b}$ and refresh the deactivated center uniformly. For a merge, do exactly that, evaluating the original two detected centers under the reverse split densities. This lets the surviving center move toward the merged group's captures and lets both split centers move toward their respective captures. The full forward/reverse AC proposal correction for a split is

$$\log g_{a\cup b}(s_a^{old})-\log A-\log g_a(s_a^{new})-\log g_b(s_b^{new}).$$

For a merge it is

$$\log g_a(s_a^{old})+\log g_b(s_b^{old})-\log g_{a\cup b}(s_a^{new})+\log A.$$

All AC prior densities cancel because they are uniform on the same rectangle, including for excluded slots. If the AC density model is changed (e.g., inhomogeneous density or a nonrectangular habitat mask), both the target-density and proposal corrections must be revisited. These formulas are not automatically valid for other state-space geometries or individual AC priors.

**4. Metropolis–Hastings ratio.** The ratio includes the full affected encounter history likelihoods (including nondetections), change in N prior, pairwise score difference, Poisson combinatorial factor for sample assignments when applicable, and the allocation and AC proposal ratios. For a split, the augmentation prior and uniform excluded-ID selection cancel to `log(N+1)`; the allocation correction is `-log.p.split`. For a merge the respective terms are `-log(N)` and `+log.p.split`. The AC proposal correction above is additional. The spatial proposal weights do not enter the target likelihood. Only cross-group score pairs change, so their LLR is counted once, with negative sign for a split and positive sign for a merge.

**5. Updating model state.** Linked lists limit score differences and compatibility checks to affected groups. Only the two affected encounter rows and AC-dependent rate or probability vectors are recalculated during a joint proposal. On rejection, activity centers, membership, abundance, encounter rows and their affected log probabilities are restored. On acceptance, the linked lists and excluded-ID list are updated. The full score likelihood, derived capture counts and detected abundance, and saved MCMC state are synchronized after the sweep rather than after every proposal.

The testscript settings include:

```r
use.SM <- TRUE
sm.ups <- 100
sm.anchor.probs <- c(0.05,0.95) #uniform, match-favoring
sm.anchor.spatial <- 1
sm.spatial <- 1
sm.ac.scale <- 1.5
sm.ac.uniform <- 0.1
id.uniform <- 0.05
sm.report <- 0
```

The proposal scales and mixture weights are starting values, not empirically optimized settings. Diagnostics report attempts, acceptances and MH probabilities for splits and merges using uniform weights or weights favoring probable matches. If no compatible anchor pairs are available, split–merge proposals are disabled.

`sm.anchor.spatial=0` recovers score-only anchor weighting; `sm.spatial=0` recovers score-only sequential allocation, but the AC proposals remain spatially informed. Diagnostics include rejected incompatible merges and splits at `N=M`.

### Activity center updates (`sSampler`)

The AC sampler for all slots: included activity centers use a symmetric adaptive random walk and excluded activity centers are drawn from the uniform prior. Both the joint split-merge proposals and these ordinary AC updates are needed; split-merge moves alone are not a replacement for updating individual ACs.

### Potential mixing limitations under extensive validation

The Bernoulli ID sampler supports exchanges of at most one overlapping recipient component. Confirmed-match components may span many trap-occasion cells, so exchanging a focal component can require simultaneous reassignment of several recipient components. Such moves are not implemented. Although some configurations may be reached through intermediate transfers and split–merge moves, mixing may deteriorate if intermediates have low posterior mass. Assess mixing under extensive validation. This particular overlap limitation does not apply to the Poisson observation model. More generally, strong spatial or score evidence can create poorly mixing partitions even when the sampler is correct. Irreducibility has not been established for every possible validation configuration.

## Numerical safeguards

- Both `IDSampler` and `IDSamplerSM` convert the setup copy of `control$scores` to double using `storage.mode(scores) <- "double"` to preserve missing scores in compiled NIMBLE.
- Local pairwise score differences use individual pairwise log densities rather than Poisson-specific sufficient statistics. Missing scores contribute nothing; MultiCat sums over observed classifiers.
- Both ID samplers synchronize `capcounts` and `n` with `mvSaved` after accepted sweeps, alongside IDs and cached likelihoods.
- Full affected encounter histories are used in MH ratios, including nondetections. Validation constraints and Bernoulli restrictions are checked before accepting proposals.
- No score-mean ordering constraint is imposed.
- AC proposals include normal truncation constants and the uniform mixture density; excluded-slot ACs are retained. See the spatial split–merge derivation for assumptions about state-space geometry.

## Posterior tests of the custom samplers

`numerical posterior test samplers.R` compares the MCMC distribution of abundance and unlabeled identity partitions against an independently calculated reference posterior. Detection, score-distribution and abundance-prior parameters are held fixed. This tests latent-state updates, not parameter recovery.

### Reference posterior calculation

1. Construct a small fixed dataset with six samples and augmentation limit `M=7`. Integer scores include deliberately missing values; MultiCat can include a pair with only one classifier missing.
2. Enumerate all 203 unlabeled partitions before constraints, discard incompatible partitions, and consider every feasible abundance from detected abundance `n` to `M`.
3. Integrate each possible individual encounter likelihood over its uniformly distributed AC using tensor-product Gauss–Legendre quadrature, including a separate integral for all-zero histories. Calculate joint posterior probabilities using the Poisson abundance prior, score likelihood, encounter likelihood, combinatorial correction for sample assignments when applicable and the label multiplicity $N!/(N-n)!$. Normalize over admissible partitions and N.
4. Compile the selected model and run the specified samplers, always including ordinary AC updates. Discard burn-in and compare posterior frequencies with the reference. Relabel IDs by order of first appearance to remove arbitrary individual labels.

The reference is computed at two quadrature orders and the joint TV difference must be below `1e-6` before running MCMC. This is a convergence diagnostic, not a rigorous quadrature error bound.

The test includes samples from different traps in the same occasion, distinct samples in the same trap-occasion cell, an inactive trap-occasion in the Bernoulli test, unequal K1D in the Poisson test, integer missing scores and a deliberately small augmentation limit. The default missing-score pair is from the same trap on different occasions, so it is not structurally prohibited from matching. In the validation case, the known match is from different traps on the same occasion, explicitly testing the SCR-specific Bernoulli constraint. The Poisson test includes repeat captures of one individual in the same cell.

### Running individual tests

Restart R (Ctrl+Shift+F10), open the posterior test from the repository root, edit the settings and source the script. Restart R between model variants.

```r
obs <- "Bernoulli" #"Poisson" or "Bernoulli"
score <- "Poisson" #"Poisson" or "MultiCat"
validation.mode <- "none" #"none", "zero" or "validate"
samplers <- c("Z","SM") #c("ID","Z"), c("Z","SM") or c("ID","Z","SM")
niter <- 300000
seed <- 1
lambda.N <- 4
napair <- c(2,6)
shared.score.pars <- FALSE #MultiCat only
burn <- 0.1
quad.order <- 48

```

Use 1,000 iterations for a quick compilation and execution check, then longer chains for posterior comparisons. Test `ID+Z`, `Z+SM` and `ID+Z+SM` separately so that one identity-update mechanism cannot conceal deficiencies in another. Validation mode `none` uses the standard model; `zero` uses the validation-enabled implementation without labels; `validate` supplies a confirmed match and nonmatch. Standard and zero-validation versions should have the same reference posterior for identical data and parameters; their MCMC trajectories need not be identical. Increasing `lambda.N` (e.g., to 20) tests behavior near `M`. For MultiCat, test both shared and separate parameters.

Use an unconstrained missing-score pair with reference match probability appreciably greater than zero and less than one to test missing-score handling. The pair in the example spans different occasions at the same trap. Set `napair <- integer(0)` to disable deliberately missing scores.

### Interpreting the results

Total variation distance (TV) is half the sum of absolute differences in probability across the states of two distributions. It ranges from zero (identical distributions) to one (disjoint support).

| Output | Interpretation |
|---|---|
| `TV(N)` | Difference between reference and sampled marginal abundance distributions. |
| `TV(partition)` | Difference between reference and sampled distributions of unlabeled identity partitions. |
| `TV(joint)` | Difference between reference and sampled joint distributions of abundance and identity partitions. This checks their association as well as their marginal distributions. |
| `TV(half vs half)` | Difference between partition distributions in the two halves of the retained chain; an informal reference for Monte Carlo variability and mixing, not a formal significance test. |
| `E[N] reference` and `mcmc` | Reference and sampled posterior mean abundance. Agreement alone is insufficient to establish correctness. |
| `Missing-score pair match probability` | Reference and sampled probability that the deliberately missing-score pair shares an identity. |
| `N reference` and `N MCMC` | Reference and sampled probabilities for each feasible abundance, in increasing order. |
| Top six partitions | Reference and sampled probabilities of the six most probable reference partitions. For example, `122314` assigns samples 1 and 5 to one individual, samples 2 and 3 to another, and samples 4 and 6 to two other individuals. |
| State check / stored and recalculated log probability | Cached model log probability and the result of recalculating it at the final state; these should agree numerically. The script also checks sampled support and final ID, encounter history, capture count, membership, and abundance consistency. |

`check.SCR.state()` independently reconstructs encounter histories and checks membership, abundance, validation, Bernoulli trap-occasion constraints, AC support, cached rate/probability vectors and stored versus recalculated log probability.

Agreement provides evidence of sampler correctness for tested cases, not a proof for all datasets or evidence of adequate parameter recovery or mixing on realistic datasets.

### Automated testing and assessment

Open the self-contained `run all tests.R` in RStudio from the repository root. The same runner works in the CR and SCR repositories and detects the model family. No additional packages are needed for the runner itself; individual tests require the model dependencies.

```r
test.level <- "full" #"quick" or "full"
n.cores <- 4
niter.quick <- 1000
niter.full <- 300000
seeds <- 1
tv.tolerance <- 0.03
half.tolerance <- 0.03
assessment.confidence <- 0.99
```

The default grid contains 36 configurations: two observation models, two score distributions, three validation modes and three sampler combinations. Each runs in a separate R process. Quick tests use fewer iterations to detect initialization, compilation, execution and state-consistency failures early; full tests perform the same checks and assess posterior agreement. Quick tests are optional. Expand the grid with `lambda.N.values <- c(4,20)`, `shared.score.values <- c(FALSE,TRUE)`, additional seeds or missing-score pairs (`napairs`). Score grouping is tested only where relevant. Parameter recovery simulations are not included.

The script ends with:

```r
test.summary <- run.tests()

test.assessment <- assess.tests()
```

Source the entire script to run and assess tests. To assess existing results without rerunning MCMC, load the settings and function definitions and execute only the last line. Both calls use `test.level` to select the results directory.

Results are saved in `automated tests/quick/` or `automated tests/full/`:

- `test.summary.csv`: settings, execution status, warnings/errors, elapsed time and posterior diagnostics.
- `test.results.rds`: reference and sampled posterior distributions, state checks and ordered joint-state indices in newer runs.
- Per-configuration `test.log`, `settings.rds` and `result.rds`: detailed output and resumable results.
- `test.assessment.csv` and `test.assessment.rds`: automated verdicts and reasons.

A failed or crashed process does not stop the remaining configurations. With `resume <- TRUE`, successful configurations are skipped if settings, source hashes and software versions match. Set `resume <- FALSE` to rerun. Editing source files or changing iteration counts can invalidate previous results.

The automated assessment checks execution, saved-state consistency, reference posterior equivalence between standard and zero-validation versions when both are available, and SCR quadrature convergence, posterior agreement. A status of `completed` means execution and state checks succeeded, not that posterior agreement is established.

| Verdict | Interpretation |
|---|---|
| `QUICK_PASS` | Execution, state and available reference checks passed; posterior accuracy not assessed. |
| `PASS` | Observed joint TV is consistent with estimated Monte Carlo error, the estimated upper bound on the true posterior TV discrepancy is within tolerance, and no mixing warning was flagged. |
| `SCREEN_PASS` | Older results without ordered draws meet joint and half-chain partition TV tolerances; this is a practical screen, not an autocorrelation-adjusted pass. |
| `REVIEW_SCREEN` | Older results exceed a screening tolerance; obtain ordered draws for a more informative assessment. |
| `REVIEW_POSTERIOR` | Discrepancy exceeds estimated Monte Carlo uncertainty, even if practically small. |
| `INCONCLUSIVE` | Insufficient precision or a mixing warning; longer runs, different initial states or improved proposals may be needed. |
| `FAIL_POSTERIOR` | Discrepancy exceeds the practical tolerance after accounting for estimated Monte Carlo uncertainty. |
| `FAIL_EXECUTION`, `FAIL_STATE`, `FAIL_REFERENCE`, `FAIL_ASSESSMENT`, `INCOMPLETE` | Inspect the reason and corresponding test log. |

The joint TV tolerance of 0.03 is a configurable practical accuracy requirement: a TV distance at most 0.03 bounds the difference in probability of any posterior event by three percentage points. It is not a universal statistical cutoff. For new full results, nonoverlapping batch means of joint-state indicators at two batch lengths (50 and 100 batches) account approximately for autocorrelation. Gaussian multiplier simulations estimate an upper confidence bound on Monte Carlo error measured in TV distance (`mc.radius` in the output), and the larger estimate from the two batch lengths is used. The triangle inequality gives approximate bounds on the true posterior TV discrepancy by adding or subtracting this estimated Monte Carlo error bound from observed TV (with the lower bound constrained to be nonnegative). The confidence level is per configuration, not familywise. The assessment also screens for unvisited reference mass, half-chain joint TV disagreement and sensitivity to batch length. At least 10,000 retained draws are required for this batch-means assessment.

These checks rely on adequate mixing and a Markov chain CLT. No finite-chain test establishes stationarity or correctness for every dataset. Investigate persistent discrepancies across longer chains or seeds; do not rerun passing tests solely because an assessment was generated.

### Testing status

All 36 full configurations passed the automated autocorrelation-adjusted assessment before the latest encounter-history restructuring. The current explicit `M x J` and `M x J x K` representations and revised operation inputs require renewed compilation and posterior testing; the earlier results do not verify those changes.

The current two-strategy split–merge anchor mixture (5% uniform, 95% match-favoring) requires renewed posterior testing; previous test results used the three-strategy implementation.

## Related work and repositories

[Capture-Recapture-Classify-Pairwise](https://github.com/benaug/Capture-Recapture-Classify-Pairwise) is the classical nonspatial counterpart.

[RoyleYoung](https://github.com/benaug/RoyleYoung) contains less-developed latent-ID spatial capture-recapture models for area or transect searches in which individuals themselves, rather than their sign, are detected. These models represent realized individual locations during sampling, distinguish availability within the searched area from detection conditional on availability, and allow density and within-home-range resource-selection covariates. Latent-ID versions use spatial information alone or combine it with Poisson or zero-inflated negative binomial pairwise scores. Split–merge updates are not currently implemented there.

See also Amanda Ellis's [PhD dissertation](https://uknowledge.uky.edu/statistics_etds/31/) for related nonspatial methods.
