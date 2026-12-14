# Simulation: rhythmic local h²

This checks whether GCTA REML with $G$ and $G\circ T$, as fitted in the pipeline (step 04), recovers known $h^2_{mes}$ and $h^2_{rhy}$. It also checks whether calling genes rhythmic from expression shifts $\hat h^2$.

The design follows PhenoCpp Simulator (Hivert et al. 2021, `github.com/vhivert/NonAddVar-AJHG-2021`, `PhenoCpp_Simulator/`): real genotypes, causal SNPs drawn uniformly, standardised genotypes, $N(0,1)$ effects, and every component rescaled to its exact realised variance. PhenoCpp has no rhythmic term, so the steps are reimplemented in R.

## Model

Additive model with each causal SNP's effect a cosinor in circadian time $\theta$:
$$\beta_j(\theta) = b_j + \gamma^c_j\cos\theta + \gamma^s_j\sin\theta .$$
Individual $i$ is observed once, at $\theta_i$. With $W_c$ the standardised genotypes of the $n_c$ causal SNPs, $c = (\cos\theta_i)$ and $s = (\sin\theta_i)$:
$$y = A\cos(\theta - \phi) + \underbrace{W_cb}_{g} + \underbrace{c\circ(W_c\gamma^c) + s\circ(W_c\gamma^s)}_{r} + \varepsilon .$$
With $b, \gamma^c, \gamma^s$ independent and iid, $\text{Var}(g) \propto G_c$ and $\text{Var}(r) \propto G_c\circ T$, where $T = cc' + ss'$ and $G_c$ is the GRM of the causal SNPs. $A\cos(\theta-\phi)$ lies in the span of the covariates $(\cos\theta, \sin\theta)$, so it cannot change $\hat h^2$ under the fitted model. It acts as a negative control, and it sets which genes the expression test calls rhythmic.

## One replicate (one gene)

1. **Seed:** `set.seed(1e5 * scenario + rep)`.
2. **Gene:** draw one gene uniformly from step 02's `genes.tsv` among those with at least 20 window SNPs. Extract its window, [start − 1 Mb, end + 1 Mb], from step 01's `genotypes/chr<c>` (all donors, MAF > 0.05) with plink2.
3. **GRM:** run `gcta --make-grm` on all window SNPs, as step 04. With `--n=<donors>`, a random subset of $n$ donors is then kept (rows and columns of $G$, and their genotypes), as a tissue's donors are a subset of the genotyped donors.
4. **Causal SNPs:** draw $n_c$ window SNPs uniformly. Export their allele counts and standardise them as $(x - 2\hat p)/\sqrt{2\hat p(1-\hat p)}$ with the sample $\hat p$. A missing genotype becomes 0 and a monomorphic SNP is dropped (PhenoCpp).
5. **Phases:** $\theta_i \sim U(0, 2\pi)$ per donor and $\phi \sim U(0, 2\pi)$ per gene.
6. **Effects:** $b, \gamma^c, \gamma^s \sim N(0, I_{n_c})$.
7. **Rescaling** to exact realised variance (centred, divisor $N$; PhenoCpp's `coeff * sqrt(h/var)`):
   - $g = W_cb$ to $h^2_{mes}$;
   - $r = c\circ(W_c\gamma^c) + s\circ(W_c\gamma^s)$ to $h^2_{rhy}$;
   - $\varepsilon \sim N(0, I)$ to $1 - h^2_{mes} - h^2_{rhy}$.
8. **Phenotype:** $y = A\cos(\theta - \phi) + g + r + \varepsilon$.
9. **Expression rhythm test:** OLS F test of $y \sim 1$ against $y \sim 1 + \cos\theta + \sin\theta$.
10. **Fit:** GCTA REML as step 04: $G$ and $G\circ T$ (`rhythmic_kernel()`), $(\cos\theta, \sin\theta)$ as qcovar, `--reml-no-constrain --reml-lrt 2`, algorithms 0/1/2 in turn, and the same degeneracy rule. With `--ncov=<k>`, $k$ extra $N(0,1)$ covariates per replicate join the qcovar (they have no effect on $y$; they use up degrees of freedom as GTEx's 15 PEER factors and sex do). With `--priors=he`, GCTA starts from the replicate's HE variance components (`--reml-priors-var`, step 11) instead of its own start ($V_p/3$ each, one EM step). GCTA's AI and Fisher steps have no step control and abort when $V$ stops being positive definite, which happens when the maximum has a negative component; a start near the maximum tests whether that is why fits fail.
11. **Haseman–Elston** (`he_minque0()` in `Code/R/he.R`, the function step 04c uses on GTEx): with $Q$ an orthonormal basis of the fixed effects $X = (1, \cos\theta, \sin\theta[, \text{covariates}])$ and $P = I - QQ'$, the residuals $\tilde y = Py$ have $E[\tilde y\tilde y'] = \sigma^2_g A_1 + \sigma^2_r A_2 + \sigma^2_e P$ with $A_1 = PGP$, $A_2 = P(G\circ T)P$. The three moment equations $\operatorname{tr}(A_kA_l)\,\theta_l = \tilde y'A_k\tilde y$ (MINQUE(0); HE regression on all pairs, diagonal included) are solved exactly, and $h^2 = \sigma^2/(\sigma^2_g + \sigma^2_r + \sigma^2_e)$. Closed form, so every replicate has an estimate, including those where REML fails. (Runs before 2026-12-14 used the classic off-diagonal HE without projecting $G$.)

## Scenarios

5 × 6 × 6 × 3 = **540**, one SLURM array task each, $R$ replicates per task (`--reps`, default 500).

| factor | values |
|---|---|
| $h^2_{mes}$ | 0, 0.05, 0.10, 0.15, 0.20 |
| $h^2_{rhy}$ | 0, 0.02, 0.04, 0.06, 0.08, 0.10 |
| $A$ | 0, 0.1, 0.2, 0.3, 0.4, 0.5 (the rhythm explains $A^2/2$ of $V_p = 1$) |
| $n_c$ | 1, 10, 20 |

## Outputs (`<OUT_DIR>/sim_rhythmic/`)

- `tasks/scenario_XXX.csv`: one row per replicate. Columns: gene, number of window SNPs, causal SNPs, $p$ of the expression test, GCTA estimates, LRT, status.
- `all_fits.csv`.
- `summary_by_scenario.csv`, per scenario:
  - bias, SD and mean SE of both $\hat h^2$;
  - rejection rate of $p_{rhy} < 0.05$, with $p_{rhy} = 1 - \Phi(\text{sign}(\hat h^2_{rhy})\sqrt{\text{LRT}})$;
  - mean $\hat h^2$ for replicates called rhythmic ($p < 0.05/R$) and for the rest;
  - % of REML fits failed; HE mean and SD over all replicates, and HE mean over the replicates where REML converged (a difference between the two shows that REML failures select replicates).
- `boxplots_by_scenario.pdf`: one page per scenario, with boxplots of the per-replicate $\hat h^2_{mes}$ and $\hat h^2_{rhy}$ side by side (REML converged fits in white, HE on all replicates in grey) and a dotted line at each true value.

## Running on Bunya (from `simulation/slurm/`)

The scripts use the pipeline's helpers (`Code/R/`), `Code/slurm/common.sh` and `Code/config.R`.

```
# list scenarios
cd ../ && Rscript sim_rhythmic.R --list=1 && cd slurm
mkdir -p logs
# test: 10 replicates of scenarios 1, 200 and 540, in a separate output folder
sbatch --array=1,200,540 --time=1:00:00 sim_rhythmic.slurm --reps=10 --out=/scratch/user/uqschauq/rhyh2/wheeler2016/sim_rhythmic_test
# full run: 500 replicates per scenario (default)
sbatch sim_rhythmic.slurm
# merge
cd ../ && Rscript sim_rhythmic.R --combine=1
```

Round 2 (not implemented): CHIRAL-sized phase error, phases drawn from empirical CHIRAL distributions, and non-isotropic (amplitude-only or phase-only) effects.
