# Reproducing Section 5

Use the repository root as the working folder in MATLAB. The reference calculations used MATLAB R2025a in double precision with one computational thread. The finite interpolation requires Statistics and Machine Learning Toolbox. The two solver runs require Optimization Toolbox.

## Full experiment

```matlab
outDir = run_experiments('paper');
```

The default directory is `results/section5`. Use a fresh directory for each full run. For example, `run_experiments('paper', fullfile(pwd,'results','run2'))` leaves the first run intact. The entry point restores the MATLAB search path and computational thread setting on exit.

To run the three stages separately, use a single output directory.

```matlab
outDir = fullfile(pwd, 'results', 'staged');
run_experiments('geometry', outDir);
run_experiments('solvers', outDir);
run_experiments('figures', outDir);
```

The last command redraws the plots from `geometry.mat`, `bfgs.mat` and `dfp.mat` without rerunning either solver.

## Construction and checks

[adaptive_orbit.m](../section5/adaptive_orbit.m) starts with $\tau_0=2^{-10}$ and follows Section 2 for $J=100{,}000$ cycles. For cycle $j$, the angles are $\delta_{2j}=h_{2j}-\tau_j/3$ and $\delta_{2j+1}=\tau_j$. The gradient factors are $\zeta_{2j}=1$ and $\zeta_{2j+1}=\exp(-\tau_j^{3/2})$. The second DFP update determines $\tau_{j+1}$. The terminal radius is normalized to one.

The code checks the secant equation, the DFP update and positive definiteness. It checks the strong Wolfe conditions with $(1/4,1/2)$ using both the recurrence and the reconstructed endpoints. In the MATLAB arrays row $k+1$ corresponds to iterate $k$.

[AdaptiveDFP.m](../section5/AdaptiveDFP.m) constructs a single finite objective before either solver runs. At each point the correction radius is 0.40 times the nearest-neighbor distance. The code checks a numerical bound on the Hessian perturbation, interpolation at selected sites and directional derivatives in the transition regions.

## Solver comparison

For $H_0=LL^\top$, both calls to `fminunc` start at $z=0$ in coordinates $x=x_0+Lz$. The trace reports the gradient norm in the original coordinates. The stopping tolerance is $10^{-10}$ and the iteration limit is 5,000. Solver traces can vary across MATLAB releases and platforms.

[adaptive_figures.m](../section5/adaptive_figures.m) uses the constructed DFP orbit for Figure 2 and the DFP solver trace for Figure 3. Both figures use the same BFGS run.

| Output | Contents |
| --- | --- |
| `geometry.mat`, `geometry.json`, `cycles.csv` | Orbit, checks and selected cycle statistics |
| `matched_finite.mat`, `setup.json`, `versions.txt` | Sites, correction vectors, radii, initial conditions and environment |
| `dfp.csv`, `bfgs.csv` | Iteration, function value, gradient norm and both coordinates |
| `dfp.mat`, `bfgs.mat`, `dfp.json`, `bfgs.json` | Solver traces and summaries |
| `Fig2.pdf`, `Fig3.pdf`, `Fig2.png`, `Fig3.png` | Trajectories and gradient norms |

## Short checks

```matlab
run_experiments('smoke');
run_experiments('test');
```

The short example runs 200 cycles and a BFGS solve. The tests cover the recurrence, endpoint Wolfe conditions, interpolation, derivatives and earlier experiments. To inspect just the recurrence without toolboxes, use `addpath('section5')` followed by `o = adaptive_orbit(12, 2^-10)`.

## Previous experiments

The [archived data](https://github.com/bqliu815/DFP-Counterexample/releases/tag/section6-matched-data) correspond to the [previous code and instructions](https://github.com/bqliu815/DFP-Counterexample/blob/94531be14746baa2423d7fc18af53197e7ed108c/docs/REPRODUCIBILITY.md). Their parameters and file layout differ from those used here. The modes `previous`, `previous-figures` and `previous-certify` run that protocol, redraw its figures and check its certificate, respectively. Modes `legacy`, `legacy-figures`, `legacy-certify`, `wolfe` and `scales` still call the original routines under [polar](../polar).
