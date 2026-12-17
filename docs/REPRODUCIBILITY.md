# Reproducing Section 5

Use the repository root as the working folder in MATLAB. The reference calculations used MATLAB R2025a Update 1 on Apple silicon in double precision with one computational thread. The finite interpolation requires Statistics and Machine Learning Toolbox. The two solver runs require Optimization Toolbox.

## Inspect the recorded results

Extract [DFP-Section5-data.zip](https://github.com/bqliu815/DFP-Counterexample/releases/download/section5-data-20261217/DFP-Section5-data.zip) into `results/`. The folder `results/DFP-Section5-data/` contains the original figures, the MATLAB data, CSV traces, two independent checks and a SHA-256 manifest. The archived Figure 2 includes the legend adjustment made after export. The [current Figure 3](assets/section5-gradient-norms.pdf) uses the same data and curves as the archived figure. Its vertical axis reads $\lVert g_k\rVert$ to match the manuscript’s notation for the Euclidean norm.

To redraw the plots while preserving the archived files, copy the three MAT files to a separate folder.

```matlab
recorded = fullfile(pwd, 'results', 'DFP-Section5-data');
plots = fullfile(pwd, 'results', 'redraw');
mkdir(plots);
for name = {'geometry.mat', 'bfgs.mat', 'dfp.mat'}
    copyfile(fullfile(recorded, name{1}), plots);
end
run_experiments('figures', plots);
```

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

For $H_0=LL^\top$, both calls to `fminunc` start at $z=0$ in coordinates $x=x_0+Lz$. The trace reports the gradient norm in the original coordinates. The stopping tolerance is $10^{-10}$ and the iteration limit is 5,000. For the recorded runs, the output function stopped BFGS at the gradient tolerance and DFP at the iteration limit. MATLAB returns `exitflag = -1` in both cases. See the `status` field in the solver summaries for the stopping reason. Solver traces can vary across MATLAB releases and platforms.

[adaptive_figures.m](../section5/adaptive_figures.m) uses the constructed DFP orbit for Figure 2 and the DFP solver trace for Figure 3. Both figures use the same BFGS run.

| Output | Contents |
| --- | --- |
| `geometry.mat`, `geometry.json`, `cycles.csv` | Orbit, checks and selected cycle statistics |
| `matched_finite.mat`, `setup.json`, `versions.txt` | Sites, correction vectors, radii, initial conditions and environment |
| `dfp.csv`, `bfgs.csv` | Iteration, function value, gradient norm and both coordinates |
| `dfp.mat`, `bfgs.mat`, `dfp.json`, `bfgs.json` | Solver traces and summaries |
| `Fig2.pdf`, `Fig3.pdf`, `Fig2.png`, `Fig3.png` | Trajectories and gradient norms |

## Verify the stored data

The experiments and figures use MATLAB alone. The optional Python checks below verify the interpolation data and solver traces independently. Run them from the repository root after the full experiment. To check the archive instead, replace `results/section5` with a copy of the extracted folder. Each script writes its report under `checks/`.

```sh
python3 -m pip install numpy scipy h5py
python3 section5/certify.py results/section5
python3 section5/audit_matlab.py --data results/section5
```

For the archived interpolation points, `setup.json` gives a floating-point estimate of 0.820319 for the perturbation bound. The certificate verifies the separation of the disks and the upper bound $10.5 \times 0.07813 = 0.820365$ in exact arithmetic. The second script recovers the turning angles from the points, checks all 200,000 constructed steps against the strong Wolfe conditions and recomputes the objective values and gradient norms in the solver traces.

## Short checks

```matlab
run_experiments('smoke');
run_experiments('test');
```

The short example runs 200 cycles and a BFGS solve. The tests cover the recurrence, endpoint Wolfe conditions, interpolation, derivatives and earlier experiments. To inspect just the recurrence without toolboxes, use `addpath('section5')` followed by `o = adaptive_orbit(12, 2^-10)`.

## Previous experiments

The [archived data](https://github.com/bqliu815/DFP-Counterexample/releases/tag/section6-matched-data) correspond to the [previous code and instructions](https://github.com/bqliu815/DFP-Counterexample/blob/94531be14746baa2423d7fc18af53197e7ed108c/docs/REPRODUCIBILITY.md). Their parameters and file layout differ from those used here. The modes `previous`, `previous-figures` and `previous-certify` run that protocol, redraw its figures and check its certificate, respectively. Modes `legacy`, `legacy-figures`, `legacy-certify`, `wolfe` and `scales` still call the original routines under [polar](../polar).
