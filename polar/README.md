# Earlier polar DFP experiments

For the current Section 5 experiments, see the [reproduction guide](../docs/REPRODUCIBILITY.md).

This earlier construction uses one prescribed orbit to build the finite objective for both numerical figures. `PolarDFP.orbit(100000, 32^3, 1.03)` returns the 100,000 two-step cycles. `PolarDFP.finite` builds the interpolant at all 200,001 sites, and `PolarDFP.solve` runs MATLAB’s DFP or BFGS update from the prescribed starting data.

Run the following from the repository root.

```matlab
outDir = fullfile(pwd, 'results', 'section6');
run_experiments('previous', outDir);
```

`previous-figures` redraws the trajectories and gradient norms from the stored run. `previous-certify` verifies support separation and the global Hessian bounds on the stored interpolation data. See the [archived instructions](https://github.com/bqliu815/DFP-Counterexample/blob/94531be14746baa2423d7fc18af53197e7ed108c/docs/REPRODUCIBILITY.md) for inputs and outputs and the [earlier dataset](https://github.com/bqliu815/DFP-Counterexample/releases/download/section6-matched-data/DFP-Section6-data.zip) for the reference figures and traces.

The `legacy`, `scales`, and `wolfe` modes preserve experiments from earlier revisions. The legacy MATLAB routine `certify_finite.m` uses a separation test tailored to those smaller interpolation sets.
