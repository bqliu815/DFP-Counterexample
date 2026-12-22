# DFP-Counterexample

MATLAB code and data for *A counterexample to global convergence of classical DFP under the standard strong Wolfe conditions*, by Benqi Liu, Zichen Wang, Zaiwen Wen, Yaxiang Yuan, and Liwei Zhang. [Preprint](https://arxiv.org/abs/2608.21708)

## Lean 4 formalization

[Lean source code](https://github.com/optpku/ReasBook/tree/v4.32.0/ReasBook/Papers/DFP_wolfe_local/) · [Interactive theorem map](https://optpku.github.io/ReasBook/versions/v4.32.0/theorem-maps/papers/dfp_wolfe_local/?view=paper)

The Lean 4 formalization covers all nine numbered results in the revised manuscript. The theorem map links each result to its Lean statement and proof.

## Section 5 of the revised manuscript

[Recorded data and figures](https://github.com/bqliu815/DFP-Counterexample/releases/download/section5-data-20261217/DFP-Section5-data.zip) · [Release notes and checksum](https://github.com/bqliu815/DFP-Counterexample/releases/tag/section5-data-20261217) · [Reproduction guide](docs/REPRODUCIBILITY.md)

To repeat the experiment, open the repository root in MATLAB and run

```matlab
outDir = run_experiments('paper');
```

This generates the data and exports Figures 2 and 3 as PDF and PNG files in `results/section5`. The reference run used MATLAB R2025a Update 1 with Optimization Toolbox and Statistics and Machine Learning Toolbox.

**Figure 2. DFP and BFGS trajectories.** The [two-step recurrence](section5/adaptive_orbit.m) determines each turning angle from the current DFP matrix and scale. Starting at $\tau_0=2^{-10}$, the code generates 100,000 cycles and checks the strong Wolfe conditions with parameters $(1/4,1/2)$ at all 200,000 steps. The left panel shows this DFP trajectory. The right panel shows BFGS on the finite objective interpolating the values and gradients at all 200,001 points.

![DFP winds around the unit circle while the BFGS trajectory approaches the origin](docs/assets/section5-trajectories.png)

**Figure 3. Gradient norms.** MATLAB’s `fminunc` runs DFP and BFGS on the same fixed objective with the same starting point and initial inverse Hessian approximation. The BFGS trajectory is the one in Figure 2. DFP uses the solver’s own line search in this comparison.

| Method | Iterations in the reference run | Final gradient norm |
| --- | ---: | ---: |
| DFP | 5,000 | 1.070916 |
| BFGS | 24 | 1.12 × 10⁻¹² |

[![Gradient norms of DFP and BFGS on the same finite interpolant](docs/assets/section5-gradient-norms.png)](docs/assets/section5-gradient-norms.pdf)

The finite experiment illustrates slow progress over a fixed iteration budget. The nonconvergence result concerns the infinite construction proved in the manuscript.

## Earlier versions

The first arXiv version and the [earlier data release](https://github.com/bqliu815/DFP-Counterexample/releases/tag/section6-matched-data) use different turning rules from the current experiment. The [previous reproduction guide](https://github.com/bqliu815/DFP-Counterexample/blob/94531be14746baa2423d7fc18af53197e7ed108c/docs/REPRODUCIBILITY.md) and [previous figures](https://github.com/bqliu815/DFP-Counterexample/blob/94531be14746baa2423d7fc18af53197e7ed108c/README.md) remain available. Run `run_experiments('previous')` for the earlier matched experiment.

For the previous formalization, see the [archived Lean code and walkthrough](docs/FORMAL_VERIFICATION.md) and the [ReasLab project](https://reaslab.io/share/fqxVBj9GRaqFajkYxVtyXQR1210a9.MTc.YWxs).

## Citation and license

[Citation metadata](CITATION.cff) · [MIT License](LICENSE) · [Contact Benqi Liu](mailto:bqliu@pku.edu.cn)
