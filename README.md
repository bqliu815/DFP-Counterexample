# DFP-Counterexample

MATLAB code for *A counterexample to global convergence of classical DFP under the standard strong Wolfe conditions*, by Benqi Liu, Zichen Wang, Zaiwen Wen, Yaxiang Yuan, and Liwei Zhang. [Preprint](https://arxiv.org/abs/2608.21708)

## Section 5 of the revised manuscript

Open the repository root in MATLAB and run

```matlab
outDir = run_experiments('paper');
```

This generates the data and exports Figures 2 and 3 as PDF and PNG files in `results/section5`. The reference run used MATLAB R2025a with Optimization Toolbox and Statistics and Machine Learning Toolbox. See the [reproduction guide](docs/REPRODUCIBILITY.md) for individual stages, diagnostics and tests.

**Figure 2. DFP and BFGS trajectories.** The [two-step recurrence](section5/adaptive_orbit.m) determines each turning angle from the current DFP matrix and scale. Starting at $\tau_0=2^{-10}$, the code generates 100,000 cycles and checks the strong Wolfe conditions with parameters $(1/4,1/2)$ at all 200,000 steps. The left panel shows this DFP trajectory. The right panel shows BFGS on the finite objective interpolating the values and gradients at all 200,001 points.

**Figure 3. Gradient norms.** MATLAB’s `fminunc` runs DFP and BFGS on the same fixed objective with the same starting point and initial inverse Hessian approximation. The BFGS trajectory is the one in Figure 2. DFP uses the solver’s own line search in this comparison.

| Method | Iterations in the reference run | Final gradient norm |
| --- | ---: | ---: |
| DFP | 5,000 | 1.070916 |
| BFGS | 24 | 1.12 × 10⁻¹² |

The finite experiment illustrates slow progress over a fixed iteration budget. The nonconvergence result concerns the infinite construction proved in the manuscript.

## Earlier experiments

The first arXiv version and the [earlier data release](https://github.com/bqliu815/DFP-Counterexample/releases/tag/section6-matched-data) use different turning rules from the current experiment. The [previous reproduction guide](https://github.com/bqliu815/DFP-Counterexample/blob/94531be14746baa2423d7fc18af53197e7ed108c/docs/REPRODUCIBILITY.md) and [previous figures](https://github.com/bqliu815/DFP-Counterexample/blob/94531be14746baa2423d7fc18af53197e7ed108c/README.md) remain available. Run `run_experiments('previous')` for the earlier matched experiment.

## Formal verification and citation

The pinned Lean snapshot covers an earlier polar counterexample and the planar convergence theorem (Theorem 2 in the revision). The theorem map and walkthrough retain the numbering of the earlier manuscript. [Formalization and theorem map](docs/FORMAL_VERIFICATION.md) · [ReasLab project](https://reaslab.io/share/fqxVBj9GRaqFajkYxVtyXQR1210a9.MTc.YWxs)

[Citation metadata](CITATION.cff) · [MIT License](LICENSE) · [Contact Benqi Liu](mailto:bqliu@pku.edu.cn)
