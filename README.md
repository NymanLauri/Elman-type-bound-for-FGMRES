# Elman-type bound for FGMRES

This repository contains MATLAB code for reproducing the figures and numerical results of the accompanying paper (https://arxiv.org/abs/2612.06045). The code has been tested with MATLAB R2025b.

From this folder, run

```matlab
reproduce_all
```

The scripts can also be run separately:

| Script | Figure |
| --- | --- |
| `run_bounds.m` | Figures 3.1 and 3.2: admissible inner tolerances and guaranteed contraction factors |
| `run_convection_diffusion.m` | Figure 4.1: convection-diffusion problems with two convection strengths |
| `run_bndcompare.m` | Figure 5.1: comparison of predicted convergence factors when M = A |
| `run_relaxation.m` | Figure 5.2: constant and relaxing inner tolerances |
