# Backup Control Barrier Function Synthesis using Sum-of-Squares Reachability

MATLAB code and figure outputs for the paper:

> J. Chun, S. S. Mousavi, D. E. J. van Wijk, E. Daş, A. D. Ames, and F. Biertümpfel, **“Backup Control Barrier Function Synthesis using Sum-of-Squares Reachability.”** Accepted for publication in *IEEE Control Systems Letters (L-CSS)*; final manuscript submitted, publication pending.
>
> **Preprint:** [arXiv:2608.27916v2](https://arxiv.org/abs/2608.27916)

## Contents

- [`DoubleIntegrator/`](DoubleIntegrator/) — double-integrator SOS synthesis, bCBF-QP simulations, and exported figures (Fig. 1).
- [`ReducedQuadrotor/`](ReducedQuadrotor/) — reduced-quadrotor SOS synthesis, bCBF-QP simulations, and exported figures (Fig. 2).

Both folders contain their own `main_bCBF_comparison.m` entry point. Run **each example from its corresponding folder** because the folders contain functions with identical names.

## Requirements

- MATLAB with Optimization Toolbox / Control System Toolbox / Image Processing Toolbox (imgaussfilt)
- [SOSTOOLS](https://github.com/oxfordcontrol/SOSTOOLS)
- [MOSEK](https://www.mosek.com/) installed and configured for use with SOSTOOLS

The SOS scripts select MOSEK as their solver.

## Run the examples

Open MATLAB, configure SOSTOOLS/MOSEK, and select the example directory:

**Double Integrator**

```matlab
cd('/path/to/BCBFsyn_SOS_Reachability/DoubleIntegrator')
main_bCBF_comparison
```

**Quadrotor with Vertical Dynamics Neglected**

```matlab
cd('/path/to/BCBFsyn_SOS_Reachability/ReducedQuadrotor')
main_bCBF_comparison
```

The scripts compute the SOS synthesis, perform the bCBF-QP simulations, and export plots. The original MATLAB scripts are provided unchanged. The figures below are supplied exports, rather than plots independently regenerated while preparing this repository.

## Figure outputs

| Example | Files |
| --- | --- |
| Double integrator | [State-space comparison](DoubleIntegrator/Original_vs_BRS_rev.pdf), [control input](DoubleIntegrator/Control_input_comparison_rev.pdf) |
| Reduced quadrotor | [State-space comparison (2D slices)](ReducedQuadrotor/Quadrotor_BRS_slices_rev.pdf), [state trajectories](ReducedQuadrotor/Quadrotor_trajectories_rev.pdf), [control inputs](ReducedQuadrotor/Control_input_comparison_rev.pdf) |

The preprint presents the combined results as Figs. 1 and 2; the links above are the separate author-provided exports used for comparison.

## Citation

Please cite the paper when using this code. Until the IEEE publication details are available, cite the preprint:

```bibtex
@article{chun2026backup,
  title={Backup Control Barrier Function Synthesis using Sum-of-Squares Reachability},
  author={Chun, Jungbae and Mousavi, Shima Sadat and van Wijk, David EJ and Da{\c{s}}, Ersin and Ames, Aaron D and Biert{\"u}mpfel, Felix},
  journal={arXiv preprint arXiv:2608.27916},
  year={2026}
}
```

**Publication note:** The linked arXiv v2 is a preprint, not the forthcoming IEEE published version. Will update the citation after the final DOI and publication information are available.
