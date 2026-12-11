# Backup Control Barrier Function Synthesis using Sum-of-Squares Reachability

MATLAB source code and figure outputs for the paper:

> J. Chun, S. S. Mousavi, D. E. J. van Wijk, E. Daş, A. D. Ames, and F. Biertümpfel, **“Backup Control Barrier Function Synthesis using Sum-of-Squares Reachability.”** Accepted for publication in *IEEE Control Systems Letters (L-CSS)*; final manuscript submitted, publication pending.
>
> **Preprint:** [arXiv:2608.27916v2](https://arxiv.org/abs/2608.27916)

This repository accompanies the paper's two numerical examples of SOS-based backward reachability for synthesizing an enlarged backup set–controller pair used in backup control barrier function (bCBF) safety filtering. The extended backup controller uses input saturation of the synthesized polynomial controller, as in Eq. (17) of the preprint.

## Contents

- [`DoubleIntegrator/`](DoubleIntegrator/) — double-integrator SOS synthesis, bCBF-QP simulations, and exported figures (Fig. 1).
- [`ReducedQuadrotor/`](ReducedQuadrotor/) — reduced-quadrotor SOS synthesis, bCBF-QP simulations, and exported figures (Fig. 2).

Both folders contain their own `main_bCBF_comparison.m` entry point. Run **each example from its corresponding folder** because the folders contain functions with identical names.

## Requirements

- MATLAB, with **Optimization Toolbox** (`quadprog`)
- [SOSTOOLS](https://github.com/oxfordcontrol/SOSTOOLS)
- [MOSEK](https://www.mosek.com/) installed and configured for use with SOSTOOLS
- For the reduced quadrotor: **Control System Toolbox** (`lqr`, `lyap`) and **Image Processing Toolbox** (`imgaussfilt`)

The SOS scripts select MOSEK as their solver. Tool versions for the original experiments are not specified in the supplied materials.

## Run the examples

Open MATLAB, configure SOSTOOLS/MOSEK, and select the example directory:

**Double integrator**

```matlab
cd('/path/to/backup-cbf-sos-reachability/DoubleIntegrator')
main_bCBF_comparison
```

**Reduced quadrotor**

```matlab
cd('/path/to/backup-cbf-sos-reachability/ReducedQuadrotor')
main_bCBF_comparison
```

The scripts compute the SOS synthesis, perform the bCBF-QP simulations, and export plots. The original MATLAB scripts are provided unchanged. The figures below are supplied exports, rather than plots independently regenerated while preparing this repository.

## Figure outputs

| Example | Files |
| --- | --- |
| Double integrator | [State-space comparison](DoubleIntegrator/Original_vs_BRS_rev.pdf), [control input](DoubleIntegrator/Control_input_comparison_rev.pdf) |
| Reduced quadrotor | [Backup-set slices](ReducedQuadrotor/Quadrotor_BRS_slices_rev.pdf), [state trajectories](ReducedQuadrotor/Quadrotor_trajectories_rev.pdf), [control inputs](ReducedQuadrotor/Control_input_comparison_rev.pdf) |

The preprint presents the combined results as Figs. 1 and 2; the links above are the separate author-provided exports used for comparison.

## Citation

Please cite the paper when using this code. Until the IEEE publication details are available, cite the preprint:

```bibtex
@misc{chun2026backup,
  author        = {Chun, Jungbae and Mousavi, Shima Sadat and van Wijk, David E. J. and Da{\c{s}}, Ersin and Ames, Aaron D. and Biert{\"{u}}mpfel, Felix},
  title         = {Backup Control Barrier Function Synthesis using Sum-of-Squares Reachability},
  year          = {2026},
  eprint        = {2608.27916},
  archivePrefix = {arXiv},
  primaryClass  = {eess.SY},
  url           = {https://arxiv.org/abs/2608.27916},
  note          = {Accepted for publication in IEEE Control Systems Letters}
}
```

**Publication note:** The linked arXiv v2 is a preprint, not the forthcoming IEEE published version. Update the citation after the final DOI and publication information are available.
