# FRACMATH

FRACMATH is a vectorized MATLAB framework for crack-band regularized continuum damage with a hybrid CPU-GPU implementation and an Abaqus user material subroutine (UMAT). This repository contains the [JOSS manuscript](paper/paper.md), [reviewer guide](paper/REVIEWER_GUIDE.md), and simulation package.

## Download and first run

Clone this repository and record the exact Git commit used to reproduce a result.

1. Open `benchmarks/start_here.m` in MATLAB and press **Run**.
2. The supplied medium-mesh three-point bending example uses 2,000 increments, Oliver's width and modified von Mises equivalent strain.
3. Read [BEGINNER_GUIDE.md](benchmarks/BEGINNER_GUIDE.md) for units, settings and the calculation sequence.

Outputs are written to `benchmarks/student_results`. Supplied reference results are preserved. This MATLAB example does not require Abaqus.

## Requirements

- MATLAB R2024b was used for the recorded simulations.
- Hybrid GPU calculations require Parallel Computing Toolbox and a compatible GPU. Sparse assembly and equilibrium solutions remain on the CPU.
- Abaqus/Standard 2024 and configured Intel Fortran are needed for Abaqus examples and fresh UMAT checks.
- Install Python analysis dependencies with `python -m pip install -r requirements.txt`.
- Rebuilding the native flowchart requires TeX with TikZ. PDF figure verification requires Poppler's `pdftoppm`.

## Code and documentation

| Path | Contents |
| --- | --- |
| [3pb](3pb/) | Three-point bending MATLAB and Abaqus code and inputs |
| [Noor mohammad](Noor%20mohammad/) | Nooru-Mohamed geometry and earlier illustrative sources |
| [Torsion](Torsion/) | Torsion code, mesh and geometry resources |
| [benchmarks](benchmarks/) | Study runners, reference results, figures and instructions |
| [doc](doc/) | Theory reference and implementation walkthrough |
| [tests](tests/) | MATLAB package smoke checks |

Lengths are in mm, forces in N, stresses in MPa and fracture energy in N/mm. Each study records its settings. [NOTATION.md](benchmarks/NOTATION.md) maps manuscript symbols to code names.

## Reproduce the manuscript

[REPRODUCIBILITY.md](REPRODUCIBILITY.md) gives an overview; [benchmarks/REPRODUCE.md](benchmarks/REPRODUCE.md) provides commands.

| Result | Records under `benchmarks/reproducibility/` |
| --- | --- |
| Ten material examples | `material_examples/` |
| Matched bending and area/Oliver width comparison | `fixed_increment_extension/` |
| Coarse-mesh 4,000-increment refinement | `fixed_increment_retry/` |
| Two equivalent-strain definitions | `equivalent_strain_study/` |
| Published beam trace and attribution | `experimental_2d/` |
| Current pure-tension mesh study | `unified_softening_20261014/mesh_study/` |
| Completed mixed-mode continuation and half-step check | `unified_softening_20261014/mixed_mode_solver_20261021/` |
| Earlier qualitative mixed-mode images | `nooru_proportional/`; panels in `benchmarks/figure_sources/nooru/` |
| Final torsion geometry, torque and six-increment damage figure | `../figure_sources/torsion/` (see reproduction guide) |
| Five computing configurations, three timing observations | `scaling_study/` and `timing_repeats/` |

Reconstruct response and damage figures from saved data:

```powershell
python benchmarks/plot_current_figures.py --output C:/runs/current_figures
python benchmarks/verify_current_figures.py --workspace C:/runs/current_figure_check
```

[SCALING_STUDY.md](benchmarks/SCALING_STUDY.md) gives the timing-table export and optional plotting commands. The editable flowchart is `benchmarks/figure_sources/damage_update_flowchart.tex`. The mixed-mode front view is generated from the actual TET4 mesh and boundary-node sets by `benchmarks/figure_sources/plot_nooru_boundary_conditions.py`; it verifies the prescribed displacements against both completed saved solutions.

## Interpretation

MATLAB's 2D solver updates damage after solving with the previous damage state. Abaqus performs equilibrium iterations with a secant UMAT matrix. Matching meshes and increments does not make their equilibrium accuracy identical. Failed fixed-increment records are retained as diagnostics and excluded from completed comparisons.

Current 3D calculations use the manuscript calibration. Earlier mixed-mode images retained in the paper use an earlier calibration and remain separate qualitative illustrations. No experimental 3D validation is claimed. See [VALIDATION_SCOPE.md](benchmarks/VALIDATION_SCOPE.md).

All five timing configurations are retained. MATLAB load-loop time and Abaqus analysis/output wall time cover different work; see [ABAQUS_TIMING_SCOPE.md](benchmarks/ABAQUS_TIMING_SCOPE.md).

## License, citation and support

The code is [MIT licensed](LICENSE). [CITATION.cff](CITATION.cff) describes the current package; cite its exact commit. [DOI 10.5281/zenodo.23138595](https://doi.org/10.5281/zenodo.23138595) identifies the earlier numerical-core archive, not the current submission package.

Use [GitHub Issues](https://github.com/jaymavani7/JOSS_FRACMATH/issues) for questions. See [CONTRIBUTING.md](CONTRIBUTING.md) for contributions.

Code support: [Jaykumar Mavani](mailto:jmavani@unm.edu). The paper corresponding author remains Madura Pathirage. The final torsion figure is reproduced from saved numerical arrays, using the code and data described in [REPRODUCE.md](benchmarks/REPRODUCE.md#final-manuscript-figure-6).

## Development history

The authors began developing FRACMATH about two years before this submission preparation. Earlier work was developed outside the public GitHub record and was uploaded together later. The public record spans two GitHub repositories. The timeline distinguishes dates recorded in Git from dates supported by a public review or release record. All dates below are UTC.

| Date | Record |
| --- | --- |
| May–June 2026 | The original JOSS repository was created on May 24, and its first recorded commit was made the same day. [Original commit history](https://github.com/jaymavani7/JOSS_FRACMATH/commits/db5e7fd4b7e2a41f665717f31ebc06f7fcdd366c/) |
| July 1, 2026 | The public JOSS pre-review linked this repository. The review was closed after screening, where the editor raised the limited public development record. [Pre-review record](https://github.com/openjournals/joss-reviews/issues/10849) |
| July 10–October 22, 2026 | The recovered branch contains 80 original commits covering work in the other FRACMATH repository. The commit dates document when changes were recorded. [Recovered Git history](https://github.com/Jaykumar9033/FRACMATH/commits/archive/pre-rewrite-history/) |
| October 29, 2026 | The other repository published a GitHub release. [Release record](https://github.com/Jaykumar9033/FRACMATH/releases/tag/current) |
| November 30, 2026 | The current software, benchmark inputs and results, documentation, and JOSS manuscript were brought together in this repository. The integration retained the original commit ancestry. [Integration commit](https://github.com/jaymavani7/JOSS_FRACMATH/commit/58d09cd09d15c7bcce4aa8864e057c791865f5dc) |

The July pre-review and October release establish public milestones. The recovered commit history provides additional evidence of development. Current maintenance and reproducibility feedback are tracked through this repository's [issues](https://github.com/jaymavani7/JOSS_FRACMATH/issues) and [pull requests](https://github.com/jaymavani7/JOSS_FRACMATH/pulls).
