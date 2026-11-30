# Reproducing the FRACMATH study

The current manuscript uses ten material examples, completed fixed-increment MATLAB-Abaqus bending comparisons, an element-area/Oliver width study, a two-driver CPU equivalent-strain comparison, and MATLAB panel/torsion examples. [benchmarks/REPRODUCE.md](benchmarks/REPRODUCE.md) gives the detailed sequence. [VALIDATION_SCOPE.md](benchmarks/VALIDATION_SCOPE.md) explains the limits.

## Environment

- MATLAB R2024b on Windows 11 for the recorded structural runs.
- Parallel Computing Toolbox and a supported GPU for the optional hybrid backend.
- Abaqus/Standard 2024 and configured Intel Fortran for Abaqus runs.
- Python dependencies: `python -m pip install -r requirements.txt`.
- TeX with TikZ for the native flowchart, and Poppler `pdftoppm` for PDF image comparison.

## First MATLAB run

Open `benchmarks/start_here.m` and press Run. The supplied medium mesh uses 2,000 fixed increments to a final prescribed displacement of -0.1 mm, Oliver width, modified von Mises equivalent strain and one CPU thread. It writes to `benchmarks/student_results`. Set `show_figures = false` for a headless run.

The bare solver in `3pb/matlab` has separate historical defaults. Use `start_here.m` or the study runner to select the current manuscript mesh and settings explicitly.

## Current figure reconstruction

From the repository root:

```powershell
python benchmarks/plot_current_figures.py --output C:/runs/current_figures
python benchmarks/verify_current_figures.py --workspace C:/runs/current_figure_check
```

The figure scripts read the fixed-increment extension, the equivalent-strain archive and the supplied 3D figure sources. Figure 4 selects two completed load-CMOD histories from the preserved five-run archive. It has no load-displacement panel. The scripts do not solve the model. The native damage-update flowchart is in `benchmarks/figure_sources/damage_update_flowchart.tex`.

Figure 4 includes the published experimental 100 mm beam trace stored in [experimental_2d](benchmarks/reproducibility/experimental_2d/README.md). [extract_published_beam_curve.py](benchmarks/extract_published_beam_curve.py) recovers its vertices from the native author figure and records source hashes and axis calibration. The open markers select actual graphic vertices; they are not generated from simulation results. The figure shows CMOD from 0 to 0.16 mm; the recovered experimental trace extends to 0.3363 mm. The exact experimental notch width, loading control and replicate identity are unverified, and the numerical parameters are not fitted to the trace.

## Material examples

```powershell
python benchmarks/run_material_examples.py --workspace benchmarks/reproducibility/material_examples --check
```

This rechecks the ten saved states. Fresh compilation and MATLAB execution require an empty output folder and the software listed above; omit `--check` for that workflow. The ten saved examples are the manuscript material verification set.

## Fixed-increment structural studies

[COMPARISON_EXTENSION.md](benchmarks/COMPARISON_EXTENSION.md) documents preparation and sequential execution. The completed medium/fine Abaqus cases and their MATLAB references use the same exact mesh, 2,000 fixed increments and final displacement of -0.1 mm. The builder sets `ABQ_INCREMENT_MODE=fixed`; unconverged points are not accepted through a NO STOP override.

Original fixed baseline/coarse failures are retained. The baseline 20,000-increment retry also failed after 5,174 converged increments (failure during attempt 5,175); its diagnostic record is `benchmarks/reproducibility/fixed_increment_retry/baseline/`. The coarse 4,000-increment comparison completed and passed exact-mesh, schedule, loading-coverage and finite-history checks. Failed fixed jobs are not replaced with adaptive histories. [MESH_STUDY.md](benchmarks/MESH_STUDY.md) covers the three-mesh `sqrt(2*A)`/Oliver comparison.

## 3D examples

The three-mesh pure-tension archive is `benchmarks/reproducibility/unified_softening_20261014/mesh_study/`. It supports numerical mesh consistency. The mixed-mode panel and imposed-twist torsion fields are qualitative demonstrations. No experimental 3D curve or Abaqus torsion response is claimed. Nooru-Mohamed remains the benchmark author attribution.

## Timing interpretation

MATLAB measures assembly, factorization, backsolve, damage and remaining load-loop work. Abaqus `.msg` gives combined sparse-solver time and solution counts. The remainder of the Abaqus wall time is not assembly alone. MATLAB values are saved reference observations; the fixed-increment Abaqus timings are separate fresh observations and include analysis/output.

Separate material-call timers and native profiles are described in [ABAQUS_TIMING_SCOPE.md](benchmarks/ABAQUS_TIMING_SCOPE.md). They do not provide complete Abaqus assembly wall time. The five-configuration timing study and all three observations are retained; no full sparse GPU result is claimed.

## Numerical equality

Use the recorded mesh, material law, increment schedule and backend when comparing arrays. Check finite histories, prescribed displacement coverage and post-update residuals. Matching increment counts does not imply matching nonlinear equilibrium accuracy. Runtime, timestamps and PDF metadata are not exact reproduction targets. CPU/GPU comparisons use tolerances rather than a promise of bit-for-bit equality.

## Two equivalent-strain definitions

[The study guide](benchmarks/EQUIVALENT_STRAIN_STUDY.md) describes modified von Mises and Rankine stress. The selected completed runs use one exact coarse mesh, Oliver width and 2,000 fixed increments. The UMAT and hybrid GPU kernel retain the default modified-von-Mises definition.

## Final manuscript Figure 6

The final figure is generated from numerical arrays by `benchmarks/figure_sources/plot_torsion_evolution.py`. It contains original geometry and boundary-condition drawings, the reference torque-rotation curve, damage at increments 41, 61, 69, 80, 100 and 140, and three views at increment 140. The saved cache also retains increments 21 and 120. Dimensions are in mm; geometry is undeformed. Figure 6 uses the same turbo color map, 0.95-1.00 limits and d >= 0.95 display threshold as Figure 5.

```powershell
python benchmarks/figure_sources/plot_torsion_evolution.py --output C:/runs/current_figures
```

The inputs are `benchmarks/figure_sources/torsion/evolution_states.npz` and `torque_rotation_reference.csv`. No MATLAB rerun is required to reconstruct the figure. `evolution_provenance.json` records the state-cache hash and replay differences. The torque panel uses the original reference curve; recovered damage arrays are retained explicitly. The replay torque differs from the reference by at most 0.00341005% of its peak; the maximum damage-history difference is 3.35e-9 and the peak element-damage difference is 3.17e-11. These are provenance diagnostics, not additional equilibrium or experimental validation.

For vertically stacked tetrahedron-face blocks, element owners must be tiled in the same block order. This mapping is corrected in the plotting script and native MATLAB visualization helpers. The material equations and structural increment controls are unchanged. Earlier purple-background raster panels and the supplied published geometry illustration are not used in the final manuscript.
