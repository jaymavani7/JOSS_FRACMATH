---
title: 'FRACMATH: A vectorized MATLAB framework for crack-band regularized continuum damage with hybrid GPU implementation'
tags:
  - MATLAB
  - finite element analysis
  - continuum damage
  - crack-band regularization
  - GPU computing
authors:
  - name: Jaykumar Mavani
    affiliation: 1
  - name: Madura Pathirage
    affiliation: 1
affiliations:
  - name: Gerald May Department of Civil, Construction, and Environmental Engineering, University of New Mexico, Albuquerque, New Mexico, United States
    index: 1
date: 24 November 2026
repository: https://github.com/jaymavani7/JOSS_FRACMATH
bibliography: paper.bib
header-includes:
  - |
    ```{=latex}
    \IfFileExists{placeins.sty}{\usepackage{placeins}}{\providecommand{\FloatBarrier}{\expandafter\ifx\csname @deferlist\endcsname\empty\else\clearpage\fi}}
    \AtBeginDocument{\ifdefined\DraftwatermarkOptions\DraftwatermarkOptions{text={}}\fi}
    \AtBeginDocument{\ifdefined\rightlinenumbers\rightlinenumbers\setlength{\linenumbersep}{5pt}\fi}
    \renewenvironment{figure}[1][]{\origfigure[!htbp]}{\endorigfigure}
    \renewcommand{\topfraction}{0.9}
    \renewcommand{\bottomfraction}{0.8}
    \renewcommand{\textfraction}{0.1}
    ```
---

# Summary

Damage models describe stiffness loss in quasi-brittle materials, such as concrete and rock, and help predict their load-carrying capacity [@bazant1998]. This paper presents FRACMATH, an open MATLAB framework for two- and three-dimensional continuum damage analysis. FRACMATH gives researchers working examples for studying damage models. A user can change the equivalent strain, width or damage law while keeping the mesh and other material settings fixed. Source code, meshes, results, and plotting scripts are provided so the calculations can be reproduced and extended.

# Statement of need

When a local model includes strain softening, deformation can concentrate in a band one element wide. A finer mesh makes this band narrower and reduces the energy dissipated during softening. The calculated response therefore changes with the mesh [@bazant1983; @jirasek2002]. Regularization introduces a length scale to obtain mesh-objective energy dissipation during damage localization.

The crack-band method adjusts the softening law using an element length so that the tensile work per unit crack area equals the fracture energy.

Material-point tests provide a first check before a modified model is used in a structural analysis. The supplied code, meshes and results allow others to repeat the calculations. The CPU and hybrid versions also provide a way to examine the time spent on element calculations, data transfer and the global solution.

# State of the field

Damage models are available in commercial programs such as ATENA [@cervenka2008], Abaqus [@abaqusTheory2024] and LS-DYNA [@lsdyna]. Some built-in softening models use an element characteristic length to relate the softening response to fracture energy. In an Abaqus user material subroutine, the developer specifies the stress update and uses the characteristic length to calculate the regularized softening parameters.

Open-source programs such as OOFEM [@patzak2012] and Kratos Multiphysics [@dadvand2010] also include regularized damage models. These programs support many types of analysis. However, to follow or change one material model, a user may first need to understand a substantial part of the program.

FRACMATH provides a smaller MATLAB implementation focused on regularized continuum damage. Users can change the equivalent strain, characteristic length or damage law and examine the effect on the response. Vectorization replaces repeated element loops with array calculations [@rahman2013; @cuvelier2016]. A hybrid CPU-GPU version and an independent Abaqus user material subroutine (UMAT) are also provided. The work presents the software and its checks. The constitutive model itself is established.

# Software design

The strain-history variable $\kappa$ stores the largest equivalent strain reached during loading. The uniaxial tensile strength is $f_t$, and Young's modulus is $E$. Damage initiates when $\kappa$ exceeds $\varepsilon_0 = f_t/E$. The exponential damage law is

$$
d = 1 \mathbin{\text{-}} \frac{\varepsilon_0}{\kappa}\exp\left[\text{-}\frac{\kappa\mathbin{\text{-}}\varepsilon_0}{\varepsilon_f\mathbin{\text{-}}\varepsilon_0}\right].
$$

The softening parameter is

$$
\varepsilon_f = \frac{\varepsilon_0}{2} + \frac{G_F}{h\,f_t}.
$$

Damage is zero while $\kappa\leqslant\varepsilon_0$. The fracture energy is $G_F$, and $h$ is the crack-band width. For uniaxial tension with fixed width, the elastic and softening parts give a total tensile work per unit volume of $f_t(\varepsilon_f\mathbin{\text{-}}\varepsilon_0/2)=G_F/h$.

The crack-band approach [@bazant1983] relates $h$ to the element geometry using Oliver's projection [@oliver1989]:

$$
h(\mathbf{n}) = \frac{2}{\displaystyle\sum_{a=1}^{n_v}\left|\nabla N_a\cdot\mathbf{n}\right|}.
$$

The unit vector $\mathbf n$ is the local crack normal, taken in the maximum-principal-strain direction. The shape function $N_a$ weights the displacement at local node $a$. $\nabla N_a$ is its spatial gradient. The mesh uses four-node tetrahedral (TET4) elements in 3D and three-node triangular (T3) elements in 2D, so $n_v$ is four and three, respectively. The crack direction is calculated from the full strain tensor in 3D and the in-plane tensor in 2D.

The 2D example starts from `benchmarks/start_here.m`. This file sets the increments, CPU threads, CPU or GPU version, width and equivalent strain, then calls `solver_main_3pb.m`. Text files provide nodes, elements and node sets for supports, loading and crack-mouth opening displacement (CMOD).

Before loading, FRACMATH reads the mesh, material properties and boundary conditions. It calculates each element's elastic stiffness once. For each displacement increment, the 2D solver finds the nodal displacements using the damage from the previous increment. The resulting strains are used to calculate equivalent strain, crack direction and width, and to update history and damage. The element stiffness matrices are then assembled again, and the load, CMOD, damage and force imbalance are saved. This process continues to the final prescribed displacement.

The 3D examples use the same damage law, with the crack direction calculated from the full strain tensor. Their solution procedures differ. Pure tension uses Newton-Raphson iterations to satisfy force equilibrium and reduces the loading increment when needed. Mixed-mode loading uses a measure of local opening to control loading while the boundary displacements and equilibrium are solved together. Torsion repeats the displacement solution and applies only part of the calculated damage change before solving again.

Element calculations are carried out together in MATLAB arrays, rather than in a separate loop for each element [@rahman2013; @cuvelier2016]. In the hybrid version, element strains and damage are calculated on the GPU because these calculations can be performed independently. The element results return to the CPU, which assembles the global stiffness matrix and solves for nodal displacements. Both 2D versions use Cholesky factorization for the sparse system. If this factorization fails, the solver uses LU factorization.

Abaqus uses the material model through the UMAT [@abaqusUser2024]. During its equilibrium iterations, Abaqus sends strain and stored state variables to the UMAT. The UMAT calculates stress, updates the state variables and returns the secant material stiffness. Abaqus assembles and solves the global equations and repeats this process as needed. The 2D MATLAB solver makes one damage update per increment, whereas the 3D tension and mixed-mode solvers iterate until their equilibrium tolerance is met.

The UMAT uses the supplied element gradients for Oliver's width. Missing entries use the Abaqus characteristic length.

# Research impact statement

Source code, models, numerical histories and plotting scripts are available in the [FRACMATH package](https://github.com/jaymavani7/JOSS_FRACMATH/tree/main/benchmarks).

The material model is checked with ten strain histories: zero strain, elastic and damaging tension, compression, pure shear, biaxial strain, rotated strain, unloading, reloading and split input. MATLAB and the UMAT give equivalent strain, history, stress and damage within the tolerance of $2\times10^{\text{-}10}$ absolute plus $2\times10^{\text{-}10}$ relative difference.

The medium-mesh peaks are 4.205 kN in MATLAB and 4.087 kN in Abaqus, a 2.88% difference relative to Abaqus. The fine-mesh peaks are 4.459 and 4.339 kN, a 2.78% difference. Abaqus accepts only converged increments.

![Fixed-increment 2D comparison. (a) Beam geometry and medium CPS3 mesh. (b,c) Completed medium- and fine-mesh load-CMOD responses. Dots mark peak loads.](figures/figure1_fixed_advanced.pdf){width=79%}

| Mesh | Area-based width (kN) | Oliver's width (kN) |
|:--|--:|--:|
| Coarse | 4.113 | 4.194 |
| Medium | 4.123 | 4.205 |
| Fine | 4.400 | 4.459 |

: Three-point bending peak loads for the two crack-band width definitions.

The peak-load range divided by the three-mesh mean is 6.80%, compared with 6.19% for Oliver's width.

On the coarse mesh, modified von Mises and Rankine stress give peak loads of 4.194 and 4.781 kN, respectively. The difference is 13.99%, although the other settings are unchanged. Both runs reach $\text{-}0.1$ mm, with maximum force imbalances after the damage update of 1.13-1.21%. The two measures give different responses because modified von Mises uses the strain invariants and strength ratio, whereas Rankine stress uses the largest positive undamaged principal stress.

![Two-dimensional sensitivity studies of the three-point bending beam with 2,000 increments.](figures/equivalent_strain_comparison.pdf){width=65%}

The coarse, medium and fine meshes contain 35,917, 94,525 and 144,791 elements. Each run starts with 600 loading intervals. Subdivision of failed intervals gives 608, 605 and 602 accepted increments, respectively. The peak loads are 16.635, 16.395 and 16.521 kN. Their range is 1.45% of the three-mesh mean. All accepted increments meet the relative equilibrium tolerance of $10^{\text{-}6}$. The largest residual is $9.69\times10^{\text{-}7}$. The three meshes give similar responses for this loading case.

```{=latex}
\FloatBarrier
\begingroup
\renewenvironment{figure}[1][]{\origfigure[H]}{\endorigfigure}
\setlength{\intextsep}{4pt}
```

![Pure-tension responses on three meshes.](figures/nooru_tension_comparison.pdf){width=65%}

![Nooru-Mohamed mixed-mode boundary conditions. The front view shows the prescribed displacements and the node with $u_z=0$.](figures/nooru_boundary_conditions.pdf){width=62%}

![The updated mixed-mode calculation and its half-step check complete the loading path while meeting the original equilibrium tolerance.](figures/nooru_damage_completed_shared_bar.png){width=68%}

```{=latex}
\endgroup
```

The second study uses small and large geometrically similar beams, each with three meshes. The problems have 3,772-101,088 degrees of freedom. Runs use an Intel Core i9-13900 processor, an NVIDIA RTX A2000 12 GB GPU and MATLAB R2024b Update 6. MATLAB CPU1 and CPU8 use one and eight computational threads. Abaqus CPU1 and CPU8 use `cpus=1` and `cpus=8`. MATLAB uses 2,000 fixed increments, while Abaqus uses the hardware study's saved increment settings.

One-thread MATLAB has the lowest median MATLAB time for completing the loading increments in all six cases. Eight MATLAB threads take about 4-10% longer. Eight Abaqus threads reduce analysis time in five of the six cases. The hybrid GPU time is about 23% higher than CPU1 for the smallest problem and 3% higher for the largest. The hybrid time includes transfers, CPU assembly and CPU factorization. These findings apply to the tested problems and workstation.

| Size | Mesh | DOFs | MATLAB CPU1 | MATLAB CPU8 | Hybrid GPU | Abaqus CPU1 | Abaqus CPU8 |
|:--|:--|--:|--:|--:|--:|--:|--:|
| Small | coarse | 3,772 | 31.3 | 33.8 | 38.5 | 158 | 234 |
| Small | medium | 14,686 | 131.2 | 144.0 | 146.1 | 832 | 403 |
| Small | fine | 25,534 | 232.3 | 251.8 | 255.0 | 1667 | 691 |
| Large | coarse | 14,686 | 127.6 | 140.0 | 147.0 | 819 | 398 |
| Large | medium | 56,954 | 598.9 | 639.6 | 626.4 | 4380 | 1586 |
| Large | fine | 101,088 | 1155.5 | 1206.0 | 1193.9 | 8548 | 2947 |

: Measured times in seconds for the five computing configurations. Each entry gives the median of three runs.

The torsion example uses a $400\times100\times100$ mm notched beam [@brokenshire1996; @jefferson2004; @jefferson2005]. One end is fixed, and the other is rotated by 0.003 rad over 140 increments.

```{=latex}
\FloatBarrier
\renewenvironment{figure}[1][]{\origfigure[H]}{\endorigfigure}
\setlength{\intextsep}{4pt}
```

![Three-dimensional torsion example. (a) Model, TET4 mesh and boundary conditions, with dimensions in mm. (b) Torque-rotation response. (c,d) Top and side views.](figures/torsion_model_response.pdf){width=90%}

![Damage at six increments. Markers (a–f) on the torque–rotation curve in Figure 6(b) identify these states.](figures/torsion_damage_progression.pdf){width=94%}

![Final damage views. (a) Top view. (b) Side view. (c) Opposite side. The color scale applies to both sets of damage panels.](figures/torsion_damage_final_views.pdf){width=96%}

![Torsion specimen halves. (a) Simulated halves at increment 140, separated along the weakest surface through the damage band. Grey crack faces have $d<0.95$. (b) Supplied schematic of separated halves for Brokenshire's torsion test [@brokenshire1996].](figures/torsion_specimen_halves.pdf){width=80%}

# AI usage disclosure

Generative AI tools were used to assist with wording, formatting and implementation support. The authors reviewed and edited the content and take full responsibility for it.

# Acknowledgements

The authors acknowledge support from the National Aeronautics and Space Administration (NASA) and the New Mexico Space Grant Consortium under grant 80NSSC22M0044. The funders had no role in study design, data analysis, manuscript writing or the decision to submit for publication.

# References

```{=latex}
\small
```
