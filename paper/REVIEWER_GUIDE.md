# Reviewing FRACMATH

This repository contains the JOSS manuscript and the simulation package used for the reported results. See the [repository README](../README.md), [reproduction guide](../REPRODUCIBILITY.md), and [theory manual](../doc/theory_manual.pdf).

From the root of that repository, run the [MATLAB smoke check](../tests/README.md):

~~~matlab
addpath('tests')
run_smoke_checks
~~~

The check verifies bundled inputs, results, and documentation. The reproduction guide lists the commands for running the MATLAB and Abaqus examples.

See the [study-specific reproduction guide](../benchmarks/REPRODUCE.md) for the material-point tests, matched bending benchmarks, and three-dimensional studies. GPU and Abaqus dependencies apply to their respective reruns.
