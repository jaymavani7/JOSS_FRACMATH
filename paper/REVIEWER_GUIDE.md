# Reviewing FRACMATH

The [JOSS draft branch](https://github.com/jaymavani7/JOSS_FRACMATH/tree/codex/joss-draft) contains the manuscript and earlier benchmark workflows. See the [repository README](../README.md), [reproduction guide](../REPRODUCIBILITY.md), and [theory manual](../doc/theory_manual.pdf).

From the root of that repository, run the [MATLAB smoke check](../tests/README.md):

~~~matlab
addpath('tests')
run_smoke_checks
~~~

The check verifies bundled inputs, results, and documentation. The reproduction guide lists the commands for running the earlier MATLAB and Abaqus examples.

The results reported in the current manuscript use [FRACMATH commit 1a27497](https://github.com/Jaykumar9033/FRACMATH/tree/1a27497e8a9fb72b4128cf63c5b3ffb803c8f28b). Follow the [snapshot reproduction guide](https://github.com/Jaykumar9033/FRACMATH/blob/1a27497e8a9fb72b4128cf63c5b3ffb803c8f28b/softwarex/REPRODUCE.md) for the current material-point tests, matched bending benchmarks, and three-dimensional studies. GPU and Abaqus dependencies apply to their respective reruns.
