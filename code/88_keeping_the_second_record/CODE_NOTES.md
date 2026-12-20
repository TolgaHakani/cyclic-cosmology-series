# Numerical checks for Paper 88

The input is a mathematical model. No observational data, remote services or external data files are used. K keeps the angular velocity, R redraws it at selected phase renewals and Y reverses its sign at selected renewals. The three labels have equal prior probability on each trial. In a binary comparison each tested pair has equal priors. Probabilities and gains are fractions of one.

## Reproduction

Tested on CPython 3.12.16 with NumPy 2.3.5 and SciPy 1.17.0. Run the following in the package root in a Python environment with those packages.

    sh reproduce.sh

To install the dependencies in a clean environment, run `python3 -m pip install -r requirements.txt` first. The script regenerates all eight CSV files and the text summary in a temporary directory, compares every reference file using bytewise comparison, checks for unexpected output and removes the temporary directory. To retain fresh outputs, use `python3 -B code/check.py fresh`. The code requires Python assertions, so it rejects optimization mode.

## Contents and tests

- `code/paths.py` enumerates all positive-probability sequences of discrete events in chronological order. The two middle preparations at g = 0 share a phase and are separately counted. Independent uniform phase indices must cancel separately. The Fourier moment for each independent speed draw is q raised to the absolute signed multiplicity. Rational arithmetic is used to construct all density matrices and verify every element of their differences against the formulas.
- `code/check.py` runs all checks. Matrix positivity, traces, pairwise trace distances, conditional probabilities, measurement scores, dual feasibility and dual objective agreement use an absolute tolerance of 1e-12. CSV decimal fields are rounded to twelve places. Values below half a last place in the dual diagnostics are displayed as zero. Bytewise comparisons apply to the saved representations. The diagnostics do not require identical optimizer trajectories across machines.
- `cases.csv` gives twelve rational parameter choices, eight with positive distance and four zero-distance controls. The latter use g = 0, a = 0, s = 1 or q = 1. At q = 1 the initial speed is zero modulo a full turn. The first row is the reference case, with 128, 2187 and 2187 paths for K, R and Y. Each row tests three pairwise trace distances and the best local X/Y success for each pair.
- `dual.csv` lists the lowest state eigenvalue across the three states, their traces, the dual trace and minimum eigenvalues of the three dual slacks. The dual uses a common eigenbasis for the two differences from R.
- `xy.csv` lists all sixteen equatorial X/Y combinations for the reference case, with one ternary and three binary scores per row. The code checks the sixteen settings for every case.
- `bell.csv` tests the six positions of a Bell measurement, with X on both other qubits. Indices start at one. Four positions cross the 12|34 cut. Only the middle pair is required by the specified sequential protocol.
- `equator.csv` records a 200,000-point random scan and a differential evolution search. The first 100 random settings are cross-checked against a direct Born calculation. The search is a diagnostic. The analytical upper bound uses positivity under partial transposition.
- `dephasing.csv` gives direct and encoded Bell readouts. At each of 102 memory parameters (hundredths including zero and one, plus two thirds) all sixteen outcomes are checked against maximum likelihood. The raw Z and encoded Z columns refer to these particular protocols.
- `wait.csv` evaluates the analytic formulas at the 101 integer gaps 0 through 100 with η = (9/10)^g. It checks increasing total success on that grid and maximum excess success at seven.
- `optimum_wait.csv` varies the two decay factors in the normalized excess μ^g(1−λ^g). For each pair the continuous optimum log(1+x/y)/x with x = −log λ and y = −log μ is bracketed by adjacent integers. Exact rational comparisons over 0 through 100 verify that every observed maximizer lies in the bracket. A vertical bar lists tied maximizers. Multiply normalized gain by v^4 s^(2d)(1−q^(2d))/96 for the actual gain.
- `verification.txt` is the success summary with the exact probability fractions for the reference case.

The summary also gives the rounded-up normal-approximation sample size per independent arm (two-sided 5% level, 80% power). It compares classical storage to encoded readout at gap three with coherence one or one half. No human or observational data were collected. Plotting is optional. Run python3 -B code/figure.py at the package root to regenerate the two language versions of the vector figure from results/wait.csv. The PDF byte stream can depend on the local font and graphics libraries.
