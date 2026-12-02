# Arithmetic Fourier Energy and Local Equidistribution Beyond the Period Scale in Rational Bases

**Yusuke Takagi** · Preprint · December 1, 2026

[Read the paper (PDF)](paper.pdf) · [LaTeX source](latex/paper.tex) · [Finite checks](checks/README.md)

DOI [10.5281/zenodo.24738789](https://doi.org/10.5281/zenodo.24738789)

## Main results

Theorem 1 proves an arithmetic Fourier energy estimate for rational bases $P/Q$ with coprime integers $P>Q\ge2$. The quantitative Subspace Theorem and entropy bounds based on digit prediction and coding control low-energy frequencies in an exponentially growing band.

Proposition 2 separates this arithmetic estimate from the Fourier cancellation that must be proved for each word measure. For an interval of length $X$, set $n=\lceil\log_Q X\rceil$, where the residue period $Q^n$ is comparable to $X$. If the measure satisfies the decay hypothesis, its weighted seed count has main term $XZ_L/Q^L$, where $Z_L$ is the total weight of length-$L$ words. The relative asymptotic is uniform in the location of the interval and across depths $n\le L\le(1+\eta_0)n$ for some $\eta_0>0$.

- **Theorem 3** gives the main term $X(2/3)^L$ for the number of seeds surviving $L$ steps in the $4/3$ problem.
- **Theorem 4** counts integer parts that admit confinement through time $L$, with main term $X|W_L|/Q^L$ for the greedy word set $W_L$. It covers $Q<P<Q^2$, including base $3/2$ in Mahler’s $Z$-number problem. It also yields a power-saving upper bound for the number of $Z_{P/Q}$-numbers.
- **Theorems 22 and 24** give local counts for words with prescribed full-support overlapping block frequencies and characterize the length residue classes of regular languages on which the local asymptotic holds.
- **Theorem 31** gives a Hamming-distance lower bound for prefixes of individual minimal words compared with periodic words, improving the elementary logarithmic bound by a factor of order $\log\log N/\log\log\log N$.

## Quantitative scope in base $4/3$

Section 7.9.2 certifies the extension rate $\eta=\exp(-\exp(6\cdot10^{14}))$. At depth $L=n+\lfloor\eta n\rfloor$, an interval of length $X$ covers a fraction of order $X^{-\eta}$ of the residue period. For $n<1/\eta$, the certified range contains only $L=n$. A small error at that depth also requires the proof’s frequency cutoff $\delta$ to satisfy $\delta n\gg1$, since the truncation term is $3^{-\delta n}$. The relative error $O(e^{-bG(n)})$, with $G(n)=\log n\,\log\log n/\log\log\log n$ and an effective $b>0$, decays faster than any fixed inverse power of $n$.

Proposition 29 gives upper bounds for survival at specified depths, which also bound the number of seeds surviving indefinitely. The exponent is $\log_3 2-\kappa$, with $\kappa=3.3\cdot10^{-19}$ for an effective implied constant and $\kappa=0.0082$ for an ineffective implied constant at extension rate $0.0281$.

## Reproduce the numerical results

Run the commands from this directory with Python 3.9 or newer and assertions enabled. The scripts use the Python standard library. The interval scan also needs a C++17 compiler available as `c++`, or selected with the `CXX` environment variable.

```sh
python3 reproduce_43.py constants
python3 reproduce_43.py energy
python3 reproduce_43.py intervals
```

- `constants` checks the rational comparisons in Proposition 29 and selected rational and logarithmic inequalities used in Section 7.9.2. The paper derives the final extension rate.
- `energy` reproduces the four exact finite-depth minima in Table 3, rounded as in the paper.
- `intervals` reproduces the six finite interval scans in Table 4. The first three rows use $\ell=\lfloor n/4\rfloor$ and the last three use $\ell=\lfloor0.57n\rfloor$. All six rows are outside the certified range and illustrate behavior at these two rates. The largest row scans $2^{29}$ residues and takes more time and memory than the other checks.

Run `python3 reproduce_43.py all` for all three. The driver compiles the included [C++ interval scanner](scan_43_survival_intervals.cpp) in a temporary directory.

## Check proof identities on finite examples

The [finite checks guide](checks/README.md) maps four independent finite checks to the corresponding statements in the paper. These checks test the stated identities and constructions on small inputs. The general estimates are proved in the paper.

## Build the paper

Run from this directory with a LaTeX installation containing `latexmk`, `amsart`, `amssymb`, and `hyperref`.

```sh
cd latex
latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
```

The build writes `paper.pdf` inside `latex/`. The PDF linked at the top is the bundled preprint.
