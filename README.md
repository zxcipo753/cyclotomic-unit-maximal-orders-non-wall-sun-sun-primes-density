# Maximal order growth of cyclotomic units and the density of non-Wall-Sun-Sun primes

Peiwei Wu and Qian Peng · December 28, 2026  
Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff)

## Results

For each fixed prime $\ell\ge5$, Theorem 2 gives a common set $S_\ell$ of rational primes of lower relative density $\gg\ell^{-1/2}$. For every $p\in S_\ell$, the listed cyclotomic elements satisfy

$$
\operatorname{ord}_{p^n}(u)=p^{n-1}\operatorname{ord}_p(u)\qquad(n\ge1).
$$

The order is taken in the full quotient ring modulo $p^n$. The conductors $m$ are multiples of $\ell$ coprime to $p$ for which every prime $q\mid m$ other than $\ell$ satisfies $2\in\langle-1,q\rangle$ modulo $\ell$. Maximal growth refers to the factor gained at each lift. The initial order modulo $p$ can vary.

When $(\ell-1)/2$ is prime, Theorem 4 extends this conclusion to every fixed non-torsion unit of the full or real $\ell$th cyclotomic field, with finitely many exceptions depending on the unit. It also bounds the exceptional prime mass under a norm hypothesis in extensions of the real field.

At $\ell=5$, the set $S_5$ consists of all primes $p>5$ for which $p^2$ does not divide $F_{p-(p/5)}$, where $(p/5)$ is the Legendre symbol. Theorem 1 gives a lower relative density **greater than 18.8%**. The same bound holds for disagreement with each fixed rational prediction of the signed Fibonacci quotient. Theorem 3 treats the individual Fourier coefficients at moduli coprime to six.

Proposition 5 constructs a labelled set of primes satisfying the final weighted inequality at every large real scale. Its complement has lower relative density $101/536$. This limits the inference from that inequality alone. The actual density of non-Wall–Sun–Sun primes could be higher. The existence of a Wall–Sun–Sun prime remains open.

## Reproduce the finite calculations

Run from the directory containing the manuscript with Python 3.9 or later. The program uses the standard library, requires assertions, and reads no data files.

```sh
python3 -I -B verify.py
```

A successful run exits with status zero and ends with `All exact certificates and finite stress tests passed.` Assertions use integers and rational numbers. Decimal output is for display.

| Part of the paper | Routines | Exact finite calculation |
| --- | --- | --- |
| Section 5 | `Jarea`, `balanced` | 99 moduli and 6,843 endpoints, with minimum excess $1429/4368$ at $d=5$ |
| Section 8 | `profile`, `five` | Both valuation profiles and two integrations of the clipped sum of 17 dilates. The relative bound is about 0.1880050502 and both logarithmic bounds are about 0.2975891299. |
| Section 9 | `obstruction` | 18 breakpoints and two interior maxima to test. The maximum weighted mass is $374842331/192686816$. |

The remaining routines test finite examples. They check Fourier coordinates, cyclotomic norm identities, lifts through $p^4$, conjugate spans, matrix entries and valuations, and pairings on both selected subspaces. The function `boundary_examples` reproduces the strict cutoff at $p=89$ and the two determinant valuations at $p=13$. The general norm, lattice, divisibility and limiting arguments are proved in the manuscript.

## Rebuild the paper

Use pdfLaTeX with the standard article class, Latin Modern, the AMS packages, Booktabs, Geometry and Hyperref. The bibliography is included in the source. These commands keep the distributed PDF unchanged.

```sh
mkdir -p build
for pass in 1 2 3; do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build main.tex || exit 1
done
```

The rebuilt paper is `build/main.pdf`. Check the six distributed files against the manifest with `shasum -a 256 -c SHA256SUMS.txt`. The manifest includes the hidden metadata file `.zenodo.json` and excludes itself. Different TeX distributions may produce different PDF bytes.

## Citation

Peiwei Wu and Qian Peng. *Maximal order growth of cyclotomic units and the density of non-Wall-Sun-Sun primes*. Preprint, 2026.

The repository name is `cyclotomic-unit-maximal-orders-non-wall-sun-sun-primes-density`. Machine-readable citation and preprint metadata are in [CITATION.cff](CITATION.cff) and [.zenodo.json](.zenodo.json).
