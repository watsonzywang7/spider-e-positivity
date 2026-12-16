# Elementary positivity of the spiders $S(nL,L-1,1)$

**David G.L. Wang** and **Watson Z.Y. Wang**

School of Mathematics and Statistics, Beijing Institute of Technology, Beijing 102400, China

**Revised preprint · Not yet peer-reviewed**

[Read the paper (PDF)](spider_epositivity.pdf) · [View the LaTeX source](spider_epositivity.tex) · [Inspect the numerical checks](verify_bounds.py)

## Main result

A spider $S(a,b,c)$ is a tree formed by joining three paths of edge lengths $a$, $b$, and $c$ at a common endpoint. Its chromatic symmetric function is *$e$-positive* if every coefficient in the elementary symmetric function basis is nonnegative.

Theorem 1.1 of the manuscript gives the following classification for integers $L \ge 2$ and $n \ge 1$.

$$
X_{S(nL,L-1,1)} \text{ is } e\text{-positive}
\quad\Longleftrightarrow\quad
\gcd(L,n!)=1.
$$

For fixed $L$, the first multiplier $n$ at which positivity fails is the smallest prime divisor of $L$. For example, when $L=35$, the spiders are $e$-positive for $n=1,2,3,4$ and fail to be $e$-positive for every $n\ge5$.

Taking $L=n!m+1$ recovers the family in the conjecture of Aliniaeifard, Wang, and van Willigenburg, recorded as [Conjecture 6.3 in Zheng's paper](https://arxiv.org/abs/2008.05038).

## Guide to the proof

- **Section 2** gives an explicit negative coefficient whenever a prime $p\le n$ divides $L$. It also relates the sign of each coefficient indexed by a partition without ones to the expected cost of a prefix of sum $L$ in a random ordering of the parts.
- **Sections 3–5** develop a probability bound for shuffles and use cyclic orders, descent, packing, and boundary exchanges to restrict a possible counterexample.
- **Sections 6–8** complete the argument by separating cases according to the number of parts equal to two.

## Run the numerical checks

The script requires Python 3.9 or later and uses only the standard library. Run it from the repository root with assertions enabled.

```sh
python verify_bounds.py
```

The script uses exact rational arithmetic to check selected bounds, table entries, and polynomial coefficient comparisons in Sections 6–8. A successful run ends with the following message.

```text
All listed numerical checks passed.
```

These checks cover the specified calculations. The general proof and its hypotheses are given in the manuscript.

## Build the paper

Use a LaTeX distribution with pdfLaTeX, such as TeX Live or MiKTeX. Run the following commands from the repository root to resolve the table of contents and cross-references.

```sh
pdflatex -halt-on-error spider_epositivity.tex
pdflatex -halt-on-error spider_epositivity.tex
pdflatex -halt-on-error spider_epositivity.tex
```

The bibliography is included in the source. The build produces `spider_epositivity.pdf`.
