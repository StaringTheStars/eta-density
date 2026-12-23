# Prime densities of eta powers modulo 2

**StaringTheStars** · AI-assisted working draft · 23 December 2026

[中文导读](notes/README.md) · [Prior work and overlap](PRIOR_ART.md) · [Reproduce the computations](REPRODUCING.md)

Two powers of the modular discriminant give a small test of an equidistribution prediction. Write $\Delta=\sum_{j>0,\ j\text{ odd}}q^{j^2}$ over $\mathbf F_2$, and let $\delta(f)$ be the natural density of primes with $[q^p]f=1$, measured among **all primes**. These notes derive

```math
\delta(\Delta^{49})=\frac{17}{128},
\qquad \delta(\Delta^{73})=\frac{15}{128}.
```

Both powers belong to grade 1 modulo 8. The proposed values straddle $1/8$, the prediction recorded in [Charlton, Mauth and Medvedovsky, §4.1](https://link.springer.com/article/10.1007/s40687-025-00507-9). They also conflict with the low-order statement on [slide 113 of Bellaïche's 2012 lecture](https://people.brandeis.edu/~jbellaic/mod2columbiabeamer.pdf#page=113). That discrepancy deserves independent scrutiny. Start with the [short finite computation](notes/trace/counter.md), the [second enumeration](code/audit/thirteenth.py) and its [counts](code/audit/thirteenth.json).

## From two powers to a distribution

The argument proceeds from the image of a trace map to the classification of exceptional powers. The final step studies **a different density**, $D(n)$, attached to the positive eta exponent $n$ by [CMM, Definition 2.1](https://link.springer.com/article/10.1007/s40687-025-00507-9). The [definition and normalization](notes/sources/eta.md) specify which coefficient is tested at each prime.

| Question | Claim in the draft | Argument |
| --- | --- | --- |
| How far can a homogeneous nonspecial form of level 1 deviate? | Grades 3, 5 and 7 give $1/8$. The sharp interval in grade 1 is $[15/128,17/128]$. | [Translation](notes/trace/lift.md) · [Sharp bound](notes/trace/sharp.md) |
| Which powers are special? | The classification uses the linear span of abelian and dihedral forms. The extra finite lists have 8 entries at level 1 and 11 in the relevant level 9 subspace. | [Level 1](notes/trace/pure.md) · [Level 9](notes/trace/level_proof.md) |
| Where does $D(n)$ reach its maximum? | A proposed proof of the CMM prediction of $5/8$, attained precisely at 21, 23, 39, 57, 63 and 105. | [Nine cases and equality sets](notes/trace/asymptotic.md) |
| How does $D(n)$ vary with $n$? | A second-order term in the sum and a five-atom weak limit. The exact frequencies at the positive atoms remain open here. | [Average and limit, N33–N36](notes/trace/asymptotic.md) |

```math
\sum_{1\le n\le M}D(n)=\frac{257}{768}M-4\log_2 M+O(1).
```

The [exact computation](notes/trace/nine.md) is polynomial in the **value** of $n$. The [approximation argument](notes/trace/asymptotic.md) gives a separate bound polynomial in $\log(2n)+b$ for absolute or relative accuracy $2^{-b}$.

## Try it

Run from the repository root with Python 3.10 or later. All scripts use the standard library.

```sh
python -B code/trace/exact.py --powers 49
python -B code/trace/exact.py --powers 73
python -B code/trace/nine.py 23 80 147 219
python -B verify.py
```

The first two commands return `17/128` and `15/128`. Combining both powers in one call asks for their **sum over the binary field**. The third command returns $5/8$, $1/8$, $65/128$ and $63/128$ in order. The last rebuilds 23 JSON snapshots in a temporary directory.

## How to read the evidence

The detailed notes are in Chinese. The [reading guide](notes/README.md) maps the logical dependencies, and [the review ledger](REPRODUCING.md) separates finite checks, sample comparisons and arguments that still require expert review. AI assistants contributed to the derivations, writing, software and internal cross-checks. The material has not undergone external peer review or formal proof verification. The [literature comparison](PRIOR_ART.md) records related results, including the partial overlap with Axiom Math. No priority claim is made.
