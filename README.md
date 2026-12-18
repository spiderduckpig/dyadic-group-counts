# Cup products and prescribed squares in the enumeration of finite groups

[spiderduckpig](https://github.com/spiderduckpig) · 18 December 2026 · Preprint

**[Read the paper (PDF)](proofs/erdos1160.pdf)** · [TeX source](proofs/erdos1160.tex) · [Verification transcript](checks/verification.txt)

This paper gives an alternative computer-assisted proof of [Erdős problem 1160](https://www.erdosproblems.com/1160) and the strict sum inequality. Let $g(n)$ count isomorphism classes of groups of order $n$. For positive integers $n$ and nonnegative integers $m$,

$$
n\le 2^m \quad\Longrightarrow\quad g(n)\le g(2^m).
$$

Equality occurs exactly at $n=2^m$ and at $(n,m)=(1,1)$. The stronger comparison is

$$
\sum_{1\le n<2^m}g(n)<g(2^m) \qquad (m\ge 7).
$$

The threshold is sharp. The sum exceeds the right side for $2\le m\le6$, equals it at $m=1$, and is empty at $m=0$.

## Relation to earlier work

[Guillabert and Camelo](https://github.com/max-otc/crx-erdos-1160/blob/55adde401cba48c5834bb3d6121f05151de1561f/paper/erdos-1160.pdf) give an earlier argument for the pointwise comparison. [Meng](https://github.com/sezryo/open-math-agents/blob/80a2aba1d7f5941071e5945885733ecc55c67743/paper/Meng-Dyadic-Groups.pdf) states the sum comparison with the same threshold and further majority results. [Su and Xia](https://arxiv.org/abs/2610.11092) and [Li and Qiao](https://arxiv.org/abs/2610.14509v3) treat sufficiently large exponents and obtain sharper asymptotic results on finite groups. No priority is claimed for the comparisons.

## How this proof works

The map $G\mapsto G\times C_2$ accounts exactly for the groups of order $2^m$ having a direct factor of order two. Cancelling these against the term $g(2^{m-1})$ leaves a lower bound from class-two groups without this factor. Two estimates control the remaining sum.

* **Central extensions.** Sections 2–4 keep the squares in the polynomial cohomology ring over $\mathbb F_2$. Computing the kernel of multiplication of quadrics by linear forms gives useful bounds even for a line or plane of forms. Tracking these bounds through successive extensions gives $\log_2 g(2^b)\le 2b^3/27-b^2/5$ for every integer $b\ge11$.
* **Outer actions.** At an index-two step along a series, the square of the next image is already prescribed. Section 5 bounds the number of possible roots. Sections 6–7 use this estimate for every odd part, including three.

Two finite examples isolate the effect of these estimates. At $b=15$ the target is $2^{205}$. The integer part of the base-two logarithm of the upper bound is 204. Removing only the line estimate raises it to 208, and removing only the plane estimate raises it to 209. At $m=11$ the comparison after cancellation is $1{,}703{,}436{,}814{,}552{,}220 < 1{,}773{,}495{,}111{,}926{,}582$. Replacing the matrix count $\Psi(4)=30$ by the uniform bound 256 makes a single summand exceed the right side. [The diagnostics](scripts/diagnostics.py) reproduce both examples.

## Reproduce the finite checks

From the repository root, run the following command with [uv](https://docs.astral.sh/uv/).

```sh
uv run --locked scripts/check_proof.py
```

The project pins Python 3.13 and uses only the standard library. Leave assertions enabled. Once the interpreter is available locally, the main check can run offline. Its five steps regenerate the three result tables, test the examples above and cross-check the finite calculations. All decisions on the inequalities use integers or rationals. Logarithms in the tables are rounded for display.

| Range | Calculation | Result |
| --- | --- | --- |
| $11\le b\le53$ | [Extension tree](scripts/binary.py) | [Bounds by exponent](data/binary_states.csv) |
| $54\le b\le499$ | [Moment estimate](scripts/binary.py) over 123,319 rank and exponent pairs | [Maximum by exponent](data/binary_moments.csv) |
| $1\le m\le10$ | [Direct comparison](scripts/compare.py) | [Maxima and sums](checks/verification.txt) |
| $11\le m\le109$ | [Comparison after cancellation](scripts/compare.py) | [Upper and lower bounds](data/comparison.csv) |

Sections 4 and 7 handle the infinite ranges analytically. These checks verify the arithmetic of the finite argument. They do not formally verify the group theory.

### Second implementation

[The binary check](checks/binary_primary.py) obtains the coefficients $U_n$ of the orbit bound from the logarithmic derivative of its generating function. With $U_0=1$ it uses

$$
nU_n=\sum_{i=1}^n U_{n-i}\sum_{e\mid i}2e\,2^{i/e}\bigl(1+[2\mid i/e]\bigr).
$$

It moves the mass of each upper tail one state at a time and reverses the order of summation in the residual term of the moment bound. [The comparison check](checks/audit_primary.py) uses a [forward sieve](checks/audit_compare.py) over orders below $2^{18}$ and compares all 185,863 nonzero contributions with those of the recursive calculation. Both implementations use the same underlying catalogue data.

### Check the source tables

The inputs are [group counts through order 1024](data/order_counts.csv), the rank intervals at order 1024 and [41 simple groups with outer automorphism orders](data/simple_orders.csv). An optional check downloads three catalogues, verifies their SHA-256 digests and reconstructs the inputs.

```sh
uv run --locked scripts/check_sources.py
```

The sources are [GAP SmallGrp 1.7.0](https://github.com/gap-packages/SmallGrp/releases/download/v1.7.0/SmallGrp-1.7.0.tar.gz), [Burrell's GRPS1024 manual](https://davidburrell.github.io/GRPS1024/doc/chap2.html) and [GAP CTblLib 1.3.8](https://www.math.rwth-aachen.de/homes/Thomas.Breuer/ctbllib/ctbltoc/views/simplebyorder.html). Downloads are cached in `sources/`. See the [catalogue check transcript](checks/catalogues.txt).

### Build the manuscript

The PDF was built with Tectonic 0.17.0.

```sh
tectonic -X compile proofs/erdos1160.tex
```
