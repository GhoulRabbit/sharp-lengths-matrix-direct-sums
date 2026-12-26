# Sharp lengths of direct sums of matrix algebras and separating invariants

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0 · 27 December 2026

[Paper (PDF)](paper.pdf) · [XeLaTeX source](paper.tex) · [Exact finite checks](check.py) · [Recorded output](check-output.txt)

## Problems and results

The length of a unital algebra is the largest, over generating sets, of the least word length needed to span it, counting the identity as a word of length zero. A direct sum requires a single linear combination of words to interpolate every component simultaneously.

* **Equal orders.** Theorem 1.1 proves the $k\ge2$ case of [Blagoveshchenskaya and Markova, Conjecture 3.9](https://www.mathnet.ru/eng/fpm1957). For $k$ copies of $M_n(F)$ the length is at most $(k+1)n-2$ over every field, with equality if $|F|\ge k$. The single-summand case is Paz's conjecture and is outside this result.
* **Mixed orders.** For a split product of orders $n_i$, put $t=\sum n_i$, $D=\sum n_i^2$, $a=\max n_i$ and $T=\max(t,\sqrt{2D})$. Theorem 1.2 gives length strictly below $T+D/T-1$. This yields the upper bound $t+a-2$ in Conjecture 3.22 whenever $t\ge8a/7$. Section 6 gives refined bounds for repeated orders and exact large-field answers for $k\ge2$ copies of $M_2$ with one to four scalar summands.
* **Dihedral groups.** Theorem 7.1 gives $\ell(FD_n)=n$ for the group of order $2n$, $n\ge3$, over every field. It settles the even case left in [Khrystik, Theorem 4.11 and Remark 4.12](https://arxiv.org/abs/2412.06123). The proof uses an estimate for principal commutator ideals and includes modular group algebras.
* **Small finite fields.** Theorem 8.1 gives the joint dependence on the number of summands and the field size considered in Remark 3.13 of Blagoveshchenskaya and Markova. For $k\ge q$, the length of $M_n(\mathbb F_q)^{\oplus k}$ has order $(q-1)\log_q k$, with constants depending only on $n$. Section 9 treats algebras with a nilpotent ideal and one full matrix algebra as quotient.
* **Separating invariants.** Theorem 10.1 and Corollary 10.2 give separating degree at most $3n-2$ for simultaneous conjugation and for quiver representations of total dimension $n$ over algebraically closed fields of every characteristic. In characteristic $p>0$, the coefficient of $z^d$ in $\det(I+zw)$ is tested for powers $d$ of $p$, including $1$, with $d|w|\le 3n-2d$. Traces alone see multiplicities modulo $p$. Corollary 10.3 gives a $3n-2$ word bound in Specht's criterion for tuples.

The direct-sum proof develops a quotient construction from [Vorotnikov, Glebskii, Shipova and Afanasev](https://arxiv.org/abs/2612.41381v1). Different large summands force distinct diagonal blocks in one transition pencil. The paper includes the full attributions and an acknowledgment of AI assistance.

## Reproduction

Use Python 3.10 or later with its standard library, in the directory containing these five files.

```sh
python -B check.py
```

Compare standard output with [check-output.txt](check-output.txt), ignoring platform line endings. The program uses assertions. Run it without Python optimization.

The checks include direct sums, truncated polynomial rings, mixed examples, finite grids and all 65,536 ordered pairs in the product of two binary matrix algebras of order two. They test the reflection generators and commutator ideal dimensions for $3\le n\le18$ in characteristics 2, 3, 5 and 7, as well as the alternating trace identity, Frobenius coefficients and numerical inequalities in the proof. The computations supplement the mathematical arguments. No formal verification of the general theorems is claimed.

To typeset the manuscript, install Times New Roman and TeX Gyre Termes Math and run XeLaTeX twice.

```sh
xelatex -no-shell-escape -halt-on-error paper.tex
xelatex -no-shell-escape -halt-on-error paper.tex
```

## Citation

Zirun Nie. *Sharp lengths of direct sums of matrix algebras and separating invariants*. Preprint, version 1.0, 27 December 2026.

Search terms include length of direct sums of matrix algebras, length of dihedral group algebras in modular characteristic, quiver separating degree, Specht criterion, simultaneous unitary similarity, matrix word length, 矩阵代数直和的长度, 二面体群代数的长度, 箭图分离不变量 and 同时酉相似的迹判据.

## Problem and version links

[Blagoveshchenskaya and Markova, Conjectures 3.9 and 3.22 and Remark 3.13](https://www.mathnet.ru/eng/fpm1957) · [Paper page](https://ghoulrabbit.github.io/sharp-lengths-matrix-direct-sums/) · [Version 1.0](https://github.com/GhoulRabbit/sharp-lengths-matrix-direct-sums/tree/v1.0) · [Citation](CITATION.cff)

How long must words be to span a direct sum of matrix algebras? What word length suffices in the trace test for simultaneous unitary similarity? For k ≥ 2 copies of Mₙ the upper bound holds over every field, with equality when the field has at least k elements. At each fixed finite field and order the length grows logarithmically in k. The mixed-size conjecture holds if the total order is at least 8/7 of the largest order. The group algebra of the dihedral group of order 2n has length n for n ≥ 3, over every field. Words of length 3n−2 suffice for Specht’s criterion. The single-block Paz conjecture remains open.

当 k≥2 时，k 个 n 阶矩阵代数直和的长度至多为 (k+1)n−2，域中至少有 k 个元素时取等。固定有限域与阶数时，长度按 k 的对数增长。另证任意域上 2n 阶二面体群代数的长度恰为 n（n≥3），以及总维数为 n 的箭图分离次数上界 3n−2。单块的 Paz 猜想仍开放。
