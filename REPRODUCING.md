# Reproducing the calculations

[Overview](README.md) · [中文导读](notes/README.md) · [Prior work](PRIOR_ART.md)

Use CPython 3.10 or later with assertions enabled. The publication check used CPython 3.12.16 on Windows. The commands require only the standard library and no network access.

## Rebuild every recorded output

```sh
python -B verify.py
```

[The runner](verify.py) copies the Python sources to a fresh temporary directory, excludes the stored JSON, generates the trace data before the checks that read it, then compares parsed JSON values with the stored files. A nonzero exit indicates failure. Running a component script directly with no arguments may rewrite its own snapshot. The root runner leaves the archive untouched.

Expected final line after all 23 checks succeed

```text
Matched 23 regenerated JSON snapshots.
```

## Inspect specific values

```sh
python -B code/trace/exact.py --powers 49
python -B code/trace/exact.py --powers 73
python -B code/trace/exact.py --powers 49 73
python -B code/trace/nine.py 23 80 147 219 721 1176
python -B code/trace/approx.py --relative --bits 50 999999999999999999999999999997 1267650600228229401496703205377
```

| Call | Expected result |
| --- | --- |
| One power at a time | $17/128$ and $15/128$ |
| Both powers in the same call | $1/8$ for the sum in $\mathbf F_2$ |
| Six values of $D(n)$ | $5/8,\ 1/8,\ 65/128,\ 63/128,\ 16777215/33554432,\ 17/128$ |
| Relative accuracy, first large input | Center $1/2$, radius $2^{-55}$ |
| Relative accuracy, second large input | $7/2^{52}$ exactly |

The exact procedure can take substantial time and memory as the integer exponent grows. For large inputs use [the approximation interface](code/trace/approx.py). The error guarantees depend on the reasoning in [N30–N36 and §4](notes/trace/asymptotic.md).

## Review ledger

| Claim or computation | Internal check | Boundary |
| --- | --- | --- |
| Two endpoint fractions | [Four-coordinate computation](code/trace/counter.py) and [full matrix computation](code/audit/thirteenth.json). The latter counts 69,632 and 61,440 out of 524,288. | Both rely on the interpretation of the quotient. The [lecture discrepancy](PRIOR_ART.md) remains open to external review. |
| Direct coefficient sample | Among 78,498 primes up to one million, the two nonzero counts were 10,414 and 9,120. See [the data](code/trace/counter.json). | A finite sample alone cannot prove a natural density. |
| Trace distribution | [Fibers](code/audit/fibers.py), [identities](code/audit/identities.py) and [adjoint check](code/audit/adjoint.py) cross-check finite levels. | The passage to all levels uses the written lifting and image arguments. |
| Special powers at level 1 | [Highest two layers](code/sparse_general/verify.py), [finite-state checks](code/trace/pure.py) and an [independent expansion through degree 2047](code/audit/pure_check.py). | Extension to all input words depends on the state encoding and closure argument. |
| Level 9 | [Matrix identities](code/audit/nine.py), [classification](code/trace/level_proof.py) and [independent checks](code/audit/level.py). [Direct expansions](code/trace/nine.py) agree with recurrences through 259. The same small powers give identical results at recurrence cutoffs 259 and 775. | Group quotients, local conditions, the definition of the special subspace and ring class field arguments require mathematical review. |
| Extremal values, means and frequencies | [Finite exceptions](code/trace/approx.json) and [sector checks](code/bias/sector.json) complement internal review of the derivation. | No finite scan alone proves the equality set, logarithmic correction, full complexity bound or exact frequencies. |

## 中文复核说明

全部 23 份记录在发布前均由源码重建并比对通过。不同实现得到相同数据、项目内部对证明的交叉阅读、外部专家审稿，是三个不同层次。这里完成了前两类工作，内部复核有 AI 参与。复跑不能独立证明所有全称命题。

建议优先检查三个环节。第一，早期讲义与两项端点计算使用的阶数、分次和特殊性定义是否一致。第二，九级子空间的群商和张成判据是否覆盖分类所需的全部情形。第三，从有限状态闭包到无限族估计，再到平均和次项的每一步是否保留了所需的一致性。
