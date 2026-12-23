# 模二 eta 幂与素数密度

[English overview](../README.md) · [与已有工作的关系](../PRIOR_ART.md) · [复跑与审查范围](../REPRODUCING.md)

读这组笔记，可以从一个可重复的计算开始。把模判别式 $\Delta$ 的第 49 次幂和第 73 次幂分别展开，在每个素数下标记录系数的奇偶性。两者都属于模 8 的第 1 分量，却分别给出 $17/128$ 和 $15/128$ 的密度。它们离预测值 $1/8$ 一样远，方向相反。

[有限商的计算](trace/counter.md)解释这两个分数怎样得出。读者可以再对照[另一套矩阵枚举](../code/audit/thirteenth.py)。截至一百万的素数样本只用来发现实现错误，关于极限的论证还依赖有限群上的分布定理。

## 两种密度

- $\delta(f)$ 以**全体素数**为分母，计数固定模二形式 $f$ 在素数下标处系数为 1 的情形。即便只讨论一个剩余类，分母仍保持不变。
- $D(n)$ 沿用 [Charlton、Mauth 和 Medvedovsky 的定义 2.1](https://link.springer.com/article/10.1007/s40687-025-00507-9)，随 eta 幂的正整数指数 $n$ 变化。[定义与四项公式](sources/eta.md)写出了所取系数。部分笔记还用不带括号的 $D$ 记 $\Delta\bmod 2$。

## 证明从哪里读起

| 主题 | 阅读顺序 | 核对重点 |
| --- | --- | --- |
| 一级的四个分量 | [外部依据与投影](sources/image.md) → [平移](trace/lift.md) → [矩阵像](trace/chart.md) → [锐界](trace/sharp.md) | 3、5、7 分量的等分布与 1 分量可以出现的偏差 |
| 特殊纯幂 | [最高两层](sparse_general/README.md) → [一级分类](trace/pure.md) → [四个算子](trace/eta_axes.md) | 特殊形式采用阿贝尔形式与二面体形式的线性张成空间 |
| 一级精确求值 | [Hecke 坐标](trace/coordinate.md) → [二次和消元](bias/README.md) → [三条轴](bias/axes.md) → [计算](trace/exact.md) | 从有限商计数到精确有理数 |
| 九级子空间 | [两个迹](sources/nine.md) → [特殊性判据](trace/special9.md) → [三族的密度](sources/dihedral9.md) | 仅处理公式所需的子空间 $W$ |
| 全部正指数 | [统一求值](trace/nine.md) → [九级分类和最大值](trace/level_proof.md) → [极值、平均与近似](trace/asymptotic.md) | 有限例外如何同无限族合并 |
| 精确命中 | [固定层差的换基](bias/leading.md) → [可保证等号的区域](bias/sector.md) | 给出部分下界，完整频率仍待研究 |

## 怎样理解最后的分布

稿件提出

```math
\sum_{n\le M}D(n)=\frac{257}{768}M-4\log_2 M+O(1).
```

另一个结论描述 $D(1),\ldots,D(M)$ 的经验分布。令 $M$ 趋于无穷，稿件给出的弱极限如下。

| 点 | $1/2$ | $1/4$ | $1/8$ | $1/16$ | $0$ |
| --- | --- | --- | --- | --- | --- |
| 质量 | $1/2$ | $1/4$ | $7/48$ | $1/16$ | $1/24$ |

一个数列可以一直靠近某个点，同时一次也没有取到那个值。表中正点的权重不能直接读成精确取等的频率。可核对 [N35 和 N36](trace/asymptotic.md) 中的区别。

稿件保留 G、N、SG、BZ 等公式编号，方便跨篇追踪。部分编号有间断。推导、程序和内部复核有 AI 参与，尚未经外部同行评议。文献中的预期、已发表定理和本稿提出的证明在[文献对照](../PRIOR_ART.md)中分列。
