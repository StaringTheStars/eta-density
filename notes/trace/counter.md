# 第 1 分量中两个纯幂给出不同于 1/8 的素数密度

[中文目录](../README.md) · [外部定理与分次](../sources/image.md) · [有限计算](../../code/trace/counter.py) · [完整计数](../../code/trace/counter.json) · [其余三个分量](lift.md)

这里研究的是一个独立可核对的模形式问题。Charlton、Mauth、Medvedovsky 在[期刊版第 21 页 §4.1](https://pure.mpg.de/pubman/item/item_3624945_4/component/file_3665002/Charlton-Mauth-Medvedovsky_On%2Bthe%2Bparity%2Bof%2Bcoefficients%2Bof%2Beta%2Bpowers_2025.pdf#page=21)转述了 Bellaïche 的非正式预期。按该文的定义，若一级模 2 形式 f 在一个模 8 分量内，且不在阿贝尔形式和二面体形式的线性包内，那么其非零素数系数的密度应为 $`1/8`$。这是文中所列的预期，未用作已证定理。以下给出第 1 分量的反例及这一小范围的精确公式。本文是研究稿，没有经过期刊同行评议。

记 $`D=\Delta\bmod 2=\sum_{j>0,\ j\ \mathrm{odd}}q^{j^2}`$，K 为其正奇次幂的有限线性包。密度的分母是**所有素数**。本稿结论为
```math
 \boxed{\quad \delta(D^{49})=\frac{17}{128},\qquad
               \delta(D^{73})=\frac{15}{128}.\quad}              \tag{G1}
```
两者均为非特殊的齐次形式。此现象已经发生在总次数 6 的迹商中。以下证明只需 32,768 个四元组加分次标记，可用整数移位及异或复算。

**需要说明的一处冲突。** [Bellaïche 2012 年 Columbia 演讲稿，PDF 第 113 页](https://people.brandeis.edu/~jbellaic/mod2columbiabeamer.pdf#page=113)在列出这一猜想后还写有一个标作 Theorem 的低阶断言，其中包括幂零指标至多 12 的全部情形。按同页 $`n+m>a`$ 时 $`x^ny^mf=0`$ 的口径，本文两例均为 6。我们查到的讲稿没有附上足以逐行比对该低阶断言的完整论证。此处结论与该页文字冲突。2025 年期刊文献将一般式列为非正式预期。[内部交叉核验](../../REPRODUCING.md)另用完整矩阵商和 q 系数重算。建议核查者首先直接验证以下 60 个迹值的配对。

## 1　把问题降到有限轨道

使用[期刊文献](https://link.springer.com/article/10.1007/s40687-025-00507-9) §§3.1–3.5、4.1 所述的连续对偶、迹及群结构，详见[背景说明](../sources/image.md)。在 $`\mathbf Q`$ 上仅容许有限素点 2 分歧的最大 pro-2 扩张的 Galois 群 G 中，取 $`g=\mathrm{Frob}_3`$，c 为复共轭。令 $`X=\tau(g),Y=\tau(cg)`$，则 Hecke 代数为
$`\mathcal A=\mathbf F_2[[X,Y]]`$，$`\mathfrak m=(X,Y)`$。取
```math
 A=\begin{pmatrix}0&1\\1&X\end{pmatrix},\qquad
 C=\begin{pmatrix}1&X+Y\\0&1\end{pmatrix}.
```
群表示 $`g\mapsto A,c\mapsto C`$ 连续，迹是 $`\tau`$。可由 $`G=\langle g,c\mid c^2=1\rangle_{\mathrm{pro}\text{-}2}`$ 验证存在性，剩余像阶 2，同余核为 pro-2 群。迹由 $`\tau(g),\tau(c)=0,\tau(cg)`$ 及二阶行列式一的迹恒等式唯一确定。下文 h 在矩阵乘积中代表其像。

记 $`\lambda_f(H)=[q]Hf`$。当 $`\lambda_f(\mathfrak m^7)=0`$ 时，只需在 $`\mathcal A/\mathfrak m^7`$ 计算。由 Chebotarev 在有限商上的等分布，$`\delta(f)`$ 就是 G 的 Haar 概率中 $`\lambda_f(\tau(h))=1`$ 的概率。只记录
```math
 (a,b,c_0,d)=
 (\operatorname{tr}h,\operatorname{tr}(hA),
   \operatorname{tr}(hC),\operatorname{tr}(hAC))
```
及 $`g,c`$ 的出现次数模 2，分别记作 $`i,j`$。从 $`(0,X,0,Y,0,0)`$ 出发，右乘两个生成元，在 $`\mathfrak m^7`$ 截断下使用
```math
\begin{aligned}
 A\colon &(a,b,c_0,d)\longmapsto(b,a+Xb,d,c_0+Xd),\\
 C\colon &(a,b,c_0,d)\longmapsto(c_0,d+Xc_0+Ya,a,b+Xa+Yc_0).
\end{aligned}                                                     \tag{G2}
```
各自翻转一个标记。第一行用 $`A^2=1+XA`$。第二行用 $`CA=AC+XC+Y,\ CAC=A+X+YC`$。两个变换可逆，在有限轨道上都是置换。生成的正字已经走遍轨道，连续性保证没有遗漏群元素。右不变概率在这一个传递轨道上均匀。**无需假定单独第一项 a 在所有不同迹值上均匀。** 四个模 8 分量按 $`3^i7^j\bmod8`$ 分开。

## 2　配对后只有四个例外迹

置 $`u=X^2,\ v=Y^2,\ J=u+v,\ z=uvJ`$。按 (G2) 将每个新状态只入栈一次。终态总数 32,768，各分量 8,192。第 1 分量有 60 个不同的第一项。具体有限结论是

* 其中 56 个各出现 128 次，以 $`a\leftrightarrow a+z`$ 成对。
* 另 4 个各出现 256 次。恰为
```math
                    uv+r u^2+s v^2+rs z,\qquad r,s\in\mathbf F_2.     \tag{G3}
```
  它们各自加 z 后的值不在轨道内。

上述两条是全部需要的有限计算。可按 (G2) 直接重建。另见[程序](../../code/trace/counter.py)的 dist 与 finite，以及[全部 60 行](../../code/trace/counter.json)。程序把 $`X^iY^j`$ 存在二进位 $`i+8j`$，乘以 X、Y 只需移位并保留 $`i+j<7`$ 的位。每次从栈中取一个状态，增加相应分量中 a 的计数，再对两个后继分别查重。代码逐条检查两项计数和配对关系。

第 1 分量的特殊形式是 $`\lambda_f`$ 消去 $`uvJ\,\mathbf F_2[[u,v]]`$ 的形式。这是[文献稿](../sources/image.md)两个核 $`(XY)`$ 和 $`(J)`$ 的交在本分量的部分。总次数小于 7 时它只剩一维。因此非特殊性恰为 $`\lambda_f(z)=1`$。在此条件下，56 个迹的符号 $`(-1)^{\lambda_f(a)}`$ 两两抵消。余下四个不同迹的符号和为
```math
 \sum_{r,s}(-1)^{\lambda_f(uv)+r\lambda_f(u^2)+s\lambda_f(v^2)+rs}
       =2(-1)^{\lambda_f(uv)+\lambda_f(u^2)\lambda_f(v^2)} .
```
条件偏差为该值乘 $`256/8192`$。先将符号均值转成取 1 的概率，再乘分量的 $`1/4`$，得
```math
  \boxed{\quad \delta(f)=
 \frac{16-(-1)^{\lambda_f(uv)+\lambda_f(u^2)\lambda_f(v^2)}}{128}.
 \quad}                                                           \tag{G4}
```
以上给出这个商上全部非特殊第 1 分量的密度。忽略对素数无影响的常数泛函，有 256 种，两个值各占一半。

## 3　两个具体的纯幂

在 $`x=T_3,y=T_5`$ 坐标，记 $`m(i,j)`$ 与 $`x^iy^j`$ 对偶。用[两条 Hecke 多项式递推](../../code/trace/hecke.py)直接给出
```math
       D^{49}=m(2,2)+m(4,2),\qquad
       D^{73}=m(4,0)+m(2,4).
```
可只算 $`[D]x^iy^j D^k`$，因为 $`[D]`$ 与 $`[q]`$ 相同。x 至少降两次，y 至少降四次，分量要求 i、j 均偶。程序 hecke 穷尽所需范围。于是两个泛函都消去 $`\mathfrak m^7`$。

$`X=x,\ Y=y+O(\mathfrak m^3)`$。Y 的线性项来自分次参数，且没有该分次的偶总次数项。在特征 2 中，$`v=y^2+O(\mathfrak m^6)`$，故计算 G4 中的 $`u^2,v^2,uv,z`$ 时分别可用 $`x^4,y^4,x^2y^2,x^4y^2+x^2y^4`$。两例均读 z 为 1，验证非特殊性。前三个值依次为 $`(0,0,1)`$ 和 $`(1,0,0)`$，由 (G4) 得 (G1)。

**直接系数检错。** 另按 $`D^{49}=D(q)D(q^{16})D(q^{32})`$ 与 $`D^{73}=D(q)D(q^8)D(q^{64})`$ 作二元域卷积。在一百万以内的 78,498 个素数中，非零者各有 10,414 和 9,120 个。这个样本不参与无限密度的证明。运行 `python -B code/trace/counter.py` 可一起重建表格与样本。
