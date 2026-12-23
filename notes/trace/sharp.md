# 第 1 分量的锐界，及偏离 1/8 的衰减

[中文目录](../README.md) · [矩阵像](chart.md) · [三个等分布分量](lift.md) · [低阶的有限证明](counter.md) · [检错程序](../../code/trace/sharp.py)

这是[反例](counter.md)以外的全称控制。只用二元域，密度分母仍为所有素数。$`K_1`$ 是 $`D=\Delta\bmod 2`$ 的正奇幂中次数模 8 为 1 的分量。**任意非特殊的 $`f\in K_1`$ 均满足**
```math
                     \boxed{\quad \frac{15}{128}\le\delta(f)
                                  \le\frac{17}{128}.\quad}        \tag{G21}
```
两端都能取到。本稿另给出两个端点的纯代数证明，不需要枚举有限群。更一般地，偏差会随 f 的非特殊部分增长而趋于零。

## 1　只按非特殊方向计量

沿用[三个坐标稿](chart.md)的 $`R=\mathbf F_2[[u,v]],\ w=u+v,\ \mathfrak n=(u,v)`$。对偶读数为 $`\lambda_f(T)=[q]Tf`$。令
```math
 \Lambda(g)=\lambda_f(uvw g),\qquad
 J=\{a\in R:\ \Lambda(aR)=0\},\qquad W=R/J,\qquad
                     l=\dim_{\mathbf F_2} W .
```
非特殊性等价于 $`\Lambda\ne0`$。由于 $`\lambda_f`$ 连续，$`J`$ 含有 $`\mathfrak n`$ 的某个幂，故 $`1\le l<\infty`$。W 上的配对 $`(x,y)\mapsto\Lambda(xy)`$ 非退化，极大理想记为 $`\mathfrak p`$。它的湮灭子 $`\mathcal S`$ 是一维，因为正好是 $`\mathfrak p`$ 的正交补。若 $`l\ge2`$，则 $`\mathcal S\subseteq\mathfrak p,\ \mathcal S^2=0`$，且 $`\Lambda`$ 在 $`\mathcal S`$ 上非零。

**精细界。** 当 $`l\ge2`$ 时，
```math
              \boxed{\quad |\delta(f)-1/8|\le 2^{-l-5}.\quad}   \tag{G22}
```
若 $`j`$ 为 $`\Lambda`$ 非零的最高齐次次数，则 $`l\ge j+1`$，因为 $`\mathfrak p^j\ne0`$ 时 $`W\supset\mathfrak p\supset\cdots\supset\mathfrak p^j\supset0`$ 每次都是严格下降。这里的 l 只涉及非特殊读数。任意加上更高层的特殊形式，界仍有效。

## 2　固定三个一元投影后的条件平均

设 $`H=P+QT+LU+SV`$ 是式 (G15) 的陪集代表，$`c=P+wS`$ 为单位。按 (G18)–(G19)，在这个陪集上平均符号 $`(-1)^{\lambda_f(\operatorname{tr}h)}`$，只需乘上固定的 $`(-1)^{\lambda_f(\operatorname{tr}H)}`$，再把
```math
           (-1)^{\Lambda(c z+ S\alpha+(L+S)b+Qd_0)}              \tag{G23}
```
在 $`\alpha,b,d_0`$ 上平均。三者是独立均匀的 W 元素。式 (G17) 在 W 中仍有唯一解，因为 $`\mathfrak p`$ 幂零。即使 J 并非齐次理想，这一步也成立，W 是 R 的有限加法商，投影保持均匀性。

本节假设 $`l\ge2`$。若 $`Q_0=1`$ 或 $`S_0=1`$，分别把 $`d_0`$ 或 $`\alpha`$ 平移 $`\mathcal S`$ 中的非零元素。式 (G17) 的右侧不变，因为所有涉及这两个变量的项都有极大理想因子。符号翻转，平均为零。因此只余 $`Q_0=S_0=0`$。

**关键消元。** 先固定 $`\alpha,d_0`$。此时 z 的方程对 z 为可逆的加法方程，对 b 的依赖也是加法加常数。记 $`\Phi`$ 为平方映射相对上述非退化配对的伴随，即
$`\Lambda(\Phi(x)y)=\Lambda(xy^2)`$。取唯一的 $`\sigma\in W`$ 使
```math
       (1+uw(\alpha+d_0))\sigma+\Phi(uw\sigma)=c .                \tag{G24}
```
这是 z 方程左侧的伴随，故可逆。因 $`\mathcal S^2=0`$，代入非零的底层元素可见 $`\Phi(x)`$ 总在 $`\mathfrak p`$ 内，故 $`\sigma`$ 为单位。用 (G24) 把 (G23) 中 $`\Lambda(cz)`$ 改写成
```math
 \Lambda\big(\sigma(b^2+(u\alpha+wd_0)b+u\alpha^2+w d_0^2)\big).
```
对 b 求均值为零，除非
```math
                      \Phi(\sigma)+\sigma(u\alpha+wd_0)=L+S.    \tag{G25}
```
故还须 $`L_0=0`$。按 (G20)，至多八分之一的陪集有贡献。

## 3　一个恰好少一行的线性系统

令 $`m=\sigma\alpha,\ n=\sigma d_0`$（此处仅为 W 中的两个坐标）。由 $`\sigma`$ 是单位，满足 (G24)–(G25) 的 $`(\alpha,d_0)`$ 与下述系统的解一一对应
```math
 (\sigma,m,n)\longmapsto
 \big(\sigma+\Phi(uw\sigma)+uw(m+n),\ \Phi(\sigma)+um+wn\big)
                  =(c,L+S).                                    \tag{G26}
```
计算这个 $`\mathbf F_2`$ 线性映射的对偶核。若 $`(\xi,\eta)\in W^2`$ 在核中，则
```math
  \xi+uw\xi^2+\eta^2=0,\qquad
                 uw\xi+u\eta=0,\qquad uw\xi+w\eta=0 .
```
后两式相加得 $`v\eta=0`$，第一式乘 v 后得
$`v\xi(1+uw\xi)=0`$，故 $`v\xi=0`$。于是 $`(\eta+u\xi)`$ 被 u 和 w 同时消去，属于 $`\mathcal S`$。因而 $`\eta^2=u^2\xi^2=uw\xi^2`$，代回第一式得 $`\xi=0`$，只剩 $`\eta\in\mathcal S`$。反向这些元素都在对偶核中。

因此 (G26) 的秩恰为 $`2l-1`$，像恰为 $`W\times\mathfrak p`$，每个可解右侧的解数为 $`2^{l+1}`$。对给定陪集，至多 $`2^{l+1}/2^{2l}=2^{1-l}`$ 的 $`(\alpha,d_0)`$ 通过 b 的平均。乘上先前的 $`1/8`$，得到整个第 1 分量上符号均值的绝对值至多 $`2^{-l-2}`$。由于 $`\delta(f)=(1-\text{符号均值})/8`$，得到 (G22)。

这个推导也保留精确算法。在每个可解陪集上，只需对 (G26) 的一个仿射解空间求平均，解的权重符号为
```math
 (-1)^{\lambda_f(\operatorname{tr}H)
       +\Lambda(S\alpha+Qd_0+\sigma(u\alpha^2+w d_0^2))}.
```
所得平均再乘 $`2^{1-l}`$。用遍历实现仍可能需要按 l 指数级的代价，见下文范围说明。

## 4　首个非特殊层及全部更高的特殊加项

若 $`l=1`$，则 $`\Lambda`$ 只取常数项。(G17) 给 $`z(0)=b(0)`$。(G23) 的平均只有在
```math
                      Q_0=S_0=0,\quad L_0=1                     \tag{G27}
```
才非零，这时 (G23) 恒为 1。由 (G20) 得 $`\ell,m`$ 都是奇数，n 为偶数。写
```math
      r=d/2=(\ell-m)/2,\quad a=t/2=n/2,\quad k=s/2=(\ell+m+n)/2.
```
在这个占八分之一的条件下，$`(r,a,k)`$ 的分布就是在 $`r+a+k`$ 为奇数的三元组中均匀。其三个奇偶性一旦选定，其余各位都是相互独立的。以下以 $`\bar r,\bar a,\bar k`$ 表示三个常数位。

**余下迹的低段。** 对 (G15) 的代表有
```math
      \operatorname{tr}H\equiv
      uv+\bar r u^2+\bar a v^2+\bar r\bar a\,uvw
                                     \pmod{\mathfrak n^4}.        \tag{G28}
```
可先对非负整数指数验证，再由连续性取极限。设 $`p=A^2,q=B^2,z_0=AB`$。由 $`p q=1+U+u z_0`$ 得
```math
 \operatorname{tr}(pq)=uv,\quad
 \operatorname{tr}(p z_0)=\operatorname{tr}(q z_0)=(1+u)v+u,\quad
 \operatorname{tr}(pq z_0)=v+u v^2 .
```
行列式一、迹为 Z 的矩阵 L 满足
$`L^b=f_b(Z)L+f_{b-1}(Z)`$，其中 $`f_0=0,f_1=1,f_{b+1}=Z f_b+f_{b-1}`$。有
$`f_{2j+1}=1+O(Z^2),\ f_{2j}=(j\bmod2)Z+O(Z^3)`$，可由递推直接归纳。因 $`\ell,m`$ 奇，先代入 p、q，得
```math
 \operatorname{tr}(p^\ell q^m)=uv+\bar r u^2+O(\mathfrak n^4),\qquad
 \operatorname{tr}(p^\ell q^m z_0)=v+\bar r u(u+v)+O(\mathfrak n^3).
```
再乘 $`z_0^{2a}`$ 得 (G28)。这里 $`n=0`$ 时可直接用第一式。

任意这样的 $`\lambda_f`$，减去读取 $`u^2v`$ 系数的泛函后，剩余泛函消去 $`uvwR`$，故是三条一元投影上的线性泛函之和。确实，三映射 $`w=0,v=0,u=0`$ 的共同核正是 $`uvwR`$，各自齐次，可在固定总次数截断后把像上的泛函延拓到三空间直和。由 (G14)，在 (G27) 条件下，三个投影分别为 $`L_k(u^2),L_r(u^2),L_a(v^2)`$。故对 (G28) 的附加读数，只需在三个奇偶类上分别平均三个一元符号。把这些均值记作 $`P_i,Q_i,R_i\in[-1,1]`$，则剩余条件均值为
```math
            \frac14\sum_{x,y=0,1}(-1)^{xy}P_x Q_y R_{1+x+y}.      \tag{G29}
```
这里 $`x=\bar r,y=\bar a`$，最后一个下标 $`1+x+y=\bar k`$ 在二元域计算。这个多重仿射式的绝对值在立方体顶点处取得最大值。各变量为正负 1 时，它们的乘积只是 x、y 的一个仿射符号，四项之和为 $`\pm2`$。所以 (G29) 的绝对值至多 $`1/2`$。再乘 (G27) 的 $`1/8`$，整体第 1 分量的偏差至多 $`1/16`$，即 (G21)。

若 $`\lambda_f`$ 只读至 $`\mathfrak n^4`$ 之前，则 (G28) 直接给 (G4)，也就重新得到 $`D^{49},D^{73}`$ 两端的密度。对这些具体幂的非特殊性与对偶坐标，见[反例稿 §3](counter.md)。这条证明无需相信有限轨道程序。


以上估计针对固定形式在全体素数中的密度。合并[其余三个分量](lift.md)，得到一级、模二、齐次非特殊形式的统一界 (G21)。
