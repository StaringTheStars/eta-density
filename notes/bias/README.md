# 第 1 分量的精确密度可在指标的多项式时间求得

[中文目录](../README.md) · [三个自由坐标](../trace/chart.md) · [G26 线性消元](../trace/sharp.md) · [算法](../../code/bias/density.py) · [交叉核验](../../code/bias/verify.py) · [数据](../../code/bias/verify.json)

问题是给定一个固定的模 2 一级形式，精确求出其素数系数为 1 的密度。这里处理第 1 分量 $`K_1`$。分母为全部素数。对于特殊形式，本稿的算法也适用。对于非特殊形式，已有的 [G26](../trace/sharp.md) 有 $`2^{l+1}`$ 个解，直接遍历这个仿射空间仍需指数时间。本稿把每个陪集的平均改为至多四个有限域二次和。

**输入与成本。** 沿用 [G14–G20](../trace/chart.md) 的 $`X,Y`$，令 $`u=X^2,\ v=Y^2,\ w=u+v,\ R=\mathbf F_2[[u,v]]`$，$`\mathfrak n=(u,v)`$。输入为
```math
        \lambda(u^i v^j)=[q]X^{2i}Y^{2j} f,\qquad i+j\le d,        \tag{BZ1}
```
其中 $`d`$ 足够大，以上各项已覆盖读数的支撑。由下述构造可以在 $`(d+1)^{O(1)}`$ 位时间内算出 $`\delta(f)`$ 的精确有理值。若以 $`T_3,T_5`$ 给出系数，先做[坐标变换](../trace/coordinate.md)。这里 d 是**总次数本身**，不是它的二进制位长。所求是取素数极限后的频率，尚未求出任意一个指定下标的系数。

## 1　把行列式条件写成二次和

记
```math
 h=uvw,\quad \Lambda(z)=\lambda(hz),\quad
 J=\{z\in R:\Lambda(zR)=0\},\quad W=R/J,\quad l=\dim_{\mathbf F_2}W.
```
若 $`\Lambda=0`$，则由 (G19) 直接算第 5 节的代表矩阵即可。以下设 $`l>0`$。$`W`$ 是带非退化乘法配对 $`\Lambda(xy)`$ 的有限局部环，$`\Phi`$ 表示平方映射在这个配对下的伴随。对任意 $`z,a\in W`$ 有 $`\Phi(a^2z)=a\Phi(z)`$。

固定 $`H=A^{2\ell} B^{2m_0}(AB)^n=P+QT+LU+SV`$，令 $`c=P+wS`$。对于四个**不加约束**的变量 $`x=(a,b,d_0,z)`$，记
```math
\begin{aligned}
  K(x)&=1+F(ua+bT+d_0 U+uzV),\\
  E(x)&=z+b^2+u(a^2+ab)+w(d_0^2+d_0 b)+uw(z^2+z(a+d_0)),\\
  D(x)&=cz+Sa+(L+S)b+Qd_0 .
\end{aligned}
```
直接用 (G7)–(G8) 有
```math
 \det K(x)=1+h E(x),\qquad
 \operatorname{tr}(K(x)H)=\operatorname{tr}H+hD(x).              \tag{BZ2}
```
给定 $`a,b,d_0`$，在 R 或 W 上 $`E(x)=0`$ 恰给出一个 z，因所有涉及 z 的修正都有 $`uw`$ 因子。由 (G18)，求陪集上的条件符号均值等价于在 $`W^4`$ 限制 $`E=0`$ 后求均值。对这个限制用有限 Fourier 正交关系得
```math
\begin{aligned}
 B_H&=\mathbb E_{\mathcal K H}(-1)^{\lambda(\operatorname{tr}g)}
          =\sum_{t\in W} A_H(t),\\
 A_H(t)&=(-1)^{\lambda(\operatorname{tr}H)}
     \mathbb E_{x\in W^4}(-1)^{\Lambda(D(x)+tE(x))}.               \tag{BZ3}
\end{aligned}
```
右侧是对 t 的和。因为满足 $`E=0`$ 的比例为 $`2^{-l}`$，它与 Fourier 归一化因子正好抵消。

## 2　只保留至多四个加法陪集

把 $`X_0=(a,d_0)^{\mathsf T},\ Y_0=(z,b)^{\mathsf T}`$ 分组。二元域上平方为线性。二次和中唯一的双线性项是 $`\Lambda(t Y_0^{\mathsf T} M X_0)`$，其中
```math
 M=\begin{pmatrix}uw&uw\\u&w\end{pmatrix}.
```
先对 z 求平均。若 $`t`$ 非单位，则 $`c+t+uwt(a+d_0)+\Phi(uwt)`$ 是单位，不会为零。这里 $`c`$ 是单位，$`\Phi(uwt)`$ 属极大理想，因为和最小非零理想配对为零。确实，极大理想的湮灭子在配对下是它的一维正交补。因此只需考虑单位 t。

设 $`m=ta,\ n'=td_0,\ p=tz,\ q'=tb`$。给定单位 t，和不为零的充要条件是如下两个线性方程组同时可解
```math
\begin{split}
 M (m,n')^{\mathsf T}
   &=\big(c+t+\Phi(uwt),\ L+S+\Phi(t)\big)^{\mathsf T},\\
 M^{\mathsf T}(p,q')^{\mathsf T}
   &=\big(S+\Phi(ut),\ Q+\Phi(wt)\big)^{\mathsf T}.              \tag{BZ4}
\end{split}
```
第一行即 (G26)。证明是先在 $`Y_0`$ 上求平均，只留下第一行给定的仿射解空间，再在该空间上平均 $`X_0`$ 的剩余线性项。要使此平均不为零，余项要消去 $`\ker M`$，恰等价于第二行。令 $`R_M`$ 表示 M 的二元域秩。取第一行任意一组解，则
```math
 A_H(t)=2^{-R_M}
    (-1)^{\lambda(\operatorname{tr}H)+
      \Lambda((Sm+Q n'+um^2+w(n')^2)/t)} .                       \tag{BZ5}
```
直接求解包含 t 在内的线性方程 (BZ4) 即可，首行已排除非单位。

**秩和类数。** 写 $`k=\dim hW`$，考虑
```math
  \mathcal T=\{uw(m+n'):um+wn'=0\}.
```
先看 M 的第二行，像是 W 的极大理想，秩 $`l-1`$。关系 $`um+wn'=0`$ 组成 $`l+1`$ 维空间，其中 $`(w,u)W`$ 维数为 $`l-1`$，它在首行的像是 $`hW`$。于是
```math
    \delta_0=\dim\mathcal T-k\in\{0,1,2\},\qquad
    R_M=l-1+k+\delta_0 .                                        \tag{BZ6}
```
由 (G26) 的秩，(BZ4) 首行若有解，连同 t 在内的仿射解空间维数是 $`l+1`$。其 t 投影的维数是 $`l+1-(2l-R_M)=k+\delta_0`$。当 $`l=1`$ 时 $`u=w=0`$，可直接读到同一结论。

两组方程的 t 投影都容许任意 $`hx`$ 的平移。事实上令
```math
 \begin{aligned}
   \Delta t&=h x,&
   \Delta m&=wx+\Phi(wx),&
   \Delta n'&=ux+\Phi(ux),\\
   \Delta p&=\Phi(x),&
   \Delta q'&=\Phi(uw x).
 \end{aligned}                                                    \tag{BZ7}
```
用 $`\Phi(a^2z)=a\Phi(z)`$ 代回即得。因此所有贡献的 t 构成至多 $`2^{\delta_0}\le4`$ 个 $`hW`$ 陪集。用消元求出一个特解和齐次解基，将 t 坐标模 $`hW`$ 做一次列消元，就能列出这些陪集的代表。不需要列出所有 t。

## 3　同一类只变化一个标量相位

这是降维的关键。若 $`t,t'`$ 是 W 中两个单位，且 $`t'-t\in hW`$，选取 R 中的单位提升使 $`t'-t\in hR`$。本节在 R 上计算。令 $`\psi(a)=(-1)^{\lambda(a)}`$。则
```math
 \boxed{\qquad
 A_H(t')=A_H(t)\,\psi(t'+t'^{-1}+t+t^{-1}).\qquad}               \tag{BZ8}
```
这里的 $`\psi`$ 作用在整个差值上。只将 t 视为 W 元素时，不能把这两个单独的 $`\psi(t+t^{-1})`$ 当成已定义的量。

**证明。** 由 (G7) 令 $`\mathcal O=R+RT+RU+RV`$，$`\mathcal O'=uR+RT+RU+uRV`$。后者是 $`X=0`$ 代换的核，从而是双边理想。$`F=w+U`$ 使 $`\mathfrak a=F\mathcal O'`$ 也为双边理想。具体地，$`F A=A^{-1}F,\ F B=B^{-1}F`$ 给出在分式域上共轭 $`F^{-1} T F=T+u,\ F^{-1} U F=U,\ F^{-1} V F=V+U`$，故保持 $`\mathcal O`$ 及 $`\mathcal O'`$。又 $`F^2=vw`$ 给出 $`h\mathcal O\subset\mathfrak a`$。所有 K(x) 恰遍历 $`1+\mathfrak a`$，且均为可逆元。因 $`F=w+U`$ 的矩阵项阶为正，逆元仍属 $`1+\mathfrak a`$。也可用二阶矩阵的伴随式直接验证。

行列式映射 $`1+\mathfrak a\to1+hR`$ 满射。取 $`a=b=d_0=0`$，只需解 $`z+uw z^2`$ 的任意目标值。故可取 $`D_1\in 1+\mathfrak a`$ 满足 $`\det D_1=t/t'`$。用 $`\det H=1`$ 配方得
```math
  \operatorname{tr}(KH)+t(\det K+1)
       = t\det(K+t^{-1}H^{-1})+t+t^{-1}.
```
变换 $`K'+t'^{-1}H^{-1}=D_1(K+t^{-1}H^{-1})`$ 使右侧行列式项不变，且 K 到 $`K'`$ 是 $`1+\mathfrak a`$ 的保测双射。确实 $`D_1\equiv1\bmod\mathfrak a`$，$`t^{-1}+t'^{-1}\in hR`$，线性部分是 $`\mathfrak a`$ 的加法群自同构。这里用的是四个无约束坐标的加法 Haar 概率，与 (BZ3) 中 W 上平均相同，因 (BZ2) 中所有变量项都带 h。配方和换元给出 (BZ8)。

## 4　把逆元相位准确变成二次和

在 $`\mathbf F_2[[s]]`$ 内有唯一 $`y=s+O(s^3)`$ 满足
```math
 \frac{s^2}{1+s}=y^2+y^3+y^4.                                    \tag{BZ9}
```
当 $`y=s`$，等式已满足至 4 次。对每个 $`n\ge5`$，在 y 中改动 $`s^{n-2}`$ 的系数，右侧恰好在模 $`s^{n+1}`$ 下增加 $`s^n`$。这是因为 $`y^3`$ 中的 $`y^2s^{n-2}`$ 给出这一项，新增的平方项最低为 $`2n-4>n`$ 次。递推即得到所需的可逆形式换元。四次项不可随意删去，若删去，二次修正量将须满足 $`a+a^2=1`$ 而在二元域中无解。

单位 $`t=1+s`$，故 $`t+t^{-1}=s^2/(1+s)`$。给定 t 的 R 提升，并记 $`y=y(t+1)`$。换元把 t 的 $`hW`$ 陪集双射到 y 的 $`hW`$ 陪集，因两个方向都保持同余。令 $`x\in W`$ 遍历使 $`hx`$ 遍历 $`hW`$ 的一组线性代表。由 (BZ8)–(BZ9)，整个陪集之和为
```math
 \sum_{t'\in t+hW} A_H(t') =
 A_H(t)\sum_x (-1)^{q_y(x)},\qquad
 q_y(x)=\Lambda\big(y^2x+h(1+y)x^2+h^2x^3+h^3 x^4\big).          \tag{BZ10}
```
右边来自 $`y+hx`$ 和 y 的两值相加，再把一个 h 吸收到 $`\Lambda`$。取代表时必须稍加注意。先以 t 为基点，在 R 中提升 x，取 $`y'=y+hx`$，再用逆换元确定 $`t'`$。如果更换 x 的提升但保持 W 中的 x 不变，差属于 J，右侧不变。如果只保持 $`hx`$ 在 W 中的值不变，则 $`t'=t`$ 在 W 中时 (BZ8) 仍适用，因而对任何贡献不为零的 t，右侧符号与选择无关。

这个二元域二次形式的极化为
```math
  \mathcal B(x,z)=\Lambda\big(h^2(x^2z+xz^2)\big),\qquad
  2r=\operatorname{rank}_{\mathbf F_2}\mathcal B .                 \tag{BZ11}
```
$`\ker(h:W\to W)`$ 包含在该型的根基中，所以在上述 k 维线性代表上求秩得到相同答案。选辛基把代表空间分成 r 个配对平面和一个根基。若根基上 $`q_y`$ 非零，则和为零；否则和为
```math
           2^{k-r}(-1)^{\sum_{i=1}^r q_y(e_i)q_y(f_i)}.
```
每个配对平面直接相加四个值即可验证此式。极化与陪集、H 无关，故基只要算一次。

**定量结果。** 由 (BZ5)–(BZ11)，$`B_H`$ 为至多 $`2^{\delta_0}`$ 项 $`0,\pm 2^{1-l-\delta_0-r}`$ 的和。若 $`l\ge2`$，还由 (G20) 和 (G23)–(G25) 知只有八分之一的代表可有贡献。因 $`\delta(f)=(1-\mathbb E_H B_H)/8`$，得到
```math
             \boxed{|\delta(f)-1/8|\le 2^{-l-5-r}\quad(l\ge2).}   \tag{BZ12}
```
当 $`l=1`$ 时沿用 (G29)，界为 $`1/128`$。新因子 $`2^{-r}`$ 可能是严格改进，非特殊长度和极化秩都不因另加任意特殊形式而改变。

## 5　外层平均、算法和核验

先给出最直接的网格算法，另有[常数个二次和的版本](axes.md)。令 $`m_\star=2^{1+\operatorname{bitlength}d}`$。对于 $`P=A^2,B^2,AB`$，有 $`(P+I)^2=\operatorname{tr}(P)P`$，且其迹属于 $`\mathfrak n`$。因此 $`P^{m_\star}\equiv I\bmod\mathfrak n^{d+1}`$。当 $`d=0`$ 时取 $`m_\star=2`$。将 $`\ell,m_0,n`$ 各自遍历 $`0,\dots,m_\star-1`$，(G18) 和 (BZ3) 给出
```math
        \delta(f)=\frac18\left(1-\frac1{m_\star^3}
                                  \sum_{\ell,m_0,n} B_H\right).
```
这计算了完整有限平均，未用素数筛或近似积分。网格方法在 $`l\ge2`$ 时只遍历三个偶数，$`l=1`$ 时只遍历前两个为奇且第三个为偶的代表，其余由 (G20)、(G27) 知贡献为零。

**位成本。** 在 $`R/\mathfrak n^{d+1}`$ 中做全部运算，截断后的单项式个数 $`N_d=(d+1)(d+2)/2`$。取配对矩阵 $`(\Lambda(ab))_{a,b}`$ 的极大无关列，列标给 W 的单项式基。用这组基与任意多项式相乘后取 $`\Lambda`$，就是它的对偶坐标。在 (BZ4) 中，出现 $`\Phi`$ 的地方只需改成与基元素的平方相乘。如此直接用二元消元即可处理任意非齐次的 J。矩阵行列数为 $`O(N_d)`$。用 (BZ9) 确定 d 个系数及代入、各单位的几何级数求逆，都只需 d 的多项式次二元运算。辛基和方程组的齐次部分可预先消元一次。外层共 $`O((d+1)^3)`$ 组代表，每组至多四个类。所有分母为二幂，直接用至多 $`O(N_d+\log(d+1))`$ 位的整数累计即可。这些上界计入了读数表与消元，没有把一次长级数求值视作常数成本。

**使用。** [程序](../../code/bias/density.py)的 `density(f)` 接受 (BZ1) 的有限字典，未列项均取零，返回 `Fraction`。默认调用[八个代表算法](axes.md)，保留 `Calculator(f).grid_density()` 作网格比较。`Calculator(f).conditional(ell,m,n)` 返回单个陪集的条件符号均值 $`B_H`$。例如令 $`\lambda`$ 只在 $`(1,1),(2,1)`$ 取值 1，得到 $`17/128`$。若只在 $`(2,0),(1,2)`$ 取值 1，则为 $`15/128`$。这两个例子分别与[低阶反例](../trace/counter.md)的数值相符。

| $`\lambda`$ 唯一非零的位置 | $`l`$ | $`\dim hW`$ | $`r`$ | $`\delta_0`$ | $`\delta(f)`$ |
|---|---:|---:|---:|---:|---:|
| (2,1) | 1 | 0 | 0 | 0 | 15/128 |
| (2,2) | 2 | 0 | 0 | 0 | 1/8 |
| (4,3) | 9 | 2 | 0 | 0 | 32767/262144 |
| (3,7) | 18 | 8 | 1 | 0 | 33554431/268435456 |
| (5,5) | 20 | 8 | 1 | 1 | 1/8 |
| (4,8) | 28 | 15 | 2 | 0 | 274877906945/2199023255552 |

**交叉核验。** 在项目根目录执行 `python -B code/bias/verify.py`。程序逐一比较 (G2) 的 32,768 个状态给出的 512 组密度，对 224 组陪集和读数直接枚举每组 512 个 $`2\times2`$ 矩阵，又在 36 个样本上独立遍历原 (G26) 的全部解，不使用 (BZ8)–(BZ11)。另将 (BZ9) 以一元多项式乘法核至 202 次。详见[核验记录](../../code/bias/verify.json)。这些是实现核对，通项结论由上面的代数证明给出。
