# 三个分量中，所有非特殊形式的素数密度均为 1/8

[中文目录](../README.md) · [文献依据及实际像](../sources/image.md) · [第 1 分量的反例](counter.md) · [矩阵检错](../../code/trace/lift.py)

**命题。** 在 Charlton、Mauth、Medvedovsky [§§3.3–4.1](https://link.springer.com/article/10.1007/s40687-025-00507-9) 的记号下，对 $`i\in\{3,5,7\}`$，任意非特殊的 $`f\in K_i`$ 都满足
```math
                         \delta(f)=1/8.                          \tag{G5}
```
更强地说，在该模 8 分量中，即使先指定任意有限层的分圆特征，以及所有特殊形式中的有限多项读数，只要条件有正概率，固定同一分量中的任意有限组模特殊子空间线性无关的形式，其素数系数在条件下仍为联合均匀的比特。假设形式及条件先固定，再令素数上界趋于无穷。**不含** $`K_1`$。这个命题是本稿的推导，不能当作所引文献中的结论。

证明要找到一个群元素，左乘后让指定读数翻转，对同一分量的每个 h 都使用同一个乘子。关键在于先构造两个可以独立指定首项的矩阵坐标。全称结论不依赖数值实验。

## 1　共同的三种理想

令 $`\mathcal A=\mathbf F_2[[X,Y]]`$ 为一级模 2 完备 Hecke 代数。使用[文献稿 §2](../sources/image.md)的群 G、迹 $`\tau`$ 和参数。先选 $`g\in G^3`$，$`X=\tau(g),\ Y=\tau(cg)`$，c 为复共轭。$`G^i`$ 由模 8 分圆特征给定。记
```math
 R=\mathbf F_2[[u,v]],\quad u=X^2,\quad v=Y^2,\quad
 w=u+v,\qquad \mathfrak n=(u,v).
```
阿贝尔形式和二面体形式的线性包称为特殊子空间。由[原文所引 Bellaïche 推论 17、19](https://arxiv.org/pdf/2411.17638#page=17)，对偶描述分别为 $`(w)^\perp,(XY)^\perp`$。因而特殊子空间消去，而且恰好消去 $`(XY)\cap(w)=(XYw)`$。这一断言也可逐个总次数用有限维对偶验证。每个分量的相应子空间为
```math
 H_1=uv w R,\qquad H_3=Xv w R,\qquad
 H_5=Yu w R,\qquad H_7=XYwR .                                  \tag{G6}
```
对 $`f\in K_i`$ 非特殊等价于 $`\lambda_f(T)=[q]Tf`$ 在 $`H_i`$ 上非零。

只需处理 3 和 7。对 5 改选生成元 $`cg\in G^5`$ 替代 g，仍取同一 c。这样 X 与 Y 对调，3 的全部论证直接用于 5。以下群元和矩阵用对应字母表示，群元的交换子采用 $`[r,s]=rsr^{-1}s^{-1}`$。

## 2　矩阵代数

用[反例稿 §1](counter.md)说明过的通用迹实现
```math
 A=\begin{pmatrix}0&1\\1&X\end{pmatrix},\qquad
 C=\begin{pmatrix}1&X+Y\\0&1\end{pmatrix},\qquad
 B=CAC .
```
设 $`\Gamma`$ 是 g 和 cgc 在 G 中生成的闭子群，即字中 c 的出现次数为偶数的部分。有限字可把 c 连同剩余字向右换位得到这一点，再取闭包。于是 $`G^3`$ 是 $`\Gamma`$ 中 A、B 字长奇的部分，$`G^1`$ 是字长偶的部分，$`G^7=cG^1`$。逆字母与正字母具有相同奇偶性。

记
```math
 E=A+B,\quad T=XA,\quad U=XE,\quad V=AE,\quad
 F=AB+BA=w+U .
```
单位矩阵省略。由 $`A^2=1+XA,\ B^2=1+XB,\ \operatorname{tr}(AB)=v`$ 得
```math
 E^2=w,\qquad EA=AE+XE+w,\qquad AEA=E+wA,
 \qquad F^2=vw,\qquad AFA=BFB=F .
```
偶字属于 $`\mathcal O=R+RT+RU+RV`$。奇字属于
$`RA+RE+RX+RXV`$。这些包含关系由 $`A,B`$ 及其逆矩阵的乘法可直接核对。为便于检验，列出偶部分的完整乘法表
```math
\begin{array}{c|ccc}
       &T&U&V\\\hline
 T&u(1+T)&u V&U+u V\\
 U&u(V+U+w)&uw&w(T+u+U)\\
 V&U+wT&wT&w(1+V)
\end{array}                                                       \tag{G7}
```
偶部分的坐标唯一。例如对 $`r=a+bT+dU+eV`$ 有
```math
 \operatorname{tr}r=ub+we,\quad
 \operatorname{tr}(Fr)=vw e,\quad
 \operatorname{tr}(FrA)=Xvw d,\quad
 \operatorname{tr}(FrE)=Xvw b,\quad
 \operatorname{tr}(CFr)=XYw(b+e).                               \tag{G8}
```
前三个含 F 的等式依次确定 e、d、b，剩余标量也唯一。最后一式用 $`\operatorname{tr}(CE)=\operatorname{tr}(CV)=0`$ 和 $`\operatorname{tr}(CA)=Y`$。实际矩阵元素的阶可以比下述记账阶更高，不能反过来推断坐标消失。

## 3　保持行列式的逐次扰动

考虑在 $`\Gamma`$ 的闭交换子子群中得到的元素，矩阵写作
```math
                    K(r)=1+Fr,\qquad r=a+bT+dU+eV\in\mathcal O.
```
只对构造出来的这类元素作运算。初始例为
```math
 K_0=[A,B]=1+F(BA)^{-1},\qquad r_0=1+u+T+U+V .
```
其后乘法、取逆及 A、B 共轭都保持形式。乘法的参数为 $`r+s+rFs`$，取逆的参数为 $`r+F e`$，后一个公式由 $`\operatorname{tr}K(r)=vw e`$ 得到。由 $`\det K(r)=1`$ 与 (G8) 得到重要约束
```math
                         e=\det r.                              \tag{G9}
```
因 $`\det F=vw\ne0`$，可在整环内消去这个公因子。

约定 $`\operatorname{ord}`$ 是 $`u,v`$ 的总次数阶。定义
```math
 \nu(r)=\min\{2\operatorname{ord}a,\ 1+2\operatorname{ord}b,\
                          2+2\operatorname{ord}d,\ 1+2\operatorname{ord}e\}.
```
由 (G7) 可见 $`\nu(rs)\ge\nu(r)+\nu(s)`$，且 $`\nu(F)=2`$。矩阵 E 的每个元素均在 $`(X,Y)`$ 中，所以 r 每个元素的实际阶至少为 $`\nu(r)`$。由 (G9)，$`\operatorname{ord}e\ge\nu(r)`$。特别地，
```math
  \nu(r)\ge 2n-1\quad\Longrightarrow\quad
  a\in\mathfrak n^n,\quad b,d\in\mathfrak n^{n-1},
                        \quad e\in\mathfrak n^{2n-1}.              \tag{G10}
```
零元素的阶为无穷。称满足左端的参数位于第 n 层。所关心的是
$`(b_{n-1},d_{n-1})`$，下标表示齐次部分。第 n 层两元素相乘时，这一对直接相加，因为修正项 $`rFs`$ 的阶至少为 $`4n`$。

写 $`L_A r=A^{-1}rA^{-1},\ L_B r=B^{-1}rB^{-1}`$。由 $`AFA=BFB=F`$，共轭 $`K(r)`$ 的新参数分别为 $`L_A r,L_B r`$。令
```math
 \begin{array}{ll}
 s_A=a+wd,&(L_A+1)r=ub+we+s_A(T+u),\\
 s_B=a+w(b+d+e),&(L_B+1)r=ub+we+s_B(T+U+u).
 \end{array}                                                      \tag{G11}
```
可用 (G7) 核对，或由 $`A^{-1}r A^{-1}=r+\operatorname{tr}(r)+\operatorname{tr}(A^{-1}r) A^{-1}`$ 及 B 的同式得到。特别留意 $`s_B`$ 中的 $`we`$。

定义三个实际群运算
```math
 D_A(K)=[A,K],\quad D_B(K)=[B,K],\quad
 S(K)=(AKA^{-1})(BKB^{-1})^{-1}.
```
它们的参数**精确地**依次为
```math
 ((L_A+1)r)K^{-1},\qquad
 ((L_B+1)r)K^{-1},\qquad
 ((L_A+L_B)r)(BKB^{-1})^{-1}.                                   \tag{G12}
```
因为两个同型矩阵之商减一等于两者之差右乘第二个逆矩阵。这样可以先把一阶部分相消，再估算误差。

## 4　两个首项独立

**引理。** 对任意 $`n\ge1`$，由 $`K_0`$、乘法及上述三种运算得到的第 n 层元素，可以使 $`b_{n-1},d_{n-1}`$ 成为任意指定的一对 $`n-1`$ 次齐次多项式。

**起点。** 对 $`K_0`$ 分别使用 $`D_A,D_B`$。由 (G11)–(G12)，两例都在第 1 层，$`(b_0,d_0)`$ 分别为 $`(1,0),(1,1)`$，而 $`a_1=w`$ 都成立。这里 $`r_0`$ 的阶为零，但 $`K_0^{-1}-1`$ 的阶至少为 2，乘以第一因子后的误差至少为 3，所列三项均不受影响。

**从 n 到 $`n+1`$。** 在第 n 层写 $`\beta=b_{n-1},\ \eta=d_{n-1},\ \gamma=a_n`$。直接由 (G11)–(G12) 得到三个第 $`n+1`$ 层元素
```math
\begin{array}{c|cc}
  & b_n& d_n\\\hline
 D_A(D_A(K))&u\beta&0\\
 D_B(D_A(K))&u\beta&u\beta\\
 S(K)&w\beta&\gamma+w(\beta+\eta)
\end{array}                                                       \tag{G13}
```
并且 $`S(K)`$ 对应的 $`a_{n+1}`$ 是 u 的倍数。

逐项检查如下。$`K^{-1}-1`$ 与其 B 共轭的阶至少为 $`2n+1`$。(G11) 中两个差的阶至少为 $`2n`$。第一次 $`D_A`$ 的参数 $`r'`$ 因而与 $`(L_A+1)r`$ 相差至少 $`4n+1`$ 阶，$`\nu(r')\ge2n`$，有 $`a'_n=u\beta,\ b',d'\in\mathfrak n^n,\ e'\in\mathfrak n^{2n}`$。再作用 $`D_A,D_B`$ 时，二者的 $`s`$ 在次数 n 均为 $`u\beta`$，标量至少 $`n+1`$ 次，逆矩阵的修正不影响这两行。另一方面
```math
 (L_A+L_B)r=w(b+e)(T+u)+s_B U
```
的阶至少为 $`2n+1`$，右乘逆矩阵产生的误差至少为 $`4n+2`$ 阶。因此第三行成立，且标量在次数 $`n+1`$ 只是 $`uw\beta`$。

前两行已张成两个坐标里 u 的所有倍数。余下只看模 u，每个坐标只差一个 $`v^n`$。当 $`n=1`$ 时，用起点那两个元素，$`\gamma=w\beta`$，第三行在模 u 后给 $`v(\beta,\eta)`$，仍是两对独立向量。之后保留由 S 连续作用得到的这两条链，因其 $`\gamma\equiv0\bmod u`$，第三行在模 u 后给 $`v(\beta,\beta+\eta)`$，始终保持独立。再用前两行修正所有 u 的倍数。由层内乘法的相加性，引理得证。

## 5　翻转指定线性读数

在 $`G^3`$ 中任取 h，其矩阵可写为 $`pA+qE+X(l+sV)`$，其中 $`p,q,l,s\in R,\ p(0,0)=1`$。这是因为矩阵在 $`(X,Y)`$ 处的剩余值为 A 的剩余值。由 (G7)–(G8) 得
```math
 \tau(K(r)h)+\tau(h)=Xvw\big(pd+qb+l e+s(a+ub+we)\big).
```
在第 n 层，若取 $`\beta=0,\ \eta=P`$，括号模 $`\mathfrak n^n`$ 恰为 P，对所有 h 一致。由此得到任意首项的统一平移。

在 $`G^7`$ 中写 $`h=C h_0,\ h_0=p+qT+lU+sV,\ p(0,0)=1`$。这次取 $`\beta=P,\ \eta=0`$。左乘 $`C K(r) C`$ 后，迹的差为
```math
 \operatorname{tr}(CF r h_0)=XYw (b_{r h_0}+e_{r h_0})
                      \equiv XYw P\pmod{XYw\mathfrak n^n}.
```
这里下标表示取乘积的坐标。由 (G7)，$`e_{r h_0}\in\mathfrak n^n`$，$`b_{r h_0}\equiv bp\bmod\mathfrak n^n`$。这一步不要求 h 能作为生成元。上述所有实际乘子皆在 G 的闭交换子子群中，故保持全部分圆信息。迹差落在对应 $`H_i`$，因而所有特殊读数也保持。

若 $`\lambda_f`$ 在 $`H_i`$ 非零，由连续性可取最大的 $`n\ge1`$ 使它在 $`H_i\mathfrak n^{n-1}`$ 非零。选取上述齐次 P 使首项读为 1，更高项都读为 0。因此对同一个分量上的每个 h，这个固定乘子都精确翻转 $`\lambda_f(\tau(h))`$。Haar 测度左不变，故取值 0 与 1 各半。该分量在所有素数中占四分之一，由有限商上的 Chebotarev 得 (G5)。取任意非零线性组合重复论证，联合分布的每个非常数二元 Fourier 系数都为零，得条件联合均匀性。

## 6　对持续研究的意义

这给[文献稿的条件像](../sources/image.md)在第 3、5 分量补上了满射。第 7 分量上二面体轴投影均为零，只剩阿贝尔条件。每个固定总次数截断中，给定可达的特殊投影后，所有允许的其余迹系数都均匀出现。因此把若干非特殊读数组合成只反映素数二幂余数的结果时，必须先解释怎样消除这些独立坐标。

[检错程序](../../code/trace/lift.py)在截断环内直接乘 $`2\times 2`$ 矩阵，不调用 (G11)–(G13)。从第 1 层到第 10 层，各次的两个首项达到的秩分别为 $`2n`$，已对 825 次具体乘法检查了平移结论。见[记录](../../code/trace/lift.json)。


这里未给出随形式次数增长的一致 Chebotarev 误差。
