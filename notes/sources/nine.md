# 九级 eta 幂的 Hecke 商与两个一级迹

[三倍指标](eta.md) · [迹和特殊形式](image.md) · [一级平移 (G5)](../trace/lift.md) · [矩阵像 (G14)–(G17)](../trace/chart.md) · [偏差 (G21)–(G22)](../trace/sharp.md)

本稿只处理 CMM 公式实际需要的九级子空间 $`W`$。第 1 节列原文条件，第 2 节起为本项目推导，初稿的 (N6)–(N8) 经[内部矩阵检查](../../code/audit/nine.py)发现两条轴对调和一处交叉项误写，本版已订正，详见[复核范围](../../REPRODUCING.md)。主要结论是模 3 余 1 的迹直接服从一级通用迹的分布，余 2 的迹由同一组矩阵的两个迹共同给出。由此可计算七个分量上的整组平移，并推得其余 eta 指标的密度一极限。**分布上的降级没有给出指定素数的一级 Frobenius 替代。**

为与矩阵稿兼容，把 Charlton–Mauth–Medvedovsky（CMM）的 C 记成 $`\mathcal C`$，Monsky 的 D 也是这个级数。所有形式与算子均取模 2。

## 1　原文给出的三个接口

1. [CMM 正式版，§6.1、§6.2、推论 7.2](https://link.springer.com/article/10.1007/s40687-025-00507-9) 给出
```math
   \mathcal C=\sum_{\substack{a>0\\(a,6)=1}}q^{a^2}
   =\Delta(q)+\Delta(q^9),\qquad \mathcal C^3=\Delta(q^3).
```
   九级 $`K(9)`$ 及完备 Hecke 代数按模 24 单位分次。连续二维伪迹的行列式为 1，素数 $`p>3`$ 的 Frobenius 取值为 $`T_p`$，并通过仅在 $`2,3,\infty`$ 允许分歧的最大 pro-2 扩张。备注 6.4 讨论 $`1+4^k,3+2^k,1+3\cdot2^k`$ 的二面体情形，提出非特殊齐次形式密度 $`1/16`$ 的预期，以及与 6 互素的纯幂中特殊指标的猜测。下文不把预期当作定理。
2. [Monsky，A Hecke algebra attached to mod 2 modular forms of level 3，定义 1.1、定理 2.16–2.17、4.20、推论 4.21、§5](https://arxiv.org/pdf/1508.07523) 研究的正是
```math
   W=W_1\oplus W_5,\qquad
   W_b=\langle\mathcal C^k:k>0,\ k\equiv b\bmod6\rangle .
```
   它是三级模形式的 Hecke 子商。$`T_5:W_5\to W_1`$ 为同构，$`\mathcal C^{6m+5}`$ 的像是 $`\mathcal C^{6m+1}`$ 加更低次。置 $`S=\mathbf F_2[[T_7,T_{13}]]`$。作用于 W 上的忠实完备代数为
```math
   \mathcal A_W=S\oplus T_5 S=S[\epsilon]/(\epsilon^2),\qquad
   T_5=\lambda+\epsilon,\quad\lambda\in(T_7,T_{13})S.
   \tag{N1}
```
   $`p\equiv1\bmod6`$ 时 $`T_p\in S`$，$`p\equiv5\bmod6`$ 时 $`T_p\in T_5 S`$。这里不需要完整 $`\mathcal A(9)`$ 的呈示。
3. [Deo–Medvedovsky，Mod-2 Hecke algebras of level 3 and 5，§4.1 式 (4.1.1)、推论 4.3、§6.1](https://arxiv.org/pdf/2208.00429) 的关键条件是 **$`\Gamma_0(3)`$ 层级**。对该级模伪迹，若 $`d`$ 在 3 的分解群、$`i`$ 在 3 的惯性群，则
```math
                         \tau(di)=\tau(d).
   \tag{N2}
```
   原文同时给出在 $`2,3,\infty`$ 外不分歧的最大 pro-2 群的 Frattini 商，对应 $`\mathbf Q(i,\sqrt2,\sqrt3)`$，其单位类就是模 24 的三个二进位。这里据此选生成元，不假设该群自由。

## 2　为什么三级局部条件适用

去掉 q 指数为 3 的倍数的算子 $`\pi_3`$ 与所有 $`T_p,\ p>3`$ 对易。对 $`e=1,2`$，
```math
        \mathcal C^{3a+e}=\pi_3\big(\Delta(q)^e\Delta(q^3)^a\big).
```
事实上被保留的 $`\Delta(q)^e`$ 项就是 $`\mathcal C^e`$，其余项均为 3 倍下标。右侧作用前为三级形式。结合 Monsky 的稳定性，三级 Hecke 代数对 W 的作用可由上述投影的逆像取商。只用 $`p>3`$ 的浅 Hecke 算子，投影可在每个有限权截断上做。将三级伪迹送入该商，和 CMM 九级伪迹限制到 W 有相同的好素数取值。由连续性和逐有限商的 Chebotarev，两者相同。这一步证明了 (N2) 在 W 上有效，没有把三级条件施加给整个九级。

记 $`G`$ 为上述最大 pro-2 Galois 群，$`\chi_{24}`$ 为分圆剩余类。取复共轭 $`c`$，3 的惯性元 $`s`$ 使其模 3 为负号，以及 3 的算术 Frobenius 提升 $`g`$，用惯性调到模 3 为正号。它们的模 24 类分别为 $`23,17,19`$，构成 Frattini 商的一组基，因此拓扑生成 G。由 (N2) 与分次，
```math
  \tau(s)=\tau(1)=0,\qquad \tau(g)=\tau(sg)=0.
```
后一个等号用到 $`19`$ 与 $`11`$ 是不同分量。再有 $`c^2=1,\ \tau(c)=0`$。

令 $`\mathcal N=\{a:\tau(ah)=\tau(h)\ \forall h\in G\}`$，它是闭正规子群。迹恒等式 $` \tau(b)\tau(bh)=\tau(b^2h)+\tau(h)`$ 表明零迹元的平方在 $`\mathcal N`$ 中。取 $`\overline G=G/(\mathcal N\cap\ker\chi_{24})`$，则
```math
      s^2=g^2=(sg)^2=1,\qquad sg=gs .
```
写 $`A=cs,\ C=g`$。有 $`sAs=A^{-1},\ sCs=C`$。于是 $`\ker\chi_3\subset\overline G`$ 由 $`A,C`$ 拓扑生成，且 $`C^2=1`$。有从一级抽象群 $`G_*=\langle A,C\mid C^2=1\rangle_{\mathrm{pro}\text{-}2}`$ 满射到此子群。无需逆向证明没有其他关系。紧群满射保持归一 Haar 分布，按相容的有限剩余类作条件也保持。

## 3　分解两个陪集

置 $`X=\tau(A),\ Y=\tau(CA),\ Z=\tau(sAC)=\tau(cg)`$。由 (N1) 和 Chebotarev，模 3 余 1 的迹落在 S 中，余 2 的迹落在 $`T_5 S`$。第一类迹的闭生成代数含 $`T_7,T_{13}`$，而两个生成元的迹运算只需 X、Y。具体在任意前缀的迹配对下有
```math
       A^2=1+XA,\qquad C^2=1,\qquad CA=AC+XC+Y.
```
最后一式由 $`Y\tau(z)=\tau(zAC)+\tau(z C A^{-1})`$ 得出。有限字因此都化到 $`1,A,C,AC`$ 的 S 线性组合。由连续性 $`S=\mathbf F_2[[X,Y]]`$。两个参数分别是 $`T_7,T_{13}`$ 乘单位，因为次数分别为 7、13，且它们的线性部分必须生成极大理想模平方。故在 $`G_*`$ 上可直接用[一级矩阵](../trace/lift.md)
```math
       A=\begin{pmatrix}0&1\\1&X\end{pmatrix},\qquad
       C=\begin{pmatrix}1&X+Y\\0&1\end{pmatrix}
```
来同时算 $`\tau(h),\tau(Ch)`$。以下用同样的字母表示群元和该矩阵模型中的像。

令 $`u=X^2,\ v=Y^2,\ w=u+v,\ R=\mathbf F_2[[u,v]],\ \mathfrak n=(u,v)`$。由 $`Z^2=\tau(A^{-1}CAC)`$ 及 $`\tau(ACAC)=Y^2`$，得 $`Z^2=w`$。四个字左乘 s 再取迹依次为 $`0,0,0,Z`$，而 $`Y\tau(h)+X\tau(Ch)`$ 依次为 $`0,0,0,w`$。所以
```math
 \boxed{\quad \tau(sh)=Z D(h),\qquad
           D(h)=\frac{Y\tau(h)+X\tau(Ch)}{w}\ \in S .\quad}       \tag{N3}
```
这是精确整除，且除以 w 在闭理想 $`wS`$ 上连续，故从有限字推广到全部群元。取 $`sh`$ 为 5 的 Frobenius 可知 $`T_5\in ZS`$，反向已知 $`Z\in T_5 S`$。于是 $`Z`$ 与 $`T_5`$ 相差单位，$`\mathcal A_W=S\oplus Z S,\ (Z+X+Y)^2=0`$。

剩余类的字典如下。第一行为一级抽象模型的标签，实际分布用后两行。

|一级模型|1|3|5|7|
|---|---:|---:|---:|---:|
|$`h`$ 的模 24 类|1|7|13|19|
|$`sh`$ 的模 24 类|17|23|5|11|

第一行的每类在一级素数密度中重 $`1/4`$，实际每格在所有素数中重 $`1/8`$。对 $`f\in W`$ 写 $`\lambda_f(T)=[q]Tf`$。$`f\in W_1`$ 时只需 $`\lambda_f|_S`$，$`f\in W_5`$ 时只需 $`J\mapsto\lambda_f(ZJ)`$，由分次可见。读数对 f 的配对非退化，因为任何与 6 互素的下标 n 都能由 $`[q]T_n`$ 读出，且 $`T_n`$ 为好素数算子的多项式。

## 4　七类平移及第 1 类偏差

与本节部分结论重叠的文献见 [Axiom Math 定理 11.1](https://hexagonmath.org/pdf/2612.06195v1#page=37) 和[文献对照](../../PRIOR_ART.md)。

以下 f 均为实际模 24 类 i 的齐次形式。表中列出的子空间 $`I_i`$ 是**足够判据**。若 $`\lambda_f(I_i)\ne0`$，则第 1 类有第 (N5) 式，其余七类均有 $`\delta(f)=1/16`$。

|i|1|7|13|19|
|---|---|---|---|---|
|$`I_i`$|$`uvwR`$|$`XvwR`$|$`YuwR`$|$`XYwR`$|
|i|17|23|5|11|
|$`I_i`$|$`ZYuR`$|$`ZXYR`$|$`ZuvR`$|$`ZXvR`$|

上半表即[一级 (G5)–(G6)](../trace/lift.md)，对偶泛函只须连续，按上一节权重减半。第 1 类令
```math
   \Lambda(a)=\lambda_f(uvw a),\quad
   l=\dim_{\mathbf F_2}R/\{a:\Lambda(aR)=0\}.
   \tag{N4}
```
由[一级 (G21)–(G22)](../trace/sharp.md)，
```math
   15/256\le\delta(f)\le17/256,\qquad
   |\delta(f)-1/16|\le 2^{-l-6}\quad(l\ge2).
   \tag{N5}
```
若 $`\Lambda`$ 的最高非零齐次次数为 j，则 $`l\ge j+1`$。这组判据尚未与九级所有阿贝尔、二面体定义逐个双向对照。

### 4.1　下半表的计算

沿用[乘法表 (G7)](../trace/lift.md)，$`B=CAC,\ E=A+B,\ T=XA,\ U=XE,\ V=AE,\ F=w+U`$。令
```math
 H=P+QT+LU+SV\in G_*^1,\qquad H'=pA+qE+X(l_0+tV)\in G_*^3
```
（式中的 S 为坐标）。各坐标在 R 中，$`P,p`$ 的常数为 1。将四个基字代入 (N3) 可得
```math
 \begin{array}{ll}
 D(H)=YS,&D(CH)=X(Q+S),\\
 D(H')=XYt,&D(CH')=p+ut .
 \end{array}                                                        \tag{N6}
```

用[矩阵像 (G16)–(G17)](../trace/chart.md) 中能实际提升的乘子
```math
    K=1+Fr,\quad r=a+bT+dU+eV,\quad a=u\alpha,\quad e=uz .
```
$`\alpha,b,d`$ 任取于 R，三者都在 $`\mathfrak n^j`$ 时 $`z\in\mathfrak n^{2j}`$。例如 $`H=A^2`$ 时 $`Q=1,S=0`$，(N3) 给 $`D(H)=0,D(CH)=X`$。将 H 替成 KH，CH 替成 CKH。用 $`b_*,e_*`$ 表示 $`rH`$ 的 T、V 坐标，得
```math
   \Delta D(H)=Y(u b_*+w e_*),\qquad \Delta D(CH)=X v b_*.
```
取 $`\alpha=d=0`$、b 为任一 j 次齐次式，(G7) 给 $`b_*\equiv b\bmod\mathfrak n^{j+1}`$ 及 $`e_*\in u\mathfrak n^j`$。于是去掉 $`Yu,Xv`$ 后两式的首项均为 b，分别适用于 17、11 类。

对奇字写 $`Fr=P'+Q'T+L'U+S'V`$，逐项有
```math
  P'=wa+uw(b+d+e),\quad Q'=w(b+e),\quad
  L'=wd+a+ub+we,\quad S'=we+ub.
```
令 $`H'`$ 变为 $`KH'`$。分开乘 $`A,E,X,XV`$ 得
```math
 \begin{aligned}
 \Delta t&=L'p+Q'q+S'l_0+(P'+uQ'+wS')t,\\
 \Delta(p+ut)&=v\{p(a+ub+we)+qw e+l_0 u b+uwdt\}.
 \end{aligned}                                                     \tag{N7}
```
对 23 类取 $`b=0`$，取 $`\alpha,d`$ 为 j 次齐次式。此时 (G17) 给 $`z\in\mathfrak n^{2j+1}`$，于是 $`\Delta t\equiv u\alpha+wd\bmod\mathfrak n^{j+2}`$，覆盖所有正次齐次式。对常数项改用[交换子 $`K_0=[A,B]`$](../trace/lift.md)，其 $`r_0=1+u+T+U+V`$，故 $`\Delta t\equiv1\bmod\mathfrak n`$。对 5 类取 $`b=d=0`$，有 $`\Delta(p+ut)/(uv)\equiv\alpha\bmod\mathfrak n^{j+1}`$。

对每个分量，取去掉表内固定因子后读数非零的最高次数，再取能使它变 1 的齐次式。上述乘子与待测 H、$`H'`$ 无关，故在整类上翻转该位。条件 Haar 测度左不变，带 C 的读数以 $`CKC`$ 左乘实现。Chebotarev 给下半表的密度。特别地，第 23 类的整个对偶分量均为 $`ZXYR`$，所有非零形式都服从此结论。

### 4.2　下半表以外的剩余读数

在 17 类若读数消去 $`ZYuR`$，只需 $`D(H)/Y\bmod u`$。11 类同理只需 $`D(CH)/X\bmod v`$。5 类剩余读数可由两轴决定，因为 $`R/(uv)`$ 等同于常数项相同的两个一元级数。记 $`L_z`$ 为二进连续延拓的迹多项式 $`L_z(J+J^{-1})=J^z+J^{-z}`$。按[三个投影 (G14)](../trace/chart.md) 令 $`d=\ell-m,\ t_0=n`$，这两个参数为独立均匀的二进整数。取 $`H'=AH`$，便得
```math
 \begin{array}{c|l}
 17 & D(H)/Y\bmod u=L_{t_0}(v)/v\\
 11 & D(CH)/X\bmod v=L_d(u)/u\\
 5 & D(CAH)\bmod v=L_{1+2d}(X)/X,\quad
     D(CAH)\bmod u=L_{1-2t_0}(Y)/Y .
 \end{array}                                                       \tag{N8}
```
前两式用 $`\tau(H)=uQ+wS`$。第三式在 $`v=0`$ 时由 $`AH=A^{1+2d}`$ 得出，在 $`u=0`$ 时由 $`AB=(CA)^{-2}`$ 得出。按所需有限阶枚举二进指数的有限低位便可求出这些剩余密度。例如在单变量中只需到 h 次时，可取 $`2^{k-1}>2h+2`$ 并枚举指数模 $`2^k`$，因为 $`L_{2^{k-1}}(x)=x^{2^{k-1}}`$，行列式为 1 的矩阵 $`M`$ 满足 $`M^{2^k}=1+(\operatorname{tr}M)^{2^{k-1}} M^{2^{k-1}}`$。这只给固定读数的处理法，尚未给输入任意巨大指标时的位复杂度捷径。

## 5　无需九级纯幂分类即可得出的密度一结论

### 5.1　两个算子的统一阶数

依 [Monsky 的定义 2.23、4.7，引理 4.8，定理 4.9、4.20](https://arxiv.org/pdf/1508.07523#page=14)，记 $`g(a)=\sum a_i4^i`$，其中 $`a_i`$ 是 a 的二进位。基
```math
    [a,b,G]=\mathcal C^{5+6g(a)+12g(b)}
```
中 $`a+b<h`$ 的项张成 $`S_h`$，而 $`T_7,T_{13}`$ 均将 $`S_{h+1}`$ 映到 $`S_h`$。若 $`a>0`$，由最高二进位即得 $`g(a)>a^2/4`$。故 $`r\le M`$ 时 $`W_5`$ 中的纯幂都由 $`\mathfrak m^h`$ 消去，其中 $`\mathfrak m=(X,Y)\subset S`$，例如可取 $`h=\lceil 3\sqrt{M+4}\rceil+1`$。$`W_1`$ 中的 $`\mathcal C^r`$ 可由 $`T_5`$ 作用在至多 $`r+4`$ 次的 $`W_5`$ 形式上得到，故同一个 h 适用。

在每个奇数 $`j\in\{1,5,7,11,13,17,19,23\}`$ 上，$`T_j`$ 非零，因 $`\lambda_{\mathcal C^j}(T_j)=1`$。它或在 S 中，或在 $`ZS`$ 中，且 $`Z^2=w\ne0`$。因此乘 $`T_j`$ 在 $`\mathcal A_W`$ 上为单射。令 $`I_i=b_iR`$ 如上表。固定 $`r\bmod24`$ 和 j，令 $`i\equiv jr\bmod24`$，这是 $`T_j\mathcal C^r`$ 的分量。由分次，若 $`T_j\mathcal C^r`$ 对 $`I_i`$ 的读数为零，则 $`\lambda_{\mathcal C^r}`$ 消去整个 $`T_j b_i S`$。因为 S 的另三个分次在配对中自动为零。写 $`T_jb_i=Z^\varepsilon P`$，其中 $`\varepsilon=0,1,\ 0\ne P\in S`$ 固定，$`\varepsilon`$ 由 r 的模 3 类唯一确定。

在 $`S/\mathfrak m^h`$ 中，一个固定非零主理想的余维为 $`O(h)`$。具体地，设 P 的初阶为 d，乘 P 的核由阶数至少 $`h-d`$ 的项组成，因首项齐次多项式乘积非零。故
```math
 \dim S/(\mathfrak m^h+P S)
 =\binom{h+1}{2}-\binom{\max(h-d,0)+1}{2}.
```
同一类中的纯幂以 q 级数首项不同而线性独立，其 $`\lambda|_{Z^\varepsilon S}`$ 也由非退化性线性独立。对 j 及剩余类取有限并后，**至少有一项不合判据**的指标总数为 $`O(\sqrt M)`$。

对第 1 类再要求 $`\Lambda(\mathfrak n^L)\ne0`$，其中 L 是任一正整数。失败者的泛函消去 $`P\mathfrak n^L S`$，余维只增至多 $`\dim S/\mathfrak n^L S=4\binom{L+1}2`$。因此除 $`O(\sqrt M+L^2)`$ 个 $`r\le M,\ (r,6)=1`$ 外，八个 j 的读数均满足
```math
 \delta(T_j\mathcal C^r)=1/16\quad(jr\not\equiv1\bmod24),\qquad
 |\delta(T_j\mathcal C^r)-1/16|\le2^{-L-7}\quad(jr\equiv1\bmod24).
 \tag{N9}
```
这里利用了 $`l\ge L+1`$。例外数中的常数可取与 L 无关。取 $`L=\lceil M^{1/4}\rceil`$ 即可在 $`O(\sqrt M)`$ 个例外之外得到指数衰减。按二倍区间分别取 $`L\asymp\sqrt M/\log M`$，则在密度一的指标上误差为 $`2^{-\Omega(\sqrt r/\log r)}`$。

### 5.2　还原 CMM 的密度

对 $`(r,6)=1`$，[CMM 推论 7.2](https://link.springer.com/article/10.1007/s40687-025-00507-9) 给出的 $`D(2^a r)`$ 各项如下。后两行利用 $`U_2\mathcal C^r=0,\ U_2\mathcal C^{2r}=\mathcal C^r`$，以及偶次幂在奇下标为零。

|a|相加的 $`\delta(T_j\mathcal C^r)`$ 中 j 的集合|极限 $`c_a`$|
|---|---|---:|
|0|1, 5, 7, 11, 13, 17, 19, 23|1/2|
|1|1, 5, 7, 11|1/4|
|2|1, 5|1/8|
|3 或 4|1|1/16|
|至少 5|空|0|

每行至多有一项来自第 1 类，其余项在 (N9) 的范围内精确。尤其
```math
 \sum_{\substack{r\le M\\(r,6)=1}}\!
          |D(2^a r)-c_a|=O(\sqrt M)
 \tag{N10}
```
一致于 a。与[三倍指标 (E7)](eta.md) 合并，对任一 Lipschitz 函数 $`\varphi`$ 有
```math
 \begin{aligned}
 \frac1M\sum_{n\le M}\varphi(D(n))
 &=\tfrac12\varphi(1/2)+\tfrac14\varphi(1/4)
 +\tfrac7{48}\varphi(1/8)+\tfrac1{16}\varphi(1/16)
 +\tfrac1{24}\varphi(0)+O_\varphi(M^{-1/2}).
 \end{aligned}                                                     \tag{N11}
```
确实 $`3\nmid n`$ 时各层的总体权重为 $`1/(3\cdot2^a)`$。另外三倍指标占 $`1/3`$，其内部 $`1/2,1/4,1/8,0`$ 的权重依次为 $`1/2,1/4,3/16,1/16`$。这给出五个极限点以外任何固定 s 的精确命中数 $`O_s(\sqrt M)`$，不自动给出四个正极限点上恰好相等的频率。

不过可以给出三个精确命中的下界。在每一行排除含第 1 类的组合。对非三倍数，r 的模 24 单位类等比例，且 $`jr\equiv1\bmod24`$ 恰为 $`j\equiv r\bmod24`$。故 $`a=1,2,\{3,4\}`$ 分别保留 $`1/2,3/4,7/8`$。对三倍数，用[一级结果](eta.md)在模 8 上同算，$`a=1,\{2,3\}`$ 分别保留 $`1/2,3/4`$。乘以各层总体权重并去掉例外，有
```math
 \begin{array}{c|ccc}
 s&1/4&1/8&1/16\\\hline
 \#\{n\le M:D(n)=s\}\ \text{的下界}
 & M/8-O(\sqrt M)& 7M/64-O(\sqrt M)& 7M/128-O(\sqrt M).
 \end{array}                                                      \tag{N12}
```

### 补注　四个低次幂的截断阶数

按 §5.1，$`\mathcal C^{11},\mathcal C^{17}`$ 分别是 $`[1,0,G],[0,1,G]`$，由 $`\mathfrak m^2`$ 消去。$`\mathcal C^{23}=[1,1,G]`$ 由 $`\mathfrak m^3`$ 消去，且 $`T_5\mathcal C^{23}=\mathcal C^{19}`$，因为定理 4.20 中低次项无一与 19 同余模 24。于是 $`\mathcal C^{19}`$ 也由 $`\mathfrak m^3`$ 消去。
