# 用真实的两个 Hecke 算子作任意阶分布计算

[中文目录](../README.md) · [迹的参数](../sources/image.md) · [矩阵坐标](chart.md) · [三个分量的平移](lift.md) · [核验](../../code/trace/coordinate.py) · [记录](../../code/trace/coordinate.json)

以 $`g=\mathrm{Frob}_3`$、复共轭 c 作为生成元的优点是只有一条关系 $`c^2=1`$。难处是 $`\tau(cg)`$ 一般不能直接当 $`T_5`$。例如[η 幂稿 §2.3](../sources/eta.md)在很低的阶数还要比较八个候选代换。这里证明可以选择复共轭的代表，让两个参数有完全显式的换元。

设 $`x=T_3,y=T_5`$。令 $`\alpha=e(5)\in\mathbf Z_2^\times`$ 满足 $`(-3)^\alpha=5`$，写
```math
       L_a(T+T^{-1})=T^a+T^{-a},\qquad H_\alpha(X^2)=L_\alpha(X)/X .
```
则有某个与 c 共轭的 $`c_*`$ 满足
```math
            \boxed{\quad \tau(g)=x,\qquad
             \tau(c_*g)= y/H_\alpha(x^2).\quad}                 \tag{G35}
```
这个选择适用于所有有限商。相应地，计算任意先固定的有限组形式的**联合**素数分布时，可一律在 [G2](counter.md) 或 [(G18)](chart.md) 中取 $`X=x,\ Y=y/H_\alpha(x^2)`$。无需计算 $`5`$ 的 Frobenius 在两个生成元下的字。结论不提供给定素数 p 的 Frobenius，也没有算出单个下标 N 的系数。

## 1　先配对两条线

起初仍用 $`X=\tau(g), Y=\tau(cg)`$，以及 $`u=X^2,v=Y^2,w=u+v,\ R=\mathbf F_2[[u,v]],\ \mathfrak n=(u,v)`$。取 [G7](lift.md) 的 $`A,C,B=CAC`$。目标 $`Y_*=y/H_\alpha(u)`$ 属 $`YR`$。沿 $`Y=X`$，由[分圆投影](../sources/image.md)有 $`y=L_\alpha(X)`$，故 $`Y_*=X`$。

沿 $`X=0`$，矩阵 A 和 C 都是对合。此时任一分次为 5 的字为 $`AC`$ 的奇次幂或其极限，因 A、C 的出现次数均奇。故 $`Y_*|_{X=0}=L_a(Y)`$，其中 a 是某个奇二进整数。将 a 换为负数不影响迹，可取 $`a\equiv1\bmod4`$。取
```math
        H=(AB)^n=(AC)^{2n},\qquad n=(a-1)/4
```
对应的群元素 h。把 c 改成 $`h^{-1}ch`$，新参数为 $`\operatorname{tr}(CHAH^{-1})`$。在 $`X=0`$ 上这正是 $`L_{4n+1}(Y)`$，在 $`Y=X`$ 上仍是 X。由此新参数与 $`Y_*`$ 之差属于 $`YuwR`$。理由是除去 Y 的两项之差同时被 u 与 w 整除，这两个一次因子互素。

每一步这样的共轭都可继续作为参数。g 与新的 c 在群的模二阿贝尔化上仍给出原来的生成元，因而拓扑生成整个 pro-2 群。也可直接对每个有限 2 群商使用极大子群指数为 2 的事实。由群的表示和迹的唯一性，两者仍适用同一通用矩阵模型。替换后的 Y 与旧 Y 相差一个单位因子，平方和 $`w'=X^2+Y'^2`$ 仍生成原来的 $`(w)`$，因为在对角线上为零且一次首项相同。

## 2　从一阶主项逐层配对其余所有方向

在任一当前坐标 X、Y 中，给定 $`b\in\mathfrak n^j,\ j\ge0`$。由 [(G16)–(G18)](chart.md)，可取偶字闭子群中的元素，矩阵
```math
           K=1+Fr,\qquad r=bT+u z V,\qquad z\in\mathfrak n^{2j}.
```
这里 $`F=AB+BA,\ T=XA,\ V=A(A+B)`$，z 的阶由 (G17) 得出。选择这个共轭后，
```math
             \operatorname{tr}(CKAK^{-1})
                  \equiv Y+Yuw b\pmod{Yuw\,\mathfrak n^{j+1}}.   \tag{G36}
```
为证此式，用 $`\mathfrak m=(X,Y)`$ 先算普通阶数。$`F\in\mathfrak m^2,\ T,V\in\mathfrak m`$，故 $`D_0=Fr\in\mathfrak m^{2j+3}`$。于是 $`K^{-1}=1+D_0+O(\mathfrak m^{4j+6})`$，高阶项不影响 $`2j+5`$ 次及以下的迹。线性项用 (G8) 与 $`AC+CA=XC+Y`$ 得
```math
   \operatorname{tr}((AC+CA)D_0)
      =X\cdot XYw(b+uz)+Y\cdot vwuz
      =Yuw(b+wz).
```
含 z 的项阶数至少 $`4j+7`$。两条投影都保持，且分次限制只会出现奇次数，故余项确实属于 (G36) 的模理想。

现在若目标与当前值相差 $`Yuw b`$，取 b 的最低齐次部分作上述共轭。每次都把误差提高至少一层。换到下一个 Y 不改变误差所在的理想，因为两条线及其单位因子保持。对任意截止阶都可完成有限次配对。群紧致，给定截止阶的匹配条件为非空嵌套闭集，交集非空。这就得到同一个共轭元，对全部截止阶均成立。

论证实际容许更一般的目标。凡是 $`Y`$ 乘单位、对角线等于 X 且在 $`X=0`$ 投影为某个 $`L_a(Y)`$ 的奇二进 a，都能由复共轭代表的改变实现。这也解释了为什么[低阶例子](../sources/eta.md)中保留对角线的不同代换给出同一分布。高阶时轴上的投影条件也要保留。

## 3　读数换元的代价

对偶系数 $`\lambda_f(x^i y^j)=[q]x^iy^j f`$ 已给到所需最高次数 h 时，直接计算
```math
     \lambda_f(X^iY^j)=
          \sum_{2r\le h-i-j}[u^r]H_\alpha(u)^{-j}
                                     \lambda_f(x^{i+2r}y^j).      \tag{G37}
```
只需用到 $`\alpha\bmod 2^k,\ 2^k>2(h+1)`$。因为 $`T=1+t`$ 时 X 的 t 阶为二，两个同余指数相差的幂在 t 中至少从 $`2^k`$ 阶开始，故给出的 k 足够。逐位试两种模幂即可提升 $`(-3)^\alpha=5`$。整数下标的 $`L_a`$ 可按 $`L_{a+2}=XL_{a+1}+L_a`$ 计算。用幂级数求逆和相乘都只要 h 的多项式位操作。这是**坐标变换**的成本，尚未包括其后的联合分布计算，也不等于 $`\log h`$ 的多项式。
