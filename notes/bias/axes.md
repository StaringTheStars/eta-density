# 三条轴上只须保留八组低位代表

[前稿与记号](README.md) · [矩阵坐标](../trace/chart.md) · [算法](../../code/bias/density.py) · [交叉核验](../../code/bias/axischeck.py) · [记录](../../code/bias/axischeck.json)

本稿把精确密度算法的外层平均也缩短。沿用 (BZ1)–(BZ12)，先设 $`\Lambda\ne0`$，$`W=R/J`$，$`l=\dim W`$。下文的所有维数和秩都取二元域。对每个 $`a\in\{u,v,w\}`$，定义
```math
     r_a=\dim W/aW,\qquad
     p_a=2^{\lfloor\log_2 r_a\rfloor}.
```
只有 $`r_a\ge1`$ 才用这两个数，本稿的非零 $`\Lambda`$ 保证这一点。$`p_a`$ 与前稿的极化半秩 r 无关。三条轴分别携带 (G14) 的 $`n,d_0,s`$，在本文用 $`d_0=\ell-m_0,\ s=\ell+m_0+n`$。它们是同奇偶约束下的独立二进参数，约束为 $`s+d_0+n\equiv0\bmod2`$。

**结论。** 对每条轴 a 仅需两个余数 $`0,2p_a\bmod4p_a`$。即使保留了高于 $`\Lambda`$ 很多的特殊部分，也可把它们的全部影响写成三个一元平均。保留八组代表之后，每个代表仍至多四个二次和。精确公式见 (BZ19)。还得到
```math
 \boxed{ |\delta(f)-1/8|\le
  2^{-l-2-r}\min\!\left\{\frac18,\frac1{4p_u p_v p_w}\right\},
              \qquad l\ge2 . }                                   \tag{BZ13}
```
分母 $`p_u p_v p_w`$ 计入了三个投影各自必须满足的整除条件，未假定独立随机的判别误差。

## 1　筛掉不可能的代表

乘法配对的非退化性给出一个有用的恒等式。对 W 的任意理想 I，
```math
                         \Phi(I)\subseteq I.                      \tag{BZ14}
```
因为 $`I^\perp=\operatorname{Ann}(I)`$ 是理想，对平方封闭。若 $`t\in I,\ x\in I^\perp`$，则 $`\Lambda(\Phi(t)x)=\Lambda(tx^2)=0`$。再取一次正交补即证。

写 $`H=P+QT+LU+SV`$。若 $`B_H\ne0`$，则 (BZ4) 的第二行可解。分别取首式、次式和两式之和，用 (BZ14) 得
```math
                 S\in uW,\quad Q\in wW,\quad S+Q\in vW .
```
代入 [G14](../trace/chart.md)，得下表。余下的线性因子是 $`c=a+b`$，本稿的 c 只用于该表，和前稿 BZ2 的系数 c 无关。

| 轴 a | 该轴的坐标 b | c | 指数 j | 生成矩阵 $`P_a`$ | (G14) 的投影 | 必须消失的系数 |
|---|---|---|---|---|---|---|
| $`u`$ | $`v`$ | $`w`$ | n | $`AB`$ | $`(AB)^n`$ | S |
| $`v`$ | $`u`$ | $`w`$ | $`d_0`$ | $`A^2`$ | $`A^{2d_0}`$ | $`Q+S`$ |
| $`w`$ | $`u`$ | $`v`$ | s | $`A^2`$ | $`A^{2s}`$ | Q |

在轴上有 $`\operatorname{tr}P_a=b`$。记 $`Z_a=P_a+1`$，轴上 $`P_a^j=C_j(b)+f_j(b)Z_a`$，其中 $`b f_j(b)=L_j(b)`$，$`f_0=0,\ f_1=1,\ f_{j+2}=b f_{j+1}+f_j`$，$`C_j=f_j+f_{j-1}`$。表中最后一列正是 $`f_j`$。例如在 $`v=0`$ 时 $`U=u,\ V=T`$，在 $`u=0`$ 时 $`T=U=0,\ AB=1+V`$。$`W/aW=\mathbf F_2[[b]]/(b^{r_a})`$，非零二进 j 的 $`f_j`$ 首阶是 $`2^{\operatorname{ord}_2 j}-1`$。所以必须
```math
                              2p_a\mid j .                       \tag{BZ15}
```
对 $`j=0`$ 也成立。三条件在 (G14) 的分布下同时满足的概率为 $`2/((2p_u)(2p_v)(2p_w))`$。再与 (G20) 的八分之一及 (BZ12) 的证明合并得 (BZ13)。

## 2　只改变一轴的实际矩阵

先验证两个代数细节。记 $`\mathcal O`$ 和 $`\mathfrak a=F\mathcal O'`$ 如 (BZ8)。若 $`\mathcal O`$ 中的矩阵在上表三条轴上都为零，则它属于 $`\mathfrak a`$。两方向可用下式核实。投影都为零当且仅当存在 $`p,q,j,k\in R`$ 使
```math
       P=uwp,\quad Q=wq,\quad L=wp+vj,\quad S=u(q+vk).
```
确实，沿 $`w=0`$ 首先要求 P、Q 被 w 整除，沿 $`u=0`$ 要求 P、S 被 u 整除，沿 $`v=0`$ 要求 $`P+uL,\ Q+S`$ 被 v 整除。上式矩阵恰为
```math
     F\big(u(j+q+uk)+(q+uk)T+(p+j+uk)U+ukV\big).
```
这也给出反向。由 (G16)–(G18)，任何行列式一且三轴投影等于某个已知代表的矩阵，乘该代表的逆后就属于 $`\mathcal K`$，故也在实际像中。

再取 $`z_a\in J`$ 满足 $`z_a\bmod a=b^{r_a}`$。必有
```math
             (J^2:a)\subseteq J .                                \tag{BZ16}
```
确实，若 $`I'=(J:a)`$，则 $`J=z_a R+a I'`$。写 $`ax=z_a^2 y+a z_a y_1+a^2 y_2`$，其中 $`y_1\in I',\ y_2\in(I')^2`$。模 a 后 $`z_a^2 y=0`$，于是 a 整除 y，消去 a 得 $`x\in J`$。这一步在 R 而非 W 上进行。

现在固定一条轴，欲只将它的指数改为 $`j+e`$，其中 $`e`$ 是 $`4p_a`$ 的倍数。选
```math
             \Xi_u=F,\qquad \Xi_v=U,\qquad \Xi_w=u+U .
```
由 (G7)–(G8) 得 $`\Xi_a^2=bc,\ \operatorname{tr}\Xi_a=0`$，而且 $`\Xi_a`$ 在本轴为 b，在另外两轴为零。因此对任意 $`Z\in\mathcal O`$，$`\operatorname{tr}(Z\Xi_a)\in bcR`$。在本轴，
```math
       P_a^e+1=(C_e+1)+f_e Z_a,\qquad
       b^{r_a+1}\mid C_e+1,\quad b^{2r_a+1}\mid f_e .
```
第二式因 $`f_e`$ 首阶至少 $`4p_a-1`$。第一式因 $`(P_a+1)^2=bP_a`$，故 $`P_a^{4p_a}+1=b^{2p_a}P_a^{2p_a}`$，且 $`2p_a\ge r_a+1`$。令
```math
        A_0=z_a\frac{C_e+1}{b^{r_a+1}},\qquad
        B_0=z_a^2\frac{f_e}{b^{2r_a+1}},\qquad
        L_0=1+\Xi_a(A_0+B_0 Z_a).                                \tag{BZ17}
```
上式中的一元商取其在 R 中原样只含 b 的提升。此时 $`A_0\in J,\ B_0\in J^2`$，$`L_0`$ 正好实现所需投影。并且
```math
  \det L_0+1=B_0\operatorname{tr}(\Xi_a Z_a)
                          +bc\det(A_0+B_0 Z_a)\in bcJ^2 .
```
沿 $`a=0`$ 时行列式为 1，由 (BZ16) 得 $`\det L_0\in1+hJ`$。乘上 $`D_0=1+F u z'V`$，可使 $`L_*=D_0 L_0`$ 的行列式为 1，其中 $`z'\in J`$。这是因为 $`z'+uw(z')^2`$ 在 J 上可逆，逐次纠正即可。$`D_0`$ 的投影全为单位，$`D_0-1\in J\mathfrak a`$。由于 e 为偶数，所需三个指数满足 (G14) 的奇偶条件，必有对应的原代表。按本节首段，$`L_*`$ 属于实际群像。

## 3　各轴高位对符号的影响只有一项

任取原陪集中的 H，右乘 $`L_*`$ 把均匀分布移到新陪集。因 $`\operatorname{tr}\mathfrak a\subset hR`$，$`J\mathfrak a`$ 在 $`\lambda`$ 下的迹都为零。故新增的读数为 $`\lambda(\operatorname{tr}H(L_0-1))`$。$`\operatorname{tr}(H\Xi_a)/(bc)`$ 模 a 时恰等于 $`f_j`$，因为沿本轴分子是 $`b L_j`$，分母是 $`b^2`$。同理 $`\operatorname{tr}(H\Xi_a Z_a)/(bc)`$ 模 a 为 $`f_j+f_{j+1}`$。模 a 的余项都不贡献，因为 (BZ17) 的 $`A_0,B_0`$ 都在 J。由此新旧读数之差为
```math
          \lambda\big(bc(A_0 f_j+B_0(f_j+f_{j+1}))\big).
```
把 $`B_0`$ 换成 $`z_a f_e/b^{r_a+1}`$ 不改结果，因为二者之差 $`z_a(z_a+b^{r_a}) f_e/b^{2r_a+1}\in aJ`$。在 $`P_a^j(P_a^e+1)`$ 上取迹得最后的简式
```math
       \boxed{\quad
          \epsilon_a(j,e)=
          \lambda\left(bc z_a
               \frac{L_{j+e}(b)+L_j(b)}{b^{r_a+2}}\right).
                       \quad}                                    \tag{BZ18}
```
分子在 $`b^{r_a+2}`$ 以前确实消失。这里每一次改变新旧读数的差仅由**本轴**的指数决定，因而三条轴可以任意顺序相继处理。算法只在 $`2p_a\mid j`$ 时用这个公式，此时 $`\epsilon_a(j,e)`$ 不依赖所选的 $`z_a`$。确实，由 $`L_{2p_a m}=L_m^{2p_a}`$ 且 $`j/(2p_a)`$ 与 $`(j+e)/(2p_a)`$ 同奇偶，分子至少从 $`4p_a\ge2r_a+2`$ 次开始。除法所得是 $`b^{r_a}`$ 的倍数。若新旧提升相差 $`aD\in J`$，则 D 在 W 内消去 a，也就消去 $`b^{r_a}\in aW`$，故读数不变。

## 4　精确求和及计算

记 $`j_a=2p_a i_a,\ i_a\in\{0,1\}`$，及
```math
 \omega_a(i_a)
   =\mathbb E_{e\in 4p_a\mathbf Z_2} (-1)^{\epsilon_a(j_a,e)}.
```
令 $`B(n,d_0,s)`$ 表示以这三个轴指数为参数的 $`B_H`$，即取 $`(\ell,m_0,n)=((s-n+d_0)/2,(s-n-d_0)/2,n)`$。结合 (BZ15)、(BZ18) 和 (G14) 可得
```math
 \boxed{\quad
 \delta(f)=\frac18\left(
  1-\frac{1}{32p_u p_v p_w}
    \sum_{i_u,i_v,i_w=0,1}
        B(j_u,j_v,j_w)\prod_{a=u,v,w}\omega_a(i_a)
                  \right).\quad}                                 \tag{BZ19}
```
每组三个余数类的概率为 $`2/((4p_u)(4p_v)(4p_w))`$，条件下三轴的高位独立。

**一元平均的成本。** 用 W 中乘 a 的秩即可求得 $`r_a`$。再解 $`a y=b^{r_a}`$ 于 W，取其代表构成 $`z_a=b^{r_a}+ay`$。式 (BZ18) 只需 $`L_j`$ 至 $`d+r_a`$ 次，因 $`bc z_a`$ 至少有两次。故对指数取 $`2^{1+\operatorname{bitlength}(d+r_a)}`$ 的完整周期已足够。这里 d 是 (BZ1) 的支撑上界。可按 $`L_{j+2}=bL_{j+1}+L_j`$ 顺序迭代。只需一次消元预处理和最多八个代表的二次和。

当 $`\Lambda=0`$，对每个 $`k\ge2`$，内部读取 $`\lambda(u^i v^{k-i})`$ 在 $`1\le i<k`$ 时全相同，记为 $`\gamma_k`$，令 $`\gamma_1=0`$。三轴上分别取 $`\lambda(v^k)+\gamma_k,\lambda(u^k)+\gamma_k,\gamma_k`$，即可复原原读数。在三个指数的奇偶位固定后分别做一元平均，再加权平均四种允许的奇偶性。此时不调用 (BZ19)。

**复核。** [算法](../../code/bias/density.py)默认计算 (BZ19)，保留方法 `grid_density()` 逐代表独立计算前稿的完整网格。运行 `python -B code/bias/axischeck.py` 核对两者及每条轴的升层。[记录](../../code/bias/axischeck.json)包含 187 组完整网格比较、30 组特殊情形及长尾、5,600 次单轴平移。
