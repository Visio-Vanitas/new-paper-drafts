# 固定偶数的反射谱与随机矩阵检验

[工具总览](GoldbachTools.md) · [形状模型](GoldbachModels.md)

固定偶数 $N\ge4$。在 $n+m=N$ 上，左端的真素位置与右端的真素位置究竟重合多少？本文给出三种读法，分别用矩阵的两端谱、跨三块的闭路、带端点修正的半整数频率。辅助角色、符号和高斯向量可以随机取样，**偶数与素数表始终固定**。

| 已有输入 | 可以严格推出 | 仍须检验 |
|---|---|---|
| 两端位置及权重 | 对称矩阵的最大、最小特征值之和等于双素权 | 奇异值没有给出两列的对齐方式 |
| 三块之间的指定交叉矩阵 | 只用非反射格即可读出一块内的双素权 | 另两块须提供非零向量，交叉矩阵须有足够精度 |
| 同一噪声下的多张谱 | 还原三次迹，或精确计算其抽样方差 | 还原后的算术均值仍需证明严格为正 |
| 全部奇半频的模长 | 含跳线校正的交错平方和 | 逐频同向可以和总量为零同时成立 |

下面的结果是有限恒等式、误差界及反例。令 $P(x)$ 为真素数指示，$P(1)=0$，素数的二次及更高次幂也取零。除另行约定外，$\log$ 为自然对数。

## 1　把固定反射写进矩阵

从 $2\le n\le N-2$ 中选互异的 $n_i$，令 $m_i=N-n_i$，行权 $\sigma_i\ge0$。窗口、互素、平方自由、最小素因子及许可条件都可纳入选行规则。取两个实权 $W_L,W_R$，只要求在相应的真素位置为 1。最简单的取法是恒为 1。置

$$
 F_i=\sqrt{\sigma_i}\,P(n_i)W_R(m_i),\qquad
 G_i=\sqrt{\sigma_i}\,W_L(n_i)P(m_i),\qquad
 g=\sum_i\sigma_iP(n_i)P(m_i).
$$

于是 $F^\top G=g$。全取行、单位权给有序表示数，包括 $n=m$。窄窗只给局部质量。$g>0$ 足以推出该 $N$ 有表示，窄窗 $g=0$ 不能排除窗外有解。

设 $B=FG^\top,\ S=(B+B^\top)/2$。必要时直和一个零块使维数至少为二。其两个极端特征值是

$$
 \lambda_{\max,\min}(S)=\frac{g\pm\|F\|_2\|G\|_2}{2},\qquad
 \lambda_{\max}(S)+\lambda_{\min}(S)=g.                    \tag{1}
$$

确实，$S$ 在两列张成空间的正交补上为零，两列归一化后的和、差分别给出两个方向。共线或零列时直接代入即可。若按算子范数只知道 $B$ 到误差 $\delta$，对称化不会放大误差，极值的 Rayleigh 商各变动至多 $\delta$。故测得的极端和大于 $2\delta$ 就能认证正性。

单看 $B$ 的奇异值，只得到 $\|F\|_2\|G\|_2$。例如 $F=e_1$ 固定，$G=e_1$ 或 $e_2$ 给相同奇异值，重合量却为 1 或 0。加法 Fourier 形式也能看见缺失的相位。记 $e(t)=\exp(2\pi i t)$，则

$$
 g=\int_0^1\Big(\sum_iF_i e(n_i\alpha)\Big)
             \Big(\sum_jG_j e(m_j\alpha)\Big)e(-N\alpha)\,d\alpha .
$$

正交迫使 $n_i+m_j=N$，继而 $i=j$。把被积式取绝对值会丢失这个指定的系数。

## 2　从乘法角色构造交叉矩阵

这里先给一套可完全验算的有限输入。取整数 $X\ge N$，二幂模 $Q$ 满足 $Q/2>2X^4$。在模 $Q$ 的所有本原 Dirichlet 角色上等权平均，两种奇偶性都取。对模 $Q$ 的两个奇数单位 $c,d$，有

$$
 \mathbb E_\chi\chi(c)\overline{\chi(d)}
       =2\,1_{c\equiv d\ (Q)}-1_{c\equiv d\ (Q/2)} .
$$

证明时从全角色之和减去模 $Q/2$ 提升的角色之和即可。以下出现的正整数乘积都小于 $Q/2$，所以同余均可读成相等。模的选择只图方便。

令 $\Lambda(p^j)=\log p$ 对素数 $p$ 和 $j\ge1$ 成立，其余取零。对 $3\le d\le X$ 的奇数置 $c_d=\Lambda(d)/\sqrt d$。定义

$$
 Z_\chi=\sum_d c_d\chi(d),\qquad
 R_x(\chi)=Z_\chi\overline{\chi(x)},\qquad
 A_x(\chi)=\frac{\sqrt x}{\log x}\Re R_x(\chi).
$$

奇平方自由 $x>1$ 且 $x\le X$ 时，$\mathbb E R_x=c_x$，故 $\mathbb E A_x=P(x)$。对于互异的奇平方自由数 $n,m>1$，再要求 $n,m\le X$ 及 $1/2<n/m<2$，有

$$
 \frac12\Re\mathbb E_\chi[R_n(\chi)R_m(\chi)]
         =c_n c_m .                                           \tag{2}
$$

**证明。** 展开后必须 $d_1d_2=nm$，两只 $d_j$ 各是素数幂。这样 $nm$ 至多有两个不同素因子。若仅有一个，则两只平方自由数相等。若恰有两个，$n,m$ 只能在 $p,q,pq$ 中取值，任何一只等于 $pq$ 都使比值条件失效或两数相等。剩下 $p,q$ 两个排列恰消去 $1/2$。此证明无需事先假定交叉格互素。若 $n=m=p$，展开只有一种排列，式 (2) 不能照用。

例如选 $2N/5<n_i<N/2$，两端均为奇平方自由数，全部 $n_i,m_j$ 都满足 (2)。用 $\sqrt{n_i m_j}/(\log n_i\log m_j)$ 乘上式，再乘 $\sqrt{\sigma_i\sigma_j}W_R(m_i)W_L(n_j)$，便得到 $B_{ij}$。右端使用的是复乘积的实部，即实部乘积减虚部乘积。若改成共轭协方差，正交条件就会改成比例相等。

若输入换成 $\widetilde Z$，满足 $\|\widetilde Z-Z\|_{L^2(\chi)}\le\varepsilon$，则在乘上行列权以前，每格左端的误差至多

$$
 E_0=\varepsilon\|Z\|_{L^2(\chi)}+\varepsilon^2/2,\qquad
 \|Z\|_{L^2(\chi)}^2=\sum_d c_d^2 .
$$

第一式由平方差和 Cauchy 不等式，第二式由正交。若后乘系数分解为 $l_i r_j$，整个矩阵的 Frobenius 误差至多 $E_0\|l\|_2\|r\|_2$。这给出了替换谱输入时应支付的精度。直接构造 $Z$ 已经使用素数幂信息，也可用 $\Lambda(d)=\sum_{h\mid d}\mu(h)\log(d/h)$ 计算。单独给出一批低零点时，必须另证从零点到所需输入的截断及校准误差。

### 2.1　模数压缩、Mellin 混合投影与实纵坐标边界

1. **式 (2) 的精确模数阈值。** 在式 (2) 中参与比较的乘积为 $`d_1d_2`$ 与 $`n_im_j`$，两者均不超过 $`X^2`$（行取在 $`(2N/5,N/2)`$ 时 $`n_im_j<N^2/4`$）。因此仅就式 (2) 本身而言，精确无混叠只需 $`Q/2>X^2`$（即 $`Q>2X^2`$），不必用到 $`Q/2>2X^4`$；后者仅在需要精确展开四次矩时才出现。在 $`N=300,600`$ 的中央窗三块检验中，$`Q=2^{16},2^{18}`$（约 $`0.728N^2`$）已经将三次迹精确锁定为真值（比值 `1.0000`），而将纯特征模数继续压至 $`Q<0.2N^2`$ 时，同余碰撞 $`d_1d_2\equiv n_im_j\pmod Q`$ 会立刻引发剧烈混叠（$`N=600,\ Q=1024`$ 时比值飙至 `315.6`；见 [复算脚本](../复算/zihao_q001/verify_q001_refinements.py)）。
2. **紧支 Mellin 混合投影的精确间距判据。** 若将角色平均与偶 Schwartz 核 $`K`$（$`K(0)=1`$，尺度 $`T>0`$，写 $`W_T(z)=K(Tz)=\int w_T(t)e^{-itz}\,dt`$）结合，改用 $`Z_\chi(t)=\sum_d c_d\chi(d)d^{-it}`$ 与积分 $`\int w_T(t)R_{n_i}(\chi,t)R_{m_j}(\chi,t)\,dt`$，记 $`D_Q=\operatorname{lcm}(2,Q)`$，并记 $`\Delta`$ 为所有检测格上非相等同余素数幂乘积 $`P'\equiv n_im_j\pmod Q`$ 的最小 $`\lvert\log(P'/(n_im_j))\rvert`$。则对在 $`(-1,1)`$ 严格正、在其外为零的紧支核，全部检测格精确无混叠**当且仅当** $`T\Delta\ge 1`$，特别地 $`T D_Q\ge X^2`$ 充分（可将 $`Q`$ 一直压至纯 Mellin 情况 $`Q=1,T=X^2`$）。若改用 Gaussian 核，则任何有限 $`T>0`$ 都不能逐格精确：例如在 $`N=600,Q=64`$ 处有奇素数乘积同余对 $`90589=157\cdot 577\equiv 90653=269\cdot 337\pmod{64}`$。鸽巢计数亦表明当 $`\varphi(Q)T=o(N^2/\log^2 N)`$ 时必然出现非平凡混叠。
3. **临界线零点微扰与线性尺度退化。** 在 $`Q=1,T=N^2`$ 的纯 Mellin 投影中，即便全部零点均位于临界线上，若仅在 $`T\le\lvert\gamma\rvert\le 4T`$ 及其镜像处微调实纵坐标，仍可在保持全部低零点 $`\lvert\gamma\rvert<T`$、Weyl 计数律 $`O(\log(2+Y))`$ 误差及标准归一化二点统计误差 $`O(N^{-1/4}\log N)`$ 的前提下，将三条交叉边及三次迹 $`\operatorname{tr}(X_1X_2^\top X_3)`$ 同时压为严格负值。另一方面，若放弃乘积投影、改为把左右两列分别在线性尺度 $`TD_Q\ge N`$ 恢复再做内积，则自由度由 $`N^2`$ 降至 $`N`$，所要估计的量直接退回经典圆法中的同一个带号相位和。

## 3　只用非反射格的三块检验

把行分成互不相交的 $A,B_0,C$ 三块。下标 $B_0$ 表示行集，以区别矩阵 $B$。取

$$
 X_1=B_{A B_0},\quad X_2=B_{C B_0},\quad X_3=B_{C A},
 \qquad
 T=\begin{pmatrix}
 0&X_1&X_3^\top\\ X_1^\top&0&X_2^\top\\ X_3&X_2&0
 \end{pmatrix}.
$$

三块内都没有 $i=j$ 的数据。记

$$
 a=\|F_A\|^2,\quad b=\|G_A\|^2,\quad
 u=\|G_{B_0}\|^2,\quad v=\|F_C\|^2,\quad h=F_A^\top G_A .
$$

直接相乘得到

$$
 \operatorname{tr}(X_1X_2^\top X_3)=uvh,\qquad
 \operatorname{tr}(T^3)=6uvh .                                 \tag{3}
$$

第二式的 6 来自三个起点和两个走向。若 $uv>0$，三次迹严格为正等价于 $A$ 内出现正权双素。若 $uv=0$，统计量失去检测力。轮换三块时须逐次核对条件。

**只取两端特征值也够。** 取 $u,v>0$。压缩至 $A$ 中两列张成的空间、$B_0$ 中 $G_{B_0}$ 的方向和 $C$ 中 $F_C$ 的方向，补零至四维。按后两方向写 Schur 补，$\lambda I-T$ 的后两维对角变成 $\lambda-au/\lambda,\lambda-bv/\lambda$，非对角为 $-\sqrt{uv}(1+h/\lambda)$。乘回 $\lambda^2$ 得特征多项式

$$
 p(\lambda)=(\lambda^2-au)(\lambda^2-bv)-uv(\lambda+h)^2.
$$

令 $\eta=-\lambda_{\min}(T)\ge\sqrt{uv}$，下界由后两维主块得到。若 $h=0$ 则谱关于零对称。若 $h>0$，则 $p(\eta)=p(-\eta)-4uvh\eta<0$，故存在大于 $\eta$ 的根。于是 $\lambda_{\max}(T)+\lambda_{\min}(T)>0$。

**每块只测一次符号。** 取三个独立标准实高斯向量 $x,y,z$，维度对应 $A,B_0,C$。当 $abuv>0$ 时，

$$
 \mathbb E\,\operatorname{sgn}
 [(x^\top X_1y)(z^\top X_2y)(z^\top X_3x)]
        =\frac2\pi\arcsin\frac{h}{\sqrt{ab}} .                   \tag{4}
$$

两次出现的 $y,z$ 线性式成平方，剩下 $x$ 对 $F_A,G_A$ 两个投影的符号。高斯方向旋转对称，异号概率为两列夹角除以 $\pi$。这是对给定交叉矩阵的取样公式。

## 4　共用噪声的随机矩阵实验

设 $d$ 为 $T$ 的阶数，$W_{ij}=W_{ji}=\xi_{ij}/\sqrt d$ 对 $i\le j$，包括对角。各 $\xi_{ij}$ 独立且以相同概率取 $\pm1$。只用 $T+W,T-W$ 两张谱的三次幂和，定义

$$
 Q_W=\frac{\operatorname{tr}[(T+W)^3]+\operatorname{tr}[(T-W)^3]}{12}
     =uvh+\tfrac12\operatorname{tr}(TW^2).
$$

迹的循环不变性给出第二式。由 $T_{ii}=0$，

$$
 Q_W-uvh=\frac1d\sum_{i<j} T_{ij}\sum_k\xi_{ik}\xi_{jk},
 \quad \mathbb E Q_W=uvh,\quad
 \operatorname{Var}(Q_W)=\frac{\|T\|_F^2}{2d}.                  \tag{5}
$$

各项由两条不同的无向边组成，边对唯一确定中间点 $k$ 及外端集合 $\{i,j\}$，含自环时也成立。不同项相乘至少有一只独立符号只出现一次，故正交。独立重复 $r$ 次取平均，方差除以 $r$。

两种精确消噪办法都要求共用噪声。

* **四对谱。** 取 $D=\operatorname{diag}(I_A,sI_{B_0},tI_C)$，$s,t\in\{-1,1\}$。四个 $Q_{DWD}$ 的平均恰为 $uvh$。因为 $DW^2D$ 的块外项平均为零而 $T$ 的块对角为零。对任意实对称 $W$ 有效。
* **三张谱。** 若 $\Xi=\sqrt d\,W$ 为整矩阵，选 $b_0>0$ 满足 $\|T\|_F^3<3b_0^3$。置 $Y_j=\operatorname{tr}[(T+j b_0\Xi)^3]$。三次多项式插值得
  $$
    3Y_1-3Y_2+Y_3=\operatorname{tr}T^3+6b_0^3\operatorname{tr}\Xi^3 .
  $$
  对 $6b_0^3$ 取绝对值最小的剩余，因 $|\operatorname{tr}T^3|\le\|T\|_F^3$，即得所求。有限精度时，若每张三次迹误差至多 $e_0$，须留 $7e_0$ 的舍入余裕。

这些办法要求提供完整谱或其三次幂和。独立刷新各张谱中的噪声会破坏上述消去。

## 5　半整数频率与真实端点

沿用第 1 节的行和权，另要求 $m_i>1$ 平方自由。定义 Möbius 函数 $\mu(d)$ 在有大于 1 的平方因子时为零，其余为 $(-1)^{\omega(d)}$，其中 $\omega(d)$ 是不同素因子个数。对 $[0,1]$ 上函数作线性读数

$$
 \mathcal D(f)=\sum_i\sigma_iP(n_i)\sum_{d\mid m_i}
           \mu(d)f\!\left(\frac{\log d}{\log m_i}\right).
$$

把每个素因子选或不选，立得 $\mathcal D(1)=0$、$\mathcal D(x)=-g$。后一式中，一次函数的两重及以上差分全为零。若 $f(1-x)=f(x)$，将 $d$ 与 $m_i/d$ 配对，则奇数颗素因子的行全消失。奇数 $r$ 对应的 $\sin(\pi r x)$ 正属此类。要从这些频率读 $g$，必须另给校正。

选实函数 $\psi$ 在零附近为 1、在 $x\ge1/4$ 为零。令

$$
 a_*=-\mathcal D(x\psi),\quad b_*=-\mathcal D(\psi),\quad
 H(t)=\mathcal D(1_{x\le t}),\qquad
 d\nu=(H(t)+b_*)\,dt-a_*\delta_0+a_*\delta_1,
$$
其中 $dt$ 只在 $[0,1]$ 上，$\delta_t$ 表示点质量。对正奇数 $r$ 置 $\tau=\pi r$，定义

$$
 Z_r^*=\mathcal D\big(e^{i\tau x}-2\psi(x)(1+i\tau x)\big)
       =-i\tau\int e^{i\tau t}\,d\nu(t),\qquad
 \nu([0,1])=g+b_* .                                            \tag{6}
$$

确实，$\mathcal D(f)=-\int_0^1 f'(t)H(t)dt$ 对光滑 $f$ 成立。常数密度贡献 $2b_*$，两端原子贡献 $2i\tau a_*$，因为 $e^{i\tau}=-1$。一行 $m_i$ 为真素时，$Z_r^*$ 中该行贡献恰为零。

**交错平方公式。** 令 $K\ge1$ 为整数。依频率自然顺序取极限，有

$$
 \begin{split}
 E_K&=\frac4{\pi^3}\sum_{\substack{1\le r\le K\\r\ {\rm odd}}}
          \frac{(-1)^{(r-1)/2}}{r^3}|Z_r^*|^2,\\
 \lim_{K\to\infty}E_K
     &=(g+b_*)^2-2\iint_{|t-s|>1/2}d\nu(t)d\nu(s).              \tag{7}
 \end{split}
$$

用 (6) 展开，$E_K=\iint W_K(t-s)d\nu(t)d\nu(s)$，其中

$$
 W_K(u)=\frac4\pi\sum_{\substack{r\le K\\ r>0\ {\rm odd}}}
     \frac{(-1)^{(r-1)/2}}r\cos(\pi r u).
$$

这是 $\operatorname{sgn}(\cos\pi u)$ 的 Fourier 部分和。因分子等于 $\sin(\pi r(1/2-u))$，在离跳点距离 $\rho=\operatorname{dist}(u,1/2+\mathbb Z)>0$ 处，把和在 $1/\rho$ 切开。小频段每项为 $O(\rho)$，大频段用奇数等比和及分部求和，得到一致有界及尾项 $O(\min(1,1/(K\rho)))$。跳点取中值零。唯一可能的原子在 0 和 1，原子差不在跳点上，故可用有界收敛。有限截断的误差可将上述尾界对 $|\nu|\otimes|\nu|$ 积分。**对变化的 $N$ 没有自动一致的尾界**，而且 $b_*$ 和远距积分都必须单独控制。

处理临近跳点的测度时还有一个局部工具。对固定光滑紧支 $\varphi$ 及 $0<\delta\le1$，设 $J(v)=\varphi(v)W_K(1/2-\delta v)$。以 $\widehat J(\xi)=\int J(v)e^{-i\xi v}dv$ 为约定，

$$
 |\widehat J(\xi)|\ll_\varphi(1+|\xi|)^{-1}.
$$

对乘积求导，导数打在 $\varphi$ 上用 $W_K$ 的一致上界，另一项取 Fourier 变换后由
$\delta\sum_{r\ge1}\sum_{\pm}(1+|\xi\pm\pi r\delta|)^{-2}\ll1$
控制。因此若局部缩放后的两份有限测度 $\lambda,\kappa$ 满足
$\|\lambda\|_{-s}^2=\int|\widehat\lambda(\xi)|^2(1+|\xi|)^{-2s}d\xi<\infty$
以及相应的 $\|\kappa\|_{-t}<\infty$，且 $s,t\ge0,\ s+t\le1$，则 Fourier 反演与 Cauchy 给
$$
 \left|\iint J(v+w)d\lambda(v)d\kappa(w)\right|
       \ll_\varphi\|\lambda\|_{-s}\|\kappa\|_{-t}.
$$
这允许一端含原子并取 $s>1/2$。另一端仍须有足够的局部控制。

### 一个真实单行反例

固定 $N=172$，只取 $79+93$ 这一行，权 1。$79$ 为真素，$93=3\cdot31$。令 $\theta=\log3/\log93<1/4$，因为 $3^4<93$。把 $\psi$ 取成在 $[0,\theta]$ 上为 1 的截断。此时 $g=b_*=0,\ a_*=\theta$，而

$$
 Z_r^*=2i(\pi r\theta-\sin(\pi r\theta)).
$$

对每个正奇数，虚部严格为正且大小与 $r$ 同阶。密度 $H$ 在 $(0,\theta)$ 为 1，在 $(1-\theta,1)$ 为 $-1$，中间为零。加上原子后，两边各自的有号质量都是零。同边各点距离小于 $1/2$，异边距离大于 $1/2$。故 (7) 的极限恰为零，且 $E_K=O_\theta(1/K)$。两种符号的子级数分开却各自发散。这说明纯粹的逐频同向条件不够。该例只选了一行，不能解释为整个 $N=172$ 无表示。

## 6　混合符号与双端抽样

另一种检验把特定的双合数对当作对照。这里明确改用中央窗 $N/3<n\le2N/3,\ m=N-n$，两端各自平方自由且最小素因子均大于自身的 $\sigma$ 次方。可取 $\sigma=(\log N)^{-b}$，固定 $0<b<1,\ 1<R<2$，并只在 $R\sigma<1/2$ 时使用。记 $P^+(x)$ 为最大素因子，置

$$
 J_R(x)=1_{P^+(x)>x^{1-R\sigma}},\qquad
 S_R(x)=J_R(x)-P(x),\qquad Y_R(x)=P(x)-S_R(x).
$$

在这些行上，$S_R$ 恰好标出 $x=pv$ 且 $p,v$ 为真素、$x^\sigma<v<x^{R\sigma}$ 的位置。因最大因子大于平方根，余积小于 $x^{R\sigma}<x^{2\sigma}$，装不下两只允许的素因子。

对同一批行和非负权定义 $\mathcal T(f,k)=\sum_i\sigma_i f(n_i)k(m_i)$。展开 $J_R=P+S_R$，逐行即有

$$
 \frac{\mathcal T(Y_R,J_R)+\mathcal T(J_R,Y_R)}2
       =\mathcal T(P,P)-\mathcal T(S_R,S_R).                   \tag{8}
$$

这个对称式不需假设半开窗口换轴不变。左边严格为正即可推出该窗内有双素。它比 $\mathcal T(P,P)>0$ 更强。把 (1) 的两列换为 $\sqrt{\sigma_i}Y_R(n_i)$ 与 $\sqrt{\sigma_i}J_R(m_i)$ 及另一种换序，就能读出左边。半频只观察左端真素行，(8) 还涉及双半素格。

**形状表中的自由度。** 以 $P,S,O$ 为互斥的三个抽象类别，分别代表真素、上述半素及其余形状。下列对称质量表各行和相同，整个 $P$ 行也固定，

$$
 \frac13\begin{pmatrix}
 0&1/2&1/2\\
 1/2&t&1/2-t\\
 1/2&1/2-t&t
 \end{pmatrix},\qquad 0\le t\le1/2 .
$$

直接求和可见两边际都是均匀分布，(8) 却为 $-t/3$。在每类内另固定条件形状分布，两轴按类独立填充，则所有仅观察 $P$ 行的形状读数仍完全相同。这是边际与单行资料的辨识限制。表中没有逐个整数相加为 $N$ 的约束，不能当作整数反例。

**独立角色的方差。** 在上述中央窗再要求各端为奇数，或取 $N$ 大到 $(N/3)^\sigma>2$。对第 2 节的列 $A(\chi)=(A_x(\chi))_x$，坐标遍及奇平方自由 $3\le x\le X$。用坐标向量 $e_x$ 定义

$$
 s_x=\sum_{\substack{v\mid x,\ v\ {\rm prime}\\x^\sigma<v<x^{R\sigma}}}e_{x/v},
 \qquad K=\sum_i\sigma_i(e_{n_i}e_{m_i}^{\top}-s_{n_i}s_{m_i}^{\top}).
$$

因为 $\mathbb E A_x=P(x)$，所以 $\mathbb E s_x^\top A=S_R(x)$。这里允许预先列出短素因子。令 $\mu_A=\mathbb E A,\ C_A=\mathbb E[(A-\mu_A)(A-\mu_A)^\top]$，取两组相互独立的角色样本，大小分别为 $r,s$，各组内独立有放回，样本均值为 $U,V$。则 $U^\top K V$ 的期望恰为 (8)，且

$$
 \operatorname{Var}(U^\top K V)=
 \frac{\mu_A^\top K^\top C_A K\mu_A}{r}
 +\frac{\mu_A^\top K C_A K^\top\mu_A}{s}
 +\frac{\operatorname{tr}(C_A K C_A K^\top)}{rs}.             \tag{9}
$$

将两列拆成均值和中心部分。两个线性项与一个双线性项两两正交，按独立性计算二阶矩即得。若直接复用同一组 $U=V$，期望会多 $\operatorname{tr}(KC_A)/r$。这与 (2) 的单角色复乘积构造不同。

若有多种无偏读数及其正定协方差矩阵 $\Sigma$，最小方差线性组合的系数是
$\Sigma^{-1}\mathbf1/(\mathbf1^\top\Sigma^{-1}\mathbf1)$，由带约束 $\mathbf1^\top c=1$ 的二次型最小化得到。**最优方差只降低取样误差，不能把未知的算术期望变成正下界。**

## 7　可复算的五行检验

选 $N=174$，所有权为 1，取五行。它们满足第 2 节的交叉格条件。

| 块 | $n$ | $m$ | $P(n)$ | $P(m)$ |
|---|---:|---:|---:|---:|
| $A$ | 71 | 103 | 1 | 1 |
| $A$ | 79 | 95 | 1 | 0 |
| $A$ | 77 | 97 | 0 | 1 |
| $B_0$ | 85 | 89 | 0 | 1 |
| $C$ | 83 | 91 | 1 | 0 |

有 $a=b=2,\ u=v=h=1$。式 (3) 给 $\operatorname{tr}T^3=6$，式 (4) 给 $1/3$，式 (5) 给方差 1。下面的 Python 3 程序只用标准库。它先用素数幂乘积逐格检查 (2) 的支持与排列数，再穷举含对角在内的 $2^{15}$ 种对称符号矩阵，最后计算第 5 节反例的截断值。

~~~python
from itertools import product
from math import isqrt, log, pi, sin

def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))

N = 174
n = [71, 79, 77, 85, 83]
m = [N - i for i in n]
F, G = list(map(prime, n)), list(map(prime, m))
powers = set()
for p in range(3, N + 1, 2):
    if prime(p):
        y = p
        while y <= N:
            powers.add(y)
            y *= p
for x in n:
    for y in m:
        pairs = sum(x*y % p == 0 and x*y//p in powers for p in powers)
        assert pairs == 2 * prime(x) * prime(y)

d = len(n)
I = range(d)
T = [[0] * d for _ in I]
for left, right in [(range(3), [3]), ([4], [3]), ([4], range(3))]:
    for i in left:
        for j in right:
            T[i][j] = T[j][i] = int(F[i] and G[j])
edges = [(i, j) for i in I for j in I if i < j and T[i][j]]
tr3 = sum(T[i][j] * T[j][k] * T[k][i] for i, j, k in product(I, repeat=3))
assert tr3 == 6 and len(edges) == 5

positions = [(i, j) for i in I for j in I if i <= j]
Xi = [[0] * d for _ in I]
count = total = squares = 0
for signs in product((-1, 1), repeat=len(positions)):
    for (i, j), bit in zip(positions, signs):
        Xi[i][j] = Xi[j][i] = bit
    # value = d * (Q_W - 1)
    value = sum(Xi[i][k] * Xi[j][k] for i, j in edges for k in I)
    count += 1
    total += value
    squares += value**2
assert total == 0 and squares == count * d**2
print(tr3, count, 1 + total / (count*d), squares / (count*d*d))

theta = log(3) / log(93)
for K in (101, 1001, 10001):
    E = 4/pi**3 * sum((-1)**((r-1)//2) *
        (2*(pi*r*theta - sin(pi*r*theta)))**2 / r**3
        for r in range(1, K+1, 2))
    print(K, format(E, ".8g"))
~~~

输出如下。前四个数依次为三次迹、枚举次数、均值和方差。其余各行为截断高度和交错平方和，极限由第 5 节的支撑论证确定。

~~~text
6 32768 1.0 1.0
101 0.0014267589
1001 0.00014907878
10001 1.4952851e-05
~~~

## 8　怎样判断后续估计是否足够

1. **窗口与量词。** 固定 $N$ 后再平均辅助变量。若要覆盖全部偶数，还须给出有效起点、此前全段验证以及任何删行或例外的处理。$4=2+2$ 不在奇数角色的范围内。
2. **符号与误差。** 用 (1) 时，实测的两端特征值之和要超过误差预算。用 (3) 时，须控制 $u,v$ 和三次迹的绝对误差。用 (7) 时，须同时保留交错符号、端点校正、远距积分和截断误差。
3. **尚缺的算术输入。** 例如，若对每个充分大偶数，在第 6 节的同一批真实整数上证明 (8) 左端严格为正，就得到该范围的双素表示。这里给出的方差、谱恒等式和形状表均未给出这条逐偶下界。

