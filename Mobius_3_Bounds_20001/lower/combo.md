# 对角线组合判据的核查

沿用原来梯形 $ABDE$ 的记号，令 $d=|BD|$，$n=|AD|$，$m=h+u$，$\Delta=m^2-d^2$，$\delta=1+u^2-n^2$。程序中的整数参数 `n` 是分段数，下文另记为 $N$。令 $Q,R$ 是同一母线在 $AE,BD$ 弧上的两端，$p,s$ 分别为自 $A,B$ 起的弧长。取 $f=s/m$，$g=m-s$，$z=p/(p+g)$，$\ell=|QR|=\sqrt{1+(p+g-u)^2}$。用 $P$ 表示这条母线与纸内对角线 $AD$ 的交点。纸上及空间中同时有 $P=(1-z)Q+zR$，在纸上还有 $P=(1-z)A+zD$。记 $q_P$ 为 $P$ 到 $AD$ 朝 $B$ 方向的有向投影高度。只需处理对角线内点，两端高度为零。$D(X,Y)$ 表示纸上距离平方减空间距离平方，既非负，又沿直母线仿射。

## 两端球与第一项修正

写 $\bar R=(1-f)B+fD$，$U=R-\bar R$，$r^2=f(1-f)\Delta$。两端球给 $|U|\le r$，所以 $R$ 到 $BD$ 朝 $A$ 的有向投影高度 $q_R$ 至少为 $-r$。令 $D_A=D(A,R)$，$\kappa=ay/d^2$，$H_A=aH/d$。因为 $xy\le a^2/4<1\le H^2$，故 $0\le\kappa\le1$。由原说明中 `ridge` 的第一式及 $2(ay-hm)=\delta-\Delta$，
$$
 D_A\ge 2H_A q_R+f\delta-\big[f-(2f-1)\kappa\big]\Delta.
$$
方括号内的系数 $C=f(1-\kappa)+(1-f)\kappa$ 非负。用下标 $+$ 表示区间上界，$-$ 表示下界。固定 $f$ 的小段 $I=[j/N,(j+1)/N]$，取
$$
 d_a=\max\left(0,\min_{f\in\partial I}
  \{ f\delta_+-C_+(f)\Delta_+-2(H_A)_+r_+\}\right),
 \qquad C_+(f)=\max_{\kappa\in[\kappa_-,\kappa_+]}\{f-(2f-1)\kappa\}.
$$
这里 $r_+$ 在整段取同一个上界。大括号内关于 $f$ 为凹函数，故端点足够，进而
$$
 \boxed{\delta-D_A\le\delta_+-d_a}. \tag{C1}
$$
取正部用到了 $D_A\ge0$。式 (C1) 只控制差值。即使纸上和空间中的参数在盒内变化，也无需声称 $D_A\ge d_a$。程序 `daAt` 以整数下界代替大括号，非负分子向下除。若分子负，向零截断后仍非正，最终取正部时安全。

由平方展开和亏损沿母线仿射，
$$
 q_P^2\le z(1-z)\delta-(1-z)D(A,P)-zD(D,P)
 \le z(1-z)(\delta_+-d_a). \tag{C2}
$$
还可用 $q_P\le (1-z)p+zg=2zg$。以上两界对包含 $f=1$ 的末段也有效。

## 第二项修正与端点检验

令 $\tau=ax/n^2$，$H_B=aH/n$，其中 $0\le\tau\le1$。对 $P$ 到 $A,D,B$ 的平方距离作线性组合，得
$$
 2H_Bq_P=[(1-z)\tau+z(1-\tau)]\delta-z\Delta+D(B,P)
 -(1-\tau)D(A,P)-\tau D(D,P).
$$
代入 $D(A,P)\ge zD_A$ 和式 (C1)，得到
$$
 2H_Bq_P\le (1-z)\tau_+\delta_+
 +z(1-\tau_-)(\delta_+-d_a)-z\Delta+D(B,P). \tag{C3}
$$
另一边，把 $P$ 到 $B,D$ 的平方距离按 $1-f,f$ 加权，可得恒等式
$$
 (1-f)D(B,P)+fD(D,P)
 =r^2-|U|^2+2(1-z)(R-Q)\cdot U .
$$
令 $V=(1-z)\ell$。右侧至多为 $\max_{0\le l\le r}(r^2-l^2+2Vl)=2Vr+[r-V]_+^2$。当 $f_+<1$ 时，
$$
 D(B,P)\le 2V\sqrt{\frac{f\Delta}{1-f}}+
 \frac{[r_+-1+z]_+^2}{1-f_+},
 \qquad
 V=\sqrt{(1-z)^2+((1-z)u-g)^2}.
$$
为保留 $-z\Delta$ 的收益，取 $F\ge\sqrt{\Delta_+f_+/(1-f_+)}$。若 $\Delta_+>0$，设 $t=\Delta/\Delta_+\in[0,1]$，由 $2\sqrt t\le1+t$ 有
$$
\begin{aligned}
 -z\Delta+2V\sqrt{\frac{f\Delta}{1-f}}
 &\le 2VF-\big[z\Delta_+t+VF(1-t)\big]\\
 &\le 2VF-\min\{z\Delta_+,(1-z)F\}.
\end{aligned}
\tag{C4}
$$
$\Delta_+=0$ 时同样成立。本版在 $\Delta_+\le 1/3$ 的盒上尝试这一类估计。实际程序采用下文的可变中心版本，减项也作了相应调整。

固定 $f$ 段后，用式 (C4) 和剩余平方项代入式 (C3)。$V$ 可用 $(u,g)$ 取区间端点的各个范数的最大值来代替。范数、负的两仿射函数最小值、正部平方都是凸函数，故所得上界关于 $z$ 凸。检验端点时的外向取整只需包住相应端点处的实数表达式，无须取整后的函数本身仍凸。

若 $q_P>q$，则由 $2zg\ge q_P$ 得 $z>q/(2g)$。另一方面，$p\le w$ 和 $p+g\le u+M$ 给出 $z\le w/(w+g)$ 及 $z\le1-g/(u+M)$，后一个长度界来自 $\ell\le D_0$。再与式 (C2) 给出的 $z$ 区间相交。若交集为空，或上界在两个端点均不超过 $2(H_B)_-q$，便可安全采用 $q$ 作为本段上界。程序在每段上仅保留已经证明的上界，最后取各段的最大值。分段数取偶数，这使 $f(1-f)$ 在每段的最大值都在端点取得。

## 扇形剖分的统一半径

程序的 `slopeFloor` 还可改进扇形剖分内点的标号。取三色的零倾角支撑，令 $\rho_A,\rho_B$ 为相应对边的共同高度上界，$Z_*$ 为两条底弧相对 $E$ 的共同高度上界。对任意投影点 $X$ 都有
$$
 d g_A^{(0)}(X)+n g_B^{(0)}(X)+a g_D^{(0)}(X)
 = a(b-Z_*)-d\rho_A-n\rho_B.
$$
这是把三个零倾角支撑的线性项直接消去所得。各颜色可以取多项支撑的最大值，因此任意点至少有一种颜色的值不低于右边除以 $a+d+n$。在右边为正时，程序将分子向下、分母向上取界，再减去一个最小长度单位，得到可用的严格正半径。该判据无需对内点预先指定颜色。

## 可变中心的联合估计

本版的 pairTest 不再要求用权重 $f$ 作中心。仍在 $f\in[f_-,f_+]$ 的一段上，取 $f_+<1$，选定 $0\le\alpha\le f_-$。令

$$
 \lambda=\frac{f-\alpha}{1-\alpha},\qquad
 C_\lambda=(1-\lambda)B+\lambda D,\qquad
 R_\lambda^2=(f-\lambda)^2m^2+\lambda(1-\lambda)\Delta.
$$

端点球给出 $|R-C_\lambda|\le R_\lambda$。定义

$$
 U=(1-z)u-g,\qquad V=|R-P|=\sqrt{(1-z)^2+U^2}.
$$

注意这里的 $U$ 是纸上有向水平差，与第一节用过的空间向量不同。纸上 $C_\lambda-P$ 的水平差为 $U-(f-\lambda)m$。展开两端距离平方即得

$$
 |P-C_\lambda|^2=V^2-2U(f-\lambda)m+R_\lambda^2
 -(1-\lambda)D(B,P)-\lambda D(D,P).
$$

左边至少为 $[V-R_\lambda]_+^2$。丢弃非负亏损 $\lambda D(D,P)$，除以 $1-\lambda$，得到

$$
 D(B,P)\le 2V F_0-2U\alpha m+
 \frac{[R_\lambda-V]_+^2}{1-\lambda},\qquad
 F_0=\frac{R_\lambda}{1-\lambda}=
 \sqrt{\alpha^2m^2+\frac{f-\alpha}{1-f}\Delta}.
 \tag{C5}
$$

令 $F$ 为把 $F_0$ 中 $m,f,\Delta$ 提到各自上端后再向上舍入的值。记 $b_-=(f_- -\alpha)/(1-f_-)$。若 $F>0$，则 $F^2-F_0^2\ge b_-(\Delta_+-\Delta)$ 且 $F+F_0\le2F$。因而

$$
 2VF_0-z\Delta
 \le2VF-\min\{z,(1-z)b_-/F\}\Delta_+ .
 \tag{C6}
$$

这里用了 $V\ge1-z$。$F=0$ 时将减项置零即可。取 $\alpha=0$ 即回到原来中心的估计，修正项采用本节式 (C6)。

在 (C5) 的最后一项中，$1-\lambda\ge1-f_+$，且可用

$$
 R_\lambda\le R_+= F(1-f_-)/(1-\alpha).
$$

若 $\alpha=0$，还可以直接取第一节的 $r_+$。因此最后一项可用 $[R_+-1+z]_+^2/(1-f_+)$ 代替。在程序中，km 和 kmlo 分别界定 $\alpha m$，factor 是 $F$，rmax 是 $R_+$，correction 是式 (C6) 中减项的下界，err2 是最后一项的上界。

将以上代入 (C3)。固定实际参数及同一个 $\alpha$，所得上界关于 $z$ 为凸函数，因为 $U$ 仿射，$V$ 是仿射向量的范数，另有仿射函数、负的仿射函数最小值和正部平方。故在 (C2) 与 $q_P>q$ 确定的 $z$ 区间上只需检查两端。程序允许在不同小段或不同目标 $q$ 使用不同的 $\alpha$，每次通过必须由同一个 $\alpha$ 同时通过两个端点。每次二分只在已证明严格超出试探上界不可能时降低上端。
