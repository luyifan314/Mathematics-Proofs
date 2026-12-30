<a name="top"></a>

# Ramsey–Turán densities for a triangle and a clique · 三角形与团的 Ramsey–Turán 密度

**Yifan Lu and ChatGPT** · 29 December 2026 · Research preprints / 预印本

[仓库总目录](../README.md) · [中文专题](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/zh.html) · [English site](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/) · [下载计算档案 ZIP](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-Certificates.zip) · [BibTeX](references.bib)

[论文与源码](#papers)　[按团阶查 K4–K18](#orders)　[固定独立比](#fixed)　[一般阶数](#general)　[程序与证书](#checks)

<a name="papers"></a>
<a name="manuscripts--中英预印本"></a>

## 论文与源码 · Papers and sources

| 研究范围 · Scope | 中文 | English |
|---|---|---|
| **K6**　固定独立比精确式与偶团构造 · Fixed ratio | [PDF · 7 页](RT-K6-Fixed-ZH.pdf) · [TeX](RT-K6-Fixed-ZH.tex) | [PDF · 8 pp.](RT-K6-Fixed-EN.pdf) · [TeX](RT-K6-Fixed-EN.tex) |
| **I**　K8–K12 的精确值及有限公式 · Finite templates | [PDF · 13 页](RT-I-ZH.pdf) · [TeX](RT-I-ZH.tex) | [PDF · 15 pp.](RT-I-EN.pdf) · [TeX](RT-I-EN.tex) |
| **II**　K13 精确值、K14–K18 的界与递推 · Larger cliques | [PDF · 10 页](RT-II-ZH.pdf) · [TeX](RT-II-ZH.tex) | [PDF · 13 pp.](RT-II-EN.pdf) · [TeX](RT-II-EN.tex) |

要查二次项系数 $161/80$ 的来源，请读 [Graph40 G05 原稿](../Ramsey-Turan-K3-K6-Kim-Kim-Liu-Counterexample/)。要查消去三阶误差后的等式，请读 [K6 固定独立比论文](#fixed)。

<a name="orders"></a>
<a name="vanishing-independence-ratio--零独立比极限"></a>

## 按团阶查 · Densities by clique order

按 **Ctrl+F** 或 **⌘F** 搜索团阶。页码链接定位到相应语言的 PDF。  
Search by clique order. Page links open the indicated section in the Chinese or English edition.

以下 $\rho(3,q)$ 先令 $n\to\infty$，再令 $\delta\downarrow0$，边数以 $n^2$ 归一化。部分上界依赖有限计算。  
All densities use $e(G)/n^2$ with vanishing independence ratio. Several upper bounds are computer-assisted.

<details>
<summary>问题定义与记号 · Problem and notation</summary>

How many edges can an $n$-vertex graph have if its independence number is at most $\delta n$ and its edges can be coloured without a red triangle or a blue $K_q$? We divide the maximum by $n^2$ and first let $n$ tend to infinity. Write $\rho(3,q;\delta)$ for this limit and $\rho(3,q)$ for its limit as $\delta\downarrow0$.

给定独立数至多为 $\delta n$ 的图，要求存在一种边染色，使得既无红三角形又无蓝 $K_q$。最大边数一律除以 $n^2$。固定 $\delta$ 先令 $n\to\infty$，得到 $\rho(3,q;\delta)$。再令 $\delta\downarrow0$，得到表中的 $\rho(3,q)$。三篇论文均为研究预印本，部分上界依赖计算机辅助证明，尚未经独立同行评审。

</details>

### 精确值 · Exact values

| 蓝团 | 密度 | 依据 · Evidence | 论文与页码 · Pages |
|---|---:|---|---|
| **K4** | 1/3 | 有限公式 · Small case | [计算程序](formula.py) |
| **K5** | 2/5 | 有限公式 · Small case | [容斥核验](polynomial.py) |
| **K6** | 5/12 | Hu–Lin · [固定正 δ](#fixed) | [原文 · Paper](https://arxiv.org/abs/2212.07234) |
| **K7** | 7/16 | Hu–Lin | [原文 · Paper](https://arxiv.org/abs/2212.07234) |
| **K8** | 25/56 | [十二点反例](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/part-i-zh.html#construction) · 12 vertices | I · [中 3](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=3) · [EN 4](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=4) |
| **K9** | 6/13 | 核心枚举 · Cores | I · [中 7](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=7) · [EN 7](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=7) |
| **K10** | 13/28 | 核心枚举 · Cores | I · [中 7](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=7) · [EN 7](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=7) |
| **K11** | 8/17 | 局部上界 · Local bounds | I · [中 8](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=8) · [EN 9](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=9) |
| **K12** | 26/55 | 横截集检验 · Transversals | I · [中 10](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=10) · [EN 12](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=12) |
| **K13** | 21/44 | 上界收尾 · Final bound | II · [中 5](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=5) · [EN 7](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=7) |

K8、K12 分别超出 [Kim–Kim–Liu 猜想 8.1](https://arxiv.org/abs/1803.04721) 的预测 $1/504$、$1/1980$。K8 的上界见第一篇 [中 7](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=7) · [EN 7](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=7)，K12 的二十一点构造见 [中 4](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=4) · [EN 4](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=4)。

### 上下界 · Lower and upper bounds

| 蓝团 | [下界, 上界] | 依据 · Evidence | 上界页码 · Pages |
|---|---|---|---|
| **K14** | [67/140, 176/367] | [64 组剩余参数](remaining.tsv) · Triples | II · [中 8](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=8) · [EN 9](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=9) |
| **K15** | [13/27, 29/60] | 递推 · Corollary | II · [中 9](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=9) · [EN 13](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=13) |
| **K16** | [83/172, 309/638] | [五对构造](K16.py) · Five pairs | II · [中 7](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=7) · [EN 11](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=11) |
| **K17** | [17/35, 19/39] | 递推 · Corollary | II · [中 9](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=9) · [EN 13](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=13) |
| **K18** | [35/72, 1207/2474] | 递推 · Corollary | II · [中 9](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=9) · [EN 13](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=13) |

- **K14**　全蓝标且半权边组成匹配时，$67/140$ 取等，见第二篇 [中 4](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=4) · [EN 6](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=6)。[剩余 64 行](remaining.tsv) 记录参数三元组，每行可能对应多张图或无图。
- **K16**　第二篇 [中 1](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=1) · [EN 1](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=1) 的三十二点构造把第一篇的下界 $41/85$ 提高到 $83/172$。最大核心分支共 477,142 类，已直接检验 442,681 类。结合边数排除，该分支至多还余 32,178 类，较小核心另需处理。
- **K18**　第一篇 [中 6](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=6) · [EN 13](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=13) 讨论最大核心的障碍，第二篇给出上表区间。

The exact values for K14 and K16 remain open in this work. The K14 lower bound is sharp for all-blue marks with a half-weight matching. The 64 rows describe parameter triples. The K16 five-pair construction improves the four-pair bound by $3/14620$.

[返回目录 ↑](#top)

<a name="fixed"></a>
<a name="fixed-positive-independence-ratio--固定正独立比"></a>

## 固定正独立比 · Fixed positive independence ratio

**K6 精确式**　定理 2 [中 1](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-K6-Fixed-ZH.pdf#page=1) · [EN 1](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-K6-Fixed-EN.pdf#page=1) · 上界证明 [中 4](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-K6-Fixed-ZH.pdf#page=4) · [EN 4](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-K6-Fixed-EN.pdf#page=4) · [系数核验](fixed_coefficients.py)

对充分小的固定 $\delta>0$，六团密度满足以下等式。  
For all sufficiently small fixed $\delta>0$ the first paper obtains the equality

$$
\rho(3,6;\delta)=\frac5{12}+\frac{\delta}{2}+\frac{161}{80}\delta^2.
$$

**$0<\delta\le10/597$ 只保证下界。** G05 中的上下界相差 $400\delta^3$，带标记的新构造消去了这一差距。

The marked construction attains the lower bound for $0<\delta\le10/597$. The matching upper bound uses the [Hu–Lin stability lemma](https://arxiv.org/abs/2409.04042v3) for sufficiently small $\delta$. No explicit interval for equality follows from that lemma here.

**K10 下界 · Lower bound**　十三点循环图的应用见固定独立比论文 [中 6](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-K6-Fixed-ZH.pdf#page=6) · [EN 6](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-K6-Fixed-EN.pdf#page=6)。

$$
\rho(3,10;\delta)\ge\frac{13}{28}+\frac{\delta}{2}+\frac{143}{50}\delta^2
\qquad(0<\delta\le5/1526).
$$

<a name="general"></a>

## 一般阶数 · General clique orders

[Kim, Kim and Liu, Conjecture 8.1](https://arxiv.org/abs/1803.04721) predicts $D_{2s}=R(3,s)$, where $D_q=(1-2\rho(3,q))^{-1}$. The constructions at $s=4,6,7,8$ exceed that prediction.

对一般 $q$，第一篇用树与奇圈给出逐阶可终止的精确算法，并给出[容斥多项式版本](polynomial.py)。第二篇证明对 $s\ge5$ 有

$$
1+D_{2s-1}\le D_{2s}\le D_{2s-2}+s+\frac13.
$$

第一篇的有限算法见 [中 2](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=2) · [EN 2](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=2)，容斥公式见 [中 11](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-ZH.pdf#page=11) · [EN 13](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-I-EN.pdf#page=13)。第二篇的递推证明见 [中 9](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-ZH.pdf#page=9) · [EN 12](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-II-EN.pdf#page=12)。一般 $s$ 的简化通式仍待确定。  
Part I gives a terminating computation for each order. Part II bounds successive increments. A simplified formula for all $s$ remains open here.

<a name="checks"></a>
<a name="reproducibility--可复核性"></a>

## 程序与证书 · Verification

[复核指南 · Verification guide](VERIFY.md) · [计算档案 · ZIP](RT-Certificates.zip) · [SHA-256](SHA256SUMS) · [引用说明](CITATION.md) · [BibTeX](references.bib)

| 核对对象 · What to check | 程序或数据 · Files |
|---|---|
| 固定正独立比 · Coefficients and types | [系数恒等式](fixed_coefficients.py) · [标记图](fixed_types.py) |
| K8、K12、K14、K16 · Four-pair constructions | [四对拆点](packing.py) |
| K14 · Remaining cases | [剩余参数表](remaining.tsv) |
| K16 · Five-pair construction | [全图检查](K16.py) · [分块重建](K16_blocks.py) |
| 一般阶数 · Finite formula | [直接枚举](formula.py) · [容斥多项式](polynomial.py) |

<details>
<summary>档案内容、复核范围与编译 · Archive, scope and compilation</summary>

The archive contains the earlier manuscripts, source code, exact multipliers, graph data and logs. Large intermediate lists are reproducible from the supplied generators. Short checks cover selected finite claims and saved counts. The full proof also requires the analytic reductions and the longer searches described in the guide. The English and Chinese editions organise the same results differently, so use the paper titles and section headings when comparing them.

完整档案按证明依赖关系保留此前稿件、原始程序、整数乘子、邻域掩码和日志。早期进度说明以本页更新为准。论文源文件可用 XeLaTeX 连续编译两次。欢迎通过 [Issues](https://github.com/luyifan314/Mathematics-Proofs/issues) 提交勘误，请附论文语言版本、章节及可复现步骤。

</details>

研究预印本，尚未经独立同行评审。Research preprints awaiting independent peer review.  
[返回目录 ↑](#top) · [仓库首页 · Repository](../README.md) · [勘误 · Issues](https://github.com/luyifan314/Mathematics-Proofs/issues)
