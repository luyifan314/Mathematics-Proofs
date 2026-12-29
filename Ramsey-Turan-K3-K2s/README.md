# Ramsey–Turán densities for a triangle and a clique · 三角形与团的 Ramsey–Turán 密度

**Yifan Lu and ChatGPT** · 29 December 2026 · Research preprints / 预印本

[English project page](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/) · [中文专题](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/zh.html) · [Computational certificates / 完整计算档案](RT-Certificates.zip) · [Verification / 复核步骤](VERIFY.md) · [BibTeX](references.bib)

How many edges can an $n$-vertex graph have if its independence number is at most $\delta n$ and its edges can be coloured without a red triangle or a blue $K_q$? We divide the maximum by $n^2$ and first let $n$ tend to infinity. Write $\rho(3,q;\delta)$ for this limit and $\rho(3,q)$ for its limit as $\delta\downarrow0$.

给定独立数至多为 $\delta n$ 的图，要求存在一种边染色，使得既无红三角形又无蓝 $K_q$。最大边数一律除以 $n^2$。固定 $\delta$ 先令 $n\to\infty$，得到 $\rho(3,q;\delta)$。再令 $\delta\downarrow0$，得到下表中的 $\rho(3,q)$。三篇论文均为研究预印本，部分上界依赖计算机辅助证明，尚未经独立同行评审。

## Manuscripts · 中英预印本

| Paper / 论文 | English | 中文 |
|---|---|---|
| Fixed independence ratio · 六团的精确公式与偶团构造 | [PDF](RT-K6-Fixed-EN.pdf) · [TeX](RT-K6-Fixed-EN.tex) | [PDF](RT-K6-Fixed-ZH.pdf) · [TeX](RT-K6-Fixed-ZH.tex) |
| I. Finite templates and orders through twelve · 有限模板与十二阶以内的精确值 | [PDF](RT-I-EN.pdf) · [TeX](RT-I-EN.tex) | [PDF](RT-I-ZH.pdf) · [TeX](RT-I-ZH.tex) |
| II. From order thirteen to a five-pair construction · 从十三团到十六团的五对构造 | [PDF](RT-II-EN.pdf) · [TeX](RT-II-EN.tex) | [PDF](RT-II-ZH.pdf) · [TeX](RT-II-ZH.tex) |

### Fixed positive independence ratio · 固定正独立比

For all sufficiently small fixed $\delta>0$ the first paper obtains the equality

$$
\rho(3,6;\delta)=\frac5{12}+\frac{\delta}{2}+\frac{161}{80}\delta^2.
$$

The marked construction attains the lower bound for $0<\delta\le10/597$. The matching upper bound uses the [Hu–Lin stability lemma](https://arxiv.org/abs/2409.04042v3) for sufficiently small $\delta$. No explicit interval for equality follows from that lemma here.

[原 G05 预印本](../Ramsey-Turan-K3-K6-Kim-Kim-Liu-Counterexample/) 给出二次项系数 $161/80$，上下界还相差 $400\delta^3$。新稿用带标记的无三角形构造消去下界中的三阶损失。**等式适用于充分小的固定正 $\delta$，显式区间 $0<\delta\le10/597$ 只用于下界。** 一般偶团有两类构造，例如

$$
\rho(3,10;\delta)\ge\frac{13}{28}+\frac{\delta}{2}+\frac{143}{50}\delta^2
\qquad(0<\delta\le5/1526).
$$

### Vanishing independence ratio · 零独立比极限

| $q$ | $\rho(3,q)$ | Status and evidence / 结论与依据 |
|---:|:---:|---|
| 4, 5 | $1/3,\ 2/5$ | Small cases / [有限公式复算](formula.py) |
| 6, 7 | $5/12,\ 7/16$ | [Hu and Lin](https://arxiv.org/abs/2212.07234) |
| 8 | $25/56$ | I · twelve-vertex construction / 十二点反例，超出猜想 $1/504$ |
| 9, 10 | $6/13,\ 13/28$ | I · core enumeration / 核心枚举 |
| 11, 12 | $8/17,\ 26/55$ | I · transversal search / 横截集搜索，十二团超出猜想 $1/1980$ |
| 13 | $21/44$ | II · computer-assisted equality / 计算辅助精确值 |
| 14 | $[67/140,\ 176/367]$ | II · exact under the blue-mark matching restriction / 全蓝标匹配类内下界取等 |
| 15 | $[13/27,\ 29/60]$ | II · corollary / 递推推论 |
| 16 | $[83/172,\ 309/638]$ | II · [32 vertices, five pairs / 三十二点五对构造](K16.py) |
| 17 | $[17/35,\ 19/39]$ | II · corollary / 递推推论 |
| 18 | $[35/72,\ 1207/2474]$ | I, II · maximum-core obstruction and recurrence / 最大核心障碍与递推 |

[Kim, Kim and Liu, Conjecture 8.1](https://arxiv.org/abs/1803.04721) predicts $D_{2s}=R(3,s)$, where $D_q=(1-2\rho(3,q))^{-1}$. The constructions at $s=4,6,7,8$ exceed that prediction. For $K_{16}$ the five-pair construction improves the four-pair value $41/85$ by $3/14620$. The exact values at orders fourteen and sixteen remain open in this work.

对一般 $q$，第一篇用树与奇圈给出逐阶可终止的精确算法，并给出[容斥多项式版本](polynomial.py)。第二篇证明对 $s\ge5$ 有

$$
1+D_{2s-1}\le D_{2s}\le D_{2s-2}+s+\frac13.
$$

这尚未给出任意 $s$ 的简化闭式。十四团的 [64 个剩余参数三元组](remaining.tsv) 是松弛上界留下的候选，每个可能对应多张图或无图。十六团的最大核心分支共 477,142 类，其中 442,681 类已经直接检验。结合边数排除，该分支至多还有 32,178 类，较小核心另需处理。

## Reproducibility · 可复核性

[Verification guide](VERIFY.md) · [SHA-256](SHA256SUMS) · [Coefficient checks](fixed_coefficients.py) · [Marked types](fixed_types.py) · [Four-pair constructions](packing.py) · [Block check](K16_blocks.py)

The archive contains the earlier manuscripts, source code, exact multipliers, graph data and logs. Large intermediate lists are reproducible from the supplied generators. Short checks cover selected finite claims and saved counts. The full proof also requires the analytic reductions and the longer searches described in the guide. The English and Chinese editions organise the same results differently, so use the paper titles and section headings when comparing them.

完整档案按证明依赖关系保留此前稿件、原始程序、整数乘子、邻域掩码和日志。早期进度说明以本页更新为准。论文源文件可用 XeLaTeX 连续编译两次。欢迎通过 [Issues](https://github.com/luyifan314/Mathematics-Proofs/issues) 提交勘误，请附论文语言版本、章节及可复现步骤。
