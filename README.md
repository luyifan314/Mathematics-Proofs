<a name="index"></a>

# Mathematics Proofs · 数学研究手稿

[**Yifan Lu · 鲁益凡**](https://github.com/luyifan314)  /  [Research homepage](https://luyifan314.github.io/Mathematics-Proofs/)  /  [中文主页](https://luyifan314.github.io/Mathematics-Proofs/zh.html)

## 研究目录 · Research index

| 研究问题 · Topic | 主要结果 · Result | 论文与复核 · Files |
|---|---|---|
| [Ramsey–Turán 密度](#ramsey) · K3 vs K2s | K6 精确式，K4–K13 密度，K14–K18 上下界 | [按团阶查](Ramsey-Turan-K3-K2s/README.md#orders) · [证书](Ramsey-Turan-K3-K2s/VERIFY.md) |
| [Graph40 G05](#g05) · Kim–Kim–Liu | K6 反例原稿，二次项系数 $161/80$ | [中文](Ramsey-Turan-K3-K6-Kim-Kim-Liu-Counterexample/Kim-Kim-Liu-Conjecture-Ramsey-Turan-K3-K6-ZH.pdf) · [English](Ramsey-Turan-K3-K6-Kim-Kim-Liu-Counterexample/Kim-Kim-Liu-Conjecture-Ramsey-Turan-K3-K6-EN.pdf) |
| [莫比乌斯纸带](#mobius) · Möbius bands | 三次半扭转，长宽比下界 $2.0001$ | [证明](Mobius_3_Bounds_20001/README.md) · [核验](Mobius_3_Bounds_20001/verify_all.sh) |
| [Erdős #478](#erdos478) · Factorial residues | 模素数的阶乘值，指数 $24/43$ | [中文 PDF](Erdos478_24_43/Erdos478_24_43.pdf) · [代码](Erdos478_24_43/verify.py) |
| [无和数列](#sum-free) · Sum-free sequences | 增长上界的级数判据与临界反例 | [中文](Sum_free_sequences_ZH_EN/Growth_ZH.pdf) · [English](Sum_free_sequences_ZH_EN/Growth_EN.pdf) · [TeX](Sum_free_sequences_ZH_EN/source/) |

点击课题名跳转，展开各节查看证明摘要与历史版本。Select a topic for its papers, source files and verification records.

<a name="ramsey"></a>
<a name="research-project--三角形与团的-ramseyturán-密度"></a>

## 图论 · Ramsey–Turán densities

**三角形与团的 Ramsey–Turán 密度** · Yifan Lu and ChatGPT · 2026-12-29

[专题目录](Ramsey-Turan-K3-K2s/) · [中文网页](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/zh.html) · [English overview](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/) · [TeX 源码](Ramsey-Turan-K3-K2s/README.md#papers) · [计算档案 ZIP](https://luyifan314.github.io/Mathematics-Proofs/Ramsey-Turan-K3-K2s/RT-Certificates.zip) · [BibTeX](Ramsey-Turan-K3-K2s/references.bib)

| 查找内容 · Question | 中文 PDF | English PDF |
|---|---|---|
| K6 固定正独立比的精确公式 · Fixed independence ratio | [六团精确式](Ramsey-Turan-K3-K2s/RT-K6-Fixed-ZH.pdf) | [Fixed ratio](Ramsey-Turan-K3-K2s/RT-K6-Fixed-EN.pdf) |
| K8–K12 精确值与一般有限公式 · Finite templates | [第一篇](Ramsey-Turan-K3-K2s/RT-I-ZH.pdf) | [Part I](Ramsey-Turan-K3-K2s/RT-I-EN.pdf) |
| K13 精确值，K14、K16 构造与上界 · Larger cliques | [第二篇](Ramsey-Turan-K3-K2s/RT-II-ZH.pdf) | [Part II](Ramsey-Turan-K3-K2s/RT-II-EN.pdf) |

**K14 和 K16 的一般精确值仍待确定。** [K14 剩余参数](Ramsey-Turan-K3-K2s/remaining.tsv) · [K16 五对构造](Ramsey-Turan-K3-K2s/K16.py) · [复核指南](Ramsey-Turan-K3-K2s/VERIFY.md)

<details>
<summary>主要结果与两种极限 · Results and limiting regimes</summary>

The [fixed-ratio paper](Ramsey-Turan-K3-K2s/RT-K6-Fixed-EN.pdf) closes the cubic gap in the original G05 manuscript below. For every sufficiently small fixed $\delta>0$ it gives $\rho(3,6;\delta)=5/12+\delta/2+(161/80)\delta^2$. [Part I](Ramsey-Turan-K3-K2s/RT-I-EN.pdf) and [Part II](Ramsey-Turan-K3-K2s/RT-II-EN.pdf) study the limit as $\delta$ tends to zero. The results include $\rho(3,8)=25/56$, $\rho(3,12)=26/55$ and $\rho(3,13)=21/44$.

[六团精确公式](Ramsey-Turan-K3-K2s/RT-K6-Fixed-ZH.pdf) 消去了下界的三阶损失。[第一篇](Ramsey-Turan-K3-K2s/RT-I-ZH.pdf) 给出有限算法和四个反例。[第二篇](Ramsey-Turan-K3-K2s/RT-II-ZH.pdf) 推进到十三团精确值，得到 $67/140\le\rho(3,14)\le176/367$ 和 $83/172\le\rho(3,16)\le309/638$。两阶的精确值仍待确定。部分上界依赖计算，详见[核验说明](Ramsey-Turan-K3-K2s/VERIFY.md)与[完整计算档案](Ramsey-Turan-K3-K2s/RT-Certificates.zip)。

</details>

<a name="g05"></a>
<a name="1-the-ramseyturán-density-of-k₃-k₆-and-a-counterexample-to-the-kimkimliu-conjecture"></a>

### Graph40 G05 · Kim–Kim–Liu 猜想的反例

**Graph40 G05** · Yifan Lu and ChatGPT · 29 December 2026 · Preprint

[English PDF · 9 pp.](Ramsey-Turan-K3-K6-Kim-Kim-Liu-Counterexample/Kim-Kim-Liu-Conjecture-Ramsey-Turan-K3-K6-EN.pdf) · [中文全文 · 9 页](Ramsey-Turan-K3-K6-Kim-Kim-Liu-Counterexample/Kim-Kim-Liu-Conjecture-Ramsey-Turan-K3-K6-ZH.pdf) · [Earlier Chinese note · 7 页](Graph40-G05.pdf) · [Project](Ramsey-Turan-K3-K6-Kim-Kim-Liu-Counterexample/)

G05 确定了二次项系数 $161/80$。[后续六团论文](Ramsey-Turan-K3-K2s/README.md#fixed) 消去了三阶误差，给出充分小的固定正 $\delta$ 下的精确等式。

<details>
<summary>原稿结论与适用范围 · Original statement and hypotheses</summary>

**The Ramsey–Turán density of (K₃, K₆) and a counterexample to the Kim–Kim–Liu conjecture**

Let $M(n,\delta)$ be the largest number of edges in an $n$-vertex graph with independence number at most $\delta n$ that admits a colouring with no red triangle and no blue $K_6$. Write $\rho_-$ and $\rho_+$ for the lower and upper limits of $M(n,\delta)/n^2$ as $n$ tends to infinity. The manuscript obtains

$$
\rho_{\pm}(\delta)=\frac{5}{12}+\frac{\delta}{2}+\frac{161}{80}\delta^2+O(\delta^3)
\qquad (\delta\downarrow0).
$$

The coefficient $161/80=2.0125$ exceeds the value $2$ conjectured by [Kim, Kim and Liu, §8.1](https://arxiv.org/abs/1803.04721). The construction in §§2–3 gives the counterexample on its own. The upper bound in §§4–5 uses the stability lemma of [Hu and Lin, arXiv:2409.04042v3](https://arxiv.org/abs/2409.04042v3).

**（K₃，K₆）的 Ramsey–Turán 密度与 Kim–Kim–Liu 猜想的一个反例**  
第六部中的加权构造将二次项系数提高到 $161/80$。取任意固定的 $0<\delta\leq 1/64000$ 和 $\varepsilon=\delta^2/320$，对所有充分大的 $n$ 都能构造反例。对充分小的固定 $\delta$，稿中给出的上下界仍相差 $400\delta^3$。

</details>

[返回目录 ↑](#index)

<a name="mobius"></a>
<a name="2-paper-möbius-bands-with-three-half-twists"></a>

## 几何 · Paper Möbius bands with three half-twists

**三次半扭转莫比乌斯纸带的长宽比** · 2026-12-29 · [当前研究笔记](Mobius_3_Bounds_20001/) · [版本与阅读顺序](Mobius_3_Bounds_20001/README.md)

$$
2.0001 \leq \lambda_3 < 2.783721477645458196.
$$

| Material · 材料 | Proof & data · 论证与数据 |
|---|---|
| Lower bound · 下界 | [Peak estimates](Mobius_3_Bounds_20001/lower/peaks.md) · [Topology](Mobius_3_Bounds_20001/lower/topology.md) · [Verification guide](Mobius_3_Bounds_20001/lower/verification.md) · [C++](Mobius_3_Bounds_20001/lower/verify.cpp) |
| Upper bound · 上界 | [Construction](Mobius_3_Bounds_20001/upper/upper.md) · [Search](Mobius_3_Bounds_20001/upper/search/) · [Parameters](Mobius_3_Bounds_20001/upper/parameters.csv.xz) · [C++](Mobius_3_Bounds_20001/upper/verify.cpp) |
| Reproduction · 复核 | [Run both checks](Mobius_3_Bounds_20001/verify_all.sh) · [Lower log](Mobius_3_Bounds_20001/lower/check_output.txt) · [Upper log](Mobius_3_Bounds_20001/upper/check_output.txt) |

<details>
<summary>下确界的定义与证明思路 · Definitions and proof outline</summary>

Let $\lambda_3$ denote the infimum of the length-to-width ratio for smoothly and isometrically embedded flat Möbius bands with an unknotted centreline $C$, boundary $K$ and $|\mathrm{lk}(C,K)|=3$.

The lower-bound argument uses two peak heights and interval subdivision. The upper bound uses a finite construction with 647,221 creases, followed by smoothing and trimming. The precise infimum remains open in these notes.

每条符合条件的纸带均满足 $L/W>2.0001$。取下确界后，左端保留等号。最新结果分布在说明文档、几何与拓扑论证和核验材料中。阅读下界时请先参照[版本说明和阅读顺序](Mobius_3_Bounds_20001/README.md)。

</details>

<details>
<summary>早期论文与构造代码 · Earlier papers and code</summary>

- [三次半扭转的纸带，长宽比必须大于 7/4](Mobius_3_Half_Twists/Mobius_7-4.pdf) · 3 pp. · Geometric lower bound
- [三次半扭转纸带的一个构造上界](Mobius_3_Half_Twists/Mobius_Upper_Bound.pdf) · 6 pp. · 299 creases, $\lambda_3<2.784484238$ · [Source](Mobius_3_Half_Twists/source/) · [Python checks](Mobius_3_Half_Twists/verification/)
- [三次半扭转莫比乌斯纸带的长宽比下界](Mobius_3_Bounds_20001/lower/base/Mobius_1905.pdf) · 9 pp. · Earlier geometric framework with the bound $1.905$

</details>

[返回目录 ↑](#index)

<a name="erdos478"></a>
<a name="3-distinct-factorial-residues-modulo-a-prime"></a>

## 数论 · Distinct factorial residues modulo a prime

**Erdős problem #478** · 模素数的不同阶乘值个数 · 28 December 2026

| Manuscript · 稿件 | PDF | Source | Checks |
|---|---|---|---|
| 当前稿 · [四点计数与三元组筛选](Erdos478_24_43/) · $24/43$ | [13 页](Erdos478_24_43/Erdos478_24_43.pdf) | [TeX](Erdos478_24_43/Erdos478_24_43.tex) | [Python](Erdos478_24_43/verify.py) · [Log](Erdos478_24_43/verification.txt) |
| 早期稿 · [共用标号的三步游走与 102/185 下界](Erdos478_102_185/) | [7 页](Erdos478_102_185/Erdos478_102_185.pdf) | [TeX](Erdos478_102_185/Erdos478_102_185.tex) | [Python](Erdos478_102_185/verify.py) · [Log](Erdos478_102_185/verification.txt) |

两稿均给出下界，原问题所问的渐近公式仍未由这两稿解决。

<details>
<summary>区间估计与两稿比较 · Interval bound and comparison</summary>

For an interval $I\subseteq\lbrace 1,\ldots,p-1\rbrace$ of length $L$ and a prime $p$, put $A(I)=\lbrace n!\bmod p:n\in I\rbrace$. The four-point counting argument gives the uniform estimate

$$
|A(I)|\gg\min\left\lbrace L^{14/25},(pL^{42})^{1/77},(pL^{23})^{1/43}\right\rbrace\gg L^{24/43}.
$$

For the full interval the exponent improves from $102/185$ to $24/43$ with no logarithmic loss. The asymptotic formula $|A(\lbrace 1,\ldots,p-1\rbrace)|\sim (1-e^{-1})p$ asked for in [Erdős problem #478](https://www.erdosproblems.com/478) is beyond these bounds.

两份独立稿件分别使用共用标号的三步游走和四点计数。后一稿结合三元组筛选，改善了全区间的幂次下界。附录另讨论六个阶乘的乘积表示。

</details>

[返回目录 ↑](#index)

<a name="sum-free"></a>
<a name="4-growth-bounds-for-sum-free-sequences-and-a-sharp-series-criterion"></a>

## 组合 · Sum-free sequences

**无和数列的增长上界与级数判据的精确适用范围** · Yifan Lu (鲁益凡) and ChatGPT · 26 December 2026 · Preprint

[English PDF · 20 pp.](Sum_free_sequences_ZH_EN/Growth_EN.pdf) · [中文全文 · 20 页](Sum_free_sequences_ZH_EN/Growth_ZH.pdf) · [TeX sources](Sum_free_sequences_ZH_EN/source/) · [Reader’s guide](Sum_free_sequences_ZH_EN/README.txt)

两版页码对应。定理 A–C 见第 1–2 页，临界反例见第 8–10 节，迭代对数与最小增长量级见第 11–12 节。

<details>
<summary>级数判据及临界条件 · Criterion and endpoint</summary>

**Growth bounds for sum-free sequences and a sharp series criterion**

Here a sum-free sequence is a strictly increasing sequence of positive integers in which no term is the sum of two or more distinct earlier terms. For nondecreasing $F\geq 1$ with $F(t)=o(t^{\sqrt{2}-1})$, the manuscript proves

$$
\exists\ (a_n)\text{ sum-free with }a_n=O(n^2 F(n))
\quad\Longleftrightarrow\quad
\sum_{n=1}^{\infty}\frac{1}{nF(n)}<\infty.
$$

A continuous example at the big-O endpoint shows why the strict growth condition matters. The manuscript also treats iterated logarithms and the absence of a least growth order.

这里的“无和”要求每个下标在同一个和中至多使用一次。当小 $o$ 放宽为大 $O$ 时，文中构造了级数发散而增长上界仍能实现的临界反例。中英文版的定理、公式和章节起始页一一对应。

</details>

[返回目录 ↑](#index)

---

引用请以相应稿件的标题、署名和版本为准。提交勘误时请附文件名、页码及公式编号。  
These are research manuscripts and working materials. For citations, use the title, byline and version of the document consulted. To report a correction, please include the filename, page and equation number in a [GitHub issue](https://github.com/luyifan314/Mathematics-Proofs/issues).
