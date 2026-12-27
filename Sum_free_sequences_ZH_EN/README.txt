无和数列的增长上界与级数判据的精确适用范围
Growth bounds for sum-free sequences and a sharp series criterion
鲁益凡（Yifan Lu）  ·  ChatGPT
2026-12-26

阅读说明

Growth_ZH.pdf 是中文全文，Growth_EN.pdf 是英文全文。两版各 20 页。
两版的 12 节起始页相同，定理、引理、命题、推论和公式的编号一致。
PDF 书签可按节跳转。文内的公式编号和文献编号可以点击。
source 文件夹内有两个独立的 UTF-8 源文件，各自包含正文和完整参考文献。

第 1 至 2 页的定理 A、B、C 给出级数判据、临界反例和精确指数范围。
第 3 至 7 节证明必要性。第 8 至 10 节构造在大 O 临界条件下的反例。
第 11 节集中讨论 n⁷、带常数的幂次上界以及固定层和变层迭代对数。
第 12 节讨论按大 O 比较时最小增长量级是否存在。
本文约定每个下标在同一个和中至多出现一次，具体定义见式 (1.1)。
本研究稿未经独立同行评审。

Reader’s guide

Growth_ZH.pdf and Growth_EN.pdf contain the complete Chinese and English texts.
Both have 20 pages. All 12 sections start on matching pages, and the numbering
of statements and equations agrees. The PDFs have section bookmarks, linked
cross-references and linked citations. Each UTF-8 file in source contains the
full article in one language, including its bibliography.

Theorems A, B and C on pages 1–2 state the criterion, the endpoint example
and the sharp ranges. Sections 3–7 prove necessity. Sections 8–10 construct
the counterexample at the big-O endpoint. Section 11 treats the bound n⁷,
polynomial growth with a constant, and iterated logarithms of fixed and
variable depth. Section 12 addresses the existence of a least growth order.
Each index may occur at most once in a sum, as specified in (1.1).
This research manuscript has not undergone independent peer review.

章节起始页 / Section starting pages

页    节号与标题 / Section number and title
 1    1 引言  /  Introduction
 3    2 利用旋转逐项选数  /  Selecting integers by a rotation
 5    3 有限前缀给出的约束  /  What a finite prefix forces
 6    4 无理旋转与发散级数  /  Irrational rotations and the divergent series
 8    5 子集和的同余条件  /  Residues of subset sums
 9    6 子集和完备性的有限傅里叶证明  /  A finite Fourier argument for completeness
11    7 定量必要性的证明  /  Proof of the quantitative necessity statement
12    8 利用一个剩余类扩充前缀  /  An extension using one residue class
13    9 两个模数之间的过渡  /  The transition between two moduli
15    10 完成临界反例的构造  /  Finishing the endpoint construction
17    11 幂次与迭代对数  /  Powers and iterated logarithms
19    12 不存在最小增长量级  /  The absence of a least order of growth
20    参考文献  /  References

编译说明 / Building the PDFs

安装配有 XeLaTeX 的 TeX Live，确保下列宏包和字体可用。
在 source 目录运行下面的命令。两个版本可以分别编译。
若交叉引用尚未稳定，再为对应的文件编译一次。无须运行 BibTeX。
字体或排版引擎的版本不同，重新编译后的分页可能略有差异。

Use TeX Live with XeLaTeX and the packages and fonts listed below.
Run the commands in the source directory. Each version builds independently.
Run XeLaTeX again if the references have changed. No BibTeX run is needed.
Page breaks may vary slightly with the font or engine version.

宏包 / Packages
geometry, fontspec, amsmath, amssymb, amsthm, mathtools, fancyhdr,
etoolbox, hyperref

字体 / Fonts
Latin Modern Roman, Latin Modern Roman Caps
Noto Serif CJK SC（两版均需常规体，中文版另需粗体）
Both editions use the regular weight of Noto Serif CJK SC for the Chinese name.
The Chinese edition also uses its bold weight.

中文 / Chinese
xelatex -interaction=nonstopmode -halt-on-error Growth_ZH.tex
xelatex -interaction=nonstopmode -halt-on-error Growth_ZH.tex

英文 / English
xelatex -interaction=nonstopmode -halt-on-error Growth_EN.tex
xelatex -interaction=nonstopmode -halt-on-error Growth_EN.tex
