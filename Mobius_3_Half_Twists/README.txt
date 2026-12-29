三次半扭转莫比乌斯纸带　研究资料

模型与结论
将矩形纸带同向扭转三个半圈（540°），要求中线不打结，纸带光滑、等距且无自交。
记这类纸带长宽比的下确界为 λ₃。两篇文稿合起来给出
    7/4 ≤ λ₃ < 2.784484238
任意一条满足条件的纸带都有 L/W > 7/4。取下确界后，左端写作非严格不等式。
两篇文稿尚未经独立同行核验，最优常数仍未确定。

阅读顺序
  Mobius_7-4.pdf          下界证明，3 页
  Mobius_Upper_Bound.pdf  上界构造，6 页。第 2 页给出 23 折痕例子，第 5–6 页列出 299 折痕参数。
  verification/           上界的验算程序、参考输出和八组整数参数
  source/                 两份文稿的 XeLaTeX 源文件、插图和表格

复核上界
进入 verification 目录，用 Python 3.9 或更高版本运行
    python verify_band.py
程序只使用标准库。请保留断言，不加 -O。可将输出与 check_output.txt 逐行比较。
程序最后应显示
    Verified smooth aspect ratio < 2.784484238
    All certificates verified.

程序用有理数检验闭合、间隙、投影交叉及长宽比估计。光滑化和拓扑论证见上界文稿第 3–4 页。
程序内已包含所有参数。parameters.csv 另存同一组整数，供单独读取。
各列依次为折痕数 m、最高层编号 r、公分母 D、下标 i、方向参数 T_i、带符号的长度参数 A_i。
每组首尾两行的 A_i 为零，长度按文稿里的闭合方程求出。

重新编译
安装带中文支持的 TeX Live，进入 source 目录，分别执行
    xelatex Mobius_7-4.tex
    xelatex Mobius_Upper_Bound.tex
上界文稿会自动读入同目录的 diagram.tex、shortparams.tex、params1.tex、params2.tex。
