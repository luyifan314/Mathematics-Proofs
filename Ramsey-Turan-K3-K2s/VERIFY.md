# Verification guide · 计算证书复核指南

**Yifan Lu and ChatGPT** · [Project / 专题](README.md) · [Certificate archive / 完整档案](RT-Certificates.zip)

All paths below are relative to the extracted **Ramsey14_16** directory unless indicated. Run scripts with Python 3.10+ and assertions enabled. For complete enumeration use Bash and GNU C++17 on Linux. Several programs use CPU-specific compiler flags. Allow several GB for temporary tables and considerable CPU time for the longer runs. The archive includes exact integer multipliers, so numerical optimisation packages are unnecessary for the replay below.

解压后以 **Ramsey14_16** 为工作目录。使用 Python 3.10 或更新版本、Bash 和 GNU C++17。不要用 Python 的 -O 或设置 PYTHONOPTIMIZE，编译时不要定义 NDEBUG。重新生成大表需要数 GB 临时空间，运行时间随机器而异。复核已有乘子无需数值优化库，另行求乘子才需要 NumPy 与 SciPy。

## 1. Integrity and short checks · 校验与快速复核

Run the first three lines from a local copy of the project directory. If only the zip was downloaded, start at the second line. SHA-256 checks file integrity. It cannot certify a mathematical assertion.

从专题目录运行以下命令。只下载压缩包时从第二行开始。第一行检查发布文件，第四行检查解压后的内部清单。

~~~sh
sha256sum -c SHA256SUMS
unzip RT-Certificates.zip
cd Ramsey14_16
sha256sum -c MANIFEST.sha256
python3 -B fixed/fixed_coefficients.py
python3 -B fixed/fixed_types.py
python3 -B previous/checks/packing.py
python3 -B lower/K16.py
python3 -B lower/K16_blocks.py
python3 -B check_bundle.py
~~~

| Evidence / 证据 | What is checked / 复核范围 |
|---|---|
| fixed/fixed_coefficients.py | Seed graphs, exact parameters, coefficient 161/80 and the two upper envelopes. 检查构造参数、系数和上界代数恒等式。 |
| fixed/fixed_types.py | Marked type graphs at the endpoints of the lower-bound intervals. 六团 11 种、十团 183 种删边模式。 |
| previous/checks/packing.py | Four disjoint open neighbourhoods for orders 8, 12, 14, 16. 十六团四对版本为 41/85。 |
| lower/K16.py | All 33,260 red-independent sets, maximum blue cost 15, effective order 86/3, density 83/172. 直接核验五对版本。 |
| lower/K16_blocks.py | Reconstruct the same example by blocks and test the 80 independent sets in its ten-vertex block. 分块重建。 |
| check_bundle.py | Selected constructions, integer certificates and recorded counts. 汇总检查读取部分日志，不重新生成大核心。 |

The fixed-ratio proof also uses a probabilistic construction, a limiting argument and the Hu–Lin stability lemma. These steps require reading the proof. In particular the lower-bound endpoint 10/597 does not certify the same interval for equality.

固定独立比论文的概率构造、极限论证及 Hu–Lin 稳定性引理须从正文核对。短检查仅覆盖有限部分。

## 2. Orders through twelve · 第一篇

~~~sh
python3 -B previous/formula/formula.py 4 5 6
python3 -B previous/formula/polynomial.py 4 5
python3 -B previous/checks/examples_initial.py
bash previous/verify_basic.sh
bash previous/upper/run.sh
~~~

The first two commands test the general finite formula and the inclusion–exclusion implementation. The basic script checks two searches at orders eight and ten, including the equality tests. The upper script regenerates the large cores for eleven and twelve, validates the local multipliers and splits the fourteen-vertex transversal search into six parts. Its final line should read **All upper-bound checks passed.** Compare previous/upper/full.log and the proof notes in that directory. Large intermediate tables are generated on demand.

前两条命令用于一般公式的小例子。初版 examples_initial.py 和修订版 examples.py 均保留。八团检验采用七、八点核心，不以任何十五点红图的计数为前提。十一、十二团的完整复核由最后一条命令完成，十四点核心横截集检验分为六片。参见 previous/README.md、previous/upper/duals.json 和 previous/upper/full.log。

## 3. Larger cores · 第二篇

Keep the same shell and the absolute temporary directory throughout. Retain its contents for inspection. The source data for the 22-vertex catalogue and starting graphs are included.

使用同一个终端保留临时目录变量。重建全部二十一点核心后，两个文件分别应有 604,976 与 513,460 行，共 1,118,436 行。不要把这两部分的和当成未经去重的所有带标号图的数目。

~~~sh
work=$(mktemp -d)
python3 -B large14/verify22.py
bash small14/test.sh
bash cores/rebuild.sh "$work"
(cd group && bash replay.sh "$work")
bash high16/check.sh
bash max16/check.sh high16
~~~

The first core checks and two rounds of extension are recorded in large14/part.log, cores/p5.log, the two prom logs and cores/c0.log through cores/c6.log. The six-way group check appears in group/six.log. The last two commands concern partial coverage of the 27-vertex core at order sixteen. The global upper bound uses only the complete smaller check with 5,583 rows and the edge-count inequality from the paper.

二十七点核心的部分枚举用于检验十六团下界是否可能取等。全局上界只需上述较小的完整检查和正文中的边数下界。目录根部的 README.md 逐项说明核心生成、提升、横截集与各日志的对应关系。

## 4. Integer certificates and recurrences · 整数乘子与递推

~~~sh
python3 -B matches/verify.py
python3 -B group/verify.py
python3 -B group/verify_all.py
(cd blue12 && python3 -B verify.py)
g++ -O3 -std=c++17 ext/sharp.cpp -o "$work/sharp"
"$work/sharp"
bash general/test.sh
(cd blue15 && python3 -B audit.py)
~~~

The three maxima in blue12/verify.log are 319/15, 109/5 and 1319/60. The sharper test for budget thirteen uses general/more.cpp. Run it from general with arguments **43 0**, **44 0**, **45 1** and see general/frontier.py for the 64 remaining parameter triples. The budget-fifteen replay gives the upper bound 319/10 for the all-blue-mark branch. Saved files in blue15 propose bounds which audit.py checks again.

十四团余下的是参数三元组而非具体图。k 为半权独立核心大小，z 和 t 分别为均衡指派后至少含二点、三点的组数。三列代表三种支撑规模限制。横线表示该项不能严格超过 70/3。合并去重后 k 为 18、19、20 的行数分别为 12、25、27。详见 general/README.md。

## 5. Versions · 版本

The archive preserves the earlier working manuscripts and verification files. The latest bilingual preprints are at the project root. Section numbering differs between languages. Historical references to 41/85 record the earlier four-pair construction. The bound 83/172 in Part II supersedes it. No exact value at order fourteen or sixteen is asserted outside the stated restricted classes.

六份正式排版的预印本及独立 XeLaTeX 源文件均在专题根目录下。历史版本和原始日志按原路径保留，个别说明文字已整理。各正文源文件可独立编译两次。中文稿需安装 Noto Serif CJK SC 和 Noto Sans CJK SC，另用 Latin Modern 及 Latin Modern Math。
