# A137637 · 一个二项式和的递推式及其最优阶数与次数

[中文论文，5 页](output/pdf/hanna-row-zh.pdf) · [English paper, 5 pages](output/pdf/hanna-row.pdf) · [双语源码](paper/proof.tex) · [Lean 证明](formal/HannaRow.lean) · [复核指南](../VERIFICATION.md)

## 问题与结论

[Paul D. Hanna 的 A137637](https://oeis.org/A137637) 是数表 [A137634](https://oeis.org/A137634) 从零开始编号的第 2 行。它以 $1,6,32,170,899,4764,\dots$ 开头，定义为

$$
a_n=\sum_{k=0}^n\binom{2k+2}{k}\binom{2k+2}{n-k}.
$$

R. J. Mathar 于 2026 年 12 月 11 日提出了[一条五阶递推式](https://github.com/oeis/oeisdata/blob/7d95608e7c94f8570f34ba7b8b77a32e1aad2c60/seq/A137/A137637.seq#L8)。把负下标的项定义为零，记原式六个乘子为 $p_0,\dots,p_5$，依次为

$$
\begin{aligned}
p_0&=-(n+2)(73n-24), & p_1&=2(70n^2+184n+211),\\
p_2&=1113n^2+126n+604, & p_3&=4(456n^2-525n+122),\\
p_4&=4(310n^2-696n+291), & p_5&=2(79n-63)(2n-5).
\end{aligned}
$$

**定理 1**　$\sum_{i=0}^5 p_i(n)a_{n-i}$ 在 $n=0,1$ 时等于 $48$，对所有 $n\ge2$ 等于零。递推从 $a_0=1,a_1=6$ 即可启动。论文第 2 节构造相邻两项之差，逐项求和后只剩边界。Lean 从自然数二项式和开始验证整个结论，包括负下标约定与两个例外值。

**定理 2**　设 $\mathcal R_{r,d}$ 是所有从某一项起恒成立的线性递推关系组成的空间。允许滞后量从 $0$ 到 $r$，系数为次数至多 $d$ 的复多项式，首尾允许为零。论文第 3 至 4 节证明

$$
\dim_{\mathbb C}\mathcal R_{r,d}=\max\{0,(r-3)d-3\}.
$$

每个这样的关系都从 $n\ge\max(0,r-3)$ 起成立。限制系数为一次、二至三次、四次及以上时，最低阶数分别为 7、5、4。三个最优组合 $(7,1),(5,2),(4,4)$ 在相应限制下都只有一条非零关系，差一个常数因子。

四阶四次公式已经出现在 [Georg Fischer 的 2023 年 jOEIS 实现](https://github.com/archmageirvine/joeis/blob/dc04ec50c975f35c16f88ec7d2964bc069b326a0/src/irvine/oeis/a137/A137637.java)中，整体符号和存储次序有别。[bilbillm 对 A137644 的研究](https://github.com/bilbillm/math/tree/4dd1be1f38663644f090678056aeddefd059e8f5/002-A137644-optimal)处理另一个数列的同类问题。

## 复算

在本目录运行以下命令。前三行分别计算数列、重建相消证书、重建三个行列式和最优递推式。

```sh
python3 code/recurrence.py 15
python3 code/discover.py
python3 code/relations.py
python3 tests/test_recurrence.py
```

[递推程序](code/recurrence.py)支持 `--direct` 直接计算定义式。[证书程序](code/discover.py)用有理数消元求出 12 个系数。两个变量的次数上界分别为 7 和 6，因此 $8\times7$ 个格点足以确定多项式恒等式。[消元程序](code/relations.py)给出[完整系数和模 101 的行列式](results/relations.txt)。[测试](tests/test_recurrence.py)另用整数无分数消元复核三个行列式，并独立累加二项式和的各列，复现 [Seiichi Manyama 的 1,001 项表](https://oeis.org/A137637/b137637.txt)。

## Verification scope

[Theorem 1](formal/HannaRow.lean) is formalized as `HannaRow.residual` and `HannaRow.mathar`. The proof derives the recurrence from the binomial sum. Theorem 2 is a written proof using a polynomial map, coprimality, and three finite rank witnesses. The checks for 54 small order and degree combinations are additional tests. The four-lag quartic formula is credited to Fischer above.

[Build instructions](../VERIFICATION.md) · [Repository index](../README.md) · AI-generated preprint, not peer reviewed.
