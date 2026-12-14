# A360279 · Hanna 对角系数方程的共同增长常数

[中文论文，16 页](output/pdf/growth-zh.pdf) · [English paper, 16 pages](output/pdf/growth.pdf) · [主体源码](paper/proof.tex) · [修正项定理源码](paper/exact.tex) · [复核指南](../VERIFICATION.md)

## 问题与结论

Vaclav Kotesovec 在 [A360279](https://oeis.org/A360279) 记录了七条数列共同的增长常数，并在 [A360237](https://oeis.org/A360237) 等条目中给出幂指数的数值预测。2026 年 11 月 29 日，Le Duy Phuc [猜想该常数是一个超越方程的唯一正根](https://github.com/oeis/oeisdata/blob/7d95608e7c94f8570f34ba7b8b77a32e1aad2c60/seq/A360/A360279.seq#L11)。

固定整数 $s\ge-1$。Paul D. Hanna 的形式幂级数 $A(x)=\sum_{n\ge0}a_nx^n$ 由 $a_0=1$ 和以下等式逐项确定，$[x^n]$ 表示取 $x^n$ 的系数。

$$
[x^n]A(x)^{n+1}=[x^n]\bigl(1+xA(x)^{n+s}\bigr)^{n+1},\qquad n\ge1.
$$

**共同增长常数**　对每个这样的固定 $s$，论文证明

$$
\lim_{n\to\infty}\left(\frac{a_n}{n!}\right)^{1/n}
=d=2.1246065836242897918278825746989\ldots,\qquad d\log d=\exp(1/d).
$$

**更精细的结果**　存在 $K_s>0$，使任意固定整数 $J\ge0$ 都有

$$
a_n=K_s n!\, d^n n^{\alpha_s}
\left(1+\sum_{j=1}^J b^*_{s,j}n^{-j}+O_{s,J}(n^{-J-1})\right).
$$

论文式 (2) 给出 $\alpha_s$ 的精确公式，其数值约为 $1.256334309718766+0.944995375431747s$。证明给出 $K_s$ 的存在性和正性，未求出它的闭式。误差项依赖 $s,J$，结论不涉及随 $n$ 增长的参数。

| $s$ | 对应条目 | 复核的下标 | $s$ | 对应条目 | 复核的下标 |
| --- | --- | --- | --- | --- | --- |
| −1 | [A360231](https://oeis.org/A360231) | 0–400 | 3 | [A360235](https://oeis.org/A360235) | 0–300 |
| 0 | [A302702](https://oeis.org/A302702) | 0–300 | 4 | [A360236](https://oeis.org/A360236) | 0–300 |
| 1 | [A302703](https://oeis.org/A302703) | 0–300 | 5 | [A360237](https://oeis.org/A360237) | 0–300 |
| 2 | [A360234](https://oeis.org/A360234) | 0–300 | | | |

**修正项定理**　每个 $b^*_{s,j}$ 都是关于 $s$ 的 $2j$ 次多项式。记 $\rho=1/d$，$T=\rho e^\rho=\log d$，$\mu=1+(1+\rho)T$，则 $\mu^{3j}b^*_{s,j}\in\mathbb{Q}[\rho,T,s]$，且

$$
[s^{2j}]b^*_{s,j}=\frac{\kappa^j}{j!},\qquad
\kappa=\frac{(1+2\rho)\mu^2-(1+3\rho+\rho^2)T}{2\mu^3}>0.
$$

例如，第一阶修正项的三个系数四舍五入后为

$$
b^*_{s,1}\approx 0.354519277s^2+1.169631484s-3.054051112.
$$

## 证明路线

1. **第 2 至 3 节**　令 $y=x/A(x)$，引入 $B(y)=A(x(y))$ 和 $C(y)=1-1/B(y)$。对有序分拆作对称平均，得到 $c_n=[y^n]C$ 的非负递推。单独处理最小参数 $s=-1$。
2. **第 4 至 6 节**　标出第一个最大部分，控制其余部分的总贡献。主项权重的生成函数为 $\Phi(z)=z\exp(z e^z)$。令 $\Phi(\rho)=1$ 即得到 $d=1/\rho$。
3. **第 7 至 10 节**　在指数加权范数下展开递推权重。选择 $\alpha_s$ 使归一化后的权重和为 $1+O(n^{-2})$，再用差分估计证明正极限和逐阶余项界。
4. **第 11 节**　反演时有交错符号。这里证明首项只乘上正因子 $e^{-\rho}$，从而把结论传回原数列。
5. **第 12 至 15 节**　用偏导数标记唯一最大部分，把任意滞后量的贡献合并成生成函数。利用欧拉微分算子和有限次多项式运算求出修正项，再提取关于 $s$ 的最高次项。第 16 节给出数值复核。

## 复算

在本目录运行以下命令。前两行计算系数并检验定义式，随后可验证根的有理区间、生成修正项，并分别复算其精确多项式和截断近似值。

```sh
python3 code/hanna.py 0 12 --direct
python3 tests/test_growth.py
python3 code/certify.py
python3 code/exact.py --order 5 --places 50
python3 code/exact.py --order 1 --polynomials
python3 tests/test_exact.py
python3 code/corrections.py 0 --order 3 --cutoff 60 --digits 50
```

- [hanna.py](code/hanna.py) 的两种方法都用整数运算生成系数。[长期计算](tests/tables.py)复现七张表的 2,207 项，输出[归一化数据](results/diagnostics.csv)。
- [certify.py](code/certify.py) 先用牛顿法建议端点，再用有理数级数余项界严格判定两端的符号。[区间宽度](results/bracket.txt)为 $10^{-75}$。
- [exact.py](code/exact.py) 和 [polynomial.py](code/polynomial.py) 用有限运算计算修正多项式。[数值表](results/corrections.csv)给出七个参数下的幂指数与前五阶修正项，均用有理区间确认至小数点后 50 位，向零截取。用 `--shift 8` 等参数可指定任意固定整数 $s\ge-1$。
- `--polynomials` 输出逐项有理系数。标记 `V` 和 `A` 分别代表变换后与原数列的修正项乘以 $\mu^{3j}$，每行表示一个单项式 $c\,\rho^i T^k s^\ell$。将同一标记和阶数的所有行相加，再除以 $\mu^{3j}$ 即得到对应修正项。
- [corrections.py](code/corrections.py) 用递推权重展开求修正项，计算前三阶时只需 $c_1,\dots,c_5$。[比值检验](tests/ratios.py)用 $n=100,200,300$ 的数据检查误差。[结果表](results/ratios.csv)给出零至五阶的误差，并将截断求和与有限公式交叉比较。这些误差属于数值诊断。

## Verification scope

The [paper](output/pdf/growth.pdf) gives an analytic proof for every fixed integer shift $s\ge-1$. The Python code checks the original coefficient identities, the transformed weights, all seven OEIS tables and a rational enclosure for the positive root. The [correction theorem](paper/exact.tex) evaluates each normalized correction by finite arithmetic in $\rho$ and $T$. A separate implementation uses truncated sums as a cross-check. The asymptotic proof has not been formalized in Lean.

[Build instructions](../VERIFICATION.md) · [Repository index](../README.md) · AI-generated preprint, not peer reviewed.
