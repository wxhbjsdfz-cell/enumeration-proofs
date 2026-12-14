# 复核说明 · Verification guide

## 1. Python

在仓库根目录运行。普通测试与完整测试都只用 Python 3.10 以上的标准库，均可离线执行。第三条命令可选，需事先将下表中的 8 个原始文件放入同一目录。复核时使用了 Python 3.13.7。

```sh
python3 check.py
python3 check.py --full
python3 check.py --data /path/to/oeis-bfiles
```

The short check runs both unit test suites, rebuilds the order and degree results, and certifies the growth constant. The full check regenerates both long tables, taking several minutes on one machine. The data option includes the long checks and compares with independently stored OEIS files. Python scripts only read those files. No option downloads them.

| 证据 / Evidence | 复核范围 / Scope |
| --- | --- |
| [A137637 tests](OEIS-A137637/tests/test_recurrence.py) | The sum by columns and the recurrence agree through 1,000. Also checks direct sums through 100 and the boundary-aware certificate. |
| [A137637 witnesses](OEIS-A137637/results/relations.txt) | Determinants modulo 101 give 29, 92 and 72. Exact Bareiss elimination independently checks the residues. The kernel and residual tests cover $0\le r\le8$, $0\le d\le5$. |
| [A360279 tests](OEIS-A360279/tests/test_growth.py) | Literal power multiplication through 10, a second method through 48 at ten shifts, all ordered compositions through 11 at five shifts, and 196 interpolation checks of the leading two weight coefficients. |
| [Rational bracket](OEIS-A360279/results/bracket.txt) | 110 terms in each of two series with geometric tail bounds. Strict signs at endpoints separated by $10^{-75}$ certify all 72 significant digits in the linked snapshot. |
| [Polynomial checks](OEIS-A360279/tests/test_exact.py) | Fixed-lag derivatives checked against sums over every position of the marked part, through lag 8 at four shifts. Also checks polynomial interpolation, the Euler derivative and the leading coefficients. |
| [Certified prefixes](OEIS-A360279/results/corrections.csv) | `python3 code/exact.py --order 5 --places 50` in `OEIS-A360279`. Interval arithmetic certifies 50 digits after the decimal point, truncated toward zero, for all seven exponents and 35 correction values. |
| [Diagnostics](OEIS-A360279/results/diagnostics.csv) | Seven coefficient tables regenerated from the transformed series and checked against reference hashes. |
| [Ratio errors](OEIS-A360279/results/ratios.csv) | Numerical predictions at $n=100,200,300$ from inverse powers up to order 5. The first three corrections are separately checked at lag cutoffs 48 and 60. No amplitudes are fitted. |

The files for the ratio test report the absolute errors for zero through five correction terms. The cutoff comparison is a sensitivity check. It does not certify errors from discarded lags. The proof of the limit is in Sections 2–9 and 11 of the [growth paper](OEIS-A360279/output/pdf/growth.pdf). Section 10 supplies the higher orders. Sections 12–15 derive the finite calculation and prove the polynomial degree without any lag cutoff.

To print exact polynomials, run `python3 code/exact.py --order 3 --polynomials` inside `OEIS-A360279`. For each fixed `series` and `j`, sum the monomials with variables $x=\rho=1/d$, $T=\rho\exp(\rho)$ and $s$ and divide by $\mu^{3j}$. The labels `V` and `A` stand for $v_j$ and $b^*_{s,j}$ respectively. The two figures that enter this calculation are enclosed by [monotone functions of the certified root bracket](OEIS-A360279/code/exact.py).

## 2. 原始数据 · OEIS data

These links point to the original tables. The entries can change. To reproduce the version checked on 14 December 2026, compare SHA-256 values with [the A137637 test](OEIS-A137637/tests/test_recurrence.py) and [the other seven hashes](OEIS-A360279/results/bfiles.sha256). Canonical table bytes use decimal index, one space, decimal value and LF, starting at index zero. The local files supplied to `--data` should retain the names below.

| 条目 / Entry | 表格 / Table | 作者 / Table by | 索引 / Indices |
| --- | --- | --- | --- |
| [A137637](https://oeis.org/A137637) | [b137637.txt](https://oeis.org/A137637/b137637.txt) | Seiichi Manyama | 0–1000 |
| [A360231](https://oeis.org/A360231) | [b360231.txt](https://oeis.org/A360231/b360231.txt) | Paul D. Hanna | 0–400 |
| [A302702](https://oeis.org/A302702) | [b302702.txt](https://oeis.org/A302702/b302702.txt) | Paul D. Hanna | 0–300 |
| [A302703](https://oeis.org/A302703) | [b302703.txt](https://oeis.org/A302703/b302703.txt) | Paul D. Hanna | 0–300 |
| [A360234](https://oeis.org/A360234) | [b360234.txt](https://oeis.org/A360234/b360234.txt) | Paul D. Hanna | 0–300 |
| [A360235](https://oeis.org/A360235) | [b360235.txt](https://oeis.org/A360235/b360235.txt) | Paul D. Hanna | 0–300 |
| [A360236](https://oeis.org/A360236) | [b360236.txt](https://oeis.org/A360236/b360236.txt) | Paul D. Hanna | 0–300 |
| [A360237](https://oeis.org/A360237) | [b360237.txt](https://oeis.org/A360237/b360237.txt) | Paul D. Hanna | 0–300 |

## 3. Lean 4

第一篇的定理 1 可以单独构建和重放。首次运行需要下载 Lean 与依赖。安装好 Elan、Lake 和 Git 后，从仓库根目录进入以下目录。这里直接用 Lean 运行 Mathlib 的缓存程序，能在缺少原生链接库的精简工具链下工作。缓存程序只请求证明导入的模块及其依赖。

```sh
cd OEIS-A137637/formal
lake build Cache.Main
lake env lean --run .lake/packages/mathlib/Cache/Main.lean get $(awk '$1 == "import" {print $2}' HannaRow.lean)
lake build
lake env leanchecker HannaRow
```

[Toolchain](OEIS-A137637/formal/lean-toolchain) · [Mathlib revision](https://github.com/leanprover-community/mathlib4/tree/0df444a360eaa60ab8c11dca51a86af692955474) · [Dependency manifest](OEIS-A137637/formal/lake-manifest.json)

The commands above use the cache tool in interpreted mode. They were checked with fresh checkouts of the pinned dependencies and a local copy of the Mathlib binary cache.

The Lean file defines `row` by the original sum over natural numbers and `a` as its zero extension to integer indices with rational values. The two proof statements are `HannaRow.residual` and `HannaRow.mathar`. With Lean 4.33.1 both `#print axioms` lines report only

```text
[propext, Classical.choice, Quot.sound]
```

There are no proof placeholders. Theorem 2 and the entire second paper are written mathematical arguments. No formal verification is claimed for them.

## 4. 编译论文 · Rebuild the PDFs

两篇论文各有中英文入口文件，共用各自的公式和双语正文。以下命令从仓库根目录执行。已发布的 PDF 由 Tectonic 0.17.0 编译。首次编译可能需要联网下载 TeX 宏包。

```sh
(
  cd OEIS-A137637/paper
  tectonic -o ../output/pdf hanna-row.tex
  tectonic -o ../output/pdf hanna-row-zh.tex
)
(
  cd OEIS-A360279/paper
  tectonic -o ../output/pdf growth.tex
  tectonic -o ../output/pdf growth-zh.tex
)
```

The Chinese builds use xeCJK. They select Songti SC and PingFang SC when available and fall back to the Fandol font files. Font availability can affect line wrapping and pagination. The numerical checks are independent of TeX.

[返回首页 · Back to the index](README.md)
