# 两个 OEIS 猜想的证明 · Proofs for two OEIS conjectures

这两篇预印本研究 Paul D. Hanna 的数列。第一篇回答一个有限递推问题，第二篇解释七条不同数列为什么具有相同的阶乘增长常数。每个文件夹含完整证明、可编辑的中英双语 LaTeX 源码、程序、测试和可重新计算的结果。

| 题目与出处 | 主要结论 | 阅读论文 |
| --- | --- | --- |
| [A137637](OEIS-A137637/) · [R. J. Mathar 的猜想](https://github.com/oeis/oeisdata/blob/7d95608e7c94f8570f34ba7b8b77a32e1aad2c60/seq/A137/A137637.seq#L8) | 从二项式和证明五阶二次递推，给出所有阶数与次数限制下的维数公式 | [中文](OEIS-A137637/output/pdf/hanna-row-zh.pdf) · [English](OEIS-A137637/output/pdf/hanna-row.pdf) |
| [A360279](OEIS-A360279/) · [Le Duy Phuc 的猜想](https://github.com/oeis/oeisdata/blob/7d95608e7c94f8570f34ba7b8b77a32e1aad2c60/seq/A360/A360279.seq#L11) | 证明共同增长率满足 $d\log d=\exp(1/d)$，并给出每个固定整数 $s\ge -1$ 的全阶渐近展开及各阶修正多项式 | [中文](OEIS-A360279/output/pdf/growth-zh.pdf) · [English](OEIS-A360279/output/pdf/growth.pdf) |

**验证范围**　[A137637 的 Lean 证明](OEIS-A137637/formal/HannaRow.lean)覆盖五阶递推及其边界项。第一篇的维数定理和第二篇的渐近定理由论文推导。Python 用于重建证书、检验有限计算、复算 8 份 OEIS 数据表的 3,208 项以及给出常数的有理区间。有限数据本身不能证明无穷命题。

**出处及状态**　两项猜想均见于 [OEIS 官方数据仓库的 2026 年 12 月 14 日快照](https://github.com/oeis/oeisdata/tree/7d95608e7c94f8570f34ba7b8b77a32e1aad2c60)。论文和代码由 OpenAI Codex 生成，未经同行评审。公开仓库供独立复核，不主张优先权，也未获得 OEIS 的审定。各题目录列出此前的公式、数值预测和程序。

## 快速复核 · Reproduce the checks

在仓库根目录用 Python 3.10 或更高版本运行。程序仅需标准库，不联网。完整测试会重新生成较大的整数表，通常需要几分钟。

```sh
python3 check.py
python3 check.py --full
```

[复核说明](VERIFICATION.md)列出逐项检查、原始数据链接、Lean 构建和 PDF 编译方法。只阅读论文无需安装软件。

## English guide

- [Sharp recurrence bounds for a binomial sum](OEIS-A137637/output/pdf/hanna-row.pdf) proves the proposed order-five recurrence starting from the original sum and determines the dimension of every bounded order and degree space. The recurrence and its two exceptional indices have a [Lean 4 proof](OEIS-A137637/formal/HannaRow.lean).
- [A common growth constant for Hanna's diagonal equations](OEIS-A360279/output/pdf/growth.pdf) establishes the shared rate $d=2.1246065836242897918\ldots$ for the seven listed sequences and an infinite family of fixed shifts. It gives an all-orders expansion with positive leading amplitude. The correction at order $j$ is a polynomial of degree $2j$ in the shift. Its [exact coefficients](OEIS-A360279/code/exact.py) are computable using finite rational polynomial arithmetic and the two constants $\rho$ and $T$.
- [Verification guide](VERIFICATION.md) covers the offline Python checks, data provenance, Lean replay and PDF builds. Only the first paper's recurrence theorem is formalized. The dimension formula and asymptotic analysis rely on the written proofs.

These are AI-generated research preprints, open for scrutiny. No peer review, OEIS endorsement or priority claim is implied.
