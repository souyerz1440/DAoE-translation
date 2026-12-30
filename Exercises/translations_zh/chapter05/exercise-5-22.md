---
title: 习题 5.22：不含部分交互项的单次重复三因子模型方差分析表
short_title: 5.22 不含部分交互项的单次重复三因子模型方差分析表
description: 第9版习题5.22的中文题目、数据与答案解析
---

(exercise-5-22)=
# 习题 5.22：不含部分交互项的单次重复三因子模型方差分析表

[习题与答案](../../index.md) / [第 5 章　因子设计导论](../chapter05.md)

第 9 版 · 第 5 章 · 原书章末习题见印刷页 220～229。题目依据第 9 版，参考答案按题意匹配。

## 题目

考虑下列三因子模型：

$$y_{ijk}=\mu+\tau_i+\beta_j+\gamma_k+(\tau\beta)_{ij}+(\beta\gamma)_{jk}+\epsilon_{ijk},\qquad i=1,2,\ldots,a,\quad j=1,2,\ldots,b,\quad k=1,2,\ldots,c.$$

注意只有一次重复。假定所有因子均为固定效应，写出包含期望均方的方差分析表。为了检验假设，你会用什么作为“试验误差”？

## 答案与解析

::::{dropdown} 查看参考答案与解析

**模型与假设**：全部 $abc$ 次运行按完全随机化顺序实施，$\epsilon_{ijk}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$ 独立、正态且同方差；固定效应满足对任一下标求和为零的可识别约束。模型先验假定二阶交互作用 $(\tau\gamma)_{ik}=0$ 以及三阶交互作用 $(\tau\beta\gamma)_{ijk}=0$（对一切 $i,j,k$ 成立）。

**试验误差的构造**：由于只有单次重复（$n=1$），不存在单元内纯误差平方和；但模型未包含 $AC$ 与 $ABC$ 交互项，在 $(\tau\gamma)_{ik}=(\tau\beta\gamma)_{ijk}=0$ 的假定下，$SS_{AC}$ 与 $SS_{ABC}$ 均仅反映随机误差 $\epsilon_{ijk}$。将二者合并作为**试验误差平方和**：

$$SS_E=SS_{AC}+SS_{ABC}=SS_T-SS_A-SS_B-SS_C-SS_{AB}-SS_{BC},$$

其自由度为 $(a-1)(c-1)+(a-1)(b-1)(c-1)=b(a-1)(c-1)$，且满足 $E(MS_E)=\sigma^2$。令 $C=y_{\cdots}^2/(abc)$，各项平方和、自由度、期望均方及检验统计量（用于检验相应效应全为零的原假设 $H_0$ 对至少一个非零的 $H_1$）汇总如下：

| 来源 | 自由度 | 平方和公式 | 均方 | 期望均方 $E(MS)$ | $F_0$ |
| --- | --- | --- | --- | --- | --- |
| A | $a-1$ | $\frac{1}{bc}\sum_i y_{i\cdot\cdot}^2-C$ | $MS_A$ | $\sigma^2+\frac{bc\sum_{i=1}^a\tau_i^2}{a-1}$ | $MS_A/MS_E$ |
| B | $b-1$ | $\frac{1}{ac}\sum_j y_{\cdot j\cdot}^2-C$ | $MS_B$ | $\sigma^2+\frac{ac\sum_{j=1}^b\beta_j^2}{b-1}$ | $MS_B/MS_E$ |
| C | $c-1$ | $\frac{1}{ab}\sum_k y_{\cdot\cdot k}^2-C$ | $MS_C$ | $\sigma^2+\frac{ab\sum_{k=1}^c\gamma_k^2}{c-1}$ | $MS_C/MS_E$ |
| AB | $(a-1)(b-1)$ | $\frac{1}{c}\sum_{i,j}y_{ij\cdot}^2-C-SS_A-SS_B$ | $MS_{AB}$ | $\sigma^2+\frac{c\sum_{i,j}(\tau\beta)_{ij}^2}{(a-1)(b-1)}$ | $MS_{AB}/MS_E$ |
| BC | $(b-1)(c-1)$ | $\frac{1}{a}\sum_{j,k}y_{\cdot jk}^2-C-SS_B-SS_C$ | $MS_{BC}$ | $\sigma^2+\frac{a\sum_{j,k}(\beta\gamma)_{jk}^2}{(b-1)(c-1)}$ | $MS_{BC}/MS_E$ |
| 误差（AC + ABC） | $b(a-1)(c-1)$ | $SS_T-SS_A-SS_B-SS_C-SS_{AB}-SS_{BC}$ | $MS_E$ | $\sigma^2$ | — |
| 总计 | $abc-1$ | $\sum_{i,j,k}y_{ijk}^2-C$ | — | — | — |

注意：若实际过程中确实存在非零的 $AC$ 或 $ABC$ 交互作用，则 $E(MS_E)>\sigma^2$，会导致对 $A,B,C,AB,BC$ 的 $F$ 检验偏保守（功效下降）。

::::

---

**答案来源**：对应 `Exercises/ch05.pdf` 的 5.19S。

← [上一题 5.21](./exercise-5-21.md) · [本章题目目录](../chapter05.md) · [下一题 5.23](./exercise-5-23.md) →
