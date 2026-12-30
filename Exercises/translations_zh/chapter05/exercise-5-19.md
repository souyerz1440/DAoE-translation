---
title: 习题 5.19：每格一个观测值的两因子固定效应期望均方推导
short_title: 5.19 每格一个观测值的两因子固定效应期望均方推导
description: 第9版习题5.19的中文题目、数据与答案解析
---

(exercise-5-19)=
# 习题 5.19：每格一个观测值的两因子固定效应期望均方推导

[习题与答案](../../index.md) / [第 5 章　因子设计导论](../chapter05.md)

第 9 版 · 第 5 章 · 原书章末习题见印刷页 220～229。题目依据第 9 版，参考答案按题意匹配。

## 题目

假定两个因子均为固定效应，推导每格一个观测值（单次重复）的两因子方差分析的期望均方（Expected Mean Squares）。

## 答案与解析

::::{dropdown} 查看参考答案与解析

**模型与约束**：设每格仅有一个观测值（$n=1$），两因子固定效应模型为

$$y_{ij}=\mu+\tau_i+\beta_j+(\tau\beta)_{ij}+\epsilon_{ij},\qquad i=1,\ldots,a,\quad j=1,\ldots,b,$$

其中 $\epsilon_{ij}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$，固定效应满足可识别约束 $\sum_{i=1}^a\tau_i=0$，$\sum_{j=1}^b\beta_j=0$，$\sum_{i=1}^a(\tau\beta)_{ij}=0\ (\forall j)$，$\sum_{j=1}^b(\tau\beta)_{ij}=0\ (\forall i)$。\n\n**逐步推导**：利用上述和为零约束，行总和、列总和与总和分别为

$$y_{i\cdot}=b\mu+b\tau_i+\epsilon_{i\cdot},\qquad y_{\cdot j}=a\mu+a\beta_j+\epsilon_{\cdot j},\qquad y_{\cdot\cdot}=ab\mu+\epsilon_{\cdot\cdot},$$

其中 $E(\epsilon_{i\cdot})=0,\ \operatorname{Var}(\epsilon_{i\cdot})=b\sigma^2$；$E(\epsilon_{\cdot j})=0,\ \operatorname{Var}(\epsilon_{\cdot j})=a\sigma^2$；$E(\epsilon_{\cdot\cdot})=0,\ \operatorname{Var}(\epsilon_{\cdot\cdot})=ab\sigma^2$。由 $E(Z^2)=[E(Z)]^2+\operatorname{Var}(Z)$，有

$$E\!\left(\frac{y_{\cdot\cdot}^2}{ab}\right)=\frac{(ab\mu)^2+ab\sigma^2}{ab}=ab\mu^2+\sigma^2,$$

$$E\!\left(\frac{1}{b}\sum_{i=1}^a y_{i\cdot}^2\right)=\frac{1}{b}\sum_{i=1}^a\left[(b\mu+b\tau_i)^2+b\sigma^2\right]=ab\mu^2+b\sum_{i=1}^a\tau_i^2+a\sigma^2.$$

相减得到因子 $A$ 的期望平方和与期望均方：

$$E(SS_A)=(a-1)\sigma^2+b\sum_{i=1}^a\tau_i^2\implies E(MS_A)=\frac{E(SS_A)}{a-1}=\sigma^2+\frac{b\sum_{i=1}^a\tau_i^2}{a-1}.$$

完全对称地，对列因子 $B$ 有：

$$E\!\left(\frac{1}{a}\sum_{j=1}^b y_{\cdot j}^2\right)=ab\mu^2+a\sum_{j=1}^b\beta_j^2+b\sigma^2\implies E(MS_B)=\frac{E(SS_B)}{b-1}=\sigma^2+\frac{a\sum_{j=1}^b\beta_j^2}{b-1}.$$

对总平方和与残差（交互作用）项，因 $\sum_{i,j}(\mu+\tau_i+\beta_j+(\tau\beta)_{ij})^2=ab\mu^2+b\sum_i\tau_i^2+a\sum_j\beta_j^2+\sum_{i,j}(\tau\beta)_{ij}^2$，故

$$E\!\left(\sum_{i=1}^a\sum_{j=1}^b y_{ij}^2\right)=ab\mu^2+b\sum_{i=1}^a\tau_i^2+a\sum_{j=1}^b\beta_j^2+\sum_{i=1}^a\sum_{j=1}^b(\tau\beta)_{ij}^2+ab\sigma^2.$$

由 $SS_{\text{残差}}=SS_{AB}=SS_T-SS_A-SS_B$（自由度为 $(a-1)(b-1)$），取期望消去主效应与 $\mu^2$ 项得：

$$E(SS_{AB})=(a-1)(b-1)\sigma^2+\sum_{i=1}^a\sum_{j=1}^b(\tau\beta)_{ij}^2\implies E(MS_{AB})=\sigma^2+\frac{\sum_{i=1}^a\sum_{j=1}^b(\tau\beta)_{ij}^2}{(a-1)(b-1)}.$$

| 变异来源 | 自由度 | 平方和 | 期望均方 $E(MS)$ |
| --- | --- | --- | --- |
| 行因子 A | $a-1$ | $\frac{1}{b}\sum_i y_{i\cdot}^2-\frac{y_{\cdot\cdot}^2}{ab}$ | $\sigma^2+\frac{b\sum_{i=1}^a\tau_i^2}{a-1}$ |
| 列因子 B | $b-1$ | $\frac{1}{a}\sum_j y_{\cdot j}^2-\frac{y_{\cdot\cdot}^2}{ab}$ | $\sigma^2+\frac{a\sum_{j=1}^b\beta_j^2}{b-1}$ |
| 残差（AB） | $(a-1)(b-1)$ | $SS_T-SS_A-SS_B$ | $\sigma^2+\frac{\sum_{i=1}^a\sum_{j=1}^b(\tau\beta)_{ij}^2}{(a-1)(b-1)}$ |
| 总计 | $ab-1$ | $\sum_{i,j}y_{ij}^2-\frac{y_{\cdot\cdot}^2}{ab}$ | — |

由此可见，每格仅有一个观测时不存在独立的纯误差项；只有当 $(\tau\beta)_{ij}=0$（无交互作用）时，$MS_{AB}$ 才是 $\sigma^2$ 的无偏估计。注：`Exercises/ch05.pdf` 的 5.16 在自由度列中误把 $(a-1)(b-1)$ 印成了 $(a-1)(b-1)/(ab-1)$，上表已更正。

::::

---

**答案来源**：对应 `Exercises/ch05.pdf` 的 5.16；补充完整期望算子推导并更正原答案表中交互自由度的排印错误。

← [上一题 5.18](./exercise-5-18.md) · [本章题目目录](../chapter05.md) · [下一题 5.20](./exercise-5-20.md) →
