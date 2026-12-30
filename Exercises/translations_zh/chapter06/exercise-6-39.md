---
title: 习题 6.39：$2^k$ 设计预测响应方差与平均响应置信区间推导
short_title: 6.39 $2^k$ 设计预测响应方差与平均响应置信区间推导
description: 第9版习题6.39的中文题目、数据与答案解析
---

(exercise-6-39)=
# 习题 6.39：$2^k$ 设计预测响应方差与平均响应置信区间推导

[习题与答案](../../index.md) / [第 6 章　$2^k$ 因子设计](../chapter06.md)

第 9 版 · 第 6 章 · 原书章末习题见印刷页 P-31～P-43（PDF 第 591～603 页）。题目依据第 9 版，所有数值与图表均独立复算绘制。

## 题目

由 $2^k$ 因子设计拟合的回归模型常用于在设计空间中感兴趣的点处进行预测。假定模型包含所有主效应和两因子交互作用。

**（a）** 求设计空间中任意点 $(x_1,x_2,\ldots,x_k)$ 处预测响应 $\hat y$ 的方差。（提示：记住 $x_j$ 为编码变量；假定 $2^k$ 设计在每个设计点有相等的重复次数 $n$，从而任一回归系数估计 $\hat\beta$ 的方差为 $\sigma^2/(n2^k)$，且任意两个回归系数估计的协方差为零。）

**（b）** 利用（a）的结果，写出设计空间中点 $(x_1,x_2,\ldots,x_k)$ 处真实平均响应的 $100(1-\alpha)\%$ 置信区间公式。

## 答案与解析

::::{dropdown} 查看参考答案与解析

### （a）预测响应 $\hat y(\mathbf{x})$ 的方差推导

设包含截距、全部 $k$ 个主效应和全部 $\binom{k}{2}$ 个两因子交互作用的拟合模型为

$$\hat y(\mathbf{x}) = \hat\beta_0 + \sum_{j=1}^k \hat\beta_j x_j + \sum_{1\le i < j \le k} \hat\beta_{ij} x_i x_j.$$

在均衡重复 $n$ 次的 $2^k$ 正交设计中，设计矩阵满足 $\mathbf{X}^\top\mathbf{X} = n2^k \mathbf{I}_p$（其中参数个数 $p = 1 + k + \binom{k}{2}$），因此各系数估计相互独立（协方差均为 $0$），且方差均为 $\mathrm{Var}(\hat\beta)=\sigma^2/(n2^k)$。于是：

$$\mathrm{Var}[\hat y(\mathbf{x})] = \mathrm{Var}(\hat\beta_0) + \sum_{j=1}^k x_j^2\,\mathrm{Var}(\hat\beta_j) + \sum_{1\le i < j\le k} (x_i x_j)^2\,\mathrm{Var}(\hat\beta_{ij})$$

$$= \frac{\sigma^2}{n2^k}\left(1 + \sum_{j=1}^k x_j^2 + \sum_{1\le i < j\le k} x_i^2 x_j^2\right).$$

（若将模型简记为 $\hat y(\mathbf{x})=\hat\beta_0+\sum_{m=1}^{p-1}\hat\beta_m z_m$，其中 $z_m$ 包含主效应与交互项，则等价写作 $\mathrm{Var}[\hat y(\mathbf{x})]=\frac{\sigma^2}{n2^k}\left(1+\sum_{m=1}^{p-1} z_m^2\right)$。）

### （b）真实平均响应的 $100(1-\alpha)\%$ 置信区间

用误差均方 $MS_E$（自由度 $df_E = n2^k - p$，若仅用纯误差则为 $2^k(n-1)$）替代未知 $\sigma^2$，得预测响应的标准误：

$$\mathrm{se}[\hat y(\mathbf{x})] = \sqrt{\widehat{\mathrm{Var}}[\hat y(\mathbf{x})]} = \sqrt{\frac{MS_E}{n2^k}\left(1 + \sum_{j=1}^k x_j^2 + \sum_{1\le i < j\le k} x_i^2 x_j^2\right)}.$$

因此在点 $\mathbf{x}=(x_1,\ldots,x_k)$ 处真实平均响应 $E[y(\mathbf{x})]$ 的 $100(1-\alpha)\%$ 双侧置信区间为：

$$\hat y(\mathbf{x}) - t_{\alpha/2,\,df_E}\,\mathrm{se}[\hat y(\mathbf{x})] \;\le\; E[y(\mathbf{x})] \;\le\; \hat y(\mathbf{x}) + t_{\alpha/2,\,df_E}\,\mathrm{se}[\hat y(\mathbf{x})].$$

::::

---

**答案来源**：对应 `Exercises/ch06.pdf` 的 6.39S。

← [上一题 6.38](./exercise-6-38.md) · [本章题目目录](../chapter06.md) · [下一题 6.40](./exercise-6-40.md) →
