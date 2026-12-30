---
title: 习题 7.24：混杂 ABCDE 的两区组 2⁵ 设计同区组处理组合判别
short_title: 7.24 混杂 ABCDE 的两区组 2⁵ 设计同区组处理组合判别
description: 第9版习题7.24的中文题目、数据与答案解析
---

(exercise-7-24)=
# 习题 7.24：混杂 ABCDE 的两区组 2⁵ 设计同区组处理组合判别

[习题与答案](../../index.md) / [第 7 章　2^k 因子设计中的区组化与混杂](../chapter07.md)

第 9 版 · 第 7 章 · 原书章末习题见印刷页 P-44～P-45。题目依据第 9 版，参考答案按题意核对。

## 题目

考虑分成两个区组的 $2^5$ 因子设计。若将 $ABCDE$ 与区组混杂，则下列哪一次运行与处理组合 $acde$ 位于同一个区组中？

选项：（a）$a$；（b）$acd$；（c）$bcd$；（d）$be$；（e）$abe$；（f）以上都不是（None of the above）。

## 答案与解析

::::{dropdown} 查看参考答案与解析

选 **（d）$be$**。

当 $ABCDE$ 与区组混杂时，定义对照为

$$L=x_1+x_2+x_3+x_4+x_5\pmod 2,$$

即按处理组合中出现字母个数的奇偶性分块：

- 目标运行 $acde$：$L=1+0+1+1+1=4\equiv 0\pmod 2$（偶数字母，属主区组）；
- （a）$a$：$L=1\equiv 1\pmod 2$；
- （b）$acd$：$L=3\equiv 1\pmod 2$；
- （c）$bcd$：$L=3\equiv 1\pmod 2$；
- **（d）$be$：$L=0+1+0+0+1=2\equiv 0\pmod 2$**（偶数字母，与 $acde$ 同在主区组！）；
- （e）$abe$：$L=3\equiv 1\pmod 2$。

**重要勘误**：参考答案文件 `Exercises/ch07.pdf` 第 20 页错选了 **（f）None of the above**，经严格核验正确选项应为 **（d）$be$**。

::::

---

**答案来源**：对应 `Exercises/ch07.pdf` 的 7.24；**勘正了 `ch07.pdf` 错选（f）None of the above 的严重错误**，正确答案应为（d）$be$。

← [上一题 7.23](./exercise-7-23.md) · [本章题目目录](../chapter07.md) · [下一题 7.25](./exercise-7-25.md) →
