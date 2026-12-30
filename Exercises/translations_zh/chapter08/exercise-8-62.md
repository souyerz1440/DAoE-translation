---
title: 习题 8.62：12 次 Plackett–Burman 设计的正则性判断
short_title: 8.62 12 次 Plackett–Burman 设计的正则性判断
description: 第9版习题8.62的中文题目、数据与答案解析
---

(exercise-8-62)=
# 习题 8.62：12 次 Plackett–Burman 设计的正则性判断

[习题与答案](../../index.md) / [第 8 章　二水平分式因子设计](../chapter08.md)

第 9 版 · 第 8 章 · 原书章末习题见印刷页 P-46～P-61（PDF 第 606～621 页）。题目依据第 9 版，参考答案按题意核对并独立重算。

## 题目

最多可研究 11 个因子的 12 次 Plackett–Burman 设计是一个正则分式（regular fraction）。

选项：（a）正确（True）；（b）错误（False）。

## 答案与解析

::::{dropdown} 查看参考答案与解析

选 **（b）错误（False）**。正则两水平分式因子设计的试验次数必须是 2 的幂次（$N=2^{k-p}$，且任何两个效应要么完全正交、要么完全混杂）；$12$ 不是 2 的幂次，因此 12 次 Plackett–Burman 设计是典型的**非正则（nonregular）**分式设计，其主效应与两因子交互作用之间呈现复杂的部分别名（权重为 $\pm 1/3$）。

::::

---

**答案来源**：对应 `Exercises/ch08.pdf` 的 8.62；独立严谨推导判断。

← [上一题 8.61](./exercise-8-61.md) · [本章题目目录](../chapter08.md) · [下一题 8.63](./exercise-8-63.md) →
