"""Recompute and publish ninth-edition Chapter 8 exercises (8.1..8.68). Run with .venv-book Python."""
from pathlib import Path
import json
import os
import sys

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '_out/exercises/matplotlib'))
sys.path.insert(0, str(ROOT / '_tools'))

from ch08_lib.math_engine import RESULTS, tab
from ch08_lib import data as D
from ch08_lib.part1 import build_part1
from ch08_lib.part2 import build_part2
from ch08_lib.part3 import build_part3
from ch08_lib.part4 import build_part4

OUT = ROOT / 'Exercises/translations_zh/chapter08'
OUT.mkdir(parents=True, exist_ok=True)
DATA_DIR = ROOT / 'Exercises/data'
DATA_DIR.mkdir(parents=True, exist_ok=True)

P = {}
RELATED = {}


def add_page(n, title, q, a, source=None, related=None):
    P[n] = (title, q, a, source)
    if related:
        RELATED[n] = related


def ex_link_8(ref):
    ch, num = map(int, ref.split('.'))
    return f'./exercise-8-{num}.md' if ch == 8 else f'../chapter{ch:02}/exercise-{ch}-{num}.md'


def main():
    build_part1(add_page)
    build_part2(add_page)
    build_part3(add_page)
    build_part4(add_page)

    assert sorted(P) == list(range(1, 69)), f'Expected 1..68, got {len(P)}'

    manifest = []
    for n in range(1, 69):
        title, q, a, source = P[n]
        if source is None:
            source = f'对应 `Exercises/ch08.pdf` 的 8.{n}；公式、数值与诊断图均由编者独立重算。'

        nav = [
            f'← [上一题 {"7.27" if n == 1 else "8." + str(n - 1)}]({"../chapter07/exercise-7-27.md" if n == 1 else "./exercise-8-" + str(n - 1) + ".md"})',
            '[本章题目目录](../chapter08.md)',
        ]
        if n < 68:
            nav.append(f'[下一题 8.{n + 1}](./exercise-8-{n + 1}.md) →')

        rel_block = ''
        if n in RELATED:
            rel_parts = []
            for r in RELATED[n]:
                ch_r = int(r.split('.')[0])
                if ch_r <= 8:
                    rel_parts.append(f'[{r}]({ex_link_8(r)})')
                else:
                    rel_parts.append(f'习题 {r}')
            rel_block = f'\n**关联题目**：{" · ".join(rel_parts)}\n'

        content = f'''---
title: 习题 8.{n}：{title}
short_title: 8.{n} {title}
description: 第9版习题8.{n}的中文题目、数据与答案解析
---

(exercise-8-{n})=
# 习题 8.{n}：{title}

[习题与答案](../../index.md) / [第 8 章　二水平分式因子设计](../chapter08.md)

第 9 版 · 第 8 章 · 原书章末习题见印刷页 P-46～P-61（PDF 第 606～621 页）。题目依据第 9 版，参考答案按题意核对并独立重算。

## 题目

{q}

## 答案与解析

::::{{dropdown}} 查看参考答案与解析

{a}

::::

---

**答案来源**：{source}
{rel_block}
{' · '.join(nav)}
'''
        (OUT / f'exercise-8-{n}.md').write_text(content, encoding='utf8')
        manifest.append(dict(
            number=f'8.{n}',
            title=title,
            file=f'Exercises/translations_zh/chapter08/exercise-8-{n}.md',
        ))

    # Write chapter index page
    (OUT.parent / 'chapter08.md').write_text(
        '''---
title: 第 8 章习题：二水平分式因子设计
short_title: 第 8 章习题
description: 第9版第八章68道习题及解答
---

# 第 8 章习题：二水平分式因子设计

[全部章节](../index.md) · [本章正文](../../Chapter%2008/translations_zh/00_Two-Level_Fractional_Factorial_Designs_zh.md)

本章收录第 **9 版 8.1～8.68，共 68 题**（原书章末习题印刷页 P-46～P-61），全面涵盖 $2^{k-1}$ 一半分式、$2^{k-2}$ 四分之一分式与一般 $2^{k-p}$ 分式因子设计、生成元与完整定义关系、别名结构与分辨度、最小偏差、投影性质、全折叠与单列/部分折叠增广、分式设计的区组混杂、非正则四分之三分式、Plackett–Burman 设计、超饱和设计以及中心点弯曲检验与方差稳定变换。各题均提供完整中文题干、原始数据、独立推导的别名结构、复算方差分析表与中文残差/效应概率诊断图。

参考答案文件 `Exercises/ch08.pdf` 完整收录了 8.1～8.68 全部 68 题（无漏题与重号），但在独立编程重算核查中发现并校订了多处关键错误与笔误：
- **8.32（c）**：参考答案将全部四个主效应均误除以 2，且错算 $B$ 的高水平均值为 $4.5$（实为 $8.75$）、错将 $D$ 的低水平总和 $26$ 当作均值（实为 $6.5$），正确主效应为 $A=-1.0, B=-0.5, C=-0.5, D=+5.0$；
- **8.34（b）**：参考答案在计算 $-4x_1x_2$ 时将 $x_2=1$ 误代为 $10$ 导致结果错成 $93.2$，正确预测值为 $107.6$（同时说明第 9 版题干（a）中“16 个因子点”系 $2^{4-1}=8$ 之笔误）；
- **8.35（a）**：参考答案遗漏题干“重复三次（three replicates）”条件，误将误差自由度算作 $12$，正确总观测数 $N=48$、误差自由度为 $44$；
- **8.36（d）与 8.37（d）**：参考答案均将主效应估计 $\\bar y_+-\\bar y_-$ 误除以 2（错报告为回归系数 $\\hat\\beta$），且遗漏了题目要求的各主效应别名链；
- **8.12、8.31、8.47、8.51、8.57 等印刷/引用笔误**：已修正 8.12 表头 `D=ABC` 为 `D=-ABC`、8.31（e）定义关系漏写等号、8.47（b）引用错号（原书印 `8.28`、参考答案印 `8.35`，实指 `8.46`）、8.51 混入 7 因子截距别名错行，以及 8.44 表 P8.15 原书标题误印为 `Problem 8.43` 等问题。

## 题目目录

'''
        + tab(['题号', '题目'], [[f'[8.{n}](./chapter08/exercise-8-{n}.md)', P[n][0]] for n in range(1, 69)])
        + '\n',
        encoding='utf8',
    )

    # Write JSON manifests and numerical results
    (DATA_DIR / 'chapter08-pages.json').write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf8'
    )
    (DATA_DIR / 'chapter08-results.json').write_text(
        json.dumps(RESULTS, ensure_ascii=False, indent=2) + '\n', encoding='utf8'
    )
    source_dump = {
        '8.1_from_6.11_rep1': D.DATA_6_11_REP1,
        '8.2_from_Ex6.1': D.DATA_EX_6_1,
        '8.3_8.4_8.10_from_6.24': D.DATA_6_24,
        '8.5_8.6_8.7_from_Ex6.6': D.DATA_EX_6_6,
        '8.8_leaf_spring': D.DATA_8_8,
        '8.11_8.12_from_6.26': D.DATA_6_26,
        '8.13_from_Ex8.1': D.DATA_EX_8_1,
        '8.17_inventory': {'a': D.DATA_8_17_A, 'b': D.DATA_8_17_B, 'c': D.DATA_8_17_C},
        '8.21_anodes': D.DATA_8_21,
        '8.22_camber_y': D.DATA_8_22_Y,
        '8.23_spin_coater': D.DATA_8_23,
        '8.24_wine_ranks': D.DATA_8_24_RANKS,
        '8.25_8.56_8.57_8.58_from_6.35_6.42': D.DATA_6_35_FULL,
        '8.26_surfactin_y': D.DATA_8_26_Y,
        '8.27_apatite': D.DATA_8_27,
        '8.28_supercritical': {'factorial': D.DATA_8_28, 'center': D.DATA_8_28_CENTER},
        '8.29_solder_paste': D.DATA_8_29,
        '8.30_pb20_rate': D.DATA_8_30_RATE,
        '8.32_y': D.DATA_8_32_Y,
        '8.36_y': D.DATA_8_36_Y,
        '8.37_y': D.DATA_8_37_Y,
        '8.38_y': D.DATA_8_38_Y,
        '8.39_y': D.DATA_8_39_Y,
        '8.40_peanut_y': D.DATA_8_40_Y,
        '8.41_grill_c': D.DATA_8_41_C,
        '8.42_transistor': {'run_order': D.DATA_8_42_RUN_ORDER, 'gain': D.DATA_8_42_GAIN},
        '8.43_heat_treat': {'run_order': D.DATA_8_43_RUN_ORDER, 'pitch': D.DATA_8_43_PITCH},
        '8.44_soup_sd': D.DATA_8_44_SD,
    }
    (DATA_DIR / 'chapter08-source.json').write_text(
        json.dumps(source_dump, ensure_ascii=False, indent=2) + '\n', encoding='utf8'
    )

    manifest_path = ROOT / 'Exercises/data/pages.json'
    existing = json.loads(manifest_path.read_text(encoding='utf8'))
    before = [v for v in existing if int(v['number'].split('.')[0]) < 8]
    after = [v for v in existing if int(v['number'].split('.')[0]) > 8]
    manifest_path.write_text(json.dumps(before + manifest + after, ensure_ascii=False, indent=2) + '\n', encoding='utf8')

    tocpath = ROOT / 'toc.yml'
    toc = tocpath.read_text(encoding='utf8')
    start = toc.find('        - file: Exercises/translations_zh/chapter08.md')
    next_pos = toc.find('        - file: Exercises/translations_zh/chapter09.md')
    end = next_pos if next_pos >= 0 else toc.index('    - file: Chapter 01/')
    if start >= 0:
        toc = toc[:start] + toc[end:]
    next_pos = toc.find('        - file: Exercises/translations_zh/chapter09.md')
    end = next_pos if next_pos >= 0 else toc.index('    - file: Chapter 01/')
    lines = [
        '        - file: Exercises/translations_zh/chapter08.md',
        '          title: 第 8 章　二水平分式因子设计习题',
        '          children:',
    ]
    for v in manifest:
        lines.extend([f'            - file: {v["file"]}', f'              title: {json.dumps(v["number"] + " " + v["title"], ensure_ascii=False)}'])
    toc_updated = toc[:end] + '\n'.join(lines) + '\n' + toc[end:]
    tocpath.write_bytes(toc_updated.replace('\r\n', '\n').replace('\n', '\r\n').encode('utf8'))

    last_ch7 = ROOT / 'Exercises/translations_zh/chapter07/exercise-7-27.md'
    if last_ch7.is_file():
        s7 = last_ch7.read_text(encoding='utf8')
        if '[下一题 8.1]' not in s7:
            last_ch7.write_text(s7.rstrip() + ' · [下一题 8.1](../chapter08/exercise-8-1.md) →\n', encoding='utf8')

    print(f'Generated 68 Chapter 8 exercise pages, chapter index, JSON files, and figures.')


if __name__ == '__main__':
    main()
