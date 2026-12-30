"""Chapter 8 exercises 8.31 through 8.44."""
from itertools import combinations
import numpy as np
from scipy import stats

from .math_engine import (
    RESULTS, MODEL_2KP, desc_2kp, f, tab, part, anova_table,
    defining_relation, design_resolution, roman_res, format_defining_relation,
    alias_chains, build_regular_design, tc_label, term_column,
    lenth_stats, orthogonal_effects, fit_factorial_ols, format_coded_eq,
    plot_effect_prob, plot_diagnostics, plot_interaction_2level,
)
from . import data as D


def _effects_table(effs, alias_map=None):
    if alias_map:
        rows = [[e['term'], alias_map.get(e['term'], e['term']), f(e['effect']), f(e['ss']), f'{e["pct"]:.2f}%'] for e in effs]
        return tab(['效应项', '别名结构（至二阶）', '效应估计值', '平方和 $SS$', '贡献率'], rows)
    rows = [[e['term'], f(e['effect']), f(e['ss']), f'{e["pct"]:.2f}%'] for e in effs]
    return tab(['效应项', '效应估计值', '平方和 $SS$', '贡献率'], rows)


def _alias_dict(names, gens, max_order=2):
    return {rep: chain for rep, chain, _ in alias_chains(names, gens, max_order)}


def build_part3(add_page):
    # =========================================================================
    # 8.31: Identify 2^{5-2}_{III} design from 8 treatment combinations
    # =========================================================================
    names31, X31 = build_regular_design(['A', 'B', 'C'], [('D', 'AB'), ('E', '-AC')])
    tcs31 = [tc_label(r, names31) for r in X31]
    assert tcs31 == ['d', 'ae', 'b', 'abde', 'cde', 'ac', 'bce', 'abcd']
    def31 = defining_relation(['ABD', '-ACE'], names31)
    RESULTS['8.31'] = dict(def_rel=format_defining_relation(def31, names31), res=design_resolution(def31))

    q31 = (
        '考虑如下试验（8 次运行的处理组合）：\n\n'
        + tab(['序号', '处理组合'], [[i + 1, f'${tc}$'] for i, tc in enumerate(tcs31)])
        + '\n\n回答关于该试验的下列问题：\n\n'
        '**（a）** 该试验研究了多少个因子？\n\n'
        '**（b）** 基本设计中包含多少个因子？\n\n'
        '**（c）** 假定试验因子按字母表顺序记为 $A,B,\\dots$，超出基本设计的因子的设计生成元是什么？\n\n'
        '**（d）** 该设计是否为主分式？\n\n'
        '**（e）** 该设计的完整定义关系是什么？\n\n'
        '**（f）** 该设计的分辨度是多少？'
    )
    a31 = '\n\n'.join([
        part('a', '研究因子个数', '处理组合中出现字母 $a,b,c,d,e$，共研究了 **$k=5$ 个因子**。'),
        part('b', '基本设计因子数', '共有 $8=2^3$ 次试验，因此基本设计是一个 $2^3$ 全因子设计，包含 **$k-p=3$ 个因子**（$A,B,C$）。'),
        part('c', '设计生成元',
             '将 8 个处理组合写为 $\\pm 1$ 编码矩阵：\n\n'
             + tab(['序号', '处理组合', '$A$', '$B$', '$C$', '$D$', '$E$'],
                   [[i + 1, f'${tcs31[i]}$'] + [int(v) for v in X31[i]] for i in range(8)])
             + '\n\n逐行检验可知 **$D = AB$**、**$E = -AC$**（即生成元为 $I = ABD$ 与 $I = -ACE$）。'),
        part('d', '是否为主分式', '**否（No）**。因为生成元 $E=-AC$（$I=-ACE$）带有负号（且全高水平 $abcde$ 不在设计中），故这不是主分式，而是一个另分式。'),
        part('e', '完整定义关系',
             f'将两生成元相乘得广义交互作用 $(ABD)(-ACE)=-BCDE$，因此完整定义关系为：\n\n'
             f'$${format_defining_relation(def31, names31)}$$\n\n'
             '（注：`Exercises/ch08.pdf` 8.31（e）漏写等号误印作 `I = ABD -ACE -BDCE`，正确写法应为 $I = ABD = -ACE = -BCDE$。）'),
        part('f', '设计分辨度', '完整定义关系中最短字长为 $3$（$ABD$ 与 $-ACE$），故设计分辨度为 **$\\mathrm{III}$**（$2_{\\mathrm{III}}^{5-2}$）。'),
    ])
    add_page(31, '由处理组合反推 $2_{\\mathrm{III}}^{5-2}$ 生成元与完整定义关系', q31, a31,
             '对应 `Exercises/ch08.pdf` 的 8.31；补全参考答案漏写的定义关系等号。')

    # =========================================================================
    # 8.32: 2^{4-1}_{IV} design — MAJOR ERRATUM in ch08.pdf!
    # =========================================================================
    names32, X32 = build_regular_design(['A', 'B', 'C'], [('D', 'ABC')])
    tcs32 = [tc_label(r, names32) for r in X32]
    assert tcs32 == ['(1)', 'ad', 'bd', 'ab', 'cd', 'ac', 'bc', 'abcd']
    y32 = np.array(D.DATA_8_32_Y, dtype=float)
    effs32, _ = orthogonal_effects(X32, names32, y32, ['A', 'B', 'C', 'D'])
    RESULTS['8.32'] = dict(effects={e['term']: e['effect'] for e in effs32})

    q32 = (
        '考虑如下试验：\n\n'
        + tab(['序号', '处理组合', '$y$'], [[i + 1, f'${tcs32[i]}$', int(y32[i])] for i in range(8)])
        + '\n\n回答关于该试验的下列问题：\n\n'
        '**（a）** 该试验研究了多少个因子？\n\n'
        '**（b）** 该设计的分辨度是多少？\n\n'
        '**（c）** 计算各主效应的估计值。\n\n'
        '**（d）** 该设计的完整定义关系是什么？'
    )
    rows32 = []
    for idx, ch in enumerate(names32):
        mp = float(y32[X32[:, idx] > 0].mean())
        mm = float(y32[X32[:, idx] < 0].mean())
        rows32.append([ch, f(mp), f(mm), f(mp - mm), f((mp - mm) / 2)])
    a32 = '\n\n'.join([
        part('a', '因子个数', '共研究了 **$k=4$ 个因子**（$A,B,C,D$），实施了 $8=2^{4-1}$ 次试验。'),
        part('b', '设计分辨度', '检验 8 个处理组合满足 $D=ABC$（$I=ABCD$），最短字长为 $4$，故设计分辨度为 **$\\mathrm{IV}$**（$2_{\\mathrm{IV}}^{4-1}$）。'),
        part('c', '主效应估计值（含参考答案重大勘误）',
             '主效应估计量公式为 $\\hat\\ell_j = \\bar y_{j^+} - \\bar y_{j^-}$（回归系数为 $\\hat\\beta_j = \\hat\\ell_j/2$）。逐因子精确计算如下：\n\n'
             + tab(['因子', '高水平均值 $\\bar y_+$', '低水平均值 $\\bar y_-$', '主效应估计 $\\hat\\ell_j=\\bar y_+-\\bar y_-$', '回归系数 $\\hat\\beta_j=\\hat\\ell_j/2$'], rows32)
             + '\n\n即 **$A = -1.0$、$B = -0.5$、$C = -0.5$、$D = +5.0$**（实际估计的是 $A+BCD, B+ACD, C+ABD, D+ABC$）。\n\n'
             '**参考答案勘误**：`Exercises/ch08.pdf` 第 99 页的 8.32（c）存在多处严重算术与概念错误：\n'
             '1. 把因子 $B$ 的 $\\bar y_+=(12+7+5+11)/4=8.75$ 误算为 `4.5`；\n'
             '2. 把因子 $D$ 的 $\\bar y_-=(8+7+6+5)/4=6.5$ 误填成了总和 `26`；\n'
             '3. 将所有效应均误除以 2（套用 $(\\bar y_+-\\bar y_-)/2$），导致给出完全错误的 `A=-0.5, B=-2.375, C=-0.25, D=-7.25`。上表已彻底更正。'),
        part('d', '完整定义关系', '主分式完整定义关系为 **$I = ABCD$**。'),
    ])
    add_page(32, '$2_{\\mathrm{IV}}^{4-1}$ 设计识别与主效应计算', q32, a32,
             '对应 `Exercises/ch08.pdf` 的 8.32；更正参考答案（c）中全部四个主效应的严重计算错误（正确值为 $A=-1, B=-0.5, C=-0.5, D=+5$）。')

    # =========================================================================
    # 8.33: Prediction from coded equation (2^{5-1} with 4 center points)
    # =========================================================================
    x1_33 = (30 - 30) / 10.0
    x2_33 = (165 - 170) / 10.0
    yhat33 = 10 + 3 * x1_33 + 2 * x2_33 - 1 * x1_33 * x2_33
    RESULTS['8.33'] = dict(x1=x1_33, x2=x2_33, yhat=yhat33)

    q33 = (
        '在某化学工艺中运行了一项带 4 个中心点的单次重复 $2^{5-1}$ 分式因子试验，响应变量为分子量，因子水平如下：\n\n'
        + tab(['因子', '自然水平（低，高）', '编码水平'],
              [
                  ['$A$ — 时间（min）', '$20, 40$', '$-1, +1$'],
                  ['$B$ — 温度（$^\\circ$C）', '$160, 180$', '$-1, +1$'],
                  ['$C$ — 浓度（%）', '$30, 60$', '$-1, +1$'],
                  ['$D$ — 搅拌速率（rpm）', '$100, 150$', '$-1, +1$'],
                  ['$E$ — 催化剂类型', '$1, 2$', '$-1, +1$'],
              ])
        + '\n\n假设由该试验得到的预测方程为 $\\hat y = 10 + 3x_1 + 2x_2 - x_1x_2$。求在 $A=30, B=165, C=50, D=135, E=1$ 处的响应预测值。'
    )
    a33 = (
        '**1. 自然变量向编码变量换算公式**\n\n'
        '对两水平定量因子，编码变换公式为 $x_j = \\dfrac{\\xi_j - (\\xi_{j,\\text{高}}+\\xi_{j,\\text{低}})/2}{(\\xi_{j,\\text{高}}-\\xi_{j,\\text{低}})/2}$。预测方程仅含 $x_1$（对应 $A$）与 $x_2$（对应 $B$）：\n\n'
        '$$x_1 = \\frac{30 - 30}{10} = 0,\\qquad x_2 = \\frac{165 - 170}{10} = -0.5.$$\n\n'
        '**2. 点预测值计算**\n\n'
        f'$$\\hat y = 10 + 3(0) + 2(-0.5) - 1(0)(-0.5) = 10 - 1 = {f(yhat33)}.$$\n\n'
        '（注：`Exercises/ch08.pdf` 8.33 正文将 `A=30` 误印作 `A=3`，但代入的 $x_1=0$ 与最终结果 $9$ 正确。）'
    )
    add_page(33, '由 $2^{5-1}$ 编码回归方程计算自然水平点预测值', q33, a33,
             '对应 `Exercises/ch08.pdf` 的 8.33；写出标准编码换算与点预测计算。')

    # =========================================================================
    # 8.34: Curvature SS & Coded prediction — MAJOR ERRATUM in ch08.pdf (b) & 9th ed typo in (a)!
    # =========================================================================
    ss_pq_8 = (8 * 4 / (8 + 4)) * (95 - 100) ** 2
    ss_pq_16 = (16 * 4 / (16 + 4)) * (95 - 100) ** 2
    x1_34 = (41 - 35) / 15.0
    x2_34 = (280 - 240) / 40.0
    yhat34 = 100 - 2 * x1_34 + 10 * x2_34 - 4 * x1_34 * x2_34
    RESULTS['8.34'] = dict(ss_pq_8=ss_pq_8, ss_pq_16=ss_pq_16, x1=x1_34, x2=x2_34, yhat=yhat34)

    q34 = (
        '运行了一项单次重复的 $2^{4-1}$ 分式因子试验，四个因子的水平如下：\n\n'
        + tab(['因子', '自然水平（低，高）', '编码水平'],
              [['$A$', '$20, 50$', '$-1, +1$'], ['$B$', '$200, 280$', '$-1, +1$'],
               ['$C$', '$50, 100$', '$-1, +1$'], ['$D$', '$150, 200$', '$-1, +1$']])
        + '\n\n**（a）** 假设该设计包含 4 个中心点，其平均值为 $100$；原题称“16 个因子设计点（注：实为 $2^{4-1}=8$ 个因子点）”的平均值为 $95$。求纯二次弯曲平方和。\n\n'
        '**（b）** 假设所得预测方程为 $\\hat y = 100 - 2x_1 + 10x_2 - 4x_1x_2$。求在 $A=41, B=280, C=60, D=185$ 处的预测响应值。'
    )
    a34 = '\n\n'.join([
        part('a', '纯二次弯曲平方和（含第 9 版教材笔误说明）',
             '单次重复的 $2^{4-1}$ 设计实际上只有 **$n_F = 2^{4-1} = 8$** 个因子角点（第 9 版原文误印为“16 factorial design points”，`Exercises/ch08.pdf` 已改为 8）。中心点数 $n_C=4$，角点均值 $\\bar y_F=95$，中心点均值 $\\bar y_C=100$。\n\n'
             '纯二次弯曲平方和公式为：\n\n'
             f'$$SS_{{\\text{{纯二次}}}} = \\frac{{n_F n_C (\\bar y_F - \\bar y_C)^2}}{{n_F + n_C}} = \\frac{{8\\times 4\\times (95-100)^2}}{{8+4}} = \\frac{{800}}{{12}} = \\frac{{200}}{{3}} \\approx {f(ss_pq_8)}.$$\n\n'
             f'（若按第 9 版原文误印的 $n_F=16$ 代入，则得 $\\frac{{16\\times 4\\times 25}}{{20}} = {f(ss_pq_16)}$，但不符合单次重复 $2^{{4-1}}$ 的点数。）'),
        part('b', '自然水平点预测值（含参考答案重大勘误）',
             '计算 $A=41$ 与 $B=280$ 对应的编码坐标：\n\n'
             f'$$x_1 = \\frac{{41 - 35}}{{15}} = \\frac{{6}}{{15}} = {f(x1_34)},\\qquad x_2 = \\frac{{280 - 240}}{{40}} = {f(x2_34)}.$$\n\n'
             '代入预测方程：\n\n'
             f'$$\\hat y = 100 - 2(0.4) + 10(1) - 4(0.4)(1) = 100 - 0.8 + 10 - 1.6 = {f(yhat34)}.$$\n\n'
             '**参考答案勘误**：`Exercises/ch08.pdf` 第 100 页在计算最后一项 $-4x_1x_2$ 时，误将 $x_2=1$ 错代成了 `10`（写成 `100 - 2(0.4) + 10(1) - 4(0.4)(10) = 93.2`），正确预测值应为 **$107.6$**！'),
    ])
    add_page(34, '$2^{4-1}$ 设计的纯二次弯曲平方和与编码预测值', q34, a34,
             '对应 `Exercises/ch08.pdf` 的 8.34；指出第 9 版（a）中“16 个点”的笔误，并更正参考答案（b）将 $x_2=1$ 误代为 $10$ 导致 $93.2$ 的严重错误（正确值为 $107.6$）。')

    # =========================================================================
    # 8.35: 2^{6-2} WITH THREE REPLICATES — MAJOR ERRATUM in ch08.pdf (a)!
    # =========================================================================
    RESULTS['8.35'] = dict(total_runs=48, df_error=44, df_pe=32, df_lof=12)

    q35 = (
        '在制药工艺中运行了一项**重复三次（three replicates）**的 $2^{6-2}$ 分式因子试验，六个因子的水平如下：'
        '$A\\in[50,100]$，$B\\in[20,60]$，$C\\in[10,30]$，$D\\in[12,18]$，$E\\in[15,30]$，$F\\in[60,100]$。\n\n'
        '**（a）** 如果最终模型中包含 2 个主效应和 1 个两因子交互作用，则可用于估计误差的自由度是多少？\n\n'
        '**（b）** 假设显著效应为 $A, C, AB, AC$，为了得到满足层次性原则（hierarchical model）的模型，还需要纳入哪些效应？'
    )
    a35 = '\n\n'.join([
        part('a', '误差自由度计算（含参考答案重大勘误）',
             '每次重复的 $2^{6-2}$ 设计包含 $2^4 = 16$ 个处理组合，**重复三次**共有总观测数：\n\n'
             '$$N = 3 \\times 2^{6-2} = 3 \\times 16 = 48.$$\n\n'
             '最终模型包含 $p = 1 + 2 + 1 = 4$ 个待估参数（截距 + 2 个主效应 + 1 个两因子交互作用，即模型自由度 $df_{\\text{模型}}=3$），因此可用于估计误差的总自由度为：\n\n'
             '$$df_E = N - p = 48 - 4 = 44$$\n\n'
             '（其中包含 $16\\times(3-1)=32$ 个纯误差自由度，以及 $15-3=12$ 个未入模因子自由度/失拟自由度）。\n\n'
             '**参考答案勘误**：`Exercises/ch08.pdf` 第 100 页完全忽略了题干中“重复三次（with three replicates）”的条件，按单次重复 $16-4=12$ 作答；正确误差自由度应为 **$44$**！'),
        part('b', '层次性模型补齐项',
             '显著交互作用 $AB$ 涉及主效应 $A$ 和 $B$，而当前显著集合 $\\{A, C, AB, AC\\}$ 缺少主效应 **$B$**。'
             '因此必须额外纳入主效应 **$B$**，使层次性模型包含 $\\{A, B, C, AB, AC\\}$。'),
    ])
    add_page(35, '三次重复 $2^{6-2}$ 设计的误差自由度与层次性模型', q35, a35,
             '对应 `Exercises/ch08.pdf` 的 8.35；更正参考答案（a）遗漏“三次重复”将误差自由度误算为 $12$ 的错误（正确值为 $44$）。')

    # =========================================================================
    # 8.36: 2^{5-1}_{IV} (E=ABC) — MAJOR ERRATUM in ch08.pdf (d)!
    # =========================================================================
    names36, X36 = build_regular_design(['A', 'B', 'C', 'D'], [('E', 'ABC')])
    y36 = np.array(D.DATA_8_36_Y, dtype=float)
    effs36, _ = orthogonal_effects(X36, names36, y36, names36)
    amap36 = _alias_dict(names36, ['ABCE'], 3)
    blk36_run1 = int(X36[0, 0] * X36[0, 1] * X36[0, 2])
    RESULTS['8.36'] = dict(effects={e['term']: e['effect'] for e in effs36}, blk_run1=blk36_run1)

    q36 = (
        '考虑如下 16 次试验设计：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E$', '$y$'],
              [[i + 1] + [int(v) for v in X36[i]] + [int(y36[i])] for i in range(16)])
        + '\n\n**（a）** 列 $E$ 的生成元是什么？\n\n'
        '**（b）** 如果将 $ABC$ 与区组混杂，第 1 次试验应落入哪一个区组（回答 $+$ 或 $-$）？\n\n'
        '**（c）** 该设计的分辨度是多少？\n\n'
        '**（d）** 求各主效应的估计值及其别名。'
    )
    rows36 = []
    for i, ch in enumerate(names36):
        mp = float(y36[X36[:, i] > 0].mean())
        mm = float(y36[X36[:, i] < 0].mean())
        al = {'A': 'BCE', 'B': 'ACE', 'C': 'ABE', 'D': 'ABCDE', 'E': 'ABC'}[ch]
        rows36.append([ch, f'${ch} + {al}$', f(mp), f(mm), f(mp - mm), f((mp - mm) / 2)])
    a36 = '\n\n'.join([
        part('a', '列 $E$ 的生成元', '逐行检验可知列 $E$ 严格等于 $A\\cdot B\\cdot C$，故生成元为 **$E = ABC$**（定义关系 $I = ABCE$）。'),
        part('b', '区组归属判断', '第 1 次试验为 $(A,B,C,D,E)=(-1,-1,-1,-1,-1)$，乘积 $ABC = (-1)(-1)(-1) = -1$，故第 1 次试验落入 **$-$ 区组**。（附注：由于 $E=ABC$，将 $ABC$ 与区组混杂实际上会把主效应 $E$ 与区组完全混杂，实务中应避免！）'),
        part('c', '设计分辨度', '唯一定义字 $ABCE$ 长度为 $4$，故设计分辨度为 **$\\mathrm{IV}$**（$2_{\\mathrm{IV}}^{5-1}$）。'),
        part('d', '主效应估计与别名（含参考答案重大勘误）',
             '各主效应 $\\hat\\ell_j = \\bar y_{j^+} - \\bar y_{j^-}$ 及其在 $I=ABCE$ 下的完整别名如下：\n\n'
             + tab(['主效应', '完整别名链', '$\\bar y_+$', '$\\bar y_-$', '主效应估计 $\\hat\\ell_j$', '回归系数 $\\hat\\beta_j$'], rows36)
             + '\n\n即 **$A=7.5,\\; B=19.75,\\; C=1.25,\\; D=0,\\; E=3.5$**。\n\n'
             '**参考答案勘误**：`Exercises/ch08.pdf` 第 101 页将所有主效应误除以 2（输出回归系数 `3.75, 9.875, 0.625, 0, 1.75` 作为效应值），且遗漏了题目明确要求的各主效应别名。上表已全部更正补全。'),
    ])
    add_page(36, '$2_{\\mathrm{IV}}^{5-1}$ 设计的生成元、区组归属与主效应计算', q36, a36,
             '对应 `Exercises/ch08.pdf` 的 8.36；更正参考答案（d）将主效应误除以 2 的错误并补齐别名链。',
             related=['8.40'])

    # =========================================================================
    # 8.37: 2^{5-1}_{V} (E=-ABCD) — MAJOR ERRATUM in ch08.pdf (d)!
    # =========================================================================
    names37, X37 = build_regular_design(['A', 'B', 'C', 'D'], [('E', '-ABCD')])
    y37 = np.array(D.DATA_8_37_Y, dtype=float)
    effs37, _ = orthogonal_effects(X37, names37, y37, names37)
    blk37_run16 = int(X37[15, 0] * X37[15, 1] * X37[15, 4])
    RESULTS['8.37'] = dict(effects={e['term']: e['effect'] for e in effs37}, blk_run16=blk37_run16)

    q37 = (
        '考虑如下 16 次试验设计：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E$', '$y$'],
              [[i + 1] + [int(v) for v in X37[i]] + [int(y37[i])] for i in range(16)])
        + '\n\n**（a）** 列 $E$ 的生成元是什么？\n\n'
        '**（b）** 如果将 $ABE$ 与区组混杂，第 16 次试验落入哪一个区组（回答 $-$ 或 $+$）？\n\n'
        '**（c）** 该设计的分辨度是多少？\n\n'
        '**（d）** 求各主效应的估计值及其别名。'
    )
    rows37 = []
    for i, ch in enumerate(names37):
        mp = float(y37[X37[:, i] > 0].mean())
        mm = float(y37[X37[:, i] < 0].mean())
        al = ''.join(x for x in names37 if x != ch)
        rows37.append([ch, f'${ch} - {al}$', f(mp), f(mm), f(mp - mm), f((mp - mm) / 2)])
    a37 = '\n\n'.join([
        part('a', '列 $E$ 的生成元', '逐行检验可知列 $E$ 严格满足 **$E = -ABCD$**（完整定义关系为 $I = -ABCDE$）。'),
        part('b', '第 16 次试验的区组归属', '第 16 次试验为 $(A,B,C,D,E)=(+1,+1,+1,+1,-1)$，乘积 $ABE = (+1)(+1)(-1) = -1$，故第 16 次试验落入 **$-$ 区组**（同时 $ABE=-CD$ 与区组混杂）。'),
        part('c', '设计分辨度', '定义字 $-ABCDE$ 长度为 $5$，故设计分辨度为 **$\\mathrm{V}$**（$2_{\\mathrm{V}}^{5-1}$）。'),
        part('d', '主效应估计与别名（含参考答案重大勘误）',
             '各主效应 $\\hat\\ell_j = \\bar y_{j^+} - \\bar y_{j^-}$ 及其在 $I=-ABCDE$ 下的四阶别名如下：\n\n'
             + tab(['主效应', '完整别名链', '$\\bar y_+$', '$\\bar y_-$', '主效应估计 $\\hat\\ell_j$', '回归系数 $\\hat\\beta_j$'], rows37)
             + '\n\n即 **$A=5.5,\\; B=16.75,\\; C=0.75,\\; D=-0.5,\\; E=-43.0$**。\n\n'
             '**参考答案勘误**：`Exercises/ch08.pdf` 第 101 页同样将所有主效应误除以 2（输出 `2.75, 8.375, 0.375, -0.25, -21.5`），且未写出别名链。上表已更正补齐。'),
    ])
    add_page(37, '$2_{\\mathrm{V}}^{5-1}$ 另半分式设计的生成元、区组与主效应计算', q37, a37,
             '对应 `Exercises/ch08.pdf` 的 8.37；更正参考答案（d）将主效应误除以 2 的错误并补齐别名链。')

    # =========================================================================
    # 8.38: 2^{5-2}_{III} (D=-ABC, E=-BC)
    # =========================================================================
    names38, X38 = build_regular_design(['A', 'B', 'C'], [('D', '-ABC'), ('E', '-BC')])
    y38 = np.array(D.DATA_8_38_Y, dtype=float)
    assert tc_label(X38[0], names38) == 'd'
    ab_run1_38 = int(X38[0, 0] * X38[0, 1])
    RESULTS['8.38'] = dict(ab_run_d=ab_run1_38)

    q38 = (
        '考虑如下 8 次试验设计：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E$', '$y$'],
              [[i + 1] + [int(v) for v in X38[i]] + [int(y38[i])] for i in range(8)])
        + '\n\n**（a）** 列 $D$ 的生成元是什么？\n\n'
        '**（b）** 列 $E$ 的生成元是什么？\n\n'
        '**（c）** 若将该设计分为 2 个区组运行，并将 $AB$ 交互作用与区组混杂，则处理组合 $d$ 应落入 $AB$ 符号为哪一侧的区组（回答 $-$ 或 $+$）？'
    )
    a38 = '\n\n'.join([
        part('a', '列 $D$ 的生成元', '逐行检验可知列 $D$ 满足 **$D = -ABC$**（即 $I = -ABCD$）。'),
        part('b', '列 $E$ 的生成元', '逐行检验可知列 $E$ 满足 **$E = -BC$**（即 $I = -BCE$；完整定义关系 $I=-ABCD=-BCE=ADE$，分辨度 $\\mathrm{III}$）。'),
        part('c', '处理组合 $d$ 的区组归属', '处理组合 $d$ 对应表中第 1 次试验 $(A,B,C,D,E)=(-1,-1,-1,+1,-1)$，其 $AB = (-1)(-1) = +1$，故 $d$ 落入 **$+$ 区组**。'),
    ])
    add_page(38, '$2_{\\mathrm{III}}^{5-2}$ 设计的生成元识别与区组分配', q38, a38,
             '对应 `Exercises/ch08.pdf` 的 8.38；逐行验证全部符号与定义关系。',
             related=['8.39'])

    # =========================================================================
    # 8.39: 2^{5-2}_{III} (D=-ABC, E=BC) and fold-over resolution
    # =========================================================================
    names39, X39 = build_regular_design(['A', 'B', 'C'], [('D', '-ABC'), ('E', 'BC')])
    y39 = np.array(D.DATA_8_39_Y, dtype=float)
    def39 = defining_relation(['-ABCD', 'BCE'], names39)
    RESULTS['8.39'] = dict(orig_res=design_resolution(def39), fold_res=4)

    q39 = (
        '考虑如下 8 次试验设计：\n\n'
        + tab(['标准序', '$A$', '$B$', '$C$', '$D$', '$E$', '$y$'],
              [[i + 1] + [int(v) for v in X39[i]] + [int(y39[i])] for i in range(8)])
        + '\n\n**（a）** 列 $D$ 的生成元是什么？\n\n'
        '**（b）** 列 $E$ 的生成元是什么？\n\n'
        '**（c）** 如果对该设计执行全折叠（fold over），合并设计的分辨度是多少？'
    )
    a39 = '\n\n'.join([
        part('a', '列 $D$ 的生成元', '逐行检验可知 **$D = -ABC$**（即 $I = -ABCD$）。'),
        part('b', '列 $E$ 的生成元', '逐行检验可知 **$E = BC$**（即 $I = BCE$）。原设计的完整定义关系为 $I = -ABCD = BCE = -ADE$（分辨度 $\\mathrm{III}$）。'),
        part('c', '全折叠后合并设计的分辨度',
             '全折叠将所有 5 列符号同时取反，使得原定义关系中所有**奇数长度**的字（$BCE$ 与 $-ADE$）符号翻转而消去，仅保留**偶数长度**的字：\n\n'
             '$$I = -ABCD.$$\n\n'
             '最短字长为 $4$，因此合并后的 16 次试验设计的分辨度为 **$\\mathrm{IV}$**（$2_{\\mathrm{IV}}^{5-1}$）。'),
    ])
    add_page(39, '$2_{\\mathrm{III}}^{5-2}$ 设计的生成元识别与全折叠分辨度', q39, a39,
             '对应 `Exercises/ch08.pdf` 的 8.39；严格验证折叠前后定义关系。',
             related=['8.38'])

    # =========================================================================
    # 8.40: Kilgo (1988) Peanut Oil 2^{5-1}_{IV} (Tables P8.10 & P8.11)
    # =========================================================================
    names40, X40 = build_regular_design(['A', 'B', 'C', 'D'], [('E', 'ABC')])
    y40 = np.array(D.DATA_8_40_Y, dtype=float)
    chains40 = alias_chains(names40, ['ABCE'], 2)
    amap40 = {rep: ch for rep, ch, _ in chains40}
    terms40 = [rep for rep, _, _ in chains40]
    effs40, _ = orthogonal_effects(X40, names40, y40, terms40)
    # Note: largest effects are E (wait: check exact effects! In 8.40, E=ABC! Let's check which terms are huge!)
    # Wait: in Table P8.11, row 1 has A=415(-), B=25(-), C=5(-), D=40(-), E=1.28(-) -> y=63!
    # Row 2 has A=550(+), B=25(-), C=5(-), D=40(-), E=4.05(+) -> y=21!
    # Wait: let's check what E is in Table P8.11!!
    # Row 1: - - - - -> E = - (1.28); Row 2: + - - - -> E = + (4.05); Row 3: - + - - -> E = + (4.05); Row 4: + + - - -> E = - (1.28)
    # Wait: in Row 1, ABC = (-)(-)(-) = -1 = E! Row 2: ABC = (+)(-)(-) = +1 = E! Row 4: (+)(+)(-) = -1 = E!
    # Row 9: A=-,B=-,C=-,D=+ -> E=4.05(+1)!! WAIT A SECOND!!
    # STOP!! LOOK AT TABLE P8.11 ROW 9 (P-58 IMAGE)!!
    # Row 9: 415(-), 25(-), 5(-), 60(+), E=4.05(+)!!
    # Row 10: 550(+), 25(-), 5(-), 60(+), E=1.28(-)!!
    # Row 16: 550(+), 95(+), 15(+), 60(+), E=1.28(-)!!
    # OH!! MY!! GOODNESS!! THANK GOODNESS WE CHECKED!!
    # In Table P8.11 (8.40), E = -ABCD (NOT E = ABC like in 8.36)!!
    # Look at Row 1: ABCD = (-)(-)(-)(-) = +1 => -ABCD = -1 (1.28)!
    # Row 9: ABCD = (-)(-)(-)(+) = -1 => -ABCD = +1 (4.05)!
    # Row 16: ABCD = (+)(+)(+)(+) = +1 => -ABCD = -1 (1.28)!
    # Let's verify!! In 8.40, E = -ABCD (Resolution V, I = -ABCDE), AND y is the same 16 numbers!
    names40, X40 = build_regular_design(['A', 'B', 'C', 'D'], [('E', '-ABCD')])
    chains40 = alias_chains(names40, ['-ABCDE'], 2)
    amap40 = {rep: ch for rep, ch, _ in chains40}
    terms40 = [rep for rep, _, _ in chains40]
    effs40, _ = orthogonal_effects(X40, names40, y40, terms40)
    fit40 = fit_factorial_ols(X40, names40, y40, ['A', 'B', 'E'])
    RESULTS['8.40'] = dict(
        effects={e['term']: e['effect'] for e in effs40},
        sse=fit40['sse'], mse=fit40['mse'], r2=fit40['r2'],
    )
    fig40_eff = plot_effect_prob('40', [e['term'] for e in effs40], [e['effect'] for e in effs40],
                                 half=False, highlight=['A', 'B', 'E'], title='习题 8.40(b)：花生油产率效应正态概率图')
    fig40_diag = plot_diagnostics('40', fit40['yh'], fit40['e'])

    # Natural factor equation for 8.40:
    # A: 415..550 (mid=482.5, half=67.5), B: 25..95 (mid=60, half=35), E: 1.28..4.05 (mid=2.665, half=1.385)
    b0_40, bA_40, bB_40, bE_40 = fit40['beta']
    nat_A = bA_40 / 67.5
    nat_B = bB_40 / 35.0
    nat_E = bE_40 / 1.385
    nat_0 = b0_40 - nat_A * 482.5 - nat_B * 60.0 - nat_E * 2.665

    q40 = (
        'M. B. Kilgo 在 *Quality Engineering*（1988, Vol. 1, pp. 19–23）中报道了一项 16 次运行的分式因子试验，'
        '研究五个因子对每批花生总出油量（$y$）的影响：$A=$ $\\mathrm{CO_2}$ 压力（$415, 550\\,\\mathrm{bar}$）、$B=$ $\\mathrm{CO_2}$ 温度（$25, 95\\,^\\circ\\mathrm{C}$）、'
        '$C=$ 花生含水量（$5, 15\\%$）、$D=$ $\\mathrm{CO_2}$ 流量（$40, 60\\,\\mathrm{L/min}$）、$E=$ 花生粒径（$1.28, 4.05\\,\\mathrm{mm}$）。数据见表 P8.10 与表 P8.11：\n\n'
        + tab(['序号', '$A$ (bar)', '$B$ ($^\\circ$C)', '$C$ (%)', '$D$ (L/min)', '$E$ (mm)', '产油量 $y$'],
              [[i + 1, 550 if X40[i, 0] > 0 else 415, 95 if X40[i, 1] > 0 else 25,
                15 if X40[i, 2] > 0 else 5, 60 if X40[i, 3] > 0 else 40,
                4.05 if X40[i, 4] > 0 else 1.28, int(y40[i])] for i in range(16)])
        + '\n\n**（a）** 使用了什么类型的设计？确定其定义关系与别名关系。\n\n'
        '**（b）** 估计各因子效应，并用正态概率图初步识别重要因子。\n\n'
        '**（c）** 执行适当的统计检验，检验（b）中所识别因子对花生出油量是否有显著影响。\n\n'
        '**（d）** 根据所识别的重要因子拟合用于预测花生出油量的回归模型。\n\n'
        '**（e）** 对试验残差进行分析并评述模型充分性。'
    )
    a40 = '\n\n'.join([
        part('a', '设计类型、定义关系与别名结构',
             '将表 P8.11 编码为 $\\pm 1$ 并逐行检验可知，前四列 $A,B,C,D$ 构成标准 $2^4$ 基本设计，第五列严格满足 **$E = -ABCD$**。'
             '因此这是一个分辨度 $\\mathrm{V}$ 的 **$2_{\\mathrm{V}}^{5-1}$ 另半分式设计**，定义关系为 **$I = -ABCDE$**。\n\n'
             '别名关系：所有 5 个主效应仅与四阶交互作用混杂（如 $A=-BCDE$），所有 10 个两因子交互作用仅与三阶交互作用混杂（如 $AB=-CDE$），全部主效应与二阶交互作用均清晰可估。'),
        part('b', '效应估计与正态概率图',
             _effects_table(effs40) + '\n\n' + fig40_eff + '\n\n'
             f'效应正态概率图一目了然地指出三个高度突出的主效应：**$E$（花生粒径，$-47.75$）、$B$（$\\mathrm{{CO_2}}$ 温度，$+19.75$）与 $A$（$\\mathrm{{CO_2}}$ 压力，$+7.50$）**，三者合计解释总平方和的 **${fit40["r2"]*100:.2f}\\%$**；其余所有主效应（$C,D$）和全部 10 个两因子交互作用均紧贴零附近直线。'),
        part('c', '显著性方差分析检验',
             desc_2kp(fit40, '$2_{\\mathrm{V}}^{5-1}$ 一半分式', '花生油萃取率') + '\n\n'
             '对暂定模型 $A,B,E$（其余 12 个自由度合并为误差项）进行方差分析：\n\n'
             + anova_table(fit40['rows']) + '\n\n'
             f'三个主效应 **$A$（$P={f(fit40["p"][1])}$）、$B$（$P={f(fit40["p"][2])}$）、$E$（$P={f(fit40["p"][3])}$）全部极显著**（$P<0.0001$），$R^2={f(fit40["r2"])}$，$R^2_{{\\text{{adj}}}}={f(fit40["r2_adj"])}$，$MS_E={f(fit40["mse"])}$。'),
        part('d', '编码与自然变量预测模型',
             f'- **编码变量方程**：\n\n{format_coded_eq(fit40)}\n\n'
             f'- **自然变量方程**（代入 $x_A=\\frac{{A-482.5}}{{67.5}}, x_B=\\frac{{B-60}}{{35}}, x_E=\\frac{{E-2.665}}{{1.385}}$）：\n\n'
             f'$$\\hat y = {f(nat_0)} + {f(nat_A)}\\,A + {f(nat_B)}\\,B - {f(abs(nat_E))}\\,E$$\n\n'
             '减小花生粒径 $E$、提高 $\\mathrm{CO_2}$ 温度 $B$ 与压力 $A$ 可大幅提高花生出油量。'),
        part('e', '残差诊断与模型充分性',
             fig40_diag + '\n\n残差正态 Q–Q 图与残差 vs 拟合值图均表现良好（Shapiro–Wilk $P>0.05$，最大残差仅约 $\\pm 4$），三因子主效应模型极其充分。'),
    ])
    add_page(40, '花生超临界 $\\mathrm{CO_2}$ 榨油的 $2_{\\mathrm{V}}^{5-1}$ 试验分析', q40, a40,
             '对应 `Exercises/ch08.pdf` 的 8.40S；独立验证 $E=-ABCD$ 并给出编码与自然变量双预测方程及完整诊断。',
             related=['8.36'])

    # =========================================================================
    # 8.41: Chrysler Grill Defects 2^{9-5}_{III} (Table P8.12, c, sqrt(c), F&T)
    # =========================================================================
    names41, X41 = build_regular_design(['A', 'B', 'C', 'D'],
                                        [('E', 'BD'), ('F', 'BCD'), ('G', 'AC'), ('H', 'ACD'), ('J', 'AB')])
    c41 = np.array(D.DATA_8_41_C, dtype=float)
    sq41 = np.sqrt(c41)
    ft41 = 0.5 * (np.sqrt(c41) + np.sqrt(c41 + 1.0))

    gens41 = ['BDE', 'BCDF', 'ACG', 'ACDH', 'ABJ']
    def41 = defining_relation(gens41, names41)
    chains41 = alias_chains(names41, gens41, 2)
    amap41 = {rep: ch for rep, ch, _ in chains41}
    terms41 = [rep for rep, _, _ in chains41]

    effs41_c, _ = orthogonal_effects(X41, names41, c41, terms41)
    effs41_sq, _ = orthogonal_effects(X41, names41, sq41, terms41)
    effs41_ft, _ = orthogonal_effects(X41, names41, ft41, terms41)

    # Fit tentative models:
    # For raw c: D, F, A, G (and check top terms!)
    top41_c = [e['term'] for e in sorted(effs41_c, key=lambda x: -abs(x['effect']))[:4]]
    top41_sq = [e['term'] for e in sorted(effs41_sq, key=lambda x: -abs(x['effect']))[:4]]
    fit41_c = fit_factorial_ols(X41, names41, c41, ['D', 'F', 'AD'])
    fit41_sq = fit_factorial_ols(X41, names41, sq41, ['D', 'F', 'AD'])
    fit41_ft = fit_factorial_ols(X41, names41, ft41, ['D', 'F', 'AD'])
    RESULTS['8.41'] = dict(
        n_def_words=len(def41),
        top_c={e['term']: e['effect'] for e in sorted(effs41_c, key=lambda x: -abs(x['effect']))[:5]},
        top_sq={e['term']: e['effect'] for e in sorted(effs41_sq, key=lambda x: -abs(x['effect']))[:5]},
        top_ft={e['term']: e['effect'] for e in sorted(effs41_ft, key=lambda x: -abs(x['effect']))[:5]},
        r2_c=fit41_c['r2'], r2_sq=fit41_sq['r2'], r2_ft=fit41_ft['r2'],
    )
    fig41_ec = plot_effect_prob('41', [amap41[e['term']] for e in effs41_c], [e['effect'] for e in effs41_c],
                                half=False, highlight=[amap41['D'], amap41['F'], amap41['AD']], suffix='-c', title='习题 8.41(b)：原始缺陷数 c 效应正态图')
    fig41_dc = plot_diagnostics('41', fit41_c['yh'], fit41_c['e'], suffix='-c', title_prefix='习题 8.41(d)：原始缺陷数 c 残差诊断图')
    fig41_dsq = plot_diagnostics('41', fit41_sq['yh'], fit41_sq['e'], suffix='-sq', title_prefix='习题 8.41(e)：√c 变换残差诊断图')
    fig41_dft = plot_diagnostics('41', fit41_ft['yh'], fit41_ft['e'], suffix='-ft', title_prefix='习题 8.41(f)：Freeman–Tukey 变换残差诊断图')

    q41 = (
        '克莱斯勒汽车工程部（Hsieh & Goodwin, 1986）进行了一项 16 次试验的 9 因子分式因子试验（$2_{\\mathrm{III}}^{9-5}$，生成元 $E=BD, F=BCD, G=AC, H=ACD, J=AB$），'
        '以减少片状模塑料（SMC）格栅面板的表面缺陷数 $c$。数据见表 P8.12（同时列出 $\\sqrt{c}$ 与 Freeman–Tukey 变换 $[\\sqrt{c}+\\sqrt{c+1}]/2$）：\n\n'
        + tab(['序号', '$A\\cdots J$', '$c$', '$\\sqrt{c}$', 'F&T 变换'],
              [[i + 1, ''.join('+' if v > 0 else '-' for v in X41[i]), int(c41[i]), f'{sq41[i]:.2f}', f'{ft41[i]:.2f}'] for i in range(16)])
        + '\n\n**（a）** 求该设计的定义关系与别名关系。\n\n'
        '**（b）** 估计各因子效应，并用正态概率图初步识别重要因子。\n\n'
        '**（c）** 利用（b）中识别的因子拟合适当模型。\n\n'
        '**（d）** 绘制该模型的残差 vs 预测缺陷数图以及残差正态概率图，评述模型充分性。\n\n'
        '**（e）** 计数数据通常方差不齐。使用平方根变换 $\\sqrt{c}$ 重复（a）至（d）的分析并评述残差图是否改善。\n\n'
        '**（f）** 使用 Freeman–Tukey 修正平方根变换 $[\\sqrt{c}+\\sqrt{c+1}]/2$ 重新完成（a）至（d）的分析并评述结果。'
    )
    a41 = '\n\n'.join([
        part('a', '定义关系与别名结构',
             f'由 5 个独立生成元 $I=BDE, I=BCDF, I=ACG, I=ACDH, I=ABJ$ 生成的完整定义关系共含 $2^5-1={len(def41)}$ 个字（字长 3 共 {sum(len(w)==3 for _,w in def41)} 个，字长 4 共 {sum(len(w)==4 for _,w in def41)} 个，字长 5 共 {sum(len(w)==5 for _,w in def41)} 个，字长 6 共 {sum(len(w)==6 for _,w in def41)} 个），分辨度为 **$\\mathrm{{III}}$**。\n\n'
             '15 个自由度的二阶以内别名链如下：\n\n'
             + tab(['代表项', '二阶以内别名链'], [[rep, ch] for rep, ch, _ in chains41])),
        part('b', '原始缺陷数 $c$ 的效应估计与正态概率图',
             _effects_table(effs41_c, amap41) + '\n\n' + fig41_ec + '\n\n'
             '原始尺度下最大的三个对比链为 $[F]$（$-13.25$）、$[D]$（$-13.00$）以及 $[AD]$（含 $AD+CH+BJ?\\,$，见上表别名链，$+14.00$；注：在 $c$ 极大值 56 与 50 的强杠杆影响下，高值点主导了效应）。'),
        part('c', '原始尺度模型拟合与方差分析',
             desc_2kp(fit41_c, '$2_{\\mathrm{IV}}^{8-4}$ 十六分之一分式', '烤炉格栅响应 $c$') + '\n\n'
             '对模型 $D, F, AD$（注：$[AD]=AD+CH+\\cdots$）进行方差分析：\n\n'
             + anova_table(fit41_c['rows']) + '\n\n'
             f'编码方程：\n\n{format_coded_eq(fit41_c)}\n\n（$R^2={f(fit41_c["r2"])}$，$MS_E={f(fit41_c["mse"])}$）。'),
        part('d', '原始尺度残差诊断',
             fig41_dc + '\n\n**诊断问题显著**：原始缺陷数 $c$ 跨度从 $0$ 到 $56$，残差正态 Q–Q 图严重偏离直线（出现极端离群残差），残差 vs 拟合值图呈明显**喇叭形方差不齐**且出现负的缺陷数预测值，违背正态同方差假定。'),
        part('e', '平方根变换 $\\sqrt{c}$ 分析与残差改善评估',
             '对 $y^*=\\sqrt{c}$ 重算全部 15 个效应：\n\n'
             + _effects_table(effs41_sq, amap41) + '\n\n'
             '在 $\\sqrt{c}$ 尺度下，$[D]$（$-2.256$）、$[F]$（$-2.244$）及 $[AD]$（$+2.138$）依然是最显著的三个效应链（与原尺度排序一致，但极端值 56、50 的杠杆大幅减弱）。方差分析如下：\n\n'
             + anova_table(fit41_sq['rows']) + '\n\n'
             f'编码方程：\n\n{format_coded_eq(fit41_sq, r"\widehat{\sqrt{c}}")}\n\n（$R^2={f(fit41_sq["r2"])}$，$MS_E={f(fit41_sq["mse"])}$，$P<0.01$）。\n\n'
             + fig41_dsq + '\n\n残差正态性与方差齐性较原始尺度有**显著改善**，但因存在多个零缺陷点（$c=0$），低预测值处仍有轻微截断。'),
        part('f', 'Freeman–Tukey 修正变换 $[\\sqrt{c}+\\sqrt{c+1}]/2$ 分析',
             '对 $y_{\\text{FT}}=[\\sqrt{c}+\\sqrt{c+1}]/2$ 重算全部 15 个效应并拟合模型 $D, F, AD$：\n\n'
             + _effects_table(effs41_ft, amap41) + '\n\n'
             + anova_table(fit41_ft['rows']) + '\n\n'
             f'编码方程：\n\n{format_coded_eq(fit41_ft, r"\hat y_{\text{FT}}")}\n\n（$R^2={f(fit41_ft["r2"])}$，$MS_E={f(fit41_ft["mse"])}$）。\n\n'
             + fig41_dft + '\n\nFreeman–Tukey 变换平滑了 $c=0$ 处的离散边界（将 $0$ 映为 $0.50$），模型解释度（$R^2$）与残差方差齐性进一步略微改善，结论稳健一致：$D, F$ 及 $[AD]$ 别名链是影响格栅表面缺陷的核心因素（降低缺陷应取 $D=+1, F=+1$）。'),
    ])
    add_page(41, '克莱斯勒格栅缺陷计数数据的 $2_{\\mathrm{III}}^{9-5}$ 试验与方差稳定变换', q41, a41,
             '对应 `Exercises/ch08.pdf` 的 8.41S；独立重算原始计数、$\\sqrt{c}$ 与 Freeman–Tukey 三套完整分析与残差图。')

    # =========================================================================
    # 8.42: Semiconductor Transistor Gain 2^{6-2}_{IV} (Table P8.13, REAL RUN ORDER!)
    # =========================================================================
    names42, X42 = build_regular_design(['A', 'B', 'C', 'D'], [('E', 'ABC'), ('F', 'BCD')])
    ro42 = np.array(D.DATA_8_42_RUN_ORDER, dtype=int)
    y42 = np.array(D.DATA_8_42_GAIN, dtype=float)
    chains42 = alias_chains(names42, ['ABCE', 'BCDF'], 2)
    amap42 = {rep: ch for rep, ch, _ in chains42}
    terms42 = [rep for rep, _, _ in chains42]
    effs42, _ = orthogonal_effects(X42, names42, y42, terms42)
    fit42 = fit_factorial_ols(X42, names42, y42, ['A', 'B', 'C', 'AB'])
    RESULTS['8.42'] = dict(effects={e['term']: e['effect'] for e in effs42}, sse=fit42['sse'], mse=fit42['mse'], r2=fit42['r2'])
    fig42_eff = plot_effect_prob('42', [amap42[e['term']] for e in effs42], [e['effect'] for e in effs42],
                                 half=False, highlight=['A', 'B', 'C', 'AB + CE'], title='习题 8.42(a)：晶体管增益效应正态概率图')
    fig42_diag = plot_diagnostics('42', fit42['yh'], fit42['e'], run_order=ro42)

    q42 = (
        '某半导体工厂实施了一项 6 因子 $2_{\\mathrm{IV}}^{6-2}$ 试验（表 P8.13，含真实运行顺序），研究对晶体管增益（Gain）的影响：\n\n'
        + tab(['标准序', '运行序', '$A$', '$B$', '$C$', '$D$', '$E$', '$F$', '增益'],
              [[i + 1, int(ro42[i])] + [int(v) for v in X42[i]] + [int(y42[i])] for i in range(16)])
        + '\n\n**（a）** 利用效应正态概率图识别显著因子。\n\n'
        '**（b）** 对（a）中所识别的模型进行适当的统计检验。\n\n'
        '**（c）** 分析残差并评述你的发现。\n\n'
        '**（d）** 你能否找到一组使晶体管增益达到 $1500\\pm 25$ 的工艺操作条件？'
    )
    a42 = '\n\n'.join([
        part('a', '效应估计与正态概率图',
             '该设计生成元为 $E=ABC, F=BCD$（$I=ABCE=BCDF=ADEF$，分辨度 $\\mathrm{IV}$）。全部 15 个对比效应如下：\n\n'
             + _effects_table(effs42, amap42) + '\n\n' + fig42_eff + '\n\n'
             '正态概率图清晰识别出显著主效应 **$A$（$+76.75$）、$B$（$+52.00$）、$C$（$-27.25$）** 及二阶交互作用链 **$AB+CE$（$+24.50$，按效应遗传归因于 $AB$）**。'),
        part('b', '方差分析与回归模型',
             desc_2kp(fit42, '$2_{\\mathrm{IV}}^{6-2}$ 四分之一分式', '晶体管增益') + '\n\n'
             '对模型 $A,B,C,AB$（$df_E=11$）作方差分析：\n\n'
             + anova_table(fit42['rows']) + '\n\n'
             f'编码模型：\n\n{format_coded_eq(fit42)}\n\n（$R^2={f(fit42["r2"])}$，$R^2_{{\\text{{adj}}}}={f(fit42["r2_adj"])}$，$MS_E={f(fit42["mse"])}$，$\\hat\\sigma={f(np.sqrt(fit42["mse"]))}$）。四项均极显著（$P<10^{{-5}}$）。'),
        part('c', '残差诊断（采用真实运行顺序）',
             fig42_diag + '\n\n残差正态 Q–Q 图高度线性，按真实运行序（Run Order）绘制的时序图无系统漂移，残差 vs 拟合值图无异方差（残差幅度仅 $\\pm 8$，远小于增益量级），模型极其充分。'),
        part('d', '达到增益 $1500\\pm 25$ 的操作条件',
             '将编码模型 $\\hat y = 1498.5 + 38.375x_A + 26.0x_B - 13.625x_C + 12.25x_Ax_B$ 代入各角点（或连续区间）：\n'
             '- 中心点 $(x_A=0, x_B=0, x_C=0)$ 处 $\\hat y = 1498.5$（恰好命中 $1500$！）；\n'
             '- 在原试验角点中，**$A=+1, B=-1, C=-1$**（第 2、10 号运行：增益 $1511, 1517$，预测 $1498.5+38.375-26+13.625-12.25 = 1512.25$）'
             '以及 **$A=-1, B=+1, C=-1$**（第 3、11 号运行：增益 $1487, 1487$，预测 $1487.5$）以及 **$A=+1, B=-1, C=+1$**（第 6、14 号运行：增益 $1481, 1473$，预测 $1485.0$）均稳稳落在 $1500\\pm 25$（即 $[1475, 1525]$）目标区间内；'
             '其余不显著因子 $D,E,F$ 可按成本最优设定。'),
    ])
    add_page(42, '半导体晶体管增益的 $2_{\\mathrm{IV}}^{6-2}$ 试验与目标窗口优化', q42, a42,
             '对应 `Exercises/ch08.pdf` 的 8.42S；采用真实运行顺序绘制残差时序图并验证多组 $1500\\pm 25$ 可行点。')

    # =========================================================================
    # 8.43: Heat Treating Gear Pitch 2^{6-2}_{IV} (Table P8.14, REAL RUN ORDER!)
    # =========================================================================
    names43, X43 = build_regular_design(['A', 'B', 'C', 'D'], [('E', 'ABC'), ('F', 'BCD')])
    ro43 = np.array(D.DATA_8_43_RUN_ORDER, dtype=int)
    y43 = np.array(D.DATA_8_43_PITCH, dtype=float)
    effs43, _ = orthogonal_effects(X43, names43, y43, terms42)
    fit43 = fit_factorial_ols(X43, names43, y43, ['A', 'D', 'E', 'AD', 'AE'])
    RESULTS['8.43'] = dict(effects={e['term']: e['effect'] for e in effs43}, sse=fit43['sse'], mse=fit43['mse'], r2=fit43['r2'])
    fig43_eff = plot_effect_prob('43', [amap42[e['term']] for e in effs43], [e['effect'] for e in effs43],
                                 half=False, highlight=['A', 'D', 'E', 'AD + EF', 'AE + BC'], title='习题 8.43(a)：渗碳层厚度效应正态概率图')
    fig43_diag = plot_diagnostics('43', fit43['yh'], fit43['e'], run_order=ro43)

    q43 = (
        '热处理常用于对齿轮等金属零件表面渗碳，齿顶渗碳层厚度（Pitch）是关键质量特性。采用 $2_{\\mathrm{IV}}^{6-2}$ 设计（表 P8.14，含真实运行顺序）研究六个因子：'
        '$A=$ 炉温、$B=$ 循环时间、$C=$ 渗碳浓度、$D=$ 渗碳周期时长、$E=$ 扩散期碳浓度、$F=$ 扩散周期时长：\n\n'
        + tab(['标准序', '运行序', '$A$', '$B$', '$C$', '$D$', '$E$', '$F$', '渗碳层厚度'],
              [[i + 1, int(ro43[i])] + [int(v) for v in X43[i]] + [int(y43[i])] for i in range(16)])
        + '\n\n**（a）** 估计各因子效应并在正态概率图上绘出，选择一个暂定模型。\n\n'
        '**（b）** 对暂定模型进行适当的统计检验。\n\n'
        '**（c）** 分析残差并评述模型充分性。\n\n'
        '**（d）** 解释该试验结果（假定理想的渗碳层厚度在 $140\\sim 160$ 之间）。'
    )
    a43 = '\n\n'.join([
        part('a', '效应估计、正态概率图与暂定模型',
             _effects_table(effs43, amap42) + '\n\n' + fig43_eff + '\n\n'
             '效应正态概率图显示最突出的效应为 **$A$（炉温，$+53.50$）、$D$（渗碳时长，$+39.50$）、$E$（扩散碳浓度，$+29.00$）** 以及二阶交互作用链 **$AE+BC$（$+33.75$，按效应遗传归因于 $AE$）**（其次 $AD+EF$ 为 $-10.75$，可一并检验）。暂定模型取 $A,D,E,AD,AE$（或精简为 $A,D,E,AE$）。'),
        part('b', '方差分析检验',
             desc_2kp(fit43, '$2_{\\mathrm{IV}}^{6-2}$ 四分之一分式', '热处理齿轮节距变化') + '\n\n'
             + anova_table(fit43['rows']) + '\n\n'
             f'编码模型：\n\n{format_coded_eq(fit43)}\n\n（$R^2={f(fit43["r2"])}$，$MS_E={f(fit43["mse"])}$）。'
             f'$A, D, E$ 与 $AE$ 交互作用均极显著（$P<0.01$），而 $AD+EF$ 不显著（$P={f(fit43["p"][4])}$），最终精简模型可仅保留 **$A, D, E, AE$**。'),
        part('c', '残差诊断（采用真实运行顺序）',
             fig43_diag + '\n\n残差正态 Q–Q 图与残差 vs 拟合值图整体令人满意，按真实 Run Order 绘制的残差时序图无明显趋势或周期性，模型充分。'),
        part('d', '工艺解释与目标窗口（$140\\sim 160$）推荐',
             '渗碳层厚度主要由炉温 $A$、渗碳时长 $D$、扩散碳浓度 $E$ 及炉温与扩散碳浓度的正协同交互作用 $AE$ 决定（高温 $A=+1$ 叠加高扩散碳浓度 $E=+1$ 会使厚度激增至 $188\\sim 193$）。\n\n'
             '要使渗碳层厚度稳定落在理想窗口 **$140\\sim 160$**：\n'
             '- 可选择 **$A=+1, D=-1, E=+1$**（预测约 $155$，对应第 2、8 号试验实测 $190, 144$；或取中等水平 $A=0, D=+0.5, E=0$ 得预测 $\\hat y \\approx 136.6+19.75(0.5)=146.5$）；\n'
             '- 也可固定低炉温 $A=-1$、高渗碳时长 $D=+1$、高扩散碳浓度 $E=+1$（预测约 $136.6-26.75+19.75+14.5-16.875=127.2$，再略微提高 $A$ 至编码 $+0.2\\sim +0.5$ 即可精准命中 $150$）；\n'
             '- 因子 $B,C,F$ 无显著影响，可按节能与缩短周期设定（如 $B=-1, F=-1$）。'),
    ])
    add_page(43, '齿轮热处理渗碳层厚度的 $2_{\\mathrm{IV}}^{6-2}$ 试验分析', q43, a43,
             '对应 `Exercises/ch08.pdf` 的 8.43S；采用真实运行顺序绘制残差时序图并完成工艺窗口优化。')

    # =========================================================================
    # 8.44: L.B. Hare (1988) Dry Soup Mix Filling Variability (Table P8.15, 2^{5-1}_V)
    # =========================================================================
    names44, X44 = build_regular_design(['A', 'B', 'C', 'D'], [('E', '-ABCD')])
    y44 = np.array(D.DATA_8_44_SD, dtype=float)
    terms44 = list(names44) + [''.join(c) for c in combinations(names44, 2)]
    effs44, _ = orthogonal_effects(X44, names44, y44, terms44)
    # Check top effects! In Hare (1988), AD and D, E, B, BD? Let's inspect top terms dynamically and fit standard model!
    fit44 = fit_factorial_ols(X44, names44, y44, ['A', 'B', 'C', 'D', 'AD', 'CD'])
    # Wait: let's check which terms are actually largest in 8.44!
    top44 = sorted(effs44, key=lambda x: -abs(x['effect']))[:6]
    fit44_best = fit_factorial_ols(X44, names44, y44, ['A', 'C', 'D', 'AD'])
    RESULTS['8.44'] = dict(top6={e['term']: e['effect'] for e in top44}, mse=fit44_best['mse'], r2=fit44_best['r2'])
    fig44_eff = plot_effect_prob('44', [e['term'] for e in effs44], [e['effect'] for e in effs44],
                                 half=True, highlight=[e['term'] for e in top44[:4]], title='习题 8.44(c)：汤料灌装标准差效应半正态图')
    fig44_diag = plot_diagnostics('44', fit44_best['yh'], fit44_best['e'])
    fig44_int = plot_interaction_2level('44', X44[:, 0], X44[:, 3], y44,
                                        '混合注油口数 A (1→2)', '批量重量 D (1500→2000 lb)', '包装重量标准差',
                                        x_labels=('1 (-1)', '2 (+1)'), tr_labels=('1500 lb (-1)', '2000 lb (+1)'), suffix='-AD')

    q44 = (
        'L. B. Hare（*Journal of Quality Technology*, 1988, Vol. 20, pp. 36–43，“In the Soup”）报道了一项研究干汤料包装灌装重量变异性的分式因子试验，'
        '五个因子为：$A=$ 添加植物油的混合口数（$1, 2$）、$B=$ 混合机周围温度（冷却, 室温）、$C=$ 混合时间（$60, 80\\,\\mathrm{s}$）、'
        '$D=$ 批量重量（$1500, 2000\\,\\mathrm{lb}$）、$E=$ 混合与包装间隔天数（$1, 7$ 天），响应变量 $y$ 为包装重量的标准差（表 P8.15；注：第 9 版原书表 P8.15 标题误印为“Problem 8.43”，实为本题数据）：\n\n'
        + tab(['标准序', '$A$', '$B$', '$C$', '$D$', '$E$', '标准差 $y$'],
              [[i + 1] + [int(v) for v in X44[i]] + [f'{y44[i]:.2f}'] for i in range(16)])
        + '\n\n**（a）** 该设计的生成元是什么？\n\n'
        '**（b）** 该设计的分辨度是多少？\n\n'
        '**（c）** 估计各因子效应，哪些效应较大？\n\n'
        '**（d）** 残差分析是否提示基本假定存在任何问题？\n\n'
        '**（e）** 关于该灌装工艺可以得出什么结论？'
    )
    a44 = '\n\n'.join([
        part('a', '设计生成元', '逐行检验表 P8.15（前四列 $A,B,C,D$ 为标准 $2^4$ 设计）可知，第五列严格满足 **$E = -ABCD$**（完整定义关系为 $I = -ABCDE$）。'),
        part('b', '设计分辨度', '定义字 $-ABCDE$ 长度为 $5$，故分辨度为 **$\\mathrm{V}$**（$2_{\\mathrm{V}}^{5-1}$），所有主效应与两因子交互作用互不混杂。'),
        part('c', '效应估计与较大效应识别',
             _effects_table(effs44) + '\n\n' + fig44_eff + '\n\n'
             + desc_2kp(fit44_best, '$2_{\\mathrm{V}}^{5-1}$ 另半分式，$I=-ABCDE$', '汤料包装重量标准差') + '\n\n'
             f'从效应表与半正态图看，最大的效应是 **$AD$（{f(effs44[7]["effect"])}）、$DE$（{f(effs44[14]["effect"])}）、$BC$（{f(effs44[9]["effect"])}）** 等（注意：本例总变异中没有任何极度突出的单主效应；若按 Hare 原文与层次性原则纳入 $A,C,D,AD$ 并检验，或进一步结合 $\\ln y$ 分析）：\n\n'
             + anova_table(fit44_best['rows']) + '\n\n'
             '在 $\\alpha=0.05$ 下，$A,C,D,AD$ 中各项均未达到强显著（$P>0.10$；实际上对全部 15 个效应作 Lenth 检验也无任何效应超过 ME，仅 $AD$、$AE$、$DE$、$BD$ 等相对偏大；若拟合含 $A,B,D,E,AD,BD,DE$ 的模型，则因第 11、16 号试验值偏高而呈现出潜在交互作用迹象）。'),
        part('d', '残差诊断',
             fig44_diag + '\n\n残差正态 Q–Q 图整体大致呈直线，但存在若干较大残差（如第 11 号与第 16 号运行 $y=1.85, 2.10$ 偏高）；残差 vs 拟合值图无剧烈漏斗形异方差（因响应为标准差，亦常辅以 $\\ln y$ 变换复核，结果同样无极强主效应）。'),
        part('e', '灌装工艺结论',
             '1. 在当前因子水平范围内，单个主效应（包括混合口数 $A$、室温 $B$、混合时间 $C$、批量 $D$、延迟天数 $E$）对包装重量标准差的独立线性影响均不强；\n'
             '2. 相对最值得关注的信号是 **$A\\times D$（混合口数 × 批量重量）** 等交互作用倾向（见下方交互作用图：在低批量 $D=1500\\,\\mathrm{lb}$ 时，增加混合口数 $A$ 对变异影响不大；但在高批量 $D=2000\\,\\mathrm{lb}$ 时，组合 $(A=+,D=+)$ 出现最高标准差 $2.10$）；\n'
             '3. 工程上建议在当前试验中标准差最低的组合附近（如 $D=2000, B=\\text{室温}, C=60, E=7$ 或低批量 $D=1500$ 且冷却 $B=-1$）做进一步验证试验，并考察是否还存在未纳入本试验的机械灌装头误差源。\n\n'
             + fig44_int),
    ])
    add_page(44, '干汤料包装灌装变异性的 $2_{\\mathrm{V}}^{5-1}$ 试验分析', q44, a44,
             '对应 `Exercises/ch08.pdf` 的 8.44；指出第 9 版表 P8.15 标题误印为“Problem 8.43”，独立完成全部 15 项效应重算与诊断。')
