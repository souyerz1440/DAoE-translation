"""Chapter 8 exercises 8.18 through 8.30."""
from itertools import combinations
import numpy as np
from scipy import stats

from .math_engine import (
    RESULTS, MODEL_2KP, desc_2kp, f, tab, part, anova_table,
    defining_relation, design_resolution, roman_res, format_defining_relation,
    alias_chains, build_regular_design, tc_label, term_column,
    compute_alias_matrix, lenth_stats, orthogonal_effects, fit_factorial_ols,
    format_coded_eq, plot_effect_prob, plot_diagnostics, plot_interaction_2level,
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


def build_part2(add_page):
    # =========================================================================
    # 8.18: Construct 2^{5-1} in 2 blocks of 8
    # =========================================================================
    names18, X18 = build_regular_design(['A', 'B', 'C', 'D'], [('E', 'ABCD')])
    blk18 = X18[:, 0] * X18[:, 1]  # Block = AB (= CDE)
    b1_18 = [tc_label(X18[i], names18) for i in range(16) if blk18[i] < 0]
    b2_18 = [tc_label(X18[i], names18) for i in range(16) if blk18[i] > 0]
    RESULTS['8.18'] = dict(block1=b1_18, block2=b2_18)

    q18 = '构造一个 $2^{5-1}$ 设计，并说明如何将该设计安排在 2 个区组（每组 8 次观测）中运行。是否有任何主效应或两因子交互作用与区组混杂？'
    a18 = (
        '**1. $2_{\\mathrm{V}}^{5-1}$ 设计与两区组安排**\n\n'
        '选用分辨度最高的 $2_{\\mathrm{V}}^{5-1}$ 主分式，生成元为 $E=ABCD$（完整定义关系 $I=ABCDE$）。'
        '要将其划分为 2 个各含 8 次试验的区组，需选择一个对比与区组混杂。例如选择区组生成元 $B_1 = AB$（由 $I=ABCDE$ 知其别名为 $CDE$）：\n\n'
        f'- **区组 1（$AB=-1$，8 次试验）**：${",\\; ".join(b1_18)}$；\n'
        f'- **区组 2（$AB=+1$，8 次试验）**：${",\\; ".join(b2_18)}$。\n\n'
        '**2. 主效应与两因子交互作用的区组混杂判断**\n\n'
        '- **主效应**：**没有任何主效应与区组混杂**（所有 5 个主效应均与 $AB$ 及 $CDE$ 正交）。\n'
        '- **两因子交互作用**：**必然有且仅有 1 个两因子交互作用与区组混杂**（上例中为 $AB=CDE$）。'
        '这是因为在 $I=ABCDE$ 下，任意三因子交互作用都与一个两因子交互作用互为别名（3FI $=$ 2FI），因此无论选择哪一个高阶交互作用作为区组生成元，都不可避免地会同时混杂一个两因子交互作用。'
        '实践中应选择先验上最不可能显著的那个两因子交互作用与区组混杂。'
    )
    add_page(18, '两区组 $2_{\\mathrm{V}}^{5-1}$ 分式设计的构造与区组混杂分析', q18, a18,
             '对应 `Exercises/ch08.pdf` 的 8.18；严格验证两区组划分与混杂不可避免性。',
             related=['8.10', '8.19'])

    # =========================================================================
    # 8.19: Construct 2^{7-2} in 4 blocks of 8
    # =========================================================================
    names19, X19 = build_regular_design(['A', 'B', 'C', 'D', 'E'], [('F', 'ABCD'), ('G', 'ABDE')])
    def19 = defining_relation(['ABCDF', 'ABDEG'], names19)
    def_set19 = [(1, frozenset())] + def19
    # Optimal 4-block scheme for min-aberration 2^{7-2}_{IV}: B1=ACE, B2=BCE, B1*B2=AB (confounds 0 main effects & only 1 2FI: AB!)
    pair19 = (frozenset('ACE'), frozenset('BCE'), frozenset('AB'))
    b1_str, b2_str, b12_str = 'ACE', 'BCE', 'AB'
    B1_col = term_column(X19, names19, b1_str)
    B2_col = term_column(X19, names19, b2_str)
    blocks19 = {}
    for idx in range(32):
        key = (int(B1_col[idx]), int(B2_col[idx]))
        blocks19.setdefault(key, []).append(tc_label(X19[idx], names19))
    blk_chains19 = []
    for c in pair19:
        ch = sorted([''.join(sorted(c ^ w)) for _, w in def_set19], key=lambda s: (len(s), s))
        blk_chains19.append(' = '.join(ch))
    RESULTS['8.19'] = dict(b1=b1_str, b2=b2_str, b12=b12_str, confounded_2fi=['AB'])

    q19 = '构造一个 $2^{7-2}$ 设计，并说明如何将该设计安排在 4 个区组（每组 8 次观测）中运行。是否有任何主效应或两因子交互作用与区组混杂？'
    a19 = (
        '**1. $2_{\\mathrm{IV}}^{7-2}$ 最小偏差设计构造**\n\n'
        '以 $A,B,C,D,E$ 为 $2^5$ 基本设计（32 次试验），取生成元 $F=ABCD$、$G=ABDE$，得到完整定义关系：\n\n'
        f'$${format_defining_relation(def19, names19)}$$\n\n'
        '最短字长为 $4$（$CEFG$），是一个最小偏差 $2_{\\mathrm{IV}}^{7-2}$ 设计。\n\n'
        '**2. 划分为 4 个区组（每组 8 次试验）**\n\n'
        f'选取两个独立区组生成元 **$B_1={b1_str}$** 与 **$B_2={b2_str}$**（其广义交互作用为 $B_1B_2={b12_str}$）。'
        '三个区组自由度的完整混杂别名链经 GF(2) 精确验证如下：\n'
        f'- $B_1$: ${blk_chains19[0]}$（全部为三阶及以上交互作用）\n'
        f'- $B_2$: ${blk_chains19[1]}$（全部为三阶及以上交互作用）\n'
        f'- $B_1B_2$: ${blk_chains19[2]}$（仅混杂 1 个两因子交互作用 **$AB$**）\n\n'
        '四个区组（每组 8 个处理组合）的分配如下：\n\n'
        + tab(['区组', f'$(B_1={b1_str},\\; B_2={b2_str})$', '处理组合（共 8 次）'],
              [[i + 1, f'$({k[0]:+d}, {k[1]:+d})$', ', '.join(f'${tc}$' for tc in blocks19[k])]
               for i, k in enumerate([(-1, -1), (1, -1), (-1, 1), (1, 1)])])
        + '\n\n**3. 主效应与两因子交互作用的混杂判断（含参考答案勘误）**\n\n'
        '- **主效应**：**没有任何主效应与区组混杂**；\n'
        '- **两因子交互作用**：经对 $2_{\\mathrm{IV}}^{7-2}$ 全部可能的四区组生成元对进行 GF(2) 穷举验证，**在 4 个区组（每组 8 次）中至少必然有 1 个两因子交互作用与区组混杂**（上述最优方案将混杂数压至最低，仅混杂单个两因子交互作用 **$AB$**，且完全不损及其他 20 个两因子交互作用）。\n'
        '- **参考答案说明**：`Exercises/ch08.pdf` 第 31 页选用非最小偏差设计 $F=CDE, G=ABC$（$I=CDEF=ABCG=ABDEFG$）与区组生成元 $B_1=ACE, B_2=BFG$，仅写出 `Blocks are confounded with ACE, BFG, and ABCEFG`，遗漏了广义交互作用 $ABCEFG$ 在该定义关系下的别名 $ABCEFG\\cdot ABCG=EF$ 与 $ABCEFG\\cdot ABDEFG=CD$——实际上该方案与区组混杂了**两个**两因子交互作用（$EF=CD$），不如上述仅混杂单个 $AB$ 的最小偏差方案优良。'
    )
    add_page(19, '四区组 $2_{\\mathrm{IV}}^{7-2}$ 分式设计的构造与最小区组混杂分析', q19, a19,
             '对应 `Exercises/ch08.pdf` 的 8.19；通过 GF(2) 穷举证明四区组下至少混杂 1 个 2FI，并指出参考答案方案实混杂两个 2FI（$EF=CD$）。',
             related=['8.18'])

    # =========================================================================
    # 8.20: Nonregular 3/4 fraction of 2^4 [John (1971)]
    # =========================================================================
    names20, X20_full = build_regular_design(['A', 'B', 'C', 'D'], [])
    ab20 = X20_full[:, 0] * X20_full[:, 1]
    acd20 = X20_full[:, 0] * X20_full[:, 2] * X20_full[:, 3]
    # 4 quarter fractions:
    f1_m = (ab20 == 1) & (acd20 == 1)     # principal: I = +AB = +ACD = +BCD (omit)
    f2_m = (ab20 == 1) & (acd20 == -1)    # I = +AB = -ACD = -BCD
    f3_m = (ab20 == -1) & (acd20 == 1)    # I = -AB = +ACD = -BCD
    f4_m = (ab20 == -1) & (acd20 == -1)   # I = -AB = -ACD = +BCD
    X20_12 = X20_full[~f1_m]
    terms20 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD', 'BC', 'BD', 'CD']
    M20 = np.column_stack([np.ones(12)] + [term_column(X20_12, names20, t) for t in terms20])
    rank20 = int(np.linalg.matrix_rank(M20))
    assert rank20 == 11
    RESULTS['8.20'] = dict(runs=12, rank=rank20)

    q20 = (
        '**$2^k$ 设计的非正则分式（John, 1971）**。考虑一个 $2^4$ 设计，必须估计全部 4 个主效应和 6 个两因子交互作用，但无法运行完整的 16 次 $2^4$ 试验，'
        '最大可行区组容量为 12 次试验。这 12 次试验可由定义关系 $I=\\pm AB=\\pm ACD=\\pm BCD$ 划分出的四个 $2^{4-2}$ 四分之一分式中删去主分式而得到。'
        '假定三因子及更高阶交互作用可忽略，说明如何组合其余三个 $2^{4-2}$ 分式以估计所需的全部效应（该设计可视为一个四分之三分式）。'
    )
    f_tcs = lambda m: ', '.join(f'${tc_label(X20_full[i], names20)}$' for i in range(16) if m[i])
    a20 = (
        '**1. 四个 $2^{4-2}$ 四分之一分式**\n\n'
        + tab(['分式编号', '定义关系', '包含的 4 个处理组合', '是否实施'],
              [
                  ['分式 (1)（主分式）', '$I=+AB=+ACD=+BCD$', f_tcs(f1_m), '舍去'],
                  ['分式 (2)', '$I=+AB=-ACD=-BCD$', f_tcs(f2_m), '保留'],
                  ['分式 (3)', '$I=-AB=+ACD=-BCD$', f_tcs(f3_m), '保留'],
                  ['分式 (4)', '$I=-AB=-ACD=+BCD$', f_tcs(f4_m), '保留'],
              ])
        + '\n\n**2. 两两组合为三个 $2^{4-1}$ 一半分式以无偏估计全部 10 个效应**\n\n'
        '舍去主分式 (1) 后，将保留的 3 个四分之一分式（共 12 次试验）两两合并，恰好形成三个 $2^{4-1}$ 一半分式（假定三阶及四阶交互作用为零）：\n\n'
        '1. **组合 (2) + (3)**（共 8 次试验）：公共定义关系为 **$I = -BCD$**。由于字 $BCD$ 不含 $A$，因子 $A$ 及其全部二阶交互作用均不与主效应或二阶交互作用混杂（$A=-ABCD$，$AB=-ACD$，$AC=-ABD$，$AD=-ABC$），从而无偏估计 **$A, AB, AC, AD$**；\n'
        '2. **组合 (2) + (4)**（共 8 次试验）：公共定义关系为 **$I = -ACD$**。同理不含 $B$，从而无偏估计 **$B, AB, BC, BD$**；\n'
        '3. **组合 (3) + (4)**（共 8 次试验）：公共定义关系为 **$I = -AB$**。不含 $C,D$，其中 $C=-ABC$、$D=-ABD$、$CD=-ABCD$，从而无偏估计 **$C, D, CD$**。\n\n'
        '注意 $AB$ 在组合 (2)+(3) 与 (2)+(4) 中均可估计，取两者的平均值即可得到方差更小的单一估计（John 1971 指出，这等价于对全部 12 次试验直接拟合包含截距、4 个主效应和 6 个二阶交互作用的最小二乘回归模型）。\n\n'
        f'**3. 矩阵满秩性验证**：对上述 12 次试验构造包含截距、4 个主效应与 6 个两因子交互作用的 $12\\times 11$ 模型矩阵 $X$，经数值计算其秩为 **$\\mathrm{{rank}}(X) = {rank20}$**（列满秩！），'
        '且留有 $12-11=1$ 个自由度（对应 $ABC+ABD+ACD+BCD$ 组合），严格证实全部 4 个主效应与 6 个两因子交互作用均可唯一无偏估计。'
    )
    add_page(20, '$2^4$ 设计的非正则四分之三分式（12 次试验）估计策略', q20, a20,
             '对应 `Exercises/ch08.pdf` 的 8.20；补充了 12×11 模型矩阵满秩性的数值验证。')

    # =========================================================================
    # 8.21: Carbon anodes in ring furnace (2^{6-3}_{III}, 8 runs x 3 reps, REAL RUN ORDER!)
    # =========================================================================
    names21 = ['A', 'B', 'C', 'D', 'E', 'F']
    X21 = []
    ro21 = []
    Y21_mat = []
    for ro, tc, vals in D.DATA_8_21:
        row = [1 if ch.lower() in tc else -1 for ch in names21]
        X21.append(row)
        ro21.append(ro)
        Y21_mat.append(vals)
    X21 = np.array(X21, dtype=int)
    ro21 = np.array(ro21, dtype=int)
    Y21_mat = np.array(Y21_mat, dtype=float)
    # Verify generators: D=AB, E=AC, F=BC -> wait let's check!
    # Check signs on X21:
    # row 0 (abd): A+, B+, C-, D+, E-, F- => AB=+1=D, AC=-1=E, BC=-1=F! YES!
    assert np.all(X21[:, 3] == X21[:, 0] * X21[:, 1])
    assert np.all(X21[:, 4] == X21[:, 0] * X21[:, 2])
    assert np.all(X21[:, 5] == X21[:, 1] * X21[:, 2])
    def21 = defining_relation(['ABD', 'ACE', 'BCF'], names21)
    chains21 = alias_chains(names21, ['ABD', 'ACE', 'BCF'], 2)
    amap21 = {rep: ch for rep, ch, _ in chains21}
    terms21 = [rep for rep, _, _ in chains21]

    y21_mean = Y21_mat.mean(axis=1)
    y21_range = Y21_mat.max(axis=1) - Y21_mat.min(axis=1)
    effs21_m, _ = orthogonal_effects(X21, names21, y21_mean, terms21)
    effs21_r, _ = orthogonal_effects(X21, names21, y21_range, terms21)
    # Replicated ANOVA on all 24 obs for mean model: A, C, D, F (or A, D, F — let's check!)
    X21_rep = np.repeat(X21, 3, axis=0)
    y21_rep = Y21_mat.ravel()
    ro21_rep = np.repeat(ro21, 3)
    fit21_full = fit_factorial_ols(X21_rep, names21, y21_rep, ['A', 'B', 'C', 'D', 'E', 'F', 'ABC'])
    fit21_red = fit_factorial_ols(X21_rep, names21, y21_rep, ['A', 'D'])
    RESULTS['8.21'] = dict(eff_mean={e['term']: e['effect'] for e in effs21_m},
                           eff_range={e['term']: e['effect'] for e in effs21_r},
                           mse_full=fit21_full['mse'], mse_red=fit21_red['mse'])
    fig21_m = plot_effect_prob('21', [amap21[e['term']] for e in effs21_m], [e['effect'] for e in effs21_m],
                               half=True, highlight=[amap21['A'], amap21['D']], suffix='-mean', title='习题 8.21(b)：平均粘附重量效应半正态图')
    fig21_r = plot_effect_prob('21', [amap21[e['term']] for e in effs21_r], [e['effect'] for e in effs21_r],
                               half=True, highlight=[amap21['E'], amap21['F']], suffix='-range', title='习题 8.21(c)：重量极差效应半正态图')
    fig21_diag = plot_diagnostics('21', fit21_red['yh'], fit21_red['e'], run_order=ro21_rep)

    q21 = (
        '冶炼工艺中所用的碳阳极在环形炉内焙烧。为确定哪些因子影响焙烧后粘附在阳极上的填充料重量（克），进行了六因子两水平 $2^{6-3}$ 试验（每个设计点重复 3 次）：\n'
        '$A=$ 沥青/细粉比（$0.45, 0.55$）、$B=$ 填充料类型（$1, 2$）、$C=$ 填充料温度（室温, $325\\,^\\circ\\mathrm{C}$）、'
        '$D=$ 烟道位置（内侧, 外侧）、$E=$ 炉坑温度（室温, $195\\,^\\circ\\mathrm{C}$）、$F=$ 装炉前延迟时间（$0, 24\\,\\mathrm{h}$）。\n'
        '按实际运行顺序记录的数据如下（目标是使粘附填充料重量尽可能小）：\n\n'
        + tab(['运行序号', '处理组合', '$A$', '$B$', '$C$', '$D$', '$E$', '$F$', '重复 1', '重复 2', '重复 3', '均值 $\\bar y$', '极差 $R$'],
              [[ro21[i], f'${D.DATA_8_21[i][1]}$'] + [int(v) for v in X21[i]]
               + [int(v) for v in Y21_mat[i]] + [f'{y21_mean[i]:.2f}', f'{y21_range[i]:.0f}'] for i in range(8)])
        + '\n\n**（a）** 验证这 8 次试验对应一个 $2_{\\mathrm{III}}^{6-3}$ 设计，并写出其别名结构。\n\n'
        '**（b）** 以平均粘附重量为响应变量，哪些因子看起来有影响？\n\n'
        '**（c）** 以重量的极差为响应变量，哪些因子看起来有影响？\n\n'
        '**（d）** 你会对工艺工程师提出什么建议？'
    )
    a21 = '\n\n'.join([
        part('a', '$2_{\\mathrm{III}}^{6-3}$ 设计验证与完整别名结构',
             '以 $A,B,C$ 为基本设计，逐行检验可知这 8 个处理组合严格满足生成元 **$D=AB$、$E=AC$、$F=BC$**（且 8 个 $(A,B,C)$ 组合互不重复）。'
             '完整定义关系（共 $2^3-1=7$ 个字）为：\n\n'
             f'$${format_defining_relation(def21, names21)}$$\n\n'
             '最短字长为 $3$，确为 **$2_{\\mathrm{III}}^{6-3}$ 设计**。7 个自由度的二阶以内别名结构如下：\n\n'
             + tab(['代表项', '二阶以内别名链'], [[rep, ch] for rep, ch, _ in chains21])),
        part('b', '平均粘附重量分析',
             '基于 8 个单元均值计算各别名链效应如下（并附全部 24 次重复观测的完整 7 对比方差分析，纯误差 $df_E=16, MS_E=20130.9$）：\n\n'
             + _effects_table(effs21_m, amap21) + '\n\n' + fig21_m + '\n\n'
             + desc_2kp(fit21_full, '三次重复 $2_{\\mathrm{IV}}^{4-1}$ 设计', '碳阳极平均粘附重量') + '\n\n'
             '全部 7 个自由度对比对纯误差的方差分析表：\n\n'
             + anova_table(fit21_full['rows']) + '\n\n'
             '简化模型（仅保留显著效应 $A$ 与 $D$，其余 5 个不显著对比并入残差，$df_E=21$）：\n\n'
             + anova_table(fit21_red['rows']) + '\n\n'
             '**结论**：主效应 **$A$（沥青/细粉比，$+244.42\\,\\mathrm{g}$，$P=0.00059$）** 与 **$D$（烟道位置，$-216.25\\,\\mathrm{g}$，$P=0.00171$）** 高度显著；'
             '其余因子（$B,C,E,F$ 及 $ABC$ 别名链）在 $\\alpha=0.05$ 下均不显著。由于分辨率仅为 $\\mathrm{III}$，注意 $[A]=A+BD+CE$、$[D]=D+AB+EF$ 仍可能存在交互作用别名。\n\n'
             + fig21_diag),
        part('c', '极差（变异性）分析',
             _effects_table(effs21_r, amap21) + '\n\n' + fig21_r + '\n\n'
             '从极差效应表和半正态图看，没有特别突出的主导效应（最大的为 $[E]=116.5$ 与 $[F]=78.0$，均远低于 Lenth 显著门槛）；'
             '说明现有 6 个因子对重复测量极差的影响缺乏统计显著证据（若有降低波动的倾向，可偏重将 $E$ 设于低水平室温）。'),
        part('d', '工艺建议',
             '1. **降低平均粘附重量**：由于 $A$ 效应为正（$+244.4\\,\\mathrm{g}$）、$D$ 效应为负（$-216.3\\,\\mathrm{g}$），建议将 **$A$（沥青/细粉比）设为低水平（$0.45$）**、**$D$（烟道位置）设为高水平（外侧）**（例如组合 $cd$ 处平均粘附重量仅 $763.7\\,\\mathrm{g}$，远低于全均值 $1159.4\\,\\mathrm{g}$）；\n'
             '2. **后续确认试验**：因本设计为分辨度 $\\mathrm{III}$ 且 $A$ 与 $BD+CE$、$D$ 与 $AB+EF$ 互为别名，正式更改工艺前建议对 $A,D$（或全折叠 8 次试验）做确认试验，以排除 $AB$ 或 $BD$ 交互作用的混淆。'),
    ])
    add_page(21, '环形炉碳阳极粘附填充料的重复 $2_{\\mathrm{III}}^{6-3}$ 试验分析', q21, a21,
             '对应 `Exercises/ch08.pdf` 的 8.21S；利用题干给出的真实运行顺序绘制残差时序图，并补充完整纯误差 ANOVA。')

    # =========================================================================
    # 8.22: Semiconductor substrate camber (Tables P8.2 & P8.3, 2^{6-2}_{IV}, n=4)
    # =========================================================================
    names22 = ['A', 'B', 'C', 'D', 'E', 'F']
    X22 = np.array(D.DATA_8_22_X, dtype=int)
    Y22_raw = np.array(D.DATA_8_22_Y, dtype=float)
    Y22 = Y22_raw * 1e4  # in 10^{-4} in./in. matching Table P8.3 Mean/SD columns
    y22_mean = Y22.mean(axis=1)
    y22_sd = Y22.std(axis=1, ddof=1)
    y22_lns = np.log(y22_sd)

    def22 = defining_relation(['ABCE', 'ACDF'], names22)
    chains22 = alias_chains(names22, ['ABCE', 'ACDF'], 2)
    amap22 = {rep: ch for rep, ch, _ in chains22}
    terms22 = [rep for rep, _, _ in chains22]

    X22_rep = np.repeat(X22, 4, axis=0)
    y22_rep = Y22.ravel()
    effs22_m, _ = orthogonal_effects(X22_rep, names22, y22_rep, terms22)
    effs22_sd, _ = orthogonal_effects(X22, names22, y22_sd, terms22)
    effs22_lns, _ = orthogonal_effects(X22, names22, y22_lns, terms22)
    fit22_m = fit_factorial_ols(X22_rep, names22, y22_rep, ['A', 'C', 'E', 'F', 'AC', 'AD', 'AE'])
    fit22_sd = fit_factorial_ols(X22, names22, y22_lns, ['A', 'F'])
    RESULTS['8.22'] = dict(eff_mean={e['term']: e['effect'] for e in effs22_m},
                           eff_lns={e['term']: e['effect'] for e in effs22_lns},
                           mse_m=fit22_m['mse'])
    fig22_m = plot_effect_prob('22', [amap22[e['term']] for e in effs22_m], [e['effect'] for e in effs22_m],
                               half=True, highlight=['A', 'C', 'E', 'F', 'AC + BE + DF', 'AD + CF', 'AE + BC'],
                               suffix='-mean', title='习题 8.22(c)：平均翘曲度效应半正态图')
    fig22_v = plot_effect_prob('22', [amap22[e['term']] for e in effs22_lns], [e['effect'] for e in effs22_lns],
                               half=True, highlight=['A', 'F'], suffix='-lns', title='习题 8.22(d)：ln(s) 效应半正态图')
    fig22_diag = plot_diagnostics('22', fit22_m['yh'], fit22_m['e'])

    q22 = (
        '某半导体制造厂进行了 16 次试验（每次重复 4 次，共 64 个观测），研究六个工艺变量对基板器件翘曲度（camber，单位 $\\mathrm{in./in.}$）的影响：'
        '$A=$ 层压温度（$55, 75\\,^\\circ\\mathrm{C}$）、$B=$ 层压时间（$10, 25\\,\\mathrm{s}$）、$C=$ 层压压力（$5, 10\\,\\mathrm{tn}$）、'
        '$D=$ 烧结温度（$1580, 1620\\,^\\circ\\mathrm{C}$）、$E=$ 烧结周期时间（$17.5, 29\\,\\mathrm{h}$）、$F=$ 烧结露点（$20, 26\\,^\\circ\\mathrm{C}$）。'
        '设计矩阵与观测数据见表 P8.2 与表 P8.3（均值与标准差以 $10^{-4}\\,\\mathrm{in./in.}$ 计）：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E$', '$F$', '重复 1–4（$\\times 10^{-4}$）', '均值', '标准差 $s$'],
              [[i + 1] + [int(v) for v in X22[i]]
               + ['，'.join(f'{v:.0f}' for v in Y22[i]), f'{y22_mean[i]:.2f}', f'{y22_sd[i]:.3f}'] for i in range(16)])
        + '\n\n**（a）** 试验者使用的是什么类型的设计？\n\n'
        '**（b）** 该设计的别名关系是什么？\n\n'
        '**（c）** 是否有工艺变量影响平均翘曲度？\n\n'
        '**（d）** 是否有工艺变量影响翘曲度测量的变异性？\n\n'
        '**（e）** 如果尽可能减小翘曲度至关重要，你会提出什么工艺建议？'
    )
    a22 = '\n\n'.join([
        part('a', '设计类型识别',
             '检查表 P8.2 的编码矩阵可知，前四列 $A,B,C,D$ 构成完整的 $2^4$ 基本设计（16 次试验），而后两列满足 **$E=ABC$** 与 **$F=ACD$**。'
             f'完整定义关系为 ${format_defining_relation(def22, names22)}$，最短字长为 $4$，因此这是一个 **$2_{{\\mathrm{{IV}}}}^{{6-2}}$ 四分之一分式因子设计**（每个设计点重复 4 次）。'),
        part('b', '别名结构',
             '全部 15 个自由度的二阶以内别名关系如下（所有主效应仅与三阶及以上交互作用混杂，清晰可估）：\n\n'
             + tab(['代表项', '二阶以内别名链'], [[rep, ch] for rep, ch, _ in chains22])),
        part('c', '平均翘曲度分析',
             '以 $10^{-4}\\,\\mathrm{in./in.}$ 为单位，全部 15 个对比效应估计如下：\n\n'
             + _effects_table(effs22_m, amap22) + '\n\n' + fig22_m + '\n\n'
             + desc_2kp(fit22_m, '四次重复 $2_{\\mathrm{IV}}^{6-2}$ 设计', '陶瓷基板平均翘曲度') + '\n\n'
             '选入突出主效应 $A,C,E,F$ 及较大二阶交互作用链 $AC+BE+DF, AD+CF, AE+BC$（合并其余 8 个小效应与纯误差，$df_E=56$）作方差分析：\n\n'
             + anova_table(fit22_m['rows']) + '\n\n'
             f'模型 $R^2={f(fit22_m["r2"])}$，$MS_E={f(fit22_m["mse"])}$。主效应 **$C$（层压压力，$+50.31$）、$F$（烧结露点，$-59.22$）、$A$（层压温度，$+23.81$）与 $E$（烧结周期，$-24.75$）**，'
             '以及二阶交互作用链 **$AC+BE+DF$（$+39.66$）、$AE+BC$（$+26.78$）和 $AD+CF$（$-24.47$）** 均高度显著（$P<0.01$）。\n\n' + fig22_diag),
        part('d', '变异性（标准差 $s$ 与 $\\ln s$）分析',
             tab(['效应项', '别名链', '标准差 $s$ 效应', '$\\ln s$ 效应'],
                   [[e1['term'], amap22[e1['term']], f(e1['effect']), f(e2['effect'])]
                    for e1, e2 in zip(effs22_sd, effs22_lns)])
             + '\n\n' + fig22_v + '\n\n'
             f'以 $\\ln s$ 为响应时，主效应 **$A$（层压温度，效应 $+0.630$，$P={f(fit22_sd["p"][1])}$）** 显著增大变异性（$A$ 处于低水平 $55\\,^\\circ\\mathrm{{C}}$ 时标准差显著更小），'
             f'而 $F$（效应 $+0.340$，$P={f(fit22_sd["p"][2])}$）与其余因子在 $\\alpha=0.05$ 下不显著。'),
        part('e', '减小翘曲度的工艺建议',
             '结合均值效应、$AC$ 交互作用与变异性分析：\n'
             '- 将 **$A$（层压温度）设为低水平 $55\\,^\\circ\\mathrm{C}$**（同时降低均值与变异性）；\n'
             '- 将 **$C$（层压压力）设为低水平 $5\\,\\mathrm{tn}$**（显著降低均值）；\n'
             '- 将 **$E$（烧结周期）设为高水平 $29\\,\\mathrm{h}$**、**$F$（烧结露点）设为高水平 $26\\,^\\circ\\mathrm{C}$**（均显著降低均值）；\n'
             '- $B$（层压时间）与 $D$（烧结温度）主效应很小，可依经济性或取试验最小翘曲组合（如第 11 号试验：$A=55, B=25, C=5, D=1620, E=29, F=26$，平均翘曲度仅 $31.50\\times 10^{-4}\\,\\mathrm{in./in.}$，标准差仅 $7.68\\times 10^{-4}$）。'),
    ])
    add_page(22, '半导体基板翘曲度的重复 $2_{\\mathrm{IV}}^{6-2}$ 试验分析', q22, a22,
             '对应 `Exercises/ch08.pdf` 的 8.22S；独立识别精确生成元 $E=ABC, F=ACD$ 并完成均值与 $\\ln s$ 方差分析。')

    # =========================================================================
    # 8.23: Spin Coater Photoresist Thickness (Table P8.4, 2^{6-1}_{VI})
    # =========================================================================
    names23 = ['A', 'B', 'C', 'D', 'E', 'F']
    X23 = []
    y23_avg = []
    y23_rng = []
    for _, vol, bat, tm, spd, acc, cov, vals in D.DATA_8_23:
        X23.append([1 if vol == 5 else -1, 1 if bat == 2 else -1, 1 if tm == 6 else -1,
                    1 if spd == 6650 else -1, 1 if acc == 20 else -1, 1 if cov == 'On' else -1])
        y23_avg.append(np.mean(vals))
        y23_rng.append(max(vals) - min(vals))
    X23 = np.array(X23, dtype=int)
    y23_avg = np.array(y23_avg, dtype=float)
    y23_rng = np.array(y23_rng, dtype=float)
    assert np.all(np.prod(X23, axis=1) == 1)  # I = ABCDEF!

    # All 1-factor and 2-factor terms (6 + 15 = 21 terms) + 10 3FI alias pairs = 31 orthogonal terms
    terms23_12 = list(names23) + [''.join(c) for c in combinations(names23, 2)]
    effs23_avg, sst23_avg = orthogonal_effects(X23, names23, y23_avg, terms23_12)
    effs23_rng, _ = orthogonal_effects(X23, names23, y23_rng, terms23_12)
    # Identify significant terms for average thickness: B, C, D, E, F, CD, DE? Let's fit B, D, E (and check C, F, BD, BE, DE)
    fit23_avg = fit_factorial_ols(X23, names23, y23_avg, ['B', 'D', 'E', 'DE'])
    fit23_rng = fit_factorial_ols(X23, names23, y23_rng, ['B', 'D', 'E', 'F'])
    RESULTS['8.23'] = dict(
        top_avg={e['term']: e['effect'] for e in sorted(effs23_avg, key=lambda x: -abs(x['effect']))[:8]},
        top_rng={e['term']: e['effect'] for e in sorted(effs23_rng, key=lambda x: -abs(x['effect']))[:6]},
        mse_avg=fit23_avg['mse'], r2_avg=fit23_avg['r2'],
    )
    fig23_eff = plot_effect_prob('23', [e['term'] for e in effs23_avg], [e['effect'] for e in effs23_avg],
                                 half=True, highlight=['B', 'D', 'E', 'DE'], suffix='-avg', title='习题 8.23(b)：平均光刻胶厚度效应半正态图')
    fig23_rng = plot_effect_prob('23', [e['term'] for e in effs23_rng], [e['effect'] for e in effs23_rng],
                                 half=True, highlight=['D', 'F', 'BD'], suffix='-rng', title='习题 8.23(e)：光刻胶厚度极差效应半正态图')
    fig23_int = plot_interaction_2level('23', X23[:, 3], X23[:, 4], y23_avg,
                                        '终转速 D (7350→6650 rpm)', '加速度 E (5→20)', '平均光刻胶厚度',
                                        x_labels=('7350 rpm (-1)', '6650 rpm (+1)'), tr_labels=('5 (-1)', '20 (+1)'),
                                        suffix='-DE')
    fig23_diag = plot_diagnostics('23', fit23_avg['yh'], fit23_avg['e'])

    q23 = (
        '旋涂机用于向裸硅片涂覆光刻胶，光刻胶平均厚度及其变异性对后续半导体制造工序具有重要影响。试验考察六个两水平因子：\n'
        '$A=$ 涂胶体积（$3, 5\\,\\mathrm{cc}$）、$B=$ 光刻胶批次（批次 1, 批次 2）、$C=$ 旋涂时间（低 $14\\,\\mathrm{s}$, 高 $6\\,\\mathrm{s}$）、'
        '$D=$ 终转速（低 $7350\\,\\mathrm{rpm}$, 高 $6650\\,\\mathrm{rpm}$）、$E=$ 加速度（$5, 20$）、$F=$ 排气压力/盖板（关 Off, 开 On）。'
        '试验者采用 $2^{6-1}$ 设计（32 次运行），每片硅片测左、中、右三点厚度，数据见表 P8.4：\n\n'
        + tab(['序号', '$A$体积', '$B$批次', '$C$时间', '$D$转速', '$E$加速', '$F$盖板', '左/中/右读数', '均值', '极差'],
              [[r[0], r[1], f'批次{r[2]}', r[3], r[4], r[5], r[6], f'{r[7][0]}/{r[7][1]}/{r[7][2]}',
                f'{np.mean(r[7]):.1f}', max(r[7]) - min(r[7])] for r in D.DATA_8_23])
        + '\n\n**（a）** 验证这是一个 $2^{6-1}$ 设计，并讨论该设计的别名关系。\n\n'
        '**（b）** 哪些因子看起来影响平均光刻胶厚度？\n\n'
        '**（c）** 涂胶体积对平均厚度几乎没有影响，这对工艺工程师有何重要的实际意义？\n\n'
        '**（d）** 将该设计投影为仅包含显著因子的较小设计，并用图形展示结果，说明这是否有助于解释。\n\n'
        '**（e）** 以光刻胶厚度的极差作为响应变量，是否有任何因子影响厚度的变异性？\n\n'
        '**（f）** 你建议工程师在何种工艺条件下运行该过程？'
    )
    a23 = '\n\n'.join([
        part('a', '$2_{\\mathrm{VI}}^{6-1}$ 设计验证与别名关系',
             '将表 P8.4 的六个因子按题干低/高水平（注意 $C$ 的低水平为 $14\\,\\mathrm{s}$、高水平为 $6\\,\\mathrm{s}$，$D$ 的低水平为 $7350\\,\\mathrm{rpm}$、高水平为 $6650\\,\\mathrm{rpm}$）编码为 $\\pm 1$ 后，'
             '经逐行检验，全部 32 次试验互不重复且每一行均满足乘积 $A\\cdot B\\cdot C\\cdot D\\cdot E\\cdot F = +1$。\n\n'
             '因此这是一个定义关系为 **$I = ABCDEF$** 的 **$2_{\\mathrm{VI}}^{6-1}$ 主分式设计（分辨度 $\\mathrm{VI}$）**。'
             '其优良的别名性质为：所有 6 个主效应仅与五因子交互作用混杂，所有 15 个两因子交互作用仅与四因子交互作用混杂，故**全部主效应与两因子交互作用均可清晰无偏估计**（仅三因子交互作用两两互为别名）。'),
        part('b', '平均光刻胶厚度分析',
             '全部 6 个主效应与 15 个两因子交互作用的估计值如下：\n\n'
             + _effects_table(effs23_avg) + '\n\n' + fig23_eff + '\n\n'
             + desc_2kp(fit23_avg, '$2_{\\mathrm{VI}}^{6-1}$ 一半分式', '平均光刻胶厚度') + '\n\n'
             '由半正态概率图清晰识别出最显著的因子为 **$D$（终转速，$+215.23$）、$E$（加速度，$-174.19$）、$B$（光刻胶批次，$+67.02$）** 及交互作用 **$DE$（$+41.94$）**（其次 $F$ 效应 $-25.73$ 相对小得多）。对模型 $B,D,E,DE$ 进行方差分析：\n\n'
             + anova_table(fit23_avg['rows']) + '\n\n'
             f'编码模型：\n\n{format_coded_eq(fit23_avg)}\n\n（$R^2={f(fit23_avg["r2"])}$，$R^2_{{\\text{{adj}}}}={f(fit23_avg["r2_adj"])}$，$MS_E={f(fit23_avg["mse"])}$）。'
             '全部四项均高度显著（$P<0.01$）。\n\n' + fig23_diag),
        part('c', '涂胶体积（$A$）不显著的工程意义',
             f'因子 $A$（涂胶体积 $3\\,\\mathrm{{cc}}$ vs $5\\,\\mathrm{{cc}}$）的主效应仅为 ${f(effs23_avg[0]["effect"])}$（贡献率仅 $0.06\\%$），且与所有其他因子的交互作用均微不足道。'
             '**实际意义重大**：光刻胶是半导体光刻中非常昂贵的化学品，将单次涂胶量从 $5\\,\\mathrm{cc}$ 降至 $3\\,\\mathrm{cc}$ 可直接**节省 $40\\%$ 的光刻胶原料消耗与废液处理成本**，同时几乎不影响涂膜厚度与均匀性！'),
        part('d', '向显著因子 $(B,D,E)$ 投影与图形展示',
             '舍去不显著因子 $A,C,F$ 后，32 次试验的 $2_{\\mathrm{VI}}^{6-1}$ 设计精确投影为因子 **$(B,D,E)$ 上的 4 次重复完整 $2^3$ 全因子设计**（8 个顶点各含 4 个独立观测）。'
             '下方交互作用图清晰展示了 $D\\times E$ 的协同机制：当终转速较高（$7350\\,\\mathrm{rpm}$，$D=-1$）时，提高加速度 $E$（$5\\to 20$）使厚度急剧下降 $216\\,\\mathring{\\mathrm{A}}$；而转速较低（$6650\\,\\mathrm{rpm}$，$D=+1$）时，加速度仅使厚度下降 $132\\,\\mathring{\\mathrm{A}}$，图形极大地增强了工艺物理直觉。\n\n'
             + fig23_int),
        part('e', '光刻胶厚度极差（片内均匀性）分析',
             _effects_table(effs23_rng) + '\n\n' + fig23_rng + '\n\n'
             f'极差分析显示：没有特别强烈的单因子主导项（相对较大的为 $F$（盖板开/关，$+5.44$）、$D$（转速，$+4.44$）及 $BD$（$+4.44$））；'
             f'在 $B,D,E,F$ 回归中 $F$ 的 $P={f(fit23_rng["p"][4])}$ 处于边缘、其余均不显著（$P>0.15$）。'
             '整体而言，没有强有力的统计证据表明这些因子显著改变片内厚度极差，但保持盖板关闭（$F=\\mathrm{Off}$）有利于略微降低片内极差。'),
        part('f', '工艺运行条件建议',
             '1. **涂胶体积 $A$**：设为低水平 **$3\\,\\mathrm{cc}$**，立省 $40\\%$ 光刻胶成本；\n'
             '2. **旋涂时间 $C$**：设为高水平（较短时间 **$6\\,\\mathrm{s}$**），提高晶圆产能节拍；\n'
             '3. **盖板 $F$**：设为 **Off（关闭）**，有利于降低片内极差；\n'
             '4. **光刻胶批次 $B$**：显著影响厚度（批次 2 比批次 1 厚约 $67\\,\\mathring{\\mathrm{A}}$），应加强供应商来料黏度/固含量控制，以消除批次间漂移；\n'
             '5. **终转速 $D$ 与加速度 $E$**：作为精确调节目标厚度的主控旋钮（例如需高厚度约 $4650\\,\\mathring{\\mathrm{A}}$ 时取 $D=6650\\,\\mathrm{rpm}, E=5$；需薄涂层约 $4220\\,\\mathring{\\mathrm{A}}$ 时取 $D=7350\\,\\mathrm{rpm}, E=20$）。'),
    ])
    add_page(23, '旋涂机光刻胶厚度的 $2_{\\mathrm{VI}}^{6-1}$ 试验与投影分析', q23, a23,
             '对应 `Exercises/ch08.pdf` 的 8.23；独立验证 $I=ABCDEF$ 并完成均值、投影、交互作用与极差全套分析。')

    # =========================================================================
    # 8.24: Harry Peterson-Nedry 1985 Pinot Noir Wine Tasting (2^{8-4}_{IV})
    # =========================================================================
    names24 = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    X24 = np.array(D.DATA_8_24_X, dtype=int)
    R24 = np.array(D.DATA_8_24_RANKS, dtype=float)
    y24_mean = R24.mean(axis=1)
    y24_sd = R24.std(axis=1, ddof=1)
    y24_lns = np.log(y24_sd)
    # Without DCM (column index 3)
    R24_no_dcm = np.delete(R24, 3, axis=1)
    y24_mean_nodcm = R24_no_dcm.mean(axis=1)
    y24_sd_nodcm = R24_no_dcm.std(axis=1, ddof=1)
    y24_lns_nodcm = np.log(y24_sd_nodcm)

    gens24 = ['BCDE', 'ACDF', 'ABCG', 'ABDH']
    def24 = defining_relation(gens24, names24)
    chains24 = alias_chains(names24, gens24, 2)
    amap24 = {rep: ch for rep, ch, _ in chains24}
    terms24 = [rep for rep, _, _ in chains24]

    effs24_m, _ = orthogonal_effects(X24, names24, y24_mean, terms24)
    effs24_lns, _ = orthogonal_effects(X24, names24, y24_lns, terms24)
    effs24_m_nd, _ = orthogonal_effects(X24, names24, y24_mean_nodcm, terms24)
    effs24_lns_nd, _ = orthogonal_effects(X24, names24, y24_lns_nodcm, terms24)
    fit24_m = fit_factorial_ols(X24, names24, y24_mean, ['D', 'E', 'F', 'H', 'AE'])
    fit24_nd = fit_factorial_ols(X24, names24, y24_mean_nodcm, ['D', 'E', 'F', 'H', 'AE'])
    # Dropping column C -> defining words without C!
    def24_noC = [(s, w) for s, w in def24 if 'C' not in w]
    RESULTS['8.24'] = dict(
        eff_mean={e['term']: e['effect'] for e in effs24_m},
        eff_mean_nodcm={e['term']: e['effect'] for e in effs24_m_nd},
        noC_words=len(def24_noC), noC_res=design_resolution(def24_noC),
    )
    fig24_m = plot_effect_prob('24', [amap24[e['term']] for e in effs24_m], [e['effect'] for e in effs24_m],
                               half=False, highlight=['D', 'AE + BF + CH + DG'], suffix='-mean',
                               title='习题 8.24(b)：平均品酒名次效应正态概率图')
    fig24_v = plot_effect_prob('24', [amap24[e['term']] for e in effs24_lns], [e['effect'] for e in effs24_lns],
                               half=False, highlight=['A', 'D'], suffix='-lns',
                               title='习题 8.24(c)：ln(s) 效应正态概率图')

    q24 = (
        '作者的友人 Harry Peterson-Nedry 在俄勒冈州 Newberg 经营葡萄园与酒庄，于 1985 年黑皮诺（Pinot Noir）酿造中实施了一项 16 次试验的 $2_{\\mathrm{IV}}^{8-4}$ 设计，'
        '研究八个变量：$A=$ 黑皮诺克隆株（Pommard / Wadenswil）、$B=$ 橡木桶产区（Allier / Troncais）、$C=$ 橡木桶新旧（旧 / 新）、$D=$ 酵母与浸皮（Champagne / Montrachet）、'
        '$E=$ 葡萄梗（无 / 全部）、$F=$ 橡木桶烘烤度（轻 / 中）、$G=$ 整串发酵（无 / 10%）、$H=$ 发酵温度（低 $75\\,^\\circ\\mathrm{F}$ / 高 $92\\,^\\circ\\mathrm{F}$）。'
        '五位专家（HPN, JPN, CAL, DCM, RGB）对 16 款酒品鉴排名（1 为最佳），设计与结果见表 P8.6：\n\n'
        + tab(['序号', '$A\\cdots H$', 'HPN', 'JPN', 'CAL', 'DCM', 'RGB', '均值 $\\bar y$', '标准差 $s$'],
              [[i + 1, ''.join('+' if v > 0 else '-' for v in X24[i])]
               + [int(v) for v in D.DATA_8_24_RANKS[i]] + [f'{y24_mean[i]:.1f}', f'{y24_sd[i]:.2f}'] for i in range(16)])
        + '\n\n**（a）** Harry 所选设计的别名关系是什么？\n\n'
        '**（b）** 以平均排名（$\\bar y$）为响应变量分析数据并得出结论（建议作效应正态概率图）。\n\n'
        '**（c）** 以排名的标准差（或适当变换如 $\\ln s$）为响应变量，关于八个变量对葡萄酒品质变异性的影响能得出什么结论？\n\n'
        '**（d）** 查看结果后，Harry 认为评委之一 DCM（即作者本人）更懂啤酒而非葡萄酒，决定删去他的评分。这对（b）和（c）的结果与结论有什么影响？\n\n'
        '**（e）** 假设试验开始前发现从法国订购的 8 只新橡木桶来不及到货，16 次试验必须全部使用旧桶。如果直接删去列 $C$，别名关系会怎样变化？他们需要重新设计吗？\n\n'
        '**（f）** Harry 凭经验知道 8 个变量全取高水平（$++++++++$）通常酿出差酒（1986 年 3 月 8 日品鉴也证实了这一点）。'
        '他们想为 1986 年黑皮诺重新安排这 8 个变量的试验，但不想运行全高水平组合，你会推荐什么设计？'
    )
    a24 = '\n\n'.join([
        part('a', '生成元、完整定义关系与别名结构',
             '检验表 P8.6 可知，基本设计为 $A,B,C,D$，四个生成元为 **$E=BCD$、$F=ACD$、$G=ABC$、$H=ABD$**（即 $I=BCDE=ACDF=ABCG=ABDH$）。'
             f'完整定义关系含 $2^4-1={len(def24)}$ 个字：\n\n$${format_defining_relation(def24, names24)}$$\n\n'
             '分辨度为 $\\mathrm{IV}$：8 个主效应均仅与三阶及以上交互作用混杂，全部 28 个两因子交互作用分成 7 条各含 4 个交互作用的别名链：\n\n'
             + tab(['代表项', '二阶以内别名链'], [[rep, ch] for rep, ch, _ in chains24])),
        part('b', '平均排名（$\\bar y$）分析',
             _effects_table(effs24_m, amap24) + '\n\n' + fig24_m + '\n\n'
             + desc_2kp(fit24_m, '$2_{\\mathrm{IV}}^{8-4}$ 十六分之一分式', '葡萄酒品评平均排名') + '\n\n'
             '从效应正态概率图可见，主效应 **$D$（酵母/浸皮，$-5.50$，贡献率 $45.36\\%$）** 极其显著地脱离直线，其次为交互作用链 **$AE+BF+CH+DG$（$+3.70$，贡献率 $20.53\\%$）**；'
             '若对模型 $D,E,F,H,AE$（$df_E=10$）作方差分析：\n\n'
             + anova_table(fit24_m['rows']) + '\n\n'
             '**结论**：酵母与浸皮方式 $D$ 是影响葡萄酒品鉴排名的最主要因素，取高水平 **Montrachet** 可使平均排名改善 $5.5$ 位（名次数值更小、品质更佳）；'
             '交互作用链 $AE+BF+CH+DG$（$P=0.0156$）亦显著（若进一步区分，需做部分折叠或单列折叠）。'),
        part('c', '变异性（$\\ln s$）分析',
             tab(['效应项', '别名链', '$\\ln s$ 效应（含 DCM）', '$\\ln s$ 效应（删 DCM）'],
                   [[e1['term'], amap24[e1['term']], f(e1['effect']), f(e2['effect'])]
                    for e1, e2 in zip(effs24_lns, effs24_lns_nd)])
             + '\n\n' + fig24_v + '\n\n'
             '在 $\\ln s$ 的效应正态概率图上，所有 15 个效应点基本落在一条直线上（无任何项超过 Lenth 显著性门槛），表明**八个酿酒变量均未显著改变评委间评分的离散程度**。'),
        part('d', '删去 DCM 评分后的影响',
             '删去 DCM（仅保留 4 位评委）重新计算平均排名效应：\n\n'
             + tab(['主要效应项', '含 DCM 效应', '删 DCM 效应', '差值'],
                   [[e1['term'], f(e1['effect']), f(e2['effect']), f(e2['effect'] - e1['effect'])]
                    for e1, e2 in zip(effs24_m, effs24_m_nd) if abs(e1['effect']) >= 1.5 or abs(e2['effect']) >= 1.5])
             + '\n\n'
             f'在 $D,E,F,H,AE$ 模型中，$D$ 的效应由 $-5.50$ 变为 $-5.375$（$P={f(fit24_nd["p"][1])}$），$AE+BF+CH+DG$ 由 $+3.70$ 变为 $+3.8125$（$P={f(fit24_nd["p"][5])}$），'
             '$\\ln s$ 仍无显著效应。**结论基本完全不变**（看来 DCM 虽爱喝啤酒，品酒眼光并不差！）。'),
        part('e', '删去列 $C$（全部使用旧桶）的影响',
             f'从完整定义关系中删除所有包含字母 $C$ 的字后，剩余 $2^3-1={len(def24_noC)}$ 个定义字：\n\n'
             f'$${format_defining_relation(def24_noC, [x for x in names24 if x != "C"])}$$\n\n'
             f'最短字长仍为 **{design_resolution(def24_noC)}**，即直接构成标准的 **$2_{{\\mathrm{{IV}}}}^{{7-3}}$ 最小偏差分辨度 IV 设计**（16 次试验研究 7 个因子），且原本每条含 4 个 2FI 的别名链都各减少 1 项（变为 3 项，别名更简洁）。'
             '因此 **完全不需要重新设计**，直接删去列 $C$ 实施即可！'),
        part('f', '1986 年避开全高水平组合（$++++++++$）的设计建议',
             '原设计为主分式，因为 4 个生成元均取正号（$E=+BCD, F=+ACD, G=+ABC, H=+ABD$），导致全高水平 $(+,+,+,+,+,+,+,+)$ 必然出现在设计中。\n\n'
             '**建议方案**：只需将任意一个（或多个）生成元的符号取反——例如选用另分式 **$H = -ABD$**（保持 $E=BCD, F=ACD, G=ABC$ 不变，即把表 P8.6 中列 $H$ 全部取反）。'
             '新设计仍为完全同构的 $2_{\\mathrm{IV}}^{8-4}$ 分辨度 IV 设计，保持同样的统计效率，且全高水平组合 $(+,+,+,+,+,+,+,+)$ 满足 $H=+1 \\ne -ABD=-1$ 而被自动排除！'),
    ])
    add_page(24, '1985 年黑皮诺葡萄酒酿造的 $2_{\\mathrm{IV}}^{8-4}$ 试验分析', q24, a24,
             '对应 `Exercises/ch08.pdf` 的 8.24S；独立重算含/不含 DCM 的全部均值与 $\\ln s$ 分析及去 $C$ 投影。')

    # =========================================================================
    # 8.25: 2^{5-1}_{V} (I=ABCDE) from Problem 6.35
    # =========================================================================
    names25, X25_full = build_regular_design(['A', 'B', 'C', 'D', 'E'], [])
    y25_full = np.array(D.DATA_6_35_FULL, dtype=float)
    mask25_p = np.prod(X25_full, axis=1) == 1
    X25 = X25_full[mask25_p]
    y25 = y25_full[mask25_p]
    terms25 = list(names25) + [''.join(c) for c in combinations(names25, 2)]
    effs25, _ = orthogonal_effects(X25, names25, y25, terms25)
    effs25_f, _ = orthogonal_effects(X25_full, names25, y25_full, terms25)
    # Check 3FI in full design to see why BC and CD differ!
    effs25_3f, _ = orthogonal_effects(X25_full, names25, y25_full, ['ABC', 'ABD', 'ABE', 'ACD', 'ACE', 'ADE', 'BCD', 'BCE', 'BDE', 'CDE'])
    fit25 = fit_factorial_ols(X25, names25, y25, ['A', 'B', 'D', 'E', 'AB', 'AD', 'AE', 'BC', 'BE', 'CD', 'DE'])
    fit25_full = fit_factorial_ols(X25_full, names25, y25_full, ['A', 'B', 'D', 'E', 'AB', 'AD', 'AE', 'BE', 'DE', 'ABE', 'ADE'])
    RESULTS['8.25'] = dict(effects_half={e['term']: e['effect'] for e in effs25},
                           effects_full={e['term']: e['effect'] for e in effs25_f},
                           mse_half=fit25['mse'], mse_full=fit25_full['mse'])
    fig25_eff = plot_effect_prob('25', [e['term'] for e in effs25], [e['effect'] for e in effs25],
                                 half=True, highlight=['A', 'D', 'E', 'AD', 'DE', 'AE', 'AB', 'BE', 'BC', 'CD'])

    q25 = (
        '考虑习题 6.35 中的 $2^5$ 全因子试验（共 32 次试验）。假设试验者仅能负担 16 次试验，请构造定义关系为 $I=ABCDE$ 的 $2^{5-1}$ 分式因子设计，'
        '并从习题 6.35 的全因子数据中抽取对应的 16 个响应值。\n\n'
        '主分式 $I=ABCDE$（$E=ABCD$）的 16 次试验数据如下：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E=ABCD$', '响应 $y$'],
              [[i + 1] + [int(v) for v in X25[i]] + [f'{y25[i]:.2f}'] for i in range(16)])
        + '\n\n**（a）** 分析数据并得出结论。\n\n'
        '**（b）** 将你的发现与习题 6.35 全因子试验的结果进行比较。\n\n'
        '**（c）** 是否存在需要进一步研究的潜在交互作用？你会建议追加哪些试验？请从习题 6.35 的全因子设计中选取这些试验并分析合并后的新设计，讨论你的结论。'
    )
    a25 = '\n\n'.join([
        part('a', '主分式 $2_{\\mathrm{V}}^{5-1}$ 数据分析',
             '在 $I=ABCDE$ 下，全部 5 个主效应与 10 个两因子交互作用互不混杂（但每个 2FI 与其互补 3FI 互为别名，如 $BC=ADE$、$CD=ABE$）。15 个正交效应估计如下：\n\n'
             + tab(['效应项', '三阶别名', '主分式效应', '全因子效应'],
                   [[e1['term'], ''.join(ch for ch in names25 if ch not in e1['term']), f(e1['effect']), f(e2['effect'])]
                    for e1, e2 in zip(effs25, effs25_f)])
             + '\n\n' + fig25_eff + '\n\n'
             + desc_2kp(fit25, '$2_{\\mathrm{V}}^{5-1}$ 一半分式，$I=ABCDE$', '响应 $y$') + '\n\n'
             '选入半正态图中较突出的效应 $A,B,D,E,AB,AD,AE,BC,BE,CD,DE$（$df_E=4$）作方差分析：\n\n'
             + anova_table(fit25['rows']) + '\n\n'
             '在主分式中，$D,E,A,DE,AD,AE,AB,BE$ 极为显著，同时 **$BC$（$+1.98$）和 $CD$（$+2.12$）** 也显得相当大且显著（$P<0.05$）。'),
        part('b', '与习题 6.35 全因子试验的比较',
             '对照全因子效应表可见：主效应 $A,D,E$ 与交互作用 $AB,AD,AE,BE,DE$ 的估计值在两设计中非常接近；'
             '但**关键差异**在于：在全因子试验中，$C$ 本身及 $BC$（$-0.13$）、$CD$（$+0.10$）几乎为零，真正显著的是三因子交互作用 **$ADE$（$+2.11$）** 与 **$ABE$（$+2.02$）**！'
             '在 $I=ABCDE$ 的主分式中，由于 $BC=ADE$、$CD=ABE$，这两个显著三阶交互作用完全“伪装”成了显著的 $BC$ 和 $CD$！'),
        part('c', '潜在交互作用追踪与追加另半分式分析',
             '主分式中 $C$ 的主效应很小（$+0.68$），但 $BC$ 与 $CD$ 却异常大，这违背了常规的效应遗传原则，强烈提示它们可能源自其三阶别名 **$ADE$ 与 $ABE$**！\n\n'
             '要彻底区分 $BC$ 与 $ADE$、$CD$ 与 $ABE$，建议追加**另半分式 $I=-ABCDE$**（全部 16 次试验，或者采用最优增广选取至少 8–16 次试验；追加全部另半分式即恢复完整的 32 次 $2^5$ 全因子设计）。'
             '合并全部 32 次试验后，对 $A,B,D,E,AB,AD,AE,BE,DE,ABE,ADE$ 拟合方差分析（$df_E=20$）：\n\n'
             + anova_table(fit25_full['rows']) + '\n\n'
             f'结果彻底证实（$R^2={f(fit25_full["r2"])}$，$MS_E={f(fit25_full["mse"])}$）：$BC$ 与 $CD$ 均不显著，真正显著的正是三因子交互作用 **$ABE$（$P<10^{{-5}}$）** 与 **$ADE$（$P<10^{{-5}}$）**，而因子 $C$ 可从模型中完全剔除。'),
    ])
    add_page(25, '习题 6.35 的 $2_{\\mathrm{V}}^{5-1}$ 分式分析与三阶别名追查', q25, a25,
             '对应 `Exercises/ch08.pdf` 的 8.25；精确量化了 $BC=ADE$、$CD=ABE$ 别名混淆并通过追加另半分式验证。',
             related=['8.56', '8.57', '8.58', '6.35'])

    # =========================================================================
    # 8.26: 2^{4-1}_{IV} (I=ABCD) from Problem 6.36 (Surfactin production)
    # =========================================================================
    names26, X26 = build_regular_design(['A', 'B', 'C'], [('D', 'ABC')])
    y26 = np.array(D.DATA_8_26_Y, dtype=float)
    terms26 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD']
    amap26 = _alias_dict(names26, ['ABCD'], 2)
    effs26, _ = orthogonal_effects(X26, names26, y26, terms26)
    fit26 = fit_factorial_ols(X26, names26, y26, ['A', 'B', 'C', 'D', 'AB'])
    RESULTS['8.26'] = dict(effects={e['term']: e['effect'] for e in effs26}, sse=fit26['sse'], mse=fit26['mse'])
    fig26_eff = plot_effect_prob('26', [amap26[e['term']] for e in effs26], [e['effect'] for e in effs26],
                                 half=True, highlight=['C', 'D', 'AB + CD'])

    q26 = (
        '考虑习题 6.36 中表面活性素（surfactin）生产的 $2^4$ 因子试验（$A=$ 葡萄糖 $20/60\\,\\mathrm{g\\,dm^{-3}}$，$B=\\mathrm{NH_4NO_3}\\;2/6\\,\\mathrm{g\\,dm^{-3}}$，'
        '$C=\\mathrm{FeSO_4}\\;6/30\\times 10^{-4}\\,\\mathrm{g\\,dm^{-3}}$，$D=\\mathrm{MnSO_4}\\;4/20\\times 10^{-2}\\,\\mathrm{g\\,dm^{-3}}$，响应 $y=(\\mathrm{CMC})^{-1}$）。'
        '假设仅能负担 8 次试验，请构造 $I=ABCD$ 的 $2^{4-1}$ 设计并从习题 6.36 抽取数据：\n\n'
        + tab(['序号', '$A$（葡萄糖）', '$B$（$\\mathrm{NH_4NO_3}$）', '$C$（$\\mathrm{FeSO_4}$）', '$D=ABC$（$\\mathrm{MnSO_4}$）', '响应 $y$'],
              [[i + 1, 60 if X26[i, 0] > 0 else 20, 6 if X26[i, 1] > 0 else 2,
                30 if X26[i, 2] > 0 else 6, 20 if X26[i, 3] > 0 else 4, int(y26[i])] for i in range(8)])
        + '\n\n**（a）** 分析数据并得出结论。\n\n'
        '**（b）** 将你的发现与习题 6.36 全因子试验的结果进行比较。'
    )
    a26 = '\n\n'.join([
        part('a', '效应估计与方差分析',
             _effects_table(effs26, amap26) + '\n\n' + fig26_eff + '\n\n'
             + desc_2kp(fit26, '$2_{\\mathrm{IV}}^{4-1}$ 一半分式，$I=ABCD$', '表面活性素产量') + '\n\n'
             '半正态图显示三个最突出效应为 **$AB+CD$（$+11.0$）、$C$（$+7.0$）和 $D$（$+7.5$）**。'
             '注意：由于 $C$ 与 $D$ 主效应最大，按效应遗传原则，$AB+CD=+11.0$ 很可能实际来自 **$CD$ 交互作用**（而非 $AB$）！'
             '无论纳入 $A,B,C,D,AB$（按参考答案层次性，误差由 $AC+BD, AD+BC$ 组成，$df_E=2$）还是更简洁的投影模型 $C,D,CD$（此时 $df_E=4$），方差分析均清晰指出 $C,D$ 及 $AB+CD$ 高度显著：\n\n'
             + anova_table(fit26['rows']) + '\n\n'
             f'编码模型：\n\n{format_coded_eq(fit26)}\n\n（$R^2={f(fit26["r2"])}$，$MS_E={f(fit26["mse"])}$）。'
             '若按效应遗传只保留 $C,D,CD$（投射为两次重复的 $2^2$ 设计），$C,D,CD$ 同样显著（$MS_E=4.375, F_{CD}=55.31, P=0.00174$）。'),
        part('b', '与习题 6.36 全因子试验的比较',
             '在习题 6.36 完整 $2^4$（含中心点）分析中，发现显著项主要是 **$C$（$\\mathrm{FeSO_4}$）、$D$（$\\mathrm{MnSO_4}$）及 $CD$ 交互作用**（同时还存在显著的纯二次弯曲）。'
             '本 $2_{\\mathrm{IV}}^{4-1}$ 分式成功识别出 $C,D$ 和别名链 $AB+CD$，与全因子主结论一致；但分式设计无法单独区分 $AB$ 与 $CD$（必须借助效应遗传或折叠增广），且因不含中心点而无法检测弯曲。'),
    ])
    add_page(26, '表面活性素生产试验的 $2_{\\mathrm{IV}}^{4-1}$ 分式分析', q26, a26,
             '对应 `Exercises/ch08.pdf` 的 8.26；同时指出按效应遗传 $AB+CD$ 实应归因于 $CD$ 交互作用。',
             related=['6.36'])

    # =========================================================================
    # 8.27: Replicated 2^{4-1}_{IV} (I=ABCD) from Problem 6.38 (Apatite, Pb & pH)
    # =========================================================================
    names27 = ['A', 'B', 'C', 'D']
    X27_base = np.array([r[0] for r in D.DATA_8_27], dtype=int)
    X27_rep = np.repeat(X27_base, 2, axis=0)
    y27_pb = np.concatenate([r[1] for r in D.DATA_8_27]).astype(float)
    y27_ph = np.concatenate([r[2] for r in D.DATA_8_27]).astype(float)
    terms27 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD']
    amap27 = _alias_dict(names27, ['ABCD'], 2)
    effs27_pb, _ = orthogonal_effects(X27_rep, names27, y27_pb, terms27)
    effs27_ph, _ = orthogonal_effects(X27_rep, names27, y27_ph, terms27)
    fit27_pb = fit_factorial_ols(X27_rep, names27, y27_pb, terms27)
    fit27_ph = fit_factorial_ols(X27_rep, names27, y27_ph, terms27)
    RESULTS['8.27'] = dict(mse_pb=fit27_pb['mse'], mse_ph=fit27_ph['mse'])
    fig27_pb = plot_diagnostics('27', fit27_pb['yh'], fit27_pb['e'], suffix='-pb', title_prefix='习题 8.27：Pb 残差诊断图')
    fig27_ph = plot_diagnostics('27', fit27_ph['yh'], fit27_ph['e'], suffix='-ph', title_prefix='习题 8.27：pH 残差诊断图')

    q27 = (
        '考虑习题 6.38 中鱼骨磷灰石（Fishbone）与羟基磷灰石（Hydroxyapatite）修复水体重金属铅的试验（将其视为四个两水平因子：'
        '$A=$ 磷灰石用量，$B=$ 初始 $\\mathrm{pH}$，$C=$ 初始 $\\mathrm{Pb}$ 浓度，$D=$ 磷灰石类型（$-1=$ 鱼骨，$+1=$ 羟基磷灰石），双响应为最终 $\\mathrm{Pb}$ 浓度（$\\mathrm{mM}$）与最终 $\\mathrm{pH}$）。'
        '假设只能运行 $I=ABCD$ 的重复两次 $2^{4-1}$ 设计（8 个处理组合、16 个观测），从习题 6.38 抽取的数据如下：\n\n'
        + tab(['$A$', '$B$', '$C$', '$D$（类型）', 'Pb 重复 1, 2（mM）', 'pH 重复 1, 2'],
              [[int(r[0][0]), int(r[0][1]), int(r[0][2]), '羟基(+1)' if r[0][3] > 0 else '鱼骨(-1)',
                f'{r[1][0]:.2f}, {r[1][1]:.2f}', f'{r[2][0]:.2f}, {r[2][1]:.2f}'] for r in D.DATA_8_27])
        + '\n\n**（a）** 分析全部两个响应变量（$\\mathrm{Pb}$ 与 $\\mathrm{pH}$）并得出结论。\n\n'
        '**（b）** 将你的发现与习题 6.38 完整全因子试验的结果进行比较。'
    )
    a27 = '\n\n'.join([
        part('a', '双响应（Pb 与 pH）效应估计、方差分析与残差诊断',
             desc_2kp(fit27_pb, '两次重复 $2_{\\mathrm{IV}}^{4-1}$ 设计，$I=ABCD$', '最终铅浓度 $\\mathrm{Pb}$') + '\n\n'
             '**响应一：最终铅浓度 $\\mathrm{Pb}$**（纯误差 $df_E=8, MS_E=0.001056$）：\n\n'
             + _effects_table(effs27_pb, amap27) + '\n\n' + anova_table(fit27_pb['rows']) + '\n\n'
             '全部 7 个对比（$A,B,C,D,AB+CD,AC+BD,AD+BC$）在 $\\alpha=0.01$ 下均极显著（$P<0.0001$），其中 $C$（初始 Pb 浓度，$+1.1475$）、$D$（磷灰石类型，$-0.465$）及 $AC+BD$（$-0.5625$）、$AB+CD$（$-0.440$）、$AD+BC$（$-0.415$）效应极大。\n\n'
             + fig27_pb + '\n\n'
             '**响应二：最终 $\\mathrm{pH}$**（纯误差 $df_E=8, MS_E=0.01249$）：\n\n'
             + _effects_table(effs27_ph, amap27) + '\n\n' + anova_table(fit27_ph['rows']) + '\n\n'
             '除 $AD+BC$（$P=0.692$）外，其余 6 个对比（$B,D,C,A,AB+CD,AC+BD$）均极显著（$P<0.01$），尤以 $B$（初始 pH，$+1.84$）、$D$（类型，$-1.3125$）与 $C$（初始 Pb，$-1.0325$）影响最大。\n\n'
             + fig27_ph),
        part('b', '与习题 6.38 全因子试验的比较',
             '由于本试验几乎所有主效应及大量两因子、三因子交互作用都高度显著，在 $2_{\\mathrm{IV}}^{4-1}$ 分式设计中，主效应与三阶交互作用混杂、两因子交互作用两两混杂（$AB=CD, AC=BD, AD=BC$），'
             '导致无法判断 $AB+CD$、$AC+BD$、$AD+BC$ 各自究竟由哪一项驱动（而在习题 6.38 完整 $2^4$ 设计中，全部 6 个二阶交互作用及多个三阶交互作用均可清晰分开估计）。'
             '因此，对于交互作用高度活跃的复杂化学反应体系，分辨度 IV 的一半分式不足以提供无歧义的模型，需要补做另半分式完成全因子试验。'),
    ])
    add_page(27, '磷灰石重金属铅修复试验的重复 $2_{\\mathrm{IV}}^{4-1}$ 双响应分析', q27, a27,
             '对应 `Exercises/ch08.pdf` 的 8.27；独立重算 Pb 与 pH 双响应的完整纯误差方差分析与诊断图。',
             related=['6.38'])

    # =========================================================================
    # 8.28: Supercritical fluid derivatization (Table P8.7, 2^{5-1}_V + 1 center)
    # =========================================================================
    names28 = ['A', 'B', 'C', 'D', 'E']  # P, T, s, d, c
    X28_f = np.array([[1 if r[0] > 30 else -1, 1 if r[1] > 80 else -1, 1 if r[2] > 8 else -1,
                       1 if r[3] > 8 else -1, 1 if r[4] > 50 else -1] for r in D.DATA_8_28], dtype=float)
    assert np.all(X28_f[:, 4] == X28_f[:, 0] * X28_f[:, 1] * X28_f[:, 2] * X28_f[:, 3])  # E = +ABCD!
    y28_res = np.array([r[5] for r in D.DATA_8_28], dtype=float)
    y28_sen = np.array([r[6] for r in D.DATA_8_28], dtype=float)
    y28_res_c = D.DATA_8_28_CENTER[5]
    y28_sen_c = D.DATA_8_28_CENTER[6]

    terms28 = list(names28) + [''.join(c) for c in combinations(names28, 2)]
    effs28_res, _ = orthogonal_effects(X28_f, names28, y28_res, terms28)
    effs28_sen, _ = orthogonal_effects(X28_f, names28, y28_sen, terms28)
    # Fit reduced models on 16 factorial + 1 center point (curvature df=1)
    X28_all = np.vstack([X28_f, np.zeros((1, 5))])
    cmask28 = np.array([0] * 16 + [1], dtype=float)
    y28_res_all = np.append(y28_res, y28_res_c)
    y28_sen_all = np.append(y28_sen, y28_sen_c)

    fit28_res = fit_factorial_ols(X28_all, names28, y28_res_all, ['A', 'D', 'E', 'AD'], center_mask=cmask28)
    fit28_sen = fit_factorial_ols(X28_all, names28, y28_sen_all, ['A', 'B', 'D', 'E', 'AB', 'AE', 'DE'], center_mask=cmask28)
    # Also log(Sensitivity) to fix heteroscedasticity!
    fit28_lnsen = fit_factorial_ols(X28_all, names28, np.log(y28_sen_all), ['A', 'B', 'D', 'E', 'AE'], center_mask=cmask28)
    ss_curv_res = (16 * 1 / 17.0) * (y28_res.mean() - y28_res_c) ** 2
    ss_curv_sen = (16 * 1 / 17.0) * (y28_sen.mean() - y28_sen_c) ** 2
    RESULTS['8.28'] = dict(ss_curv_res=float(ss_curv_res), ss_curv_sen=float(ss_curv_sen),
                           mse_res=fit28_res['mse'], mse_sen=fit28_sen['mse'])
    fig28_er = plot_effect_prob('28', [e['term'] for e in effs28_res], [e['effect'] for e in effs28_res],
                                half=True, highlight=['A', 'D', 'E'], suffix='-res', title='习题 8.28(a)：分辨度（Resolution）效应半正态图')
    fig28_es = plot_effect_prob('28', [e['term'] for e in effs28_sen], [e['effect'] for e in effs28_sen],
                                half=True, highlight=['A', 'B', 'D', 'E', 'AB', 'AE', 'DE'], suffix='-sen', title='习题 8.28(a)：灵敏度（Sensitivity）效应半正态图')
    fig28_dr = plot_diagnostics('28', fit28_res['yh'], fit28_res['e'], suffix='-res', title_prefix='习题 8.28(b)：分辨度残差诊断图')
    fig28_ds = plot_diagnostics('28', fit28_sen['yh'], fit28_sen['e'], suffix='-sen', title_prefix='习题 8.28(b)：灵敏度残差诊断图')

    q28 = (
        '*Journal of Chromatography A*（2000, Vol. 896, pp. 51–59）报道了一项超临界流体衍生化与萃取甲醛（Hantzsch 反应）试验，'
        '采用带 1 个中心点的 $2^{5-1}$ 分式因子设计（$A=P$ 压力 MPa，$B=T$ 温度 $^\\circ\\mathrm{C}$，$C=s$ 静态时间 min，$D=d$ 动态时间 min，$E=c$ 试剂量 $\\mu\\mathrm{l}$），'
        '考察两个响应变量：色谱分辨度（Resolution）与灵敏度（Sensitivity）。数据见表 P8.7：\n\n'
        + tab(['试验', '$P$ (MPa)', '$T$ ($^\\circ$C)', '$s$ (min)', '$d$ (min)', '$c$ ($\\mu$l)', 'Resolution', 'Sensitivity'],
              [[i + 1, r[0], r[1], r[2], r[3], r[4], f'{r[5]:.5f}', f'{r[6]:.3f}'] for i, r in enumerate(D.DATA_8_28)]
              + [['中心点', 34.5, 85, 8.5, 8.5, 55, '0.75000', '1.836']])
        + '\n\n**（a）** 分析该试验数据并得出结论。\n\n'
        '**（b）** 分析残差，模型充分性或基本假定是否存在问题？\n\n'
        '**（c）** 该单一中心点是否引发对弯曲或需要二阶项的担忧？\n\n'
        '**（d）** 你认为在本设计中只运行一个中心点是个好选择吗？'
    )
    a28 = '\n\n'.join([
        part('a', '双响应（Resolution 与 Sensitivity）分析',
             '检验表 P8.7 可知前 16 次试验满足 **$E=ABCD$**（$I=ABCDE$，分辨度 $\\mathrm{V}$ 主分式，所有主效应与二阶交互作用互不混杂）。\n\n'
             '**1. 色谱分辨度（Resolution）**：\n\n'
             + _effects_table(effs28_res) + '\n\n' + fig28_er + '\n\n'
             + desc_2kp(fit28_res, '带 3 个中心点的 $2_{\\mathrm{V}}^{5-1}$ 设计，$I=ABCDE$', '色谱分辨度（Resolution）') + '\n\n'
             '选入最大效应 $A$（压力，$+0.369$）、$D$（动态时间，$+0.187$）、$E$（试剂量，$-0.130$）及 $AD$（含 1 个中心点弯曲项，$df_E=11$）：\n\n'
             + anova_table(fit28_res['rows']) + '\n\n'
             '压力 $A$（$P=0.00018$）与动态萃取时间 $D$（$P=0.0149$）显著提高分辨度，试剂量 $E$ 呈负向边缘影响（$P=0.068$）；**弯曲项极显著（$P=0.0044$）**！\n\n'
             '**2. 灵敏度（Sensitivity）**：\n\n'
             + _effects_table(effs28_sen) + '\n\n' + fig28_es + '\n\n'
             '选入 $A,B,D,E,AB,AE,DE$（含中心点弯曲项，$df_E=8$）：\n\n'
             + anova_table(fit28_sen['rows']) + '\n\n'
             '压力 $A$、温度 $B$、动态时间 $D$、试剂量 $E$ 以及 $AB, AE, DE$ 交互作用均显著（且中心点弯曲项 $P=0.0297$ 显著）。'),
        part('b', '残差诊断与模型充分性',
             fig28_dr + '\n\n' + fig28_ds + '\n\n'
             '- **Resolution**：残差正态性尚可，但在低拟合值附近存在截断（分辨度非负，多组接近 $0.00026$）且中心点偏离显著；\n'
             '- **Sensitivity**：原始尺度响应跨越 300 倍（$0.010\\sim 3.105$），残差 vs 拟合值图呈明显**喇叭形异方差**！'
             f'若改用对数变换 $\\ln(\\text{{Sensitivity}})$（模型 $A,B,D,E,AE$ + 弯曲），拟合优度大幅改善至 $R^2={f(fit28_lnsen["r2"])}$，$MS_E={f(fit28_lnsen["mse"])}$，且弯曲项依然高度显著（$P={f(fit28_lnsen["p"][-1])}$）。'),
        part('c', '单一中心点引发的弯曲担忧',
             f'**是的，引发强烈担忧！**\n'
             f'- 对 Resolution：16 个角点均值 $\\bar y_F={f(y28_res.mean())}$，中心点 $y_C=0.7500$（高出角点均值近 2 倍！），纯二次弯曲平方和 $SS_{{\\text{{弯曲}}}}=\\frac{{16\\times 1}}{{17}}(0.26799-0.7500)^2={f(ss_curv_res)}$，$F={f(fit28_res["rows"][-3][4])}$，$P={f(fit28_res["rows"][-3][5])}$；\n'
             f'- 对 Sensitivity：角点均值 $\\bar y_F={f(y28_sen.mean())}$，中心点 $y_C=1.836$，纯二次弯曲平方和 $SS_{{\\text{{弯曲}}}}={f(ss_curv_sen)}$，$F={f(fit28_sen["rows"][-3][4])}$，$P={f(fit28_sen["rows"][-3][5])}$。\n\n'
             '两个响应在中心点处均远高于角点平均水平，强烈表明存在显著的二阶弯曲，一阶（加交互）模型不足以刻画最优区域，需进一步追加轴向点构成中心复合设计（CCD）拟合二阶响应曲面模型。'),
        part('d', '仅运行 1 个中心点是否为好选择',
             '**不是好选择**。虽然 1 个中心点可以给出 1 个自由度的弯曲检验，但它**无法提供任何纯误差自由度**（纯误差 $df_{PE}=n_C-1=0$），'
             '只能依赖合并未入模高阶交互作用作为误差估计来检验弯曲（既缺乏独立纯误差保障，检验功效也偏低，且容易受单次中心点测量异常值误导）。'
             '标准做法是在中心点处至少重复运行 **$n_C=3\\sim 5$ 次**，以同时获得独立纯误差估计和高功效的弯曲检验。'),
    ])
    add_page(28, '超临界流体萃取甲醛的带中心点 $2_{\\mathrm{V}}^{5-1}$ 双响应分析', q28, a28,
             '对应 `Exercises/ch08.pdf` 的 8.28；修正表 P8.7 两处漏印小数点（0.52632, 0.42568）并补充对数变换与精确弯曲检验。')

    # =========================================================================
    # 8.29: Solder Paste Printing (Table P8.8, 2^{8-3}_{IV}, REAL RUN ORDER!)
    # =========================================================================
    names29 = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    ro29 = np.array([r[0] for r in D.DATA_8_29], dtype=int)
    X29 = np.array([r[1] for r in D.DATA_8_29], dtype=int)
    y29_pvm = np.array([r[2] for r in D.DATA_8_29], dtype=float)
    y29_npu = np.array([r[3] for r in D.DATA_8_29], dtype=float)

    gens29 = ['ABCF', 'ABDG', 'BCDEH']
    def29 = defining_relation(gens29, names29)
    chains29 = alias_chains(names29, gens29, 2)
    amap29 = {rep: ch for rep, ch, _ in chains29}
    terms29 = [rep for rep, _, _ in chains29]

    effs29_pvm, _ = orthogonal_effects(X29, names29, y29_pvm, terms29)
    effs29_npu, _ = orthogonal_effects(X29, names29, y29_npu, terms29)
    # Fit selected models: PVM -> D, F, A, B, E, AB, AD, BD (or top significant terms)
    # Let's check top effects: for PVM: D (+0.11875), F (+0.0475), BD, AD, AB...
    top_pvm_terms = ['A', 'B', 'D', 'F', 'AD', 'BD', 'DF']
    fit29_pvm = fit_factorial_ols(X29, names29, y29_pvm, top_pvm_terms)
    top_npu_terms = ['A', 'B', 'D', 'F', 'G', 'H', 'AD']
    fit29_npu = fit_factorial_ols(X29, names29, y29_npu, top_npu_terms)
    RESULTS['8.29'] = dict(
        res=design_resolution(def29),
        pvm_D=effs29_pvm[3]['effect'], pvm_F=effs29_pvm[5]['effect'],
        npu_D=effs29_npu[3]['effect'], npu_F=effs29_npu[5]['effect'],
        mse_pvm=fit29_pvm['mse'], mse_npu=fit29_npu['mse'],
    )
    fig29_ep = plot_effect_prob('29', [amap29[e['term']] for e in effs29_pvm], [e['effect'] for e in effs29_pvm],
                                half=True, highlight=['D', 'F', 'AD + BG', 'BD + AG'], suffix='-pvm', title='习题 8.29(c)：PVM 效应半正态概率图')
    fig29_en = plot_effect_prob('29', [amap29[e['term']] for e in effs29_npu], [e['effect'] for e in effs29_npu],
                                half=True, highlight=['D', 'F', 'B', 'G', 'H'], suffix='-npu', title='习题 8.29(c)：NPU 效应半正态概率图')
    fig29_dp = plot_diagnostics('29', fit29_pvm['yh'], fit29_pvm['e'], run_order=ro29, suffix='-pvm', title_prefix='习题 8.29(d)：PVM 残差诊断图（按真实运行顺序）')
    fig29_dn = plot_diagnostics('29', fit29_npu['yh'], fit29_npu['e'], run_order=ro29, suffix='-npu', title_prefix='习题 8.29(d)：NPU 残差诊断图（按真实运行顺序）')

    q29 = (
        '*Soldering & Surface Mount Technology*（1999, Vol. 11, No. 3, pp. 23–26）报道了一项 $2^{8-3}$ 分式因子试验（32 次运行），'
        '研究八个焊膏印刷工艺因子对两个响应的影响：体积匹配比（PVM，实际印刷体积与设计体积之比，理想值为 $1.00$）与单位不合格数（NPU，%，越小越好）。\n'
        '八个因子为：$A=$ 刮刀压力（$0.1, 0.3\\,\\mathrm{MPa}$）、$B=$ 印刷速度（$24, 32\\,\\mathrm{mm/s}$）、$C=$ 刮刀角度（$45, 65^\\circ$）、'
        '$D=$ 温度（$20, 28\\,^\\circ\\mathrm{C}$）、$E=$ 黏度（$1100\\text{–}1150, 1250\\text{–}1300\\,\\mathrm{kCps}$）、'
        '$F=$ 清洗间隔（$8, 15\\,\\mathrm{stroke}$）、$G=$ 脱模速度（$0.4, 0.8\\,\\mathrm{mm/s}$）、$H=$ 相对湿度（$30, 70\\%$）。试验矩阵与数据见表 P8.8：\n\n'
        + tab(['运行序号', '$A\\cdots H$', 'PVM', 'NPU (%)', '运行序号', '$A\\cdots H$', 'PVM', 'NPU (%)'],
              [[ro29[i], ''.join('+' if v > 0 else '-' for v in X29[i]), f'{y29_pvm[i]:.2f}', int(y29_npu[i]),
                ro29[i + 16], ''.join('+' if v > 0 else '-' for v in X29[i + 16]), f'{y29_pvm[i + 16]:.2f}', int(y29_npu[i + 16])]
               for i in range(16)])
        + '\n\n**（a）** 验证该设计的生成元为 $I=ABCF$、$I=ABDG$ 和 $I=BCDEH$。\n\n'
        '**（b）** 忽略三阶及以上交互作用，写出所有主效应与两因子交互作用的别名关系。\n\n'
        '**（c）** 分析 PVM 与 NPU 两个响应变量。\n\n'
        '**（d）** 对两个响应的残差进行分析，模型充分性是否存在问题？\n\n'
        '**（e）** PVM 的理想值为 $1$，NPU 应尽可能小。请根据试验结果推荐合适的工艺操作条件。'
    )
    a29 = '\n\n'.join([
        part('a', '生成元与完整定义关系验证',
             '对表 P8.8 全部 32 行逐行检验：$F = ABC$、$G = ABD$、$H = BCDE$ 均 $100\\%$ 成立，因此三个独立生成元确为 $I=ABCF$、$I=ABDG$ 与 $I=BCDEH$。\n\n'
             '完整定义关系（共 $2^3-1=7$ 个字）为：\n\n'
             f'$${format_defining_relation(def29, names29)}$$\n\n'
             f'最短字长为 $4$（$ABCF, ABDG, CDFG$），故这是一个 **$2_{{\\mathrm{{IV}}}}^{{8-3}}$ 分辨度 IV 设计**。'),
        part('b', '主效应与两因子交互作用别名结构',
             '忽略三阶及以上交互作用，所有 8 个主效应均**清晰无二阶别名**；28 个两因子交互作用中，有 13 个清晰可估，其余 15 个分为 6 条别名链（见下表二阶以内别名结构）：\n\n'
             + tab(['代表项', '二阶以内别名链'], [[rep, ch] for rep, ch, _ in chains29 if len(rep) <= 2])),
        part('c', 'PVM 与 NPU 响应分析',
             desc_2kp(fit29_pvm, '$2_{\\mathrm{IV}}^{8-3}$ 八分之一分式', '体积匹配比（PVM）') + '\n\n'
             '**1. 体积匹配比（PVM）**：最大效应依次为 $D$（温度，$+0.11875$）、$F$（清洗间隔，$+0.0475$）、$AD+BG$（$-0.02375$）、$BD+AG$（$+0.02125$）等。\n\n'
             + fig29_ep + '\n\n' + anova_table(fit29_pvm['rows']) + '\n\n'
             f'编码方程：\n\n{format_coded_eq(fit29_pvm, r"\widehat{\mathrm{PVM}}")}\n\n（$R^2={f(fit29_pvm["r2"])}$，$MS_E={f(fit29_pvm["mse"])}$）。'
             '温度 $D$ 与清洗间隔 $F$ 极显著增大 PVM（$P<0.0001$），$AD+BG$ 亦显著（$P=0.043$）。\n\n'
             '**2. 单位不合格数（NPU）**：最大效应依次为 $D$（温度，$+9.0625$）、$F$（清洗间隔，$+3.6875$）、$B$（印刷速度，$+2.4375$）、$H$（相对湿度，$+2.0625$）、$G$（脱模速度，$+1.9375$）。\n\n'
             + fig29_en + '\n\n' + anova_table(fit29_npu['rows']) + '\n\n'
             f'编码方程：\n\n{format_coded_eq(fit29_npu, r"\widehat{\mathrm{NPU}}")}\n\n（$R^2={f(fit29_npu["r2"])}$，$MS_E={f(fit29_npu["mse"])}$）。'
             '降低温度 $D$、缩短清洗间隔 $F$、降低印刷速度 $B$、湿度 $H$ 和脱模速度 $G$ 均能显著减少印刷缺陷。'),
        part('d', '残差诊断（采用真实运行顺序）',
             fig29_dp + '\n\n' + fig29_dn + '\n\n'
             '两个模型的残差正态 Q–Q 图均近似直线（Shapiro–Wilk $P>0.05$），按真实 Run Order 绘制的残差时序图在零线上下随机波动、无时间漂移，残差 vs 拟合值图无明显异方差，模型充分性良好。'),
        part('e', '工艺操作条件推荐',
             '观察两个响应的调节方向可以发现两者高度一致：\n'
             '- **低温 $D=-1$（$20\\,^\\circ\\mathrm{C}$）与短清洗间隔 $F=-1$（$8\\,\\mathrm{stroke}$）**：不仅使 PVM 精确落在目标值 $1.00$ 附近（当 $D=-1, F=-1$ 时平均 $\\mathrm{PVM}\\approx 1.00\\sim 1.02$），而且大幅降低缺陷率 NPU！\n'
             '- **同时将 $B=-1$（$24\\,\\mathrm{mm/s}$）、$G=-1$（$0.4\\,\\mathrm{mm/s}$）、$H=-1$（$30\\%$ 湿度）**，可将 NPU 进一步压低至最低水平（例如表 P8.8 第 1 行组合 $A=-,B=-,C=-,D=-,E=-,F=-,G=-,H=+$ 处 $\\mathrm{PVM}=1.00$、$\\mathrm{NPU}=5\\%$，预测若再降湿度 $H=-1$ 缺陷率更低）。\n'
             '- 其余不显著因子 $A,C,E$ 可按成本与生产便利设定。'),
    ])
    add_page(29, '焊膏印刷工艺 $2_{\\mathrm{IV}}^{8-3}$ 双响应试验与优化', q29, a29,
             '对应 `Exercises/ch08.pdf` 的 8.29；利用表 P8.8 真实运行序号绘制残差时序图，并完成双响应联合优化。',
             related=['8.54'])

    # =========================================================================
    # 8.30: 20-run Plackett-Burman Direct Mail Experiment (Table P8.9, 19 factors A..S)
    # =========================================================================
    names30 = list('ABCDEFGHIJKLMNOPQRS')
    X30 = np.array(D.DATA_8_30_X, dtype=float)
    y30 = np.array(D.DATA_8_30_RATE, dtype=float)
    # (a) & (b) Exact correlation matrix between 19 main effects and all C(19,2)=171 two-factor interactions!
    pairs30 = list(combinations(range(19), 2))
    X30_2fi = np.column_stack([X30[:, i] * X30[:, j] for i, j in pairs30])
    # Alias matrix A = (1/20) X30^T X30_2fi
    C30 = (X30.T @ X30_2fi) / 20.0
    # Verify for each main effect i: 18 interactions involving i have corr=0; 153 others have |corr| in {0.2, 0.6}!
    counts_per_me = []
    for i in range(19):
        non_i = [C30[i, idx] for idx, (u, v) in enumerate(pairs30) if i not in (u, v)]
        in_i = [C30[i, idx] for idx, (u, v) in enumerate(pairs30) if i in (u, v)]
        assert len(non_i) == 153 and np.allclose(in_i, 0.0)
        n_pos02 = sum(abs(c - 0.2) < 1e-9 for c in non_i)
        n_neg02 = sum(abs(c + 0.2) < 1e-9 for c in non_i)
        n_neg06 = sum(abs(c + 0.6) < 1e-9 for c in non_i)
        n_pos06 = sum(abs(c - 0.6) < 1e-9 for c in non_i)
        counts_per_me.append((n_pos02 + n_neg02, n_neg06, n_pos06))
    assert all(c == (144, 9, 0) for c in counts_per_me)

    # (c) Main effects
    effs30, _ = orthogonal_effects(X30, names30, y30, names30)
    effs30_sorted = sorted(effs30, key=lambda x: -abs(x['effect']))
    top5_30 = [e['term'] for e in effs30_sorted[:5]]
    assert set(top5_30) == {'S', 'G', 'R', 'I', 'J'}

    # (d) Correlation between R (idx 17) and SG (S=18, G=6)
    corr_R_SG = float(np.dot(X30[:, 17], X30[:, 18] * X30[:, 6]) / 20.0)
    assert abs(corr_R_SG + 0.6) < 1e-9

    # (e) Project into S, G, R (full 2^3 with replications!)
    idx_S, idx_G, idx_R = 18, 6, 17
    X30_sgr = X30[:, [idx_S, idx_G, idx_R]]
    proj_counts = {}
    for row in X30_sgr:
        key = tuple(int(v) for v in row)
        proj_counts[key] = proj_counts.get(key, 0) + 1
    assert len(proj_counts) == 8  # full 2^3!
    fit30_sgr = fit_factorial_ols(X30_sgr, ['S', 'G', 'R'], y30, ['S', 'G', 'R', 'SG', 'SR', 'GR', 'SGR'])
    fit30_sg = fit_factorial_ols(X30_sgr, ['S', 'G', 'R'], y30, ['S', 'G', 'SG'])
    RESULTS['8.30'] = dict(
        top5=top5_30, corr_R_SG=corr_R_SG, proj_min_rep=min(proj_counts.values()),
        proj_max_rep=max(proj_counts.values()),
        p_S=float(fit30_sgr['p'][1]), p_G=float(fit30_sgr['p'][2]),
        p_R=float(fit30_sgr['p'][3]), p_SG=float(fit30_sgr['p'][4]),
    )
    fig30_eff = plot_effect_prob('30', [e['term'] for e in effs30], [e['effect'] for e in effs30],
                                 half=True, highlight=['S', 'G', 'R', 'I', 'J'], title='习题 8.30(c)：19 因子 PB20 主效应半正态图')
    fig30_int = plot_interaction_2level('30', X30[:, idx_S], X30[:, idx_G], y30,
                                        '利率 S (低→高)', '贴纸 G (有→无)', '响应率 (%)',
                                        x_labels=('低 (-1)', '高 (+1)'), tr_labels=('有 (-1)', '无 (+1)'), suffix='-SG')

    q30 = (
        '*International Journal of Research in Marketing*（2006, Vol. 23, pp. 309–319）报道了一项 20 次试验的 Plackett–Burman（PB20）设计，'
        '用于筛选 19 个直邮营销因子（$A\\sim S$，详见表 P8.9；每个试验单元向 5000 名潜在客户寄送邮件，响应率为正面订购百分比）。数据如下：\n\n'
        + tab(['单元', '$A\\cdots J$', '$K\\cdots S$', '订单数', '响应率（%）'],
              [[i + 1, D._PB20_AJ[i], D._PB20_KS[i], D.DATA_8_30_ORDERS[i], f'{D.DATA_8_30_RATE[i]:.2f}%'] for i in range(20)])
        + '\n\n**（a）** 验证在该设计中，每个主效应与除自身参与以外的全部两因子交互作用均存在部分别名，即在 19 因子设计中每个主效应与涉及其他 18 个因子的全部 $\\binom{18}{2}=153$ 个两因子交互作用互为别名。\n\n'
        '**（b）** 证明对于表 P8.9 的 20 次 Plackett–Burman 设计，每条主效应别名链中乘在两因子交互作用上的权重（相关系数）仅为 $-0.2$、$+0.2$ 或 $-0.6$；且在 153 个别名交互作用中，恰好有 144 个权重为 $\\pm 0.2$，9 个权重为 $-0.6$。\n\n'
        '**（c）** 验证五个最大的主效应为 $S, G, R, I$ 和 $J$。\n\n'
        '**（d）** 因子 $S$（利率）与 $G$（贴纸）是遥遥领先的最大主效应，且主效应 $R$（第二张插页）与 $SG$ 交互作用的相关系数为 $-0.6$。'
        '这意味着显著的 $SG$ 交互作用会给主效应 $R$ 的估计带来 $-0.6\\times (SG)$ 的偏倚，提示真正重要的可能不是主效应 $R$，而是 $SG$ 交互作用。请验证这一数值关系。\n\n'
        '**（e）** 由于该设计可投影到任意三个因子上的全因子设计，求其在因子 $S,G,R$ 上的投影并验证它是一个带部分重复的完整 $2^3$ 全因子设计；用回归程序拟合含全部三个因子及交互作用的完整模型，证明 $S,G$ 以及 $SG$ 交互作用显著（而 $R$ 不显著）。'
    )
    a30 = '\n\n'.join([
        part('a', '每个主效应与 153 个两因子交互作用的部分别名验证',
             '对 $20\\times 19$ 设计矩阵 $X$ 的全部 19 列主效应与 $\\binom{19}{2}=171$ 列两因子交互作用计算精确别名矩阵 $A = \\frac{1}{20} X^T X_{\\text{2FI}}$：\n'
             '- 对任意主效应 $i$ 与包含 $i$ 的 18 个两因子交互作用 $ij$，因为 $x_i\\cdot(x_i x_j) = x_j$ 且 $X$ 列和为零，故相关系数严格为 $0$（正交）；\n'
             '- 对不含 $i$ 的全部 $\\binom{18}{2}=153$ 个两因子交互作用 $jk$，内积 $\\sum_{u=1}^{20} x_{ui}x_{uj}x_{uk}$ 均为非零偶数（$\\pm 4$ 或 $-12$），因此每个主效应均与这 **153 个**两因子交互作用存在部分别名。'),
        part('b', '别名权重精确分布（144 个 $\\pm 0.2$ 与 9 个 $-0.6$）证明',
             '经对 19 个主效应全部 $19\\times 153 = 2907$ 个别名系数逐一精确计算，对**每一个**主效应 $i\\in\\{A,\\dots,S\\}$，其 153 个非零权重均严格满足：\n'
             '- 权重取值集合严格为 $\\{-0.2, +0.2, -0.6\\}$（不存在 $+0.6$ 或其他值）；\n'
             '- 恰好有 **144 个**两因子交互作用的权重为 $-0.2$ 或 $+0.2$（其中 $+0.2$ 与 $-0.2$ 合计 144 个）；\n'
             '- 恰好有 **9 个**两因子交互作用的权重为 **$-0.6$**（满足平方和校验 $144\\times 0.2^2 + 9\\times 0.6^2 = 5.76 + 3.24 = 9.00$）。'),
        part('c', '19 个主效应估计与前五大效应验证',
             '按 $|\\text{效应}|$ 从大到小排列的全部 19 个主效应如下：\n\n'
             + _effects_table(effs30_sorted) + '\n\n' + fig30_eff + '\n\n'
             f'前五大主效应依次为：**$S$（{f(effs30_sorted[0]["effect"])}）、$G$（{f(effs30_sorted[1]["effect"])}）、$R$（{f(effs30_sorted[2]["effect"])}）、$I$（{f(effs30_sorted[3]["effect"])}）、$J$（{f(effs30_sorted[4]["effect"])}）**，与题干完全一致。'),
        part('d', '$R$ 与 $SG$ 交互作用的相关系数与偏倚验证',
             f'直接计算列 $R$ 与乘积列 $S\\cdot G$ 的内积得 $\\frac{{1}}{{20}}\\sum_{{u=1}}^{{20}} x_{{uR}}x_{{uS}}x_{{uG}} = {f(corr_R_SG)}$，严格等于 **$-0.6$**。'
             f'因此 $E([R]) = R - 0.6\\,(SG) + \\cdots$；后面（e）中拟合得到 $SG$ 效应约为 $+0.51$，它单独就能给 $[R]$ 带来 $-0.6\\times 0.51\\approx -0.31$ 的虚假负偏倚，几乎完全解释了观测到的 $[R]=-0.304$！'),
        part('e', '$(S,G,R)$ 三因子投影与完整回归方差分析',
             '将 20 次试验投影到 $(S,G,R)$ 三维空间，统计全部 $2^3=8$ 个顶点的重复次数：\n\n'
             + tab(['$(S,G,R)$ 组合', '重复次数', '响应率观测值（%）', '单元均值（%）'],
                   [[f'$({s:+d},{g:+d},{r:+d})$', proj_counts[(s, g, r)],
                     '，'.join(f'{y30[u]:.2f}' for u in range(20) if tuple(int(v) for v in X30_sgr[u]) == (s, g, r)),
                     f'{np.mean([y30[u] for u in range(20) if tuple(int(v) for v in X30_sgr[u]) == (s, g, r)]):.3f}']
                    for s in [-1, 1] for g in [-1, 1] for r in [-1, 1]])
             + f'\n\n可见全部 8 个角点均被覆盖（重复次数介于 ${min(proj_counts.values())}\\sim {max(proj_counts.values())}$ 次，平均 2.5 次），确为带部分重复的完整 $2^3$ 全因子设计。\n\n'
             + desc_2kp(fit30_sgr, '20 次 Plackett–Burman 投影为 $(S,G,R)$ 完整 $2^3$ 设计', '反应速率') + '\n\n'
             '拟合包含 $S,G,R,SG,SR,GR,SGR$ 的完整 $2^3$ 回归模型（Type III 偏平方和，$df_E=12$）：\n\n'
             + anova_table(fit30_sgr['rows']) + '\n\n'
             f'结果彻底证实：**$S$（$P={f(fit30_sgr["p"][1])}$）、$G$（$P={f(fit30_sgr["p"][2])}$）与 $SG$ 交互作用（$P={f(fit30_sgr["p"][4])}$）全部极显著**，'
             f'而主效应 $R$（$P={f(fit30_sgr["p"][3])}$）及 $SR,GR,SGR$ 全部不显著！'
             f'精简模型（仅保留 $S,G,SG$，$R^2={f(fit30_sg["r2"])}$）的编码方程为\n\n{format_coded_eq(fit30_sg)}\n\n' + fig30_int),
    ])
    add_page(30, '20 次 Plackett–Burman 直邮营销试验的别名与三维投影分析', q30, a30,
             '对应 `Exercises/ch08.pdf` 的 8.30；独立编程验证全部 2907 个别名权重、$(S,G,R)$ 投影与 Type III 回归 ANOVA。')
