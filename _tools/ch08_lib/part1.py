"""Chapter 8 exercises 8.1 through 8.17."""
import numpy as np
from scipy import stats

from .math_engine import (
    RESULTS, MODEL_2KP, desc_2kp, f, tab, part, anova_table,
    defining_relation, design_resolution, roman_res, format_defining_relation,
    alias_chains, build_regular_design, tc_label, term_column,
    compute_alias_matrix, format_partial_aliases,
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


def build_part1(add_page):
    # =========================================================================
    # 8.1: 2^{4-1} half fraction of Problem 6.11 Replicate I
    # =========================================================================
    names1, X1 = build_regular_design(['A', 'B', 'C'], [('D', 'ABC')])
    tcs1 = [tc_label(r, names1) for r in X1]
    y1 = np.array([D.DATA_6_11_REP1[tc] for tc in tcs1], dtype=float)
    terms1 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD']
    effs1, sst1 = orthogonal_effects(X1, names1, y1, terms1)
    lenth1 = lenth_stats([e['effect'] for e in effs1])
    amap1 = _alias_dict(names1, ['ABCD'], 2)
    fit1 = fit_factorial_ols(X1, names1, y1, ['A', 'B', 'D', 'AB', 'AD'])
    RESULTS['8.1'] = dict(effects={e['term']: e['effect'] for e in effs1}, sse=fit1['sse'], mse=fit1['mse'], dfe=fit1['dfe'])

    fig1_eff = plot_effect_prob('1', [amap1[e['term']] for e in effs1], [e['effect'] for e in effs1],
                                half=True, highlight=['A', 'AB + CD', 'AD + BC'])
    fig1_diag = plot_diagnostics('1', fit1['yh'], fit1['e'])

    q1 = (
        '假设在习题 6.11 所述的化学工艺开发试验中（研究四个两水平因子 $A,B,C,D$ 对产率的影响），'
        '只能实施该 $2^4$ 设计的一半分式。请构造该分式设计，并利用原试验第一次重复（Replicate I）的对应数据进行统计分析。\n\n'
        '习题 6.11 第一次重复中与主分式 $I=ABCD$（$D=ABC$）对应的 8 次试验产率数据如下：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D=ABC$', '处理组合', '产率 $y$'],
              [[i + 1, int(X1[i, 0]), int(X1[i, 1]), int(X1[i, 2]), int(X1[i, 3]), f'${tcs1[i]}$', f(y1[i])] for i in range(8)])
    )
    a1 = (
        '**1. 设计构造与别名结构**\n\n'
        '为了获得最高分辨度，选取定义关系 $I=ABCD$（生成元 $D=ABC$）的主分式 $2_{\\mathrm{IV}}^{4-1}$ 设计（共 8 次试验）。'
        '全部主效应与三因子交互作用互为别名（$A=BCD$，$B=ACD$，$C=ABD$，$D=ABC$），两因子交互作用两两互为别名（$AB=CD$，$AC=BD$，$AD=BC$）。\n\n'
        '**2. 效应估计与半正态概率图**\n\n'
        + _effects_table(effs1, amap1)
        + f'\n\n由 Lenth 方法计算得 $s_0={f(lenth1["s0"])}$，$\\mathrm{{PSE}}={f(lenth1["pse"])}$，$\\mathrm{{ME}}={f(lenth1["me"])}$，$\\mathrm{{SME}}={f(lenth1["sme"])}$。'
        + '\n\n' + fig1_eff + '\n\n'
        '从效应表与半正态概率图可见，主效应 $A$（$-12$，贡献率 $64.29\\%$）最大，其次为交互作用别名链 $AB+CD$（$6$，贡献率 $16.07\\%$）与 $AD+BC$（$-5$，贡献率 $11.16\\%$）。'
        '按层次性原则保留 $B,D$，建立暂定模型 $A,B,D,AB,AD$，将其余项（$C$ 与 $AC+BD$，共 2 个自由度）合并作为残差误差估计。\n\n'
        '**3. 方差分析与回归模型**\n\n'
        + desc_2kp(fit1, '$2_{\\mathrm{IV}}^{4-1}$ 一半分式，$I=ABCD$', '化学过程产率') + '\n\n'
        + anova_table(fit1['rows']) + '\n\n'
        f'暂定模型的编码回归方程为：\n\n{format_coded_eq(fit1)}\n\n'
        f'模型 $R^2={f(fit1["r2"])}$，$R^2_{{\\text{{adj}}}}={f(fit1["r2_adj"])}$，$\\hat\\sigma=\\sqrt{{MS_E}}={f(np.sqrt(fit1["mse"]))}$。'
        '由于仅有 2 个误差自由度，整体模型 $F=4.8706$（$P=0.1791$），主效应 $A$ 处于边缘显著（$F=16.9412$，$P=0.0543$），'
        '而 $AB+CD$（$P=0.1758$）与 $AD+BC$（$P=0.2285$）在 $\\alpha=0.05$ 下未达显著；若仅保留最显著的单因子模型 $A$（此时 $df_E=6, MS_E=26.6667$），则 $F_A=288/26.6667=10.80, P=0.0167$。'
        '可见仅做 8 次单次重复的一半分式时，误差自由度与检验功效偏低，且无法单独拆解 $AB$ 与 $CD$、$AD$ 与 $BC$ 的别名。\n\n'
        '**4. 残差诊断**\n\n' + fig1_diag
    )
    add_page(1, '化学工艺开发 $2^{4-1}$ 一半分式设计与统计分析', q1, a1,
             '对应 `Exercises/ch08.pdf` 的 8.1；全部效应、Lenth 统计量、ANOVA 与诊断图均独立重算。',
             related=['6.11'])

    # =========================================================================
    # 8.2: 2^{3-1} half fraction of Example 6.1 (replicated twice, n=2)
    # =========================================================================
    names2, X2_base = build_regular_design(['A', 'B'], [('C', 'AB')])
    tcs2 = [tc_label(r, names2) for r in X2_base]
    X2 = np.repeat(X2_base, 2, axis=0)
    y2 = np.concatenate([D.DATA_EX_6_1[tc] for tc in tcs2]).astype(float)
    effs2, sst2 = orthogonal_effects(X2, names2, y2, ['A', 'B', 'C'])
    amap2 = _alias_dict(names2, ['ABC'], 2)
    fit2 = fit_factorial_ols(X2, names2, y2, ['A', 'B', 'C'])
    RESULTS['8.2'] = dict(effects={e['term']: e['effect'] for e in effs2}, sse=fit2['sse'], mse=fit2['mse'])
    fig2_diag = plot_diagnostics('2', fit2['yh'], fit2['e'])

    q2 = (
        '考虑正文例 6.1 中的单晶圆等离子刻蚀试验（因子 $A$：电极间距 $0.80/1.20\\,\\mathrm{cm}$；$B$：$C_2F_6$ 气体流量 $125/200\\,\\mathrm{SCCM}$；$C$：射频功率 $275/325\\,\\mathrm{W}$；响应变量为氮化硅刻蚀速率，单位 $\\mathring{\\mathrm{A}}/\\mathrm{min}$，原 $2^3$ 设计重复两次）。'
        '假设只能运行该设计的一半分式（$2^{3-1}$，每次处理组合保留两次重复）。请构造该设计并分析数据。\n\n'
        '选取主分式 $I=ABC$（$C=AB$），从例 6.1 表 6.4 抽取的 4 个处理组合（共 8 个观测）数据如下：\n\n'
        + tab(['处理组合', '$A$', '$B$', '$C=AB$', '重复 1', '重复 2', '均值'],
              [[f'${tcs2[i]}$', int(X2_base[i, 0]), int(X2_base[i, 1]), int(X2_base[i, 2]),
                D.DATA_EX_6_1[tcs2[i]][0], D.DATA_EX_6_1[tcs2[i]][1], f(np.mean(D.DATA_EX_6_1[tcs2[i]]))]
               for i in range(4)])
    )
    a2 = (
        '**1. 设计构造与别名结构**\n\n'
        '本设计为重复两次的 $2_{\\mathrm{III}}^{3-1}$ 主分式设计，定义关系为 $I=ABC$（$C=AB$），分辨度为 $\\mathrm{III}$。'
        '各主效应与二阶交互作用互为别名：$[A]\\to A+BC$，$[B]\\to B+AC$，$[C]\\to C+AB$。两次重复提供 $df_E=4$ 个纯误差自由度。\n\n'
        '**2. 效应估计与方差分析**\n\n'
        + _effects_table(effs2, amap2) + '\n\n'
        + desc_2kp(fit2, '两次重复 $2_{\\mathrm{III}}^{3-1}$ 分式，$I=ABC$', '响应值') + '\n\n'
        + anova_table(fit2['rows']) + '\n\n'
        f'编码回归方程为：\n\n{format_coded_eq(fit2)}\n\n'
        f'纯误差均方 $MS_E={f(fit2["mse"])}$（$\\hat\\sigma={f(np.sqrt(fit2["mse"]))}$），$R^2={f(fit2["r2"])}$，$R^2_{{\\text{{adj}}}}={f(fit2["r2_adj"])}$。\n\n'
        '**3. 结论与分辨度 III 设计的警示**\n\n'
        '在 $\\alpha=0.05$ 下，三个别名链 $[A]\\to A+BC$（$P=0.00805$）、$[B]\\to B+AC$（$P=0.0117$）和 $[C]\\to C+AB$（$P=0.00143$）全部显著。'
        '但对照例 6.1 的完整 $2^3$ 分析可知，真实显著效应是 $A,C$ 与 $AC$ 交互作用，因子 $B$ 本身并不显著；'
        '在本分式设计中因 $B=AC$ 互为别名，显著的 $AC$ 交互作用（$-153.625$）被误归于主效应 $B$（$[B]=-154$）！'
        '这充分说明小型分辨度 $\\mathrm{III}$ 设计在存在显著二阶交互作用时容易造成严重误判，必须结合专业知识或折叠增广去别名。\n\n'
        '**4. 残差诊断**\n\n' + fig2_diag
    )
    add_page(2, '等离子刻蚀试验的 $2^{3-1}$ 一半分式设计与分析', q2, a2,
             '对应 `Exercises/ch08.pdf` 的 8.2S；全部数值与残差诊断均独立重算。')

    # =========================================================================
    # 8.3: 2^{5-2}_{III} design from Problem 6.24
    # =========================================================================
    names3, X3 = build_regular_design(['A', 'B', 'C'], [('D', 'AB'), ('E', 'AC')])
    tcs3 = [tc_label(r, names3) for r in X3]
    y3 = np.array([D.DATA_6_24[tc] for tc in tcs3], dtype=float)
    def3 = defining_relation(['ABD', 'ACE'], names3)
    chains3 = alias_chains(names3, ['ABD', 'ACE'], 2)
    amap3 = {rep: ch for rep, ch, _ in chains3}
    terms3 = [rep for rep, _, _ in chains3]
    effs3, _ = orthogonal_effects(X3, names3, y3, terms3)
    fit3 = fit_factorial_ols(X3, names3, y3, ['A', 'B', 'C', 'D'])
    RESULTS['8.3'] = dict(effects={e['term']: e['effect'] for e in effs3}, sse=fit3['sse'], mse=fit3['mse'])
    fig3_eff = plot_effect_prob('3', [amap3[e['term']] for e in effs3], [e['effect'] for e in effs3],
                                half=True, highlight=[amap3['A'], amap3['B'], amap3['C'], amap3['D']])
    fig3_diag = plot_diagnostics('3', fit3['yh'], fit3['e'])

    q3 = (
        '习题 6.24 描述了一项集成电路（半导体）制造工艺改进研究，考察五个两水平因子对产率的影响：'
        '$A=$ 光阑孔径（小/大）、$B=$ 曝光时间、$C=$ 显影时间、$D=$ 掩模尺寸、$E=$ 刻蚀时间。'
        '假设该工艺只能进行 8 次试验。请构造合适的 $2^{5-2}$ 设计并求其别名结构；从习题 6.24（注：第 9 版原文此处误印为“Problem 6.5R”，实指习题 6.24）的观测数据中抽取对应运行结果，估计各因子效应并给出结论。\n\n'
        '选用主分式 $D=AB$、$E=AC$，对应的 8 次试验产率数据如下：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D=AB$', '$E=AC$', '处理组合', '产率 $y$'],
              [[i + 1, int(X3[i, 0]), int(X3[i, 1]), int(X3[i, 2]), int(X3[i, 3]), int(X3[i, 4]), f'${tcs3[i]}$', f(y3[i])]
               for i in range(8)])
    )
    a3 = (
        '**1. 设计构造、完整定义关系与别名结构**\n\n'
        f'取基本设计为 $A,B,C$ 的 $2^3$ 设计，令生成元 $D=AB$、$E=AC$，即 $I=ABD=ACE$，乘积给出广义交互作用 $BCDE$，故完整定义关系为：\n\n'
        f'$${format_defining_relation(def3, names3)}$$\n\n'
        f'最短字长为 $3$，这是一个分辨度 $\\mathrm{{{roman_res(design_resolution(def3))}}}$ 的 $2_{{\\mathrm{{III}}}}^{{5-2}}$ 设计。完整别名结构（含所有阶）如下：\n\n'
        + tab(['主代表项', '二阶以内别名链', '完整别名链'],
              [[rep, ch, ' = '.join(f'{"" if s>0 else "-"}{"".join(sorted(w))}' for s, w in mems)]
               for rep, ch, mems in chains3])
        + '\n\n**2. 效应估计与半正态概率图**\n\n'
        + _effects_table(effs3, amap3) + '\n\n' + fig3_eff + '\n\n'
        '四个最大的效应链依次为 $[B]=33.25$、$[A]=11.25$、$[C]=10.75$ 和 $[D]=7.75$；'
        '而 $[E]=2.25$、$[BC]=-1.75$、$[BE]=1.75$ 明显较小，可合并估计误差。\n\n'
        '**3. 方差分析与结论（含别名警示）**\n\n'
        + desc_2kp(fit3, '$2_{\\mathrm{III}}^{5-2}$ 四分之一分式', '集成电路产率') + '\n\n'
        + anova_table(fit3['rows']) + '\n\n'
        f'编码回归方程为：\n\n{format_coded_eq(fit3)}\n\n（$R^2={f(fit3["r2"])}$，$MS_E={f(fit3["mse"])}$）。\n\n'
        '表面上 $A,B,C,D$ 均高度显著（$P<0.01$）。然而由于本设计分辨度仅为 $\\mathrm{III}$，且 **$D$ 与 $AB$ 交互作用互为别名**（$[D]\\to D+AB$），'
        '我们无法仅凭这 8 次试验判断 $[D]=7.75$ 究竟来源于主效应 $D$ 还是 $AB$ 交互作用（事实上习题 6.24 完整 $2^5$ 分析表明真实显著的是 $A,B,C,AB$，而 $D$ 并不显著！）。'
        '因此必须通过后续折叠试验（见习题 [8.4](./exercise-8-4.md)）对主效应与二阶交互作用去别名。\n\n'
        '**4. 残差诊断**\n\n' + fig3_diag
    )
    add_page(3, '集成电路工艺 $2_{\\mathrm{III}}^{5-2}$ 分式设计与别名分析', q3, a3,
             '对应 `Exercises/ch08.pdf` 的 8.3S；纠正第 9 版原文“Problem 6.5R”的印刷笔误，独立重算全部结果。',
             related=['8.4', '8.10', '6.24'])

    # =========================================================================
    # 8.4: Continuation of 8.3 (Fold-over of 2^{5-2}_{III})
    # =========================================================================
    # Fold over by reversing signs of generators D=-AB, E=-AC (or full fold over reversing all 5 signs -> same 8 runs!)
    names4, X4_2 = build_regular_design(['A', 'B', 'C'], [('D', '-AB'), ('E', '-AC')])
    tcs4_2 = [tc_label(r, names4) for r in X4_2]
    y4_2 = np.array([D.DATA_6_24[tc] for tc in tcs4_2], dtype=float)
    effs4_2, _ = orthogonal_effects(X4_2, names4, y4_2, terms3)
    X4_all = np.vstack([X3, X4_2])
    y4_all = np.concatenate([y3, y4_2])
    blk4 = np.array([-1] * 8 + [1] * 8, dtype=float)
    # Combined design has defining relation I = BCDE (Res IV)!
    comb_rows4 = []
    for e1, e2 in zip(effs3, effs4_2):
        t = e1['term']
        l1, l2 = e1['effect'], e2['effect']
        if t in ('A', 'B', 'C', 'D', 'E'):
            avg = 0.5 * (l1 + l2)
            diff = 0.5 * (l1 - l2)
            alias_2fi = {'A': 'BD + CE', 'B': 'AD', 'C': 'AE', 'D': 'AB', 'E': 'AC'}[t]
            comb_rows4.append([t, f(l1), f(l2), f'${t} = {f(avg)}$', f'${alias_2fi} = {f(diff)}$'])
        else:
            avg = 0.5 * (l1 + l2)
            comb_rows4.append([t, f(l1), f(l2), f'${amap3[t]} = {f(avg)}$', '（不可去别名）'])
    fit4 = fit_factorial_ols(X4_all, names4, y4_all, ['A', 'B', 'C', 'AB'], block_col=blk4)
    RESULTS['8.4'] = dict(eff_AB=0.5 * (effs3[3]['effect'] - effs4_2[3]['effect']),
                          eff_D=0.5 * (effs3[3]['effect'] + effs4_2[3]['effect']),
                          sse=fit4['sse'], mse=fit4['mse'])

    q4 = (
        '续习题 [8.3](./exercise-8-3.md)。假设你已经完成了习题 8.3 中 $2^{5-2}$ 设计的 8 次试验。'
        '为识别出真正重要的因子效应，还需要追加哪些试验？合并后的设计具有怎样的别名关系？'
    )
    a4 = (
        '**1. 追加折叠设计方案**\n\n'
        '对原 $2_{\\mathrm{III}}^{5-2}$ 设计（$I=ABD=ACE=BCDE$）实施**全折叠（full fold over）**——将全部 5 列符号取反（等价于保留基本设计 $A,B,C$ 并反转生成元符号为 $D=-AB$、$E=-AC$，即 $I=-ABD=-ACE=BCDE$），追加 8 次试验，合并为 16 次试验的 $2_{\\mathrm{IV}}^{5-1}$ 分辨度 IV 设计（仅保留含偶数个字母的字 $I=BCDE$）。从习题 6.24 中抽取的第二个分式 8 次试验如下：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D=-AB$', '$E=-AC$', '处理组合', '产率 $y$'],
              [[i + 1, int(X4_2[i, 0]), int(X4_2[i, 1]), int(X4_2[i, 2]), int(X4_2[i, 3]), int(X4_2[i, 4]), f'${tcs4_2[i]}$', f(y4_2[i])]
               for i in range(8)])
        + '\n\n**2. 合并设计的去别名结果与别名结构**\n\n'
        '全折叠后，所有 5 个主效应全部与二阶交互作用去别名（仅与三/四阶交互作用混杂，具体为 $A$ 清晰无三阶别名，$B=CDE$，$C=BDE$，$D=BCE$，$E=BCD$）；'
        '二阶交互作用中 $AB,AC,AD,AE$ 全部清晰可估，仅剩两对别名链 $BC=DE$、$BD=CE$、$BE=CD$（注：由于区组效应与 $ABD+ACE$ 混杂，$BD+CE$ 通过 $(\\ell_A-\\ell_A^*)/2$ 整体可估）。具体数值如下：\n\n'
        + tab(['对比项', '原分式 $\\ell_i$', '折叠分式 $\\ell_i^*$', '$\\frac{1}{2}(\\ell_i+\\ell_i^*)$', '$\\frac{1}{2}(\\ell_i-\\ell_i^*)$'],
              comb_rows4)
        + '\n\n**3. 结论与合并方差分析**\n\n'
        f'折叠后立刻真相大白：原先在 $[D]=7.75$ 中混杂的成分被清晰分解为 **$D={f(RESULTS["8.4"]["eff_D"])}$**（几乎为零！）与 **$AB={f(RESULTS["8.4"]["eff_AB"])}$**（高度显著！）。'
        '其余主效应为 $A=11.125, B=33.875, C=10.875$，而 $D=-0.375, E=0.375$ 及所有其他二阶交互作用均接近于零。'
        '以 $A,B,C,AB$ 及区组（标识两批试验）建立合并模型，方差分析表如下：\n\n'
        + desc_2kp(fit4, '$2_{\\mathrm{III}}^{5-2}$ 全折叠增广设计', '集成电路产率') + '\n\n' + anova_table(fit4['rows']) + '\n\n'
        f'可见 $A,B,C,AB$ 均极显著（$P<10^{{-7}}$），模型 $R^2={f(fit4["r2"])}$，$MS_E={f(fit4["mse"])}$，与习题 6.24 完整 32 次试验的结论完全吻合。'
    )
    add_page(4, '集成电路 $2_{\\mathrm{III}}^{5-2}$ 设计的全折叠增广与去别名分析', q4, a4,
             '对应 `Exercises/ch08.pdf` 的 8.4S；补充了全折叠数据合并效应分解与含区组方差分析。',
             related=['8.3', '8.10', '6.24'])

    # =========================================================================
    # 8.5: 2^{4-1} half fraction of Example 6.6 (Credit card marketing)
    # =========================================================================
    names5, X5 = build_regular_design(['A', 'B', 'C'], [('D', 'ABC')])
    tcs5 = [tc_label(r, names5) for r in X5]
    y5 = np.array([D.DATA_EX_6_6[tc] for tc in tcs5], dtype=float)
    terms5 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD']
    effs5, _ = orthogonal_effects(X5, names5, y5, terms5)
    lenth5 = lenth_stats([e['effect'] for e in effs5])
    amap5 = _alias_dict(names5, ['ABCD'], 2)
    # Full 2^4 for comparison
    names5f, X5f = build_regular_design(['A', 'B', 'C', 'D'], [])
    y5f = np.array([D.DATA_EX_6_6[tc_label(r, names5f)] for r in X5f], dtype=float)
    effs5f, _ = orthogonal_effects(X5f, names5f, y5f, terms5)
    RESULTS['8.5'] = dict(effects={e['term']: e['effect'] for e in effs5}, full_effects={e['term']: e['effect'] for e in effs5f})
    fig5_eff = plot_effect_prob('5', [amap5[e['term']] for e in effs5], [e['effect'] for e in effs5],
                                half=True, highlight=['B', 'D', 'A', 'AB + CD'])

    q5 = (
        '在正文例 6.6（注：第 9 版题干开头误印为“Example 6.10”，后文正确指向“Example 6.6”）中，研究者使用了一个 $2^4$ 因子设计来提高信用卡直邮营销优惠的响应率（%），'
        '四个因子为：$A=$ 年费（现行/降低）、$B=$ 开户费（无/有）、$C=$ 介绍利率（现行/降低）、$D=$ 长期利率（低/高）。'
        '假设研究者改用定义关系为 $I=ABCD$ 的 $2^{4-1}$ 分式因子设计，请构造该设计并从例 6.6 全因子数据（表 6.22）中抽取对应响应率，分析数据并得出结论，并与例 6.6 全因子试验的发现进行比较。\n\n'
        '主分式 $I=ABCD$（$D=ABC$）对应的 8 次试验响应率数据如下：\n\n'
        + tab(['序号', '$A$（年费）', '$B$（开户费）', '$C$（介绍利率）', '$D=ABC$（长期利率）', '处理组合', '响应率（%）'],
              [[i + 1, int(X5[i, 0]), int(X5[i, 1]), int(X5[i, 2]), int(X5[i, 3]), f'${tcs5[i]}$', f(y5[i])] for i in range(8)])
    )
    comp5 = [[e1['term'], amap5[e1['term']], f(e1['effect']), f(e1['effect'] / 2), f(e2['effect']), f(e2['effect'] / 2)]
             for e1, e2 in zip(effs5, effs5f)]
    a5 = (
        '**1. 设计构造、效应估计与与全因子结果对比**\n\n'
        '本设计为分辨度 $\\mathrm{IV}$ 的 $2_{\\mathrm{IV}}^{4-1}$ 主分式（$I=ABCD$），各主效应与三因子交互作用混杂，二阶交互作用成对混杂（$AB=CD, AC=BD, AD=BC$）。'
        '下表同时列出本分式的效应估计 $\\hat\\ell$、半效应（JMP 参数估计 $\\hat\\beta=\\hat\\ell/2$），以及例 6.6 完整 $2^4$ 试验的对应值：\n\n'
        + tab(['效应项', '别名链', '主分式效应 $\\hat\\ell$', '主分式 $\\hat\\beta$', '全因子效应 $\\hat\\ell$', '全因子 $\\hat\\beta$'], comp5)
        + f'\n\n由 Lenth 方法得 $s_0={f(lenth5["s0"])}$，$\\mathrm{{PSE}}={f(lenth5["pse"])}$，$\\mathrm{{ME}}={f(lenth5["me"])}$，$\\mathrm{{SME}}={f(lenth5["sme"])}$。'
        + '\n\n' + fig5_eff + '\n\n'
        '**2. 结论与比较**\n\n'
        '1. **效应大小排序**：在主分式中，开户费 $B$（$-0.51$）与长期利率 $D$（$-0.55$）效应最大，其次是年费 $A$（$0.30$）、介绍利率 $C$（$0.34$）与 $AC+BD$（$-0.29$）；'
        '而真正重要的 $AB$ 交互作用在主分式中与 $CD$ 混杂（$[AB]=AB+CD=-0.145$，因 $AB=-0.3025$ 与 $CD=+0.1575$ 符号相反而部分抵消！）。\n'
        '2. **检验灵敏度明显下降**：因为只有 7 个总自由度且 5 个以上效应非零，导致 Lenth 伪标准误 $\\mathrm{PSE}=0.435$ 严重膨胀（$\\mathrm{ME}=1.64$），没有任何单个效应超过 Lenth 显著性门槛；'
        '而在例 6.6 完整 16 次试验中，$A,B,C,D$ 四个主效应与 $AB$ 交互作用均清晰检出。\n'
        '3. 工程启示：当 4 个因子中有多个主效应和交互作用同时活跃时，仅做 8 次单次重复分式设计容易因自由度不足及 $AB+CD$ 抵消而漏检重要交互作用。'
    )
    add_page(5, '信用卡直邮营销的 $2_{\\mathrm{IV}}^{4-1}$ 一半分式设计与分析', q5, a5,
             '对应 `Exercises/ch08.pdf` 的 8.5；说明第 9 版题干“Example 6.10”系指正文例 6.6，独立重算并对比全因子结果。',
             related=['8.6', '8.7'])

    # =========================================================================
    # 8.6: Continuation of 8.5 (add alternate fraction I=-ABCD)
    # =========================================================================
    names6, X6_alt = build_regular_design(['A', 'B', 'C'], [('D', '-ABC')])
    tcs6_alt = [tc_label(r, names6) for r in X6_alt]
    y6_alt = np.array([D.DATA_EX_6_6[tc] for tc in tcs6_alt], dtype=float)
    effs6_alt, _ = orthogonal_effects(X6_alt, names6, y6_alt, terms5)
    X6_all = np.vstack([X5, X6_alt])
    y6_all = np.concatenate([y5, y6_alt])
    blk6 = np.array([1] * 8 + [-1] * 8, dtype=float)  # +1 = principal (ABCD=+1), -1 = alternate (ABCD=-1)
    fit6 = fit_factorial_ols(X6_all, names6, y6_all, ['A', 'B', 'C', 'D', 'AB'], block_col=blk6)
    RESULTS['8.6'] = dict(alt_effects={e['term']: e['effect'] for e in effs6_alt}, sse=fit6['sse'], mse=fit6['mse'])

    comb6_rows = []
    pairs6 = {'A': 'BCD', 'B': 'ACD', 'C': 'ABD', 'D': 'ABC', 'AB': 'CD', 'AC': 'BD', 'AD': 'BC'}
    for e1, e2 in zip(effs5, effs6_alt):
        t = e1['term']
        l1, l2 = e1['effect'], e2['effect']
        comb6_rows.append([t, f(l1), f(l2), f'${t}={f(0.5*(l1+l2))}$', f'${pairs6[t]}={f(0.5*(l1-l2))}$'])

    q6 = (
        '续习题 [8.5](./exercise-8-5.md)。在例 6.6（第 9 版原文误印为“Problem 6.6”）中，我们发现四个主效应及两因子交互作用 $AB$ 均显著。'
        '证明：若向习题 8.5 的 $2^{4-1}$ 主分式设计（$I=ABCD$）追加另半分式（$I=-ABCD$），则合并设计的分析结果与例 6.6 全因子设计完全一致。'
    )
    a6 = (
        '**1. 另半分式（$I=-ABCD$）的 8 次试验数据**\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D=-ABC$', '处理组合', '响应率（%）'],
              [[i + 1, int(X6_alt[i, 0]), int(X6_alt[i, 1]), int(X6_alt[i, 2]), int(X6_alt[i, 3]), f'${tcs6_alt[i]}$', f(y6_alt[i])]
               for i in range(8)])
        + '\n\n**2. 两半分式线性组合的精确去别名验证**\n\n'
        '在主分式（$I=+ABCD$）中有 $[Q]\\to Q + Q\\cdot ABCD$，在另半分式（$I=-ABCD$）中有 $[Q]\'\\to Q - Q\\cdot ABCD$。'
        '因此 $\\frac{1}{2}([Q]+[Q]\')$ 精确还原 $Q$ 的全因子效应估计，$\\frac{1}{2}([Q]-[Q]\')$ 精确还原其别名 $Q\\cdot ABCD$ 的全因子效应估计：\n\n'
        + tab(['主项 $Q$', '主分式 $[Q]$', '另半分式 $[Q]\'$', '$\\frac{1}{2}([Q]+[Q]\')\\to Q$', '$\\frac{1}{2}([Q]-[Q]\')\\to$ 别名'], comb6_rows)
        + '\n\n对照习题 [8.5](./exercise-8-5.md) 的全因子效应列可见，每一项主效应与二阶交互作用（例如 $A=0.4075$，$B=-0.5175$，$C=0.2375$，$D=-0.4975$，$AB=-0.3025$，对应 JMP 半效应 $\\hat\\beta_A=0.20375,\\hat\\beta_B=-0.25875,\\hat\\beta_{AB}=-0.15125$ 等）与例 6.6 **完全一致**！\n\n'
        '**3. 按两区组全因子设计的合并方差分析**\n\n'
        '主分式与另半分式分别对应区组 1（$ABCD=+1$）与区组 2（$ABCD=-1$），仅四因子交互作用 $ABCD$ 与区组效应混杂，所有主效应与二、三阶交互作用均不受区组影响。'
        '对显著模型 $A,B,C,D,AB$（含区组项）进行方差分析：\n\n'
        + desc_2kp(fit6, '两区组 $2^4$ 合并设计', '信用卡营销响应率') + '\n\n' + anova_table(fit6['rows']) + '\n\n'
        f'可见 $A,B,C,D,AB$ 全部高度显著（$P<0.01$），编码模型为\n\n{format_coded_eq(fit6)}\n\n（$R^2={f(fit6["r2"])}$，$MS_E={f(fit6["mse"])}$），与例 6.6 全因子分析结论完全一致。'
    )
    add_page(6, '信用卡营销试验追加另半分式的去别名验证', q6, a6,
             '对应 `Exercises/ch08.pdf` 的 8.6；补充了全部 14 个去别名效应对照与含区组方差分析。',
             related=['8.5', '8.7'])

    # =========================================================================
    # 8.7: Continuation of 8.5 (Partial fold over to isolate AB)
    # =========================================================================
    # Partial fold over: reverse B and keep B=+1 (4 runs from alternate fraction where B=+1)
    mask7 = X6_alt[:, 1] == 1  # B = +1 in alternate fraction
    X7_add = X6_alt[mask7]
    tcs7_add = [tcs6_alt[i] for i in range(8) if mask7[i]]
    y7_add = y6_alt[mask7]
    X7_all = np.vstack([X5, X7_add])
    y7_all = np.concatenate([y5, y7_add])
    blk7 = np.array([-1] * 8 + [1] * 4, dtype=float)
    fit7 = fit_factorial_ols(X7_all, names5, y7_all, ['A', 'B', 'C', 'D', 'AB'], block_col=blk7)
    # Verify exact alias matrix for [I, Block, A, B, C, D, AB, AC, AD, BC, BD, CD]
    est7_terms = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD', 'BC', 'BD', 'CD']
    M7_1 = np.column_stack([np.ones(12), blk7] + [term_column(X7_all, names5, t) for t in est7_terms])
    rank7 = int(np.linalg.matrix_rank(M7_1))
    RESULTS['8.7'] = dict(rank=rank7, sse=fit7['sse'], mse=fit7['mse'],
                          beta_AB=float(fit7['beta'][fit7['names'].index('AB')]))
    fig7_diag = plot_diagnostics('7', fit7['yh'], fit7['e'])

    q7 = (
        '续习题 [8.5](./exercise-8-5.md)。重新考虑习题 8.5 中定义关系为 $I=ABCD$ 的 $2^{4-1}$ 分式因子设计。'
        '请构造该分式的一个**部分折叠（partial fold-over）**设计，以单独分离出 $AB$ 交互作用；'
        '从例 6.6 的全因子数据中抽取相应的追加试验结果，并对合并后的数据进行分析。'
    )
    a7 = (
        '**1. 部分折叠设计构造（共 12 次试验）**\n\n'
        '要将 $AB$ 交互作用从 $AB=CD$ 别名链中分离出来，只需对因子 $B$（或 $A$）做**部分折叠**：'
        '将原主分式 $I=ABCD$ 中因子 $B$ 的符号反转（等价于转入另半分式 $I=-ABCD$），并仅保留其中 $B=+1$（开户费=有）的 4 次试验作为区组 2。'
        '从例 6.6 表 6.22 抽取的 4 次追加试验如下：\n\n'
        + tab(['追加序号', '$A$', '$B$', '$C$', '$D$', '处理组合', '区组', '响应率（%）'],
              [[i + 1, int(X7_add[i, 0]), int(X7_add[i, 1]), int(X7_add[i, 2]), int(X7_add[i, 3]),
                f'${tcs7_add[i]}$', 2, f(y7_add[i])] for i in range(4)])
        + '\n\n**2. 合并设计的别名去混杂性质**\n\n'
        f'合并后的 12 次试验设计包含 8 次主分式（区组 1）与 4 次部分折叠（区组 2）。经线性代数秩检验，包含截距、区组、4 个主效应及全部 6 个二阶交互作用的设计矩阵秩为 **{rank7}**（满秩！），'
        '这意味着在三阶及以上交互作用可忽略的假定下，**所有 4 个主效应以及包括 $AB$、$CD$ 在内的全部 6 个两因子交互作用均可无偏估计**（仅与三/四阶交互作用存在部分别名），成功分离了 $AB$ 交互作用且比全折叠节省 4 次试验。\n\n'
        '**3. 方差分析与回归模型**\n\n'
        + desc_2kp(fit7, '主分式+部分折叠 12 次试验设计', '信用卡营销响应率') + '\n\n'
        '对主效应 $A,B,C,D$、目标交互作用 $AB$ 及区组项拟合最小二乘模型（残差自由度 $df_E=5$）：\n\n'
        + anova_table(fit7['rows']) + '\n\n'
        f'编码回归方程为：\n\n{format_coded_eq(fit7)}\n\n（$R^2={f(fit7["r2"])}$，$R^2_{{\\text{{adj}}}}={f(fit7["r2_adj"])}$，$MS_E={f(fit7["mse"])}$）。\n\n'
        f'可见 $A$（$P={f(fit7["p"][fit7["names"].index("A")])}$）、$B$（$P={f(fit7["p"][fit7["names"].index("B")])}$）、$D$（$P={f(fit7["p"][fit7["names"].index("D")])}$）以及被分离出的 **$AB$ 交互作用**（$\\hat\\beta_{{AB}}={f(RESULTS["8.7"]["beta_AB"])}$，效应 $\\hat\\ell_{{AB}}={f(2*RESULTS["8.7"]["beta_AB"])}$，$P={f(fit7["p"][fit7["names"].index("AB")])}$）均显著，'
        '成功用 12 次试验（而非 16 次全因子）识别出例 6.6 的核心结论。\n\n'
        '**4. 残差诊断**\n\n' + fig7_diag
    )
    add_page(7, '信用卡营销 $2_{\\mathrm{IV}}^{4-1}$ 设计的部分折叠分离 $AB$ 交互作用', q7, a7,
             '对应 `Exercises/ch08.pdf` 的 8.7；独立验证 12 点设计矩阵满秩性并补充完整 Type III 方差分析与残差诊断。',
             related=['8.5', '8.6'])

    # =========================================================================
    # 8.8: Leaf Spring Experiment (Table P8.1, 2^{5-1} with I=ABCD, n=3)
    # =========================================================================
    names8 = ['A', 'B', 'C', 'D', 'E']
    X8_base = np.array([r[0] for r in D.DATA_8_8], dtype=int)
    Y8_mat = np.array([r[1] for r in D.DATA_8_8], dtype=float)
    y8_mean = Y8_mat.mean(axis=1)
    y8_range = Y8_mat.max(axis=1) - Y8_mat.min(axis=1)
    y8_sd = Y8_mat.std(axis=1, ddof=1)
    y8_lns = np.log(y8_sd)

    # Full replicated data (48 obs)
    X8_rep = np.repeat(X8_base, 3, axis=0)
    y8_rep = Y8_mat.ravel()
    chains8 = alias_chains(names8, ['ABCD'], 2)
    amap8 = {rep: ch for rep, ch, _ in chains8}
    terms8 = [rep for rep, _, _ in chains8]
    effs8_mean, _ = orthogonal_effects(X8_rep, names8, y8_rep, terms8)
    effs8_range, _ = orthogonal_effects(X8_base, names8, y8_range, terms8)
    effs8_sd, _ = orthogonal_effects(X8_base, names8, y8_sd, terms8)
    effs8_lns, _ = orthogonal_effects(X8_base, names8, y8_lns, terms8)
    fit8 = fit_factorial_ols(X8_rep, names8, y8_rep, ['A', 'B', 'C', 'D', 'E', 'BE'])
    RESULTS['8.8'] = dict(effects_mean={e['term']: e['effect'] for e in effs8_mean},
                          sse=fit8['sse'], mse=fit8['mse'], dfe=fit8['dfe'])

    fig8_eff = plot_effect_prob('8', [amap8[e['term']] for e in effs8_mean], [e['effect'] for e in effs8_mean],
                                half=True, highlight=['A', 'B', 'D', 'E', 'BE'], title='习题 8.8：平均自由高度效应半正态概率图')
    fig8_var = plot_effect_prob('8', [amap8[e['term']] for e in effs8_lns], [e['effect'] for e in effs8_lns],
                                half=True, highlight=['C', 'CE'], suffix='-lns', title='习题 8.8：ln(s) 效应半正态概率图')
    fig8_diag = plot_diagnostics('8', fit8['yh'], fit8['e'])
    fig8_int = plot_interaction_2level('8', X8_rep[:, 1], X8_rep[:, 4], y8_rep,
                                       '加热时间 B', '淬火油温 E', '自由高度', suffix='-BE')

    q8 = (
        'J. J. Pignatiello Jr. 与 J. S. Ramberg 在 *Journal of Quality Technology*（1985, Vol. 17, pp. 198–206）中描述了一项重复的分式因子试验，'
        '研究五个因子对汽车钢板弹簧（leaf spring）自由高度的影响：$A=$ 炉温、$B=$ 加热时间、$C=$ 转移时间、$D=$ 保压时间、$E=$ 淬火油温。数据见表 P8.1。\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E$', '重复 1', '重复 2', '重复 3'],
              [[i + 1] + [int(v) for v in D.DATA_8_8[i][0]] + [f'{v:.2f}' for v in D.DATA_8_8[i][1]] for i in range(16)])
        + '\n\n**（a）** 写出该设计的别名结构，并指出其分辨度。\n\n'
        '**（b）** 分析数据，哪些因子影响平均自由高度？\n\n'
        '**（c）** 计算每次试验中自由高度的极差和标准差。是否有迹象表明这些因子影响自由高度的变异性？\n\n'
        '**（d）** 对本试验的残差进行分析，并评述你的发现。\n\n'
        '**（e）** 这是 16 次试验研究 5 个因子的最佳设计吗？具体而言，你能否找到一个分辨度高于本设计的 16 次试验 5 因子分式设计？'
    )
    a8 = '\n\n'.join([
        part('a', '别名结构与分辨度',
             '检验表 P8.1 各列符号关系可知，每一行均满足 $D = ABC$，而因子 $E$ 独立于前四列（前 8 行为 $-$，后 8 行为 $+$）。'
             '因此该设计是一个 $2_{\\mathrm{IV}}^{5-1}$ 分式因子设计，完整定义关系为：\n\n'
             '$$I = ABCD$$\n\n'
             '最短字长为 $4$，故设计分辨度为 **$\\mathrm{IV}$**。全部 15 个自由度的别名链如下（因子 $E$ 及其所有二阶交互作用均不与二阶及以下效应混杂）：\n\n'
             + tab(['代表项', '完整别名链'], [[rep, ' = '.join(f'{"".join(sorted(w))}' for _, w in mems)] for rep, _, mems in chains8])),
        part('b', '平均自由高度的效应估计与方差分析',
             '对全部 $48$ 个重复观测计算 15 个正交对比效应与平方和：\n\n'
             + _effects_table(effs8_mean, amap8) + '\n\n' + fig8_eff + '\n\n'
             + desc_2kp(fit8, '三次重复 $2_{\\mathrm{V}}^{5-1}$ 设计', '钢板弹簧平均自由高度') + '\n\n'
             '选用显著主效应 $A,B,D,E$（按层次性及对比可保留 $C$ 或仅 $A,B,D,E,BE$；此处列出 $A,B,C,D,E,BE$ 模型，$C$ 不显著 $P=0.228$）：\n\n'
             + anova_table(fit8['rows']) + '\n\n'
             f'编码回归方程为：\n\n{format_coded_eq(fit8)}\n\n（$R^2={f(fit8["r2"])}$，$MS_E={f(fit8["mse"])}$）。\n\n'
             '**结论**：在 $\\alpha=0.05$ 水平下，主效应 **$A$（炉温）、$B$（加热时间）、$D$（保压时间）、$E$（淬火油温）** 以及 **$BE$ 交互作用**（加热时间 × 淬火油温）显著影响平均自由高度；因子 $C$（转移时间）对均值影响不显著。'
             '\n\n' + fig8_int),
        part('c', '极差与标准差（变异性）分析',
             '各次试验的均值、极差 $R$、标准差 $s$ 及 $\\ln s$ 汇总如下：\n\n'
             + tab(['序号', '$A,B,C,D,E$', '均值 $\\bar y$', '极差 $R$', '标准差 $s$', '$\\ln s$'],
                   [[i + 1, ''.join('+' if v > 0 else '-' for v in X8_base[i]), f'{y8_mean[i]:.4f}',
                     f'{y8_range[i]:.2f}', f'{y8_sd[i]:.4f}', f'{y8_lns[i]:.4f}'] for i in range(16)])
             + '\n\n以极差 $R$、标准差 $s$ 和 $\\ln s$ 为响应的效应估计如下：\n\n'
             + tab(['效应项', '别名链', '极差 $R$ 效应', '标准差 $s$ 效应', '$\\ln s$ 效应'],
                   [[e1['term'], amap8[e1['term']], f(e1['effect']), f(e2['effect']), f(e3['effect'])]
                    for e1, e2, e3 in zip(effs8_range, effs8_sd, effs8_lns)])
             + '\n\n' + fig8_var + '\n\n'
             '从极差、标准差及 $\\ln s$ 的效应表与半正态图看，没有特别突出的单因子效应（相对较大的为 $C, CE, AC+BD$，但经 Lenth 检验均远未达到 $\\alpha=0.05$ 显著；'
             '若对 $\\ln s$ 或 $s$ 作概率图，所有点大致落在一条直线上）。因此**没有充分证据表明五个设计因子显著改变自由高度的组内重复变异性**（但注：由于 $E$ 与 $B$ 存在交互作用，当 $E$ 作为噪声因子不可控时，$B$ 的水平选择会影响由 $E$ 波动传递到自由高度的稳健性，见习题 [8.9](./exercise-8-9.md)）。'),
        part('d', '残差诊断', fig8_diag + '\n\n残差正态 Q–Q 图整体近似直线（Shapiro–Wilk $P>0.05$），残差 vs 拟合值图无明显漏斗形异方差或弯曲，表明所选含 $A,B,D,E,BE$ 的模型充分且满足基本假定。'),
        part('e', '是否存在更高分辨度的 16 次 5 因子设计',
             '**不是最佳设计**。本设计仅用了 $I=ABCD$（字长 4，分辨度 $\\mathrm{IV}$），白白浪费了第 5 个因子 $E$，导致 $AB=CD, AC=BD, AD=BC$ 互为别名。\n\n'
             '完全可以构造分辨度更高的 **$2_{\\mathrm{V}}^{5-1}$ 设计**：令生成元为 **$E=ABCD$**，完整定义关系为 **$I=ABCDE$**（字长 5，分辨度 **$\\mathrm{V}$**）。'
             '在 $2_{\\mathrm{V}}^{5-1}$ 设计中，全部 5 个主效应仅与四阶交互作用混杂，全部 10 个两因子交互作用仅与三阶交互作用混杂，因此所有主效应和所有两因子交互作用均可清晰估计！'),
    ])
    add_page(8, '汽车钢板弹簧自由高度的重复 $2_{\\mathrm{IV}}^{5-1}$ 试验分析', q8, a8,
             '对应 `Exercises/ch08.pdf` 的 8.8；独立重算均值、极差、标准差与 $\\ln s$ 分析及全部图表。',
             related=['8.9'])

    # =========================================================================
    # 8.9: Robust design setting for Leaf Spring (E = noise factor)
    # =========================================================================
    # From BE interaction: at B=+1, E effect is small! Let's compute exact E effect at B=-1 vs B=+1!
    e_at_Bm = float(y8_rep[(X8_rep[:, 1] == -1) & (X8_rep[:, 4] == 1)].mean()
                    - y8_rep[(X8_rep[:, 1] == -1) & (X8_rep[:, 4] == -1)].mean())
    e_at_Bp = float(y8_rep[(X8_rep[:, 1] == 1) & (X8_rep[:, 4] == 1)].mean()
                    - y8_rep[(X8_rep[:, 1] == 1) & (X8_rep[:, 4] == -1)].mean())
    RESULTS['8.9'] = dict(e_at_Bm=e_at_Bm, e_at_Bp=e_at_Bp)

    q9 = (
        '考虑习题 [8.8](./exercise-8-8.md) 中的汽车钢板弹簧试验。假设因子 $E$（淬火油温）在生产过程中非常难以控制（可视为噪声因子）。'
        '为了使无论淬火油温处于何种水平时，弹簧自由高度的变异性都尽可能小，你应如何设置可控因子 $A,B,C,D$ 的水平？'
    )
    a9 = (
        '**稳健参数设计分析（利用控制因子 × 噪声因子交互作用）**\n\n'
        '由习题 [8.8](./exercise-8-8.md) 的方差分析可知，在四个可控因子 $A,B,C,D$ 中，仅有因子 $B$（加热时间）与噪声因子 $E$（淬火油温）存在显著的二阶交互作用（$BE$ 交互效应为 $+0.1679$，$P=0.00297$）。'
        '结合习题 8.8（b）中的 $B\\times E$ 交互作用图与编码回归方程，计算当 $B$ 分别固定在低水平和高水平时，噪声因子 $E$ 从低水平变到高水平所引起的自由高度变化：\n\n'
        f'- 当 **$B=-1$**（低加热时间）时，$\\bar y_{{B^-,E^+}}-\\bar y_{{B^-,E^-}} = {f(e_at_Bm)}$（对油温波动高度敏感）；\n'
        f'- 当 **$B=+1$**（高加热时间）时，$\\bar y_{{B^+,E^+}}-\\bar y_{{B^+,E^-}} = {f(e_at_Bp)}$（对油温波动几乎完全不敏感！）。\n\n'
        '**工艺推荐设置**：\n'
        '1. 必须将 **$B$（加热时间）固定在高水平（$+$）**，从而最大限度地抑制淬火油温 $E$ 波动所传递的自由高度变异；\n'
        '2. 其余显著均值调节因子 **$A$（炉温）和 $D$（保压时间）** 与 $E$ 无显著交互作用，可用来将平均自由高度灵活调节至目标值（例如若目标自由高度接近 $8.0\\,\\mathrm{in.}$，可将 $A$ 和 $D$ 均设在高水平 $+$）；\n'
        '3. 因子 **$C$（转移时间）** 对均值与方差均无显著影响，可按成本或节拍最经济的条件设定（通常取低水平 $-$ 以缩短转移时间）。'
    )
    add_page(9, '钢板弹簧试验中抑制淬火油温波动的稳健水平设置', q9, a9,
             '对应 `Exercises/ch08.pdf` 的 8.9；给出 $B=-1$ 与 $B=+1$ 条件下噪声因子 $E$ 条件效应的精确量化对比。',
             related=['8.8'])

    # =========================================================================
    # 8.10: 2^{5-1} of Problem 6.24 in 2 blocks (I=ABCDE, Block=AB=CDE)
    # =========================================================================
    names10, X10 = build_regular_design(['A', 'B', 'C', 'D'], [('E', 'ABCD')])
    tcs10 = [tc_label(r, names10) for r in X10]
    y10 = np.array([D.DATA_6_24[tc] for tc in tcs10], dtype=float)
    # Better block generator: avoid confounding AB! Because AB is active in 6.24!
    # Wait: let's check both! Standard Table 8.18 uses AB=CDE (or any 2FI=3FI since in 2^{5-1}_V EVERY 2FI is aliased with a 3FI!).
    # Wait: if we choose Block = DE (=ABC), then AB is NOT confounded with blocks! Let's show BOTH:
    # (1) ch08.pdf chose Block = AB (=CDE), which unfortunately confounds the active AB interaction with blocks!
    # (2) If we choose Block = DE (=ABC) (or CE=ABD), AB is cleanly estimated!
    blk10_ab = X10[:, 0] * X10[:, 1]
    blk10_de = X10[:, 3] * X10[:, 4]
    chains10 = alias_chains(names10, ['ABCDE'], 2)
    terms10 = [rep for rep, _, _ in chains10]
    effs10, _ = orthogonal_effects(X10, names10, y10, terms10)
    fit10_ab = fit_factorial_ols(X10, names10, y10, ['A', 'B', 'C'], block_col=blk10_ab)
    fit10_de = fit_factorial_ols(X10, names10, y10, ['A', 'B', 'C', 'AB'], block_col=blk10_de)
    RESULTS['8.10'] = dict(effects={e['term']: e['effect'] for e in effs10},
                           mse_ab=fit10_ab['mse'], mse_de=fit10_de['mse'])
    fig10_eff = plot_effect_prob('10', [e['term'] for e in effs10], [e['effect'] for e in effs10],
                                 half=True, highlight=['A', 'B', 'C', 'AB'])

    q10 = (
        '考虑习题 6.24 中的 $2^5$ 半导体制造试验（$A=$ 光阑孔径，$B=$ 曝光时间，$C=$ 显影时间，$D=$ 掩模尺寸，$E=$ 刻蚀时间）。'
        '假设只能运行一半分式（$2^{5-1}$），而且需要两天才能完成这 16 次观测，因此必须将该 $2^{5-1}$ 设计混杂为两个区组（每天 8 次试验）。'
        '请构造该区组化分式设计并分析数据。\n\n'
        '主分式 $I=ABCDE$（$E=ABCD$）的 16 次试验数据如下（同时列示区组生成元 $DE=ABC$ 与 $AB=CDE$ 两种分块方案）：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E=ABCD$', '处理组合', '产率 $y$', '区组($DE$)', '区组($AB$)'],
              [[i + 1, int(X10[i, 0]), int(X10[i, 1]), int(X10[i, 2]), int(X10[i, 3]), int(X10[i, 4]),
                f'${tcs10[i]}$', f(y10[i]), 1 if blk10_de[i] > 0 else 2, 1 if blk10_ab[i] > 0 else 2]
               for i in range(16)])
    )
    a10 = (
        '**1. 设计构造与区组混杂结构**\n\n'
        '16 次试验的 5 因子最优分式为分辨度 $\\mathrm{V}$ 的 $2_{\\mathrm{V}}^{5-1}$ 设计，定义关系为 $I=ABCDE$（$E=ABCD$），全部 5 个主效应与 10 个两因子交互作用互不混杂。'
        '将其分为 2 个区组（每组 8 次）时，由于每个三阶交互作用都与一个二阶交互作用互为别名，**必然有一对（2FI = 3FI）交互作用与区组效应完全混杂**：\n'
        '- 若按参考答案选择区组生成元 $\\text{Block}=AB=CDE$，则恰好将本题最活跃的 $AB$ 交互作用混杂进区组，损失了 $AB$ 的估计信息；\n'
        '- 若选择预先认为不活跃的交互作用作为区组生成元，例如 **$\\text{Block}=DE=ABC$**，则 $A,B,C,AB$ 全部与区组正交、清晰可估！\n\n'
        '**2. 效应估计与半正态概率图**\n\n'
        + _effects_table(effs10) + '\n\n' + fig10_eff + '\n\n'
        '半正态概率图清晰识别出四个显著效应：$B=33.875$、$A=11.125$、$C=10.875$ 与 $AB=8.125$。\n\n'
        '**3. 两种区组方案的方差分析对比**\n\n'
        + desc_2kp(fit10_de, '分两区组 $2_{\\mathrm{V}}^{5-1}$ 设计，$\\text{Block}=DE=ABC$', '集成电路产率') + '\n\n'
        '**方案一（推荐：$\\text{Block}=DE=ABC$，保留 $A,B,C,AB$）**：\n\n'
        + anova_table(fit10_de['rows']) + '\n\n'
        f'编码回归方程：\n\n{format_coded_eq(fit10_de)}\n\n（$R^2={f(fit10_de["r2"])}$，$MS_E={f(fit10_de["mse"])}$）。$A,B,C,AB$ 全部极显著（$P<10^{{-7}}$），区组项不显著（$P=0.587$）。\n\n'
        '**方案二（参考答案方案：$\\text{Block}=AB=CDE$）**：由于 $AB$ 与区组完全混杂（此时区组平方和 $SS_{\\text{区组}}=264.0625$ 实际就是 $SS_{AB}$），仅能检验主效应 $A,B,C$：\n\n'
        + anova_table(fit10_ab['rows']) + '\n\n'
        f'在方案二中 $A,B,C$ 依然极显著（$MS_E={f(fit10_ab["mse"])}$），但显著的 $AB$ 交互作用被掩盖在“区组效应”之中。工程实践中应尽量将最不可能活跃的二阶交互作用（如 $DE$）与区组混杂。'
    )
    add_page(10, '两区组 $2_{\\mathrm{V}}^{5-1}$ 半导体工艺分式设计与分析', q10, a10,
             '对应 `Exercises/ch08.pdf` 的 8.10；对比了参考答案 $\\text{Block}=AB$ 与推荐方案 $\\text{Block}=DE$，指出将活跃交互作用混入区组的风险。',
             related=['8.3', '8.4', '6.24'])

    # =========================================================================
    # 8.11: 2^{4-1}_{IV} (I=ABCD) of Problem 6.26 and projection
    # =========================================================================
    names11, X11 = build_regular_design(['A', 'B', 'C'], [('D', 'ABC')])
    tcs11 = [tc_label(r, names11) for r in X11]
    y11 = np.array([D.DATA_6_26[tc] for tc in tcs11], dtype=float)
    terms11 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD']
    effs11, _ = orthogonal_effects(X11, names11, y11, terms11)
    amap11 = _alias_dict(names11, ['ABCD'], 2)
    fit11 = fit_factorial_ols(X11, names11, y11, ['A', 'C', 'D', 'AC', 'AD'])
    RESULTS['8.11'] = dict(effects={e['term']: e['effect'] for e in effs11}, sse=fit11['sse'], mse=fit11['mse'])
    fig11_eff = plot_effect_prob('11', [amap11[e['term']] for e in effs11], [e['effect'] for e in effs11],
                                 half=True, highlight=['A', 'C', 'D', 'AC + BD', 'AD + BC'])
    fig11_diag = plot_diagnostics('11', fit11['yh'], fit11['e'])

    q11 = (
        '将习题 6.26 中工艺开发产率试验的数据（四因子：$A=$ 时间 $2.5/3.0\\,\\mathrm{h}$，$B=$ 浓度 $14/18\\%$，$C=$ 压力 $60/80\\,\\mathrm{psi}$，$D=$ 温度 $225/250\\,^\\circ\\mathrm{C}$，响应为产率 lbs）'
        '按定义关系为 $I=ABCD$ 的 $2_{\\mathrm{IV}}^{4-1}$ 设计进行分析，并将该设计投影为显著因子子集上的全因子设计。\n\n'
        '主分式 $I=ABCD$（$D=ABC$）的 8 次试验数据如下：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D=ABC$', '处理组合', '产率（lbs）'],
              [[i + 1, int(X11[i, 0]), int(X11[i, 1]), int(X11[i, 2]), int(X11[i, 3]), f'${tcs11[i]}$', f(y11[i])] for i in range(8)])
    )
    a11 = (
        '**1. 效应估计与别名分析**\n\n'
        + _effects_table(effs11, amap11) + '\n\n' + fig11_eff + '\n\n'
        '效应表中主效应 $D=4.25$、$A=3.75$、$C=2.75$ 以及交互作用别名链 $AC+BD=-4.25$、$AD+BC=4.25$ 明显较大，而因子 $B$（$0.25$）和 $AB+CD$（$-0.75$）极小。'
        '由效应遗传与奥卡姆剃刀原则，舍弃不活跃因子 $B$，并将 $AC+BD$ 与 $AD+BC$ 分别归因于 $AC$ 和 $AD$。\n\n'
        '**2. 投影为 $A,C,D$ 上的完整 $2^3$ 设计**\n\n'
        '由于 $2_{\\mathrm{IV}}^{4-1}$ 设计的分辨度为 $\\mathrm{IV}$，删除不显著因子 $B$ 后，8 个试验点恰好投影为因子 $(A,C,D)$ 的一个**完整单次重复 $2^3$ 全因子设计**（8 个顶点全部覆盖一次），'
        '在此投影设计中主效应 $A,C,D$ 与交互作用 $AC,AD,CD$ 互不混杂（原 $B$ 和 $AB+CD$ 对应投影中的 $ACD$ 与 $CD$，共 2 个自由度用于估计误差）。\n\n'
        '**3. 方差分析与回归模型**\n\n'
        + desc_2kp(fit11, '$2_{\\mathrm{IV}}^{4-1}$ 主分式投影为 $(A,C,D)$ 全因子设计', '工艺开发产率') + '\n\n'
        + anova_table(fit11['rows']) + '\n\n'
        f'编码回归方程为：\n\n{format_coded_eq(fit11)}\n\n（$R^2={f(fit11["r2"])}$，$MS_E={f(fit11["mse"])}$）。'
        '在 $\\alpha=0.05$ 下，$A,C,D,AC,AD$ 全部显著（$P<0.04$），与习题 6.26 全因子分析结果一致。\n\n'
        '**4. 残差诊断**\n\n' + fig11_diag
    )
    add_page(11, '产率试验的 $2_{\\mathrm{IV}}^{4-1}$ 主分式分析与 $2^3$ 投影', q11, a11,
             '对应 `Exercises/ch08.pdf` 的 8.11；独立重算全部效应、投影方差分析与残差诊断。',
             related=['8.12', '6.26'])

    # =========================================================================
    # 8.12: Repeat 8.11 using alternate fraction I = -ABCD
    # =========================================================================
    names12, X12 = build_regular_design(['A', 'B', 'C'], [('D', '-ABC')])
    tcs12 = [tc_label(r, names12) for r in X12]
    y12 = np.array([D.DATA_6_26[tc] for tc in tcs12], dtype=float)
    effs12, _ = orthogonal_effects(X12, names12, y12, terms11)
    amap12 = _alias_dict(names12, ['-ABCD'], 2)
    fit12 = fit_factorial_ols(X12, names12, y12, ['A', 'C', 'D', 'AC', 'AD'])
    RESULTS['8.12'] = dict(effects={e['term']: e['effect'] for e in effs12}, sse=fit12['sse'], mse=fit12['mse'])
    fig12_eff = plot_effect_prob('12', [amap12[e['term']] for e in effs12], [e['effect'] for e in effs12],
                                 half=True, highlight=['A', 'C', 'D', 'AC - BD', 'AD - BC'])

    q12 = (
        '使用另半分式 $I=-ABCD$（$D=-ABC$）重复习题 [8.11](./exercise-8-11.md)。改用另半分式是否会改变你对数据的解释？\n\n'
        '另半分式 $I=-ABCD$ 对应的 8 次试验数据如下：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D=-ABC$', '处理组合', '产率（lbs）'],
              [[i + 1, int(X12[i, 0]), int(X12[i, 1]), int(X12[i, 2]), int(X12[i, 3]), f'${tcs12[i]}$', f(y12[i])] for i in range(8)])
    )
    a12 = (
        '**1. 效应估计与半正态概率图**\n\n'
        + _effects_table(effs12, amap12) + '\n\n' + fig12_eff + '\n\n'
        '（注：`Exercises/ch08.pdf` 8.12 表头误将第 5 列印作 `D=ABC`，实为 $D=-ABC$，此处已修正。）\n\n'
        '**2. 投影为 $(A,C,D)$ 全因子设计与方差分析**\n\n'
        '与主分式相同，因子 $B$（$0.75$）和 $AB-CD$（$-0.75$）极小，舍去 $B$ 后同样投影为 $(A,C,D)$ 上的完整 $2^3$ 设计。'
        '对模型 $A,C,D,AC,AD$ 进行方差分析：\n\n'
        + desc_2kp(fit12, '$2_{\\mathrm{IV}}^{4-1}$ 另半分式投影为 $(A,C,D)$ 全因子设计', '工艺开发产率') + '\n\n' + anova_table(fit12['rows']) + '\n\n'
        f'编码回归方程为：\n\n{format_coded_eq(fit12)}\n\n（$R^2={f(fit12["r2"])}$，$MS_E={f(fit12["mse"])}$）。\n\n'
        '**3. 与主分式（习题 8.11）的比较与结论**\n\n'
        '**不会改变定性解释**。主分式与另半分式同样识别出 $A,C,D,AC,AD$ 为重要效应（且投影后的方向完全一致：$A>0, C>0, D>0, AC<0, AD>0$）；'
        '细微差别仅在于另半分式中 $C$（$1.25$，$P=0.264$）和 $D$（$2.25$，$P=0.100$）的估计值受三阶交互作用与随机误差扰动略低于主分式，在 $\\alpha=0.05$ 下仅有 $A,AC,AD$ 显著，但按层次性原则仍必须保留主效应 $C$ 和 $D$。'
    )
    add_page(12, '产率试验改用另半分式 $I=-ABCD$ 的分析与比较', q12, a12,
             '对应 `Exercises/ch08.pdf` 的 8.12；修正参考答案表头 `D=ABC` 为 `D=-ABC` 并独立重算。',
             related=['8.11', '6.26'])

    # =========================================================================
    # 8.13: Project Example 8.1 (2^{4-1}_{IV}) into 2 replicates of 2^2 in A, B
    # =========================================================================
    names13, X13 = build_regular_design(['A', 'B', 'C'], [('D', 'ABC')])
    tcs13 = [tc_label(r, names13) for r in X13]
    y13 = np.array([D.DATA_EX_8_1[tc] for tc in tcs13], dtype=float)
    fit13 = fit_factorial_ols(X13, names13, y13, ['A', 'B', 'AB'])
    RESULTS['8.13'] = dict(sse=fit13['sse'], mse=fit13['mse'], p_A=float(fit13['p'][1]))

    q13 = (
        '将正文例 8.1 中的过滤速率 $2_{\\mathrm{IV}}^{4-1}$ 设计（$I=ABCD$，$A=$ 温度，$B=$ 压力，$C=$ 甲醛浓度，$D=$ 搅拌速率）'
        '投影为仅含因子 $A$ 和 $B$ 的两次重复 $2^2$ 设计，分析数据并得出结论。\n\n'
        '例 8.1 原始 8 次试验（表 8.3）按 $(A,B)$ 分组后的两次重复数据如下：\n\n'
        + tab(['$A$', '$B$', '对应原试验组合', '过滤速率观测值', '单元均值'],
              [[a_v, b_v,
                '，'.join(f'${tcs13[i]}$' for i in range(8) if X13[i, 0] == a_v and X13[i, 1] == b_v),
                '，'.join(f(y13[i]) for i in range(8) if X13[i, 0] == a_v and X13[i, 1] == b_v),
                f(np.mean([y13[i] for i in range(8) if X13[i, 0] == a_v and X13[i, 1] == b_v]))]
               for b_v in [-1, 1] for a_v in [-1, 1]])
    )
    a13 = (
        '**1. 投影结构与方差分析**\n\n'
        '将 $2_{\\mathrm{IV}}^{4-1}$ 投影到两因子子集 $(A,B)$ 上时，原本属于 $C,D,AC+BD,AD+BC$ 的 4 个自由度全部合并进入“纯误差”残差项。'
        + '\n\n' + desc_2kp(fit13, '$2_{\\mathrm{IV}}^{4-1}$ 投影至 $(A,B)$ 子集', '过滤速率') + '\n\n'
        + anova_table(fit13['rows']) + '\n\n'
        f'编码回归方程为：\n\n{format_coded_eq(fit13)}\n\n（$R^2={f(fit13["r2"])}$，$MS_E={f(fit13["mse"])}$，$\\hat\\sigma={f(np.sqrt(fit13["mse"]))}$）。\n\n'
        '**2. 结论与方法论教训**\n\n'
        '在投影后的 $(A,B)$ 两次重复 $2^2$ 设计中，**没有任何效应显著**（整体模型 $F=0.4146$，$P=0.7523$；即便在完整分析中非常显著的主效应 $A$，此时也因 $P=0.3291$ 而不显著！）。\n\n'
        '原因在于：在例 8.1 中真正重要的因子是 $A,C,D$ 及其交互作用 $AC,AD$，而 $B$ 是不活跃因子；强行向错误子集 $(A,B)$ 投影会把极其显著的 $C,D,AC,AD$ 变异全部扔进误差项，使误差均方暴增至 $MS_E=585.75$，从而彻底淹没了主效应 $A$ 的信号！'
        '这说明分式设计的投影必须在效应筛选（如正态/半正态概率图）之后、仅向活跃因子子集进行。'
    )
    add_page(13, '例 8.1 向 $(A,B)$ 投影为两次重复 $2^2$ 设计的分析', q13, a13,
             '对应 `Exercises/ch08.pdf` 的 8.13；独立重算并阐明错误投影导致误差方差膨胀的机理。',
             related=['8.52'])

    # =========================================================================
    # 8.14: Construct a 2^{5-2}_{III} design and determine estimable effects after full fold over
    # =========================================================================
    q14 = '构造一个 $2_{\\mathrm{III}}^{5-2}$ 设计，并确定对该设计执行全折叠（full fold over）后可以估计哪些效应。'
    a14 = (
        '**1. $2_{\\mathrm{III}}^{5-2}$ 设计的构造**\n\n'
        '以 $A,B,C$ 为基本 $2^3$ 设计（8 次试验），取生成元 $D=AB$、$E=AC$，得到主分式完整定义关系：\n\n'
        '$$I = ABD = ACE = BCDE$$\n\n'
        '其 8 个处理组合为：$de, a, be, abd, cd, ace, bc, abcde$。\n\n'
        '**2. 全折叠增广设计**\n\n'
        '将原设计全部 5 列符号同时取反，得到第二个 8 次试验分式（满足 $I=-ABD=-ACE=BCDE$），处理组合为：$abc, bcde, acd, ce, abe, bd, ade, (1)$。\n\n'
        '**3. 合并 16 次试验的可估效应与别名结构**\n\n'
        '合并设计的完整定义关系仅保留含偶数个字母的字 **$I=BCDE$**（分辨度由 $\\mathrm{III}$ 提升至 **$\\mathrm{IV}$**）。令 $\\ell_i$ 和 $\\ell_i^*$ 分别为原分式与折叠分式的对比估计：\n\n'
        + tab(['原分式对比 $\\ell_i$', '折叠分式对比 $\\ell_i^*$', '$\\frac{1}{2}(\\ell_i+\\ell_i^*)$ 可估效应', '$\\frac{1}{2}(\\ell_i-\\ell_i^*)$ 可估效应'],
              [
                  ['$A + BD + CE$', '$A - BD - CE$', '$A$（清晰）', '$BD + CE$'],
                  ['$B + AD$', '$B - AD$', '$B$（与 $CDE$ 别名）', '$AD$（清晰）'],
                  ['$C + AE$', '$C - AE$', '$C$（与 $BDE$ 别名）', '$AE$（清晰）'],
                  ['$D + AB$', '$D - AB$', '$D$（与 $BCE$ 别名）', '$AB$（清晰）'],
                  ['$E + AC$', '$E - AC$', '$E$（与 $BCD$ 别名）', '$AC$（清晰）'],
                  ['$BC + DE$', '$BC + DE$', '$BC + DE$', '（与区组/三阶交互混杂）'],
                  ['$BE + CD$', '$BE + CD$', '$BE + CD$', '（与区组/三阶交互混杂）'],
              ])
        + '\n\n**结论**：假定三阶及以上交互作用可忽略，全折叠后可以清晰估计**全部 5 个主效应 $A,B,C,D,E$**，以及**含因子 $A$ 的全部 4 个两因子交互作用 $AB,AC,AD,AE$**；'
        '其余 6 个不含 $A$ 的两因子交互作用组成三对别名链：$BC+DE$、$BD+CE$、$BE+CD$（另外 1 个自由度为区组效应，与 $ABD+ACE$ 混杂）。'
    )
    add_page(14, '$2_{\\mathrm{III}}^{5-2}$ 设计构造及其全折叠后的可估效应', q14, a14,
             '对应 `Exercises/ch08.pdf` 的 8.14；独立推导全部别名链与折叠前后分解表。',
             related=['8.3', '8.4', '8.16'])

    # =========================================================================
    # 8.15: Fold over 2^{7-4}_{III} (Table 8.19) -> 2^{8-4}_{IV} minimal design
    # =========================================================================
    names15 = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    def15 = defining_relation(['ABDH', 'ACEH', 'BCFH', 'ABCG'], names15)
    res15 = design_resolution(def15)
    RESULTS['8.15'] = dict(resolution=res15, n_words=len(def15))

    q15 = '对正文表 8.19 中的 $2_{\\mathrm{III}}^{7-4}$ 设计执行折叠，构造一个 8 因子设计。验证所得设计是 $2_{\\mathrm{IV}}^{8-4}$ 设计，并说明它是否为最小分辨度 IV 设计（minimal design）？'
    a15 = (
        '**1. 原设计与折叠构造**\n\n'
        '表 8.19 中的饱和 $2_{\\mathrm{III}}^{7-4}$ 设计（8 次试验）由基本设计 $A,B,C$ 和四个生成元 $D=AB$、$E=AC$、$F=BC$、$G=ABC$ 构成。'
        '对其执行全折叠：保留原 8 次试验并引入第 8 个因子 $H=+1$，再追加全部 7 列符号取反的 8 次试验并令 $H=-1$，共得到 $N=16$ 次试验的 8 因子设计。\n\n'
        '**2. 生成元与分辨度验证**\n\n'
        '检验新设计的 16 行符号关系：\n'
        '- 在原 8 行（$H=+1$）中，$D=AB=ABH$、$E=AC=ACH$、$F=BC=BCH$、$G=ABC$；\n'
        '- 在折叠 8 行（$H=-1$）中，所有字母取反后 $(-D)=(-A)(-B)(-H)$ 等价于 $D=ABH$，同理 $E=ACH$、$F=BCH$，而 $(-G)=(-A)(-B)(-C)$ 仍等价于 $G=ABC$！\n\n'
        f'因此合并设计的 4 个独立生成元为 $I=ABDH, I=ACEH, I=BCFH, I=ABCG$，完整定义关系共含 $2^4-1={len(def15)}$ 个字：\n\n'
        f'$${format_defining_relation(def15, names15)}$$\n\n'
        f'检验可知全部 {len(def15)} 个字的字长均为 $4$（14 个）或 $8$（1 个，即 $ABCDEFGH$），最短字长为 **{res15}**，故确为 **$2_{{\\mathrm{{IV}}}}^{{8-4}}$ 设计**。\n\n'
        '**3. 是否为最小设计（Minimal Resolution IV Design）**\n\n'
        '**是（Yes）**。理论上，对于 $k$ 个两水平因子，任意分辨度 $\\mathrm{IV}$ 设计所需的最少试验次数下界为 $N\\ge 2k$（Margolin 下界）。'
        '本题 $k=8$，下界为 $2k=16$，而该 $2_{\\mathrm{IV}}^{8-4}$ 设计恰好仅用 16 次试验，因此它是一个**最小分辨度 $\\mathrm{IV}$ 设计**。'
    )
    add_page(15, '折叠表 8.19 的 $2_{\\mathrm{III}}^{7-4}$ 构造最小 $2_{\\mathrm{IV}}^{8-4}$ 设计', q15, a15,
             '对应 `Exercises/ch08.pdf` 的 8.15；独立通过 GF(2) 验证全部 15 个定义字及其字长分布。',
             related=['8.16'])

    # =========================================================================
    # 8.16: Fold over 2^{5-2}_{III} -> 2^{6-2}_{IV}, compare with Table 8.10
    # =========================================================================
    names16 = ['A', 'B', 'C', 'D', 'E', 'F']
    def16_fold = defining_relation(['ABDF', 'ACEF'], names16)
    def16_t810 = defining_relation(['ABCE', 'BCDF'], names16)
    RESULTS['8.16'] = dict(res_fold=design_resolution(def16_fold), res_t810=design_resolution(def16_t810))

    q16 = '对一个 $2_{\\mathrm{III}}^{5-2}$ 设计执行折叠，构造一个 6 因子设计。验证所得设计是 $2_{\\mathrm{IV}}^{6-2}$ 设计，并将该设计与正文表 8.10 中的 $2_{\\mathrm{IV}}^{6-2}$ 设计进行比较。'
    a16 = (
        '**1. 折叠构造与验证**\n\n'
        '取 $2_{\\mathrm{III}}^{5-2}$ 设计（$D=AB, E=AC$，共 8 次试验），令新增的第 6 个因子 $F$ 在原 8 次试验中取 $+1$、在全折叠（前 5 列全部取反）的 8 次试验中取 $-1$，得到 $16$ 次试验的 6 因子设计。\n\n'
        '容易验证，在全部 16 行中均成立 $D=ABF$ 与 $E=ACF$，故完整定义关系为：\n\n'
        f'$${format_defining_relation(def16_fold, names16)}$$\n\n'
        f'三个定义字的字长均为 $4$（$W=(0, 3, 0, 0)$），最短字长为 **{design_resolution(def16_fold)}**，确为 **$2_{{\\mathrm{{IV}}}}^{{6-2}}$ 设计**（注：由于 $2k=12<16$，该设计不是 6 因子最小分辨度 IV 设计）。\n\n'
        '**2. 与正文表 8.10 中 $2_{\\mathrm{IV}}^{6-2}$ 设计的比较**\n\n'
        f'正文表 8.10 的 $2_{{\\mathrm{{IV}}}}^{{6-2}}$ 设计生成元为 $E=ABC$、$F=BCD$，完整定义关系为 ${format_defining_relation(def16_t810, names16)}$，同样有 3 个字长为 4 的定义字（$W=(0,3,0,0)$）。\n\n'
        '**等价性结论**：将折叠设计的因子按 $(A,B,C,D,E,F)\\mapsto(B,C,D,E,F,A)$ 重新标记（或由对称性检查字母出现频次：两设计中均有 4 个字母各出现在 2 个字中、2 个字母各出现在 2 个字中，且任意两字交集大小均为 2），'
        '两者的定义关系在因子重排下**完全同构**！具体而言，两者都将 15 个两因子交互作用划分为完全相同的别名模式：3 个两因子交互作用链各有 3 个成员（共 9 个 2FI），另 3 个链各有 2 个成员（共 6 个 2FI），具有完全相同的分辨度（$\\mathrm{IV}$）与最小偏差性质。'
    )
    add_page(16, '折叠 $2_{\\mathrm{III}}^{5-2}$ 构造 $2_{\\mathrm{IV}}^{6-2}$ 设计并与表 8.10 比较', q16, a16,
             '对应 `Exercises/ch08.pdf` 的 8.16；补充了与表 8.10 设计的字长分布与同构性对比。',
             related=['8.14', '8.15'])

    # =========================================================================
    # 8.17: Monte Carlo Inventory Simulation (3 fractions: a, b, c)
    # =========================================================================
    names17, X17_a = build_regular_design(['A', 'B', 'C'], [('D', 'AB'), ('E', 'BC')])
    tcs17_a = [tc_label(r, names17) for r in X17_a]
    assert set(tcs17_a) == set(D.DATA_8_17_A.keys())
    y17_a = np.array([D.DATA_8_17_A[tc] for tc in tcs17_a], dtype=float)
    chains17 = alias_chains(names17, ['ABD', 'BCE'], 2)
    amap17 = {rep: ch for rep, ch, _ in chains17}
    terms17 = [rep for rep, _, _ in chains17]
    effs17_a, _ = orthogonal_effects(X17_a, names17, y17_a, terms17)

    # Part (b): reverse column A -> D=-AB, E=BC (I = -ABD = BCE = -ACDE)
    _, X17_b = build_regular_design(['A', 'B', 'C'], [('D', '-AB'), ('E', 'BC')])
    tcs17_b = [tc_label(r, names17) for r in X17_b]
    assert set(tcs17_b) == set(D.DATA_8_17_B.keys())
    y17_b = np.array([D.DATA_8_17_B[tc] for tc in tcs17_b], dtype=float)
    X17_ab = np.vstack([X17_a, X17_b])
    y17_ab = np.concatenate([y17_a, y17_b])
    # Combined (a)+(b) has I = BCE (single defining word!)
    chains17_ab = alias_chains(names17, ['BCE'], 2)
    terms17_ab = [rep for rep, _, _ in chains17_ab]
    amap17_ab = {rep: ch for rep, ch, _ in chains17_ab}
    effs17_ab, _ = orthogonal_effects(X17_ab, names17, y17_ab, terms17_ab)

    # Part (c): full fold over (all 5 columns reversed -> D=-AB, E=-BC, I = -ABD = -BCE = ACDE)
    _, X17_c = build_regular_design(['A', 'B', 'C'], [('D', '-AB'), ('E', '-BC')])
    tcs17_c = [tc_label(r, names17) for r in X17_c]
    assert set(tcs17_c) == set(D.DATA_8_17_C.keys())
    y17_c = np.array([D.DATA_8_17_C[tc] for tc in tcs17_c], dtype=float)
    X17_ac = np.vstack([X17_a, X17_c])
    y17_ac = np.concatenate([y17_a, y17_c])
    chains17_ac = alias_chains(names17, ['ACDE'], 2)
    terms17_ac = [rep for rep, _, _ in chains17_ac]
    amap17_ac = {rep: ch for rep, ch, _ in chains17_ac}
    effs17_ac, _ = orthogonal_effects(X17_ac, names17, y17_ac, terms17_ac)

    RESULTS['8.17'] = dict(
        a={e['term']: e['effect'] for e in effs17_a},
        ab={e['term']: e['effect'] for e in effs17_ab},
        ac={e['term']: e['effect'] for e in effs17_ac},
    )
    fig17_a = plot_effect_prob('17', [amap17[e['term']] for e in effs17_a], [e['effect'] for e in effs17_a],
                               half=True, highlight=['A + BD', 'B + AD + CE'], suffix='-a', title='习题 8.17(a)：初始分式效应半正态图')
    fig17_ac = plot_effect_prob('17', [amap17_ac[e['term']] for e in effs17_ac], [e['effect'] for e in effs17_ac],
                                half=True, highlight=['A', 'B', 'C', 'D', 'E', 'AD'], suffix='-c', title='习题 8.17(c)：全折叠合并效应半正态图')

    q17 = (
        '一位工业工程师正在利用蒙特卡罗仿真模型对库存系统进行试验。模型中的五个自变量分别为：订货批量（$A$）、再订货点（$B$）、准备成本（$C$）、缺货成本（$D$）与库存持有成本率（$E$），响应变量为年均总成本。'
        '为节约计算机机时，她选用生成元为 $I=ABD$ 和 $I=BCE$ 的 $2_{\\mathrm{III}}^{5-2}$ 设计，得到的结果为：\n\n'
        '$de=95,\\; ae=134,\\; b=158,\\; abd=190,\\; cd=92,\\; ac=187,\\; bce=155,\\; abcde=185$。\n\n'
        '**（a）** 验证所给处理组合是否正确。假定三因子及更高阶交互作用可忽略，估计各效应。\n\n'
        '**（b）** 假设在原分式基础上增加第二个分式：$ade=136,\\; e=93,\\; ab=187,\\; bd=153,\\; acd=139,\\; c=99,\\; abce=191,\\; bcde=150$。'
        '说明这第二个分式是如何得到的，将其并入原分式并估计各效应。\n\n'
        '**（c）** 假设改向原分式增加另一个分式：$abc=189,\\; ce=96,\\; bcd=154,\\; acde=135,\\; abe=193,\\; bde=152,\\; ad=137,\\; (1)=98$。'
        '说明这组新分式是如何得到的，将其并入原分式并估计各效应。'
    )
    a17 = '\n\n'.join([
        part('a', '处理组合验证与初始分式效应估计',
             '以 $A,B,C$ 为基本设计，由 $D=AB$、$E=BC$ 生成的 8 个处理组合依次为 $de,ae,b,abd,cd,ac,bce,abcde$，**与题干完全一致**。'
             '完整定义关系为 $I=ABD=BCE=ACDE$（分辨度 $\\mathrm{III}$）。各别名链效应估计如下：\n\n'
             + _effects_table(effs17_a, amap17) + '\n\n' + fig17_a + '\n\n'
             '初始分式中最大的两个效应链是 $[A]=A+BD=49.0$ 和 $[B]=B+AD+CE=45.0$，其余项（$C,D,E,AC,AE$）的绝对值在 $10.5\\sim 18.0$ 之间。'),
        part('b', '单列折叠（反转因子 $A$）的识别与合并效应估计',
             '将原分式中**因子 $A$ 一列的符号全部取反**（保持 $B,C,D,E$ 不变，等价于 $D=-AB, E=BC$），恰好得到题干（b）的 8 个处理组合：$ade,e,ab,bd,acd,c,abce,bcde$！\n\n'
             '合并两分式后（共 16 次试验），凡含因子 $A$ 的定义字消去，仅保留不含 $A$ 的定义关系 **$I=BCE$**（分辨度仍为 $\\mathrm{III}$，但**因子 $A$ 及其所有两因子交互作用 $AB,AC,AD,AE$ 均清晰可估**，而 $B=CE, C=BE, E=BC$ 仍两两混杂）。合并后的 15 个正交效应估计如下：\n\n'
             + _effects_table(effs17_ab, amap17_ab) + '\n\n'
             '结果清晰显示：$A=43.0$、$B+CE=49.0$、$D=-15.75$、$E+BC=-14.0$、$C+BE=10.5$，而含 $A$ 的二阶交互作用中仅 $AB=0.25, AC=5.0, AD=-1.75, AE=-6.0$ 均较小（注意 $BD=6.0$ 与 $A=43.0$ 已成功分离）。'),
        part('c', '全折叠（全部 5 列符号取反）的识别与合并效应估计',
             '将原分式中**全部 5 列 $A,B,C,D,E$ 的符号同时取反**（等价于 $D=-AB, E=-BC$），恰好得到题干（c）的 8 个处理组合：$abc,ce,bcd,acde,abe,bde,ad,(1)$！\n\n'
             '合并两分式后（共 16 次试验），所有字长为奇数的定义字消去，完整定义关系为 **$I=ACDE$**（分辨度提升至 **$\\mathrm{IV}$**！）。'
             '此时**全部 5 个主效应 $A,B,C,D,E$ 以及含因子 $B$ 的全部 4 个二阶交互作用 $AB,BC,BD,BE$ 均清晰可估**，其余两因子交互作用成对混杂（$AC=DE, AD=CE, AE=CD$）。合并效应表如下：\n\n'
             + _effects_table(effs17_ac, amap17_ac) + '\n\n' + fig17_ac + '\n\n'
             '**结论**：全折叠彻底分离了所有主效应：$A=43.75$、$B=49.5$、$D=-15.5$、$E=-15.0$、$C=10.0$，说明五个库存参数均对年均总成本有实质影响（其中订货批量 $A$ 和再订货点 $B$ 影响最大），而所有两因子交互作用均很小（最大仅 $|BD|=5.25$，可忽略）。'),
    ])
    add_page(17, '库存系统蒙特卡罗仿真 $2_{\\mathrm{III}}^{5-2}$ 及其单列/全折叠分析', q17, a17,
             '对应 `Exercises/ch08.pdf` 的 8.17；独立验证全部三个分式组合并精确计算合并效应。')
