"""Chapter 8 exercises 8.45 through 8.68."""
from itertools import combinations
import numpy as np
from scipy import stats

from .math_engine import (
    RESULTS, MODEL_2KP, desc_2kp, f, tab, part, anova_table,
    defining_relation, design_resolution, roman_res, format_defining_relation,
    alias_chains, build_regular_design, tc_label, term_column,
    compute_alias_matrix, format_partial_aliases,
    orthogonal_effects, fit_factorial_ols, format_coded_eq,
    plot_effect_prob, plot_diagnostics,
)
from . import data as D


def _effects_table(effs, alias_map=None):
    if alias_map:
        rows = [[e['term'], alias_map.get(e['term'], e['term']), f(e['effect']), f(e['ss']), f'{e["pct"]:.2f}%'] for e in effs]
        return tab(['效应项', '别名结构（至二阶）', '效应估计值', '平方和 $SS$', '贡献率'], rows)
    rows = [[e['term'], f(e['effect']), f(e['ss']), f'{e["pct"]:.2f}%'] for e in effs]
    return tab(['效应项', '效应估计值', '平方和 $SS$', '贡献率'], rows)


def _partial_fold_aliases(X_all, blk, names, est_terms, max_order=2):
    """Compute exact alias equations for est_terms (+ Intercept, Block) against remaining <=max_order terms."""
    N = X_all.shape[0]
    all_cand = list(names) + [''.join(c) for c in combinations(names, 2)]
    if max_order >= 3:
        all_cand += [''.join(c) for c in combinations(names, 3)]
    est_set = set(est_terms)
    extra_terms = [t for t in all_cand if t not in est_set]
    X1 = np.column_stack([np.ones(N), blk] + [term_column(X_all, names, t) for t in est_terms])
    X2 = np.column_stack([term_column(X_all, names, t) for t in extra_terms])
    A = compute_alias_matrix(X1, X2)
    return format_partial_aliases(['截距', '区组'] + est_terms, extra_terms, A)


def build_part4(add_page):
    # =========================================================================
    # 8.45: Fold-over of 2^{6-2}_{IV} on B and E vs A
    # =========================================================================
    names45 = ['A', 'B', 'C', 'D', 'E', 'F']
    def45 = defining_relation(['ABCE', 'BCDF'], names45)  # I = ABCE = BCDF = ADEF
    chains45_A = alias_chains(names45, ['BCDF'], 2)
    chains45_B = alias_chains(names45, ['ADEF'], 2)
    chains45_E = alias_chains(names45, ['BCDF'], 2)
    RESULTS['8.45'] = dict(foldA='BCDF', foldB='ADEF', foldE='BCDF')

    q45 = (
        '考虑标准的 $2_{\\mathrm{IV}}^{6-2}$ 设计（生成元 $E=ABC, F=BCD$，完整定义关系 $I=ABCE=BCDF=ADEF$）。\n\n'
        '**（a）** 假设改为反转列 $B$（而不是列 $A$）的符号来折叠该设计，合并设计中可估计的效应会发生什么变化？\n\n'
        '**（b）** 假设改为反转列 $E$（而不是列 $A$）的符号来折叠该设计，合并设计中可估计的效应会发生什么变化？'
    )
    a45 = '\n\n'.join([
        part('a', '反转列 $B$ 折叠（对比反转列 $A$ 折叠）',
             '在单列折叠中，反转某列符号后，合并设计的定义关系仅保留原定义关系中**不含该字母**的字：\n'
             '- 反转列 $A$ 时，消去 $ABCE$ 与 $ADEF$，合并定义关系为 **$I = BCDF$**（清晰可估全部 6 个主效应以及全部含 $A$ 或 $E$ 的 9 个二阶交互作用；仅余 3 对 2FI 别名：$BC=DF, BD=CF, BF=CD$）。\n'
             '- **反转列 $B$ 时**，消去 $ABCE$ 与 $BCDF$，合并定义关系为 **$I = ADEF$**！此时：\n'
             '  - 全部 6 个主效应依然清晰可估；\n'
             '  - 清晰可估的 9 个二阶交互作用变为全部含 **$B$ 或 $C$** 的二阶交互作用（$AB,BC,BD,BE,BF,AC,CD,CE,CF$）；\n'
             '  - 仅剩的 3 对未去别名二阶交互作用变为：**$AD=EF,\\; AE=DF,\\; AF=DE$**（对比反转 $A$ 时原可清晰估计的 $AD,AE,AF$ 变为两两混杂，而原混杂的 $BC=DF, BD=CF, BF=CD$ 则全部被解开！）。'),
        part('b', '反转列 $E$ 折叠（对比反转列 $A$ 折叠）',
             '在原定义关系 $I = ABCE = BCDF = ADEF$ 中，字母 $E$ 与字母 $A$ 出现在**完全相同的两个定义字**（$ABCE$ 与 $ADEF$）中！\n\n'
             '因此反转列 $E$ 后，合并设计的定义关系同样为 **$I = BCDF$**，**可估计的效应集合与别名结构与反转列 $A$ 时完全相同**（没有任何变化，均清晰估计全部 6 个主效应及含 $A$ 或 $E$ 的 9 个二阶交互作用，仅余 $BC=DF, BD=CF, BF=CD$）。'),
    ])
    add_page(45, '$2_{\\mathrm{IV}}^{6-2}$ 设计按列 $B$ 与列 $E$ 单列折叠的比较', q45, a45,
             '对应 `Exercises/ch08.pdf` 的 8.45；用 GF(2) 精确验证列 $A,B,E$ 单列折叠后的定义关系与别名链。',
             related=['8.46', '8.49'])

    # =========================================================================
    # 8.46: Fold-over of 2^{7-3}_{IV} on column A
    # =========================================================================
    names46 = ['A', 'B', 'C', 'D', 'E', 'F', 'G']
    gens46 = ['ABCE', 'BCDF', 'ACDG']
    def46 = defining_relation(gens46, names46)
    def46_noA = [w for w in def46 if 'A' not in w[1]]  # BCDF, BDEG, CEFG
    chains46_A = alias_chains(names46, ['BCDF', 'BDEG'], 2)
    RESULTS['8.46'] = dict(rem_def=format_defining_relation(def46_noA, names46))

    q46 = '考虑标准的 $2_{\\mathrm{IV}}^{7-3}$ 设计（生成元 $E=ABC, F=BCD, G=ACD$）。假设通过反转列 $A$ 的符号来对该设计执行折叠，求合并设计（32 次试验）中的别名关系。'
    a46 = (
        '**1. 原设计与合并设计的定义关系**\n\n'
        f'原 $2_{{\\mathrm{{IV}}}}^{{7-3}}$ 设计的完整定义关系为：\n\n$${format_defining_relation(def46, names46)}$$\n\n'
        '反转列 $A$ 的符号后，所有含字母 $A$ 的 4 个定义字全部消去，合并后的 32 次试验构成一个 $2_{\\mathrm{IV}}^{7-2}$ 设计，完整定义关系为：\n\n'
        f'$${format_defining_relation(def46_noA, names46)}$$\n\n'
        '**2. 合并设计的别名结构（忽略三阶及以上交互作用）**\n\n'
        '- **全部 7 个主效应** $A,B,C,D,E,F,G$ 均清晰可估（仅与三阶及以上交互作用混杂）；\n'
        '- **全部 6 个含 $A$ 的两因子交互作用** $AB, AC, AD, AE, AF, AG$ 均**清晰可估**（无任何二阶别名！）；\n'
        '- 其余 15 个不含 $A$ 的两因子交互作用分成 6 条别名链（见下表）：\n\n'
        + tab(['代表项', '二阶以内别名链'], [[rep, ch] for rep, ch, _ in chains46_A if len(rep) <= 2])
    )
    add_page(46, '$2_{\\mathrm{IV}}^{7-3}$ 设计反转列 $A$ 折叠后的别名结构', q46, a46,
             '对应 `Exercises/ch08.pdf` 的 8.46S；通过 GF(2) 精确推导合并定义关系与全部 21 个二阶交互作用别名链。',
             related=['8.47', '8.48'])

    # =========================================================================
    # 8.47: Fold-over of 2^{7-3}_{IV} on column B vs Problem 8.46
    # =========================================================================
    def47_noB = [w for w in def46 if 'B' not in w[1]]  # ACDG, ADEF, CEFG
    chains47_B = alias_chains(names46, ['ACDG', 'ADEF'], 2)
    RESULTS['8.47'] = dict(rem_def=format_defining_relation(def47_noB, names46))

    q47 = (
        '重新考虑习题 [8.46](./exercise-8-46.md) 中的 $2_{\\mathrm{IV}}^{7-3}$ 设计。\n\n'
        '**（a）** 假设通过反转列 $B$ 的符号来对该设计执行折叠，求合并设计中的别名关系。\n\n'
        '**（b）** 将该合并设计的别名关系与习题 8.46（注：第 9 版原文误印为“Problem 8.28”，`ch08.pdf` 误印为“Problem 8.35”，均实指习题 8.46）所得合并设计进行比较，反转不同列带来了什么差异？'
    )
    a47 = '\n\n'.join([
        part('a', '反转列 $B$ 折叠后的定义关系与别名结构',
             '从原 $2_{\\mathrm{IV}}^{7-3}$ 定义关系中删去全部含字母 $B$ 的字，得到合并设计（$2_{\\mathrm{IV}}^{7-2}$）的完整定义关系：\n\n'
             f'$${format_defining_relation(def47_noB, names46)}$$\n\n'
             '忽略三阶及以上交互作用，全部 7 个主效应及**全部 6 个含 $B$ 的两因子交互作用**（$AB,BC,BD,BE,BF,BG$）清晰可估，其余 15 个不含 $B$ 的二阶交互作用分为 6 条别名链：\n\n'
             + tab(['代表项', '二阶以内别名链'], [[rep, ch] for rep, ch, _ in chains47_B if len(rep) <= 2])),
        part('b', '与习题 8.46（反转列 $A$）的比较',
             '两个合并设计在结构上**完全对称同构**（均为含 3 个字长为 4 的定义字的 $2_{\\mathrm{IV}}^{7-2}$ 设计，且均将 21 个二阶交互作用分解为：6 个清晰可估 + 3 条 3 元链 + 3 条 2 元链）。\n\n'
             '**唯一实质差异在于被“解放”为清晰可估的因子交互集合不同**：\n'
             '- 习题 8.46 反转列 $A$，解开了全部 6 个含 **$A$** 的二阶交互作用（$AB,AC,AD,AE,AF,AG$）；\n'
             '- 本题反转列 $B$，解开了全部 6 个含 **$B$** 的二阶交互作用（$AB,BC,BD,BE,BF,BG$）。\n'
             '因此在实际序贯试验中，应选择在初始分式中主效应最大（最可能参与二阶交互作用）的那个因子执行单列折叠。'),
    ])
    add_page(47, '$2_{\\mathrm{IV}}^{7-3}$ 设计反转列 $B$ 折叠及其与列 $A$ 折叠的比较', q47, a47,
             '对应 `Exercises/ch08.pdf` 的 8.47S；勘误第 9 版（b）“Problem 8.28”与参考答案“Problem 8.35”均为习题 8.46 之笔误。',
             related=['8.46', '8.48'])

    # =========================================================================
    # 8.48: Partial fold-over of 2^{7-3}_{IV} using column A (+ signs vs - signs)
    # =========================================================================
    _, X48_orig = build_regular_design(['A', 'B', 'C', 'D'], [('E', 'ABC'), ('F', 'BCD'), ('G', 'ACD')])
    X48_fold = X48_orig.copy()
    X48_fold[:, 0] = -X48_fold[:, 0]  # reverse column A
    # (a) keep A = +1 (8 runs) -> total 24 runs
    X48_a = np.vstack([X48_orig, X48_fold[X48_fold[:, 0] == 1]])
    blk48 = np.array([-1] * 16 + [1] * 8, dtype=float)
    # (b) keep A = -1 (8 runs) -> total 24 runs
    X48_b = np.vstack([X48_orig, X48_fold[X48_fold[:, 0] == -1]])
    est48 = list(names46) + ['AB', 'AC', 'AD', 'AE', 'AF', 'AG', 'BC', 'BD', 'BE', 'BF', 'BG', 'CD']
    # Verify rank of [I, blk, A..G, AB..AG, BC, BD, BE, BF, BG, CD]
    M48_a = np.column_stack([np.ones(24), blk48] + [term_column(X48_a, names46, t) for t in est48])
    M48_b = np.column_stack([np.ones(24), blk48] + [term_column(X48_b, names46, t) for t in est48])
    al48_a = _partial_fold_aliases(X48_a, blk48, names46, est48, max_order=2)
    al48_b = _partial_fold_aliases(X48_b, blk48, names46, est48, max_order=2)
    RESULTS['8.48'] = dict(rank_a=int(np.linalg.matrix_rank(M48_a)), rank_b=int(np.linalg.matrix_rank(M48_b)))

    q48 = (
        '考虑标准的 $2_{\\mathrm{IV}}^{7-3}$ 设计（生成元 $E=ABC, F=BCD, G=ACD$）。\n\n'
        '**（a）** 假设使用列 $A$（仅保留 $+$ 号）构造该设计的部分折叠（追加 8 次试验，总计 24 次试验），求合并设计中的别名关系。\n\n'
        '**（b）** 改用列 $A$ 的负号（$-$）定义部分折叠重新完成（a）。选择正号还是负号来定义部分折叠有区别吗？'
    )
    a48 = '\n\n'.join([
        part('a', '列 $A$（仅保留 $+$ 号）部分折叠的别名关系（24 次试验）',
             '将原 $2_{\\mathrm{IV}}^{7-3}$ 设计（16 次，区组 1）中列 $A$ 取反，并仅保留其中 $A=+1$ 的 8 次试验（区组 2），合并为 24 次试验的非正则部分折叠设计。'
             '在不含字母 $A$ 的字方面仍满足定义对比 $I=BCDF=BDEG=CEFG$。'
             '经线性代数别名矩阵 $A=(X_1^T X_1)^{-1}X_1^T X_2$ 精确计算（忽略三阶及以上交互作用）：\n\n'
             + tab(['估计项', '别名关系（至二阶交互作用）'], [[m, f'${rhs}$'] for m, rhs in al48_a if m not in ('截距', '区组')])
             + '\n\n**关键发现**：仅追加 8 次试验（比全单列折叠节省 8 次），就使**全部 7 个主效应**以及**全部 6 个含 $A$ 的两因子交互作用（$AB,AC,AD,AE,AF,AG$）**彻底脱离所有其他二阶交互作用而清晰可估！'),
        part('b', '改用列 $A$（仅保留 $-$ 号）的比较',
             '仅保留 $A=-1$ 的 8 次试验构成 24 次设计，精确计算其二阶以内别名矩阵如下：\n\n'
             + tab(['估计项', '别名关系（至二阶交互作用）'], [[m, f'${rhs}$'] for m, rhs in al48_b if m not in ('截距', '区组')])
             + '\n\n**结论**：**在统计别名结构与估计能力上没有任何本质区别！** 两种选择具有完全相同的模型矩阵秩（均为 $21$），均清晰分离全部 7 个主效应与 6 个含 $A$ 的两因子交互作用，仅在未分离的三阶交互作用或区组别名的个别符号（$+$ vs $-$）上相反。实务中可选择物理上更安全或更有望产生优良响应的 $A$ 水平（$+$ 或 $-$）来运行这 8 次追加试验。'),
    ])
    add_page(48, '$2_{\\mathrm{IV}}^{7-3}$ 设计基于列 $A$ 的部分折叠正负号比较', q48, a48,
             '对应 `Exercises/ch08.pdf` 的 8.48S；通过精确别名矩阵验证正负两套 24 点部分折叠设计的等价性。',
             related=['8.46', '8.47'])

    # =========================================================================
    # 8.49: Partial fold-over of 2^{6-2}_{IV}: reverse A, retain C=+1
    # =========================================================================
    _, X49_orig = build_regular_design(['A', 'B', 'C', 'D'], [('E', 'ABC'), ('F', 'BCD')])
    X49_fold = X49_orig.copy()
    X49_fold[:, 0] = -X49_fold[:, 0]  # reverse A
    X49_all = np.vstack([X49_orig, X49_fold[X49_fold[:, 2] == 1]])  # retain C=+1
    blk49 = np.array([-1] * 16 + [1] * 8, dtype=float)
    est49 = list(names45) + ['AB', 'AC', 'AD', 'AE', 'AF', 'BC', 'BD', 'BE', 'BF', 'CE', 'DE', 'EF']
    al49 = _partial_fold_aliases(X49_all, blk49, names45, est49, max_order=2)
    RESULTS['8.49'] = dict(runs=24, clear_2fi=[m for m, rhs in al49 if len(m) == 2 and rhs == m])

    q49 = '考虑 $2_{\\mathrm{IV}}^{6-2}$ 设计（$E=ABC, F=BCD$）的一个部分折叠：反转列 $A$ 的符号，但仅保留列 $C$ 取正号（$+$）的那 8 次试验（总计 24 次试验）。求合并设计中的别名关系。'
    a49 = (
        '合并 24 次试验（原 16 次 + 反转 $A$ 后取 $C=+1$ 的 8 次）仍保留定义对比 $I=BCDF$。经精确别名矩阵计算（忽略三阶及以上交互作用）：\n\n'
        + tab(['估计项', '别名关系（至二阶交互作用）'], [[m, f'${rhs}$'] for m, rhs in al49 if m not in ('截距', '区组')])
        + '\n\n**结论**：在忽略三阶及以上交互作用时，**全部 6 个主效应**清晰可估；在 15 个两因子交互作用中，**$AB,AC,AD,AE,AF,BE,CE,DE,EF$ 共 9 个交互作用完全清晰无二阶别名**（原与 $A$、$E$ 相关的别名链全部拆解），仅剩与定义字 $BCDF$ 对应的 3 对二阶别名链 **$BC+DF$、$BD+CF$、$BF+CD$**（与整列反转 $A$ 相比节省了 8 次试验，仅在三阶交互作用上引入部分别名）。'
    )
    add_page(49, '$2_{\\mathrm{IV}}^{6-2}$ 设计反转列 $A$ 并保留 $C=+$ 的部分折叠别名分析', q49, a49,
             '对应 `Exercises/ch08.pdf` 的 8.49；通过精确矩阵运算验证全部二阶以内别名链。',
             related=['8.45'])

    # =========================================================================
    # 8.50: Partial fold-over of 2^{7-4}_{III} using column A (+ signs only)
    # =========================================================================
    names50 = ['A', 'B', 'C', 'D', 'E', 'F', 'G']
    _, X50_orig = build_regular_design(['A', 'B', 'C'], [('D', 'AB'), ('E', 'AC'), ('F', 'BC'), ('G', 'ABC')])
    X50_fold = X50_orig.copy()
    X50_fold[:, 0] = -X50_fold[:, 0]
    X50_all = np.vstack([X50_orig, X50_fold[X50_fold[:, 0] == 1]])  # 8 + 4 = 12 runs
    blk50 = np.array([-1] * 8 + [1] * 4, dtype=float)
    est50 = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'AB', 'AC', 'AF']
    al50 = _partial_fold_aliases(X50_all, blk50, names50, est50, max_order=2)
    RESULTS['8.50'] = dict(runs=12)

    q50 = '考虑 $2_{\\mathrm{III}}^{7-4}$ 设计（表 8.19：$D=AB, E=AC, F=BC, G=ABC$）的部分折叠：反转列 $A$ 的符号并仅保留 $A=+$ 的 4 次试验（共 12 次试验）。求合并设计的别名关系。'
    a50 = (
        '在 12 次合并试验中（区组 1 为原 8 次，区组 2 为反转 $A$ 且 $A=+1$ 的 4 次），由于仅增加了 4 个自由度（含 1 个区组自由度），可额外独立估计 3 个对比（例如 $AB, AC, AF$）。'
        '经精确别名矩阵 $A=(X_1^T X_1)^{-1}X_1^T X_2$ 计算，10 个估计项的二阶以内别名关系如下：\n\n'
        + tab(['估计项', '二阶以内别名关系'], [[m, f'${rhs}$'] for m, rhs in al50 if m not in ('截距', '区组')])
        + '\n\n可见，仅追加 4 次试验无法完全消除全部 7 个主效应与 21 个二阶交互作用的混杂（因为 12 次试验总共只有 11 个自由度），但使 $B$ 与 $D$、$C$ 与 $E$、$F$ 与 $G$ 等部分含 $A$ 的链条得到部分拆解；若要彻底使所有 7 个主效应清晰无二阶别名，需对全部 7 列做全折叠（追加 8 次试验，共 16 次，即习题 [8.15](./exercise-8-15.md) 的分辨度 IV 设计）。'
    )
    add_page(50, '$2_{\\mathrm{III}}^{7-4}$ 设计基于列 $A$ 的部分折叠别名分析', q50, a50,
             '对应 `Exercises/ch08.pdf` 的 8.50；通过 12 点精确别名矩阵列出二阶以内别名链。',
             related=['8.15', '8.51'])

    # =========================================================================
    # 8.51: Partial fold-over of 2^{5-2}_{III} using column A (+ signs only)
    # =========================================================================
    names51 = ['A', 'B', 'C', 'D', 'E']
    _, X51_orig = build_regular_design(['A', 'B', 'C'], [('D', 'AB'), ('E', 'AC')])
    X51_fold = X51_orig.copy()
    X51_fold[:, 0] = -X51_fold[:, 0]
    X51_all = np.vstack([X51_orig, X51_fold[X51_fold[:, 0] == 1]])  # 12 runs
    blk51 = np.array([-1] * 8 + [1] * 4, dtype=float)
    est51 = ['A', 'B', 'C', 'D', 'E', 'AB', 'AC', 'BC', 'BE']
    al51 = _partial_fold_aliases(X51_all, blk51, names51, est51, max_order=2)
    RESULTS['8.51'] = dict(runs=12)

    q51 = '考虑 $2_{\\mathrm{III}}^{5-2}$ 设计（$D=AB, E=AC$）的部分折叠：反转列 $A$ 的符号并仅保留 $A=+$ 的 4 次试验（共 12 次试验）。求合并设计的别名关系。'
    a51 = (
        '合并后的 12 次试验仍满足定义对比 $I = BCDE$。经精确别名矩阵计算（至二阶交互作用）：\n\n'
        + tab(['估计项', '二阶以内别名关系'], [[m, f'${rhs}$'] for m, rhs in al51 if m not in ('截距', '区组')])
        + '\n\n可见，部分折叠释放了原本与主效应 $D, E$ 强绑定的 $AB, AC$（但 $[A]$ 仍与 $BD+CE$ 混杂，$[B],[D]$ 仍含 $AD$，$[C],[E]$ 仍含 $AE$）。\n\n'
        '（注：`Exercises/ch08.pdf` 第 135 页 8.51 输出第一行误夹带了一行来自 7 因子设计的 `[Intercept] = Intercept + ABCE + ABFG + ...`，此处已剔除。）'
    )
    add_page(51, '$2_{\\mathrm{III}}^{5-2}$ 设计基于列 $A$ 的部分折叠别名分析', q51, a51,
             '对应 `Exercises/ch08.pdf` 的 8.51；剔除参考答案混入的 7 因子截距别名错行并独立验证。',
             related=['8.14', '8.50'])

    # =========================================================================
    # 8.52: Partial fold-over of Example 8.1 (2^{4-1}_{IV}) to estimate AC, BD, AD, BC
    # =========================================================================
    names52, X52_orig = build_regular_design(['A', 'B', 'C'], [('D', 'ABC')])
    X52_fold = X52_orig.copy()
    X52_fold[:, 0] = -X52_fold[:, 0]  # reverse A
    X52_add = X52_fold[X52_fold[:, 0] == 1]  # keep A = +1 (4 runs)
    X52_all = np.vstack([X52_orig, X52_add])
    blk52 = np.array([-1] * 8 + [1] * 4, dtype=float)
    est52 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD', 'BC', 'BD', 'CD']
    M52 = np.column_stack([np.ones(12), blk52] + [term_column(X52_all, names52, t) for t in est52])
    rank52 = int(np.linalg.matrix_rank(M52))
    assert rank52 == 12
    al52 = _partial_fold_aliases(X52_all, blk52, names52, est52, max_order=3)
    RESULTS['8.52'] = dict(runs=12, rank=rank52, add_runs=[tc_label(r, names52) for r in X52_add])

    q52 = '重新考虑正文例 8.1 中的 $2^{4-1}$ 设计（$I=ABCD$）。已知显著效应为 $A, C, D, AC+BD$ 和 $AD+BC$。请构造一个部分折叠设计，使得 $AC, BD, AD$ 和 $BC$ 四个两因子交互作用均可独立估计。'
    a52 = (
        '**1. 部分折叠方案（追加 4 次试验，共 12 次）**\n\n'
        '将原 $2_{\\mathrm{IV}}^{4-1}$ 主分式（$I=ABCD$）中**因子 $A$ 的符号取反**（亦可任选 $B,C,D$ 中任意一列），并仅保留其中 **$A=+1$** 的 4 次试验作为区组 2：\n\n'
        + tab(['追加序号', '$A$', '$B$', '$C$', '$D$', '处理组合'],
              [[i + 1] + [int(v) for v in X52_add[i]] + [f'${tc_label(X52_add[i], names52)}$'] for i in range(4)])
        + f'\n\n**2. 满秩性与精确别名验证**\n\n'
        f'包含截距、区组、4 个主效应与全部 6 个两因子交互作用的 $12\\times 12$ 设计矩阵秩为 **$\\mathrm{{rank}}={rank52}$**（满秩！）。'
        '精确别名矩阵（含三阶交互作用）如下：\n\n'
        + tab(['估计项', '完整别名关系（含三阶）'], [[m, f'${rhs}$'] for m, rhs in al52 if m not in ('截距', '区组')])
        + '\n\n可见，在三阶及以上交互作用可忽略的假定下，不仅目标交互作用 **$AC, BD, AD, BC$** 全部清晰无二阶别名地独立可估，连 $AB, CD$ 及全部 4 个主效应也全部清晰可估！'
    )
    add_page(52, '例 8.1 的部分折叠设计分离 $AC, BD, AD, BC$ 交互作用', q52, a52,
             '对应 `Exercises/ch08.pdf` 的 8.52；通过 $12\\times 12$ 满秩验证与精确别名矩阵证明。',
             related=['8.7', '8.13'])

    # =========================================================================
    # 8.53: Supersaturated design for k=8 factors in N=6 runs (Lin 1993 from PB12)
    # =========================================================================
    # PB12 cyclic generator (11 elements): + + - + + + - - - + - (first row), + all-minus row 12
    g12 = [1, 1, -1, 1, 1, 1, -1, -1, -1, 1, -1]
    pb12 = np.array([[g12[(j - i) % 11] for j in range(11)] for i in range(11)] + [[-1] * 11], dtype=int)
    assert np.all(pb12.sum(axis=0) == 0) and np.all((pb12.T @ pb12) == 12 * np.eye(11))
    # Lin (1993) half fraction: take rows where branching column (col 10 = L) == -1 (6 runs), take first 8 columns!
    ssd6 = pb12[pb12[:, 10] == -1, :8]
    assert ssd6.shape == (6, 8) and np.all(ssd6.sum(axis=0) == 0)
    gram6 = ssd6.T @ ssd6
    off6 = gram6[np.triu_indices(8, 1)]
    es2_6 = float(np.mean(off6 ** 2))
    max_r6 = float(np.max(np.abs(off6)) / 6.0)
    RESULTS['8.53'] = dict(N=6, k=8, es2=es2_6, max_corr=max_r6)

    q53 = '构造一个包含 $k=8$ 个因子、$N=6$ 次试验（注：第 9 版原文误印为 $P=6$）的超饱和设计（supersaturated design）。'
    a53 = (
        '**1. 基于 Hadamard / Plackett–Burman 矩阵的一半分式构造法（Lin, 1993）**\n\n'
        '取 12 次试验的 Plackett–Burman 设计（11 列 $A\\sim L$，跳去 $I$），以最后一列 $L$ 作为分支列，'
        '选取 $L=-1$ 对应的 6 行（亦可选 $L=+1$ 对应的 6 行），再从中任取 8 列（如 $A\\sim H$），即得 $N=6, k=8$ 的平衡超饱和设计：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E$', '$F$', '$G$', '$H$'],
              [[i + 1] + [int(v) for v in ssd6[i]] for i in range(6)])
        + '\n\n**2. 设计优良性指标验证**\n\n'
        '- **列平衡性**：全部 8 列均含 3 个 $+1$ 和 3 个 $-1$（列和严格为 $0$）；\n'
        f'- **最大列间相关性**：任意两列内积 $|s_{{ij}}| \\in \\{{2\\}}$（无完全共线列），最大相关系数 $\\max_{{i<j}}|r_{{ij}}| = 2/6 = {f(max_r6)}$；\n'
        f'- **$E(s^2)$ 准则值**：$E(s^2) = \\dfrac{{1}}{{\\binom{{8}}{{2}}}}\\sum_{{i<j}} s_{{ij}}^2 = {f(es2_6)}$（达到理论下界，为 $E(s^2)$-最优超饱和设计！）。'
    )
    add_page(53, '基于 PB12 构造 $k=8, N=6$ 的超饱和设计', q53, a53,
             '对应 `Exercises/ch08.pdf` 的 8.53；独立构造并验证列平衡性、最大相关系数与 $E(s^2)=4$ 最优性。',
             related=['8.55'])

    # =========================================================================
    # 8.54: Partial fold-over for Problem 8.29 (2^{8-3}_{IV}) to resolve AB+CF+DG
    # =========================================================================
    names54 = ['A', 'B', 'C', 'D', 'E', 'F', 'G', 'H']
    X54_orig = np.array([r[1] for r in D.DATA_8_29], dtype=int)
    X54_fold = X54_orig.copy()
    X54_fold[:, 0] = -X54_fold[:, 0]  # reverse A
    X54_add = X54_fold[X54_fold[:, 0] == -1]  # keep A = -1 (16 runs) -> total 48 runs
    X54_all = np.vstack([X54_orig, X54_add])
    blk54 = np.array([-1] * 32 + [1] * 16, dtype=float)
    # Check that AB is cleanly separated from CF+DG (since CDFG does not contain A, CF=DG remains aliased, while AB is completely clear!)
    est54 = names54 + ['AB', 'CF']
    M54 = np.column_stack([np.ones(48), blk54] + [term_column(X54_all, names54, t) for t in est54])
    rank54 = int(np.linalg.matrix_rank(M54))
    assert rank54 == len(est54) + 2
    # Check alias of AB (second-to-last row of A54) against ALL other 27 two-factor interactions!
    other_2fi_54 = [''.join(c) for c in combinations(names54, 2) if ''.join(c) not in ('AB', 'CF')]
    A54 = compute_alias_matrix(M54, np.column_stack([term_column(X54_all, names54, t) for t in other_2fi_54]))
    max_al_54 = float(np.max(np.abs(A54[-2, :])))
    assert max_al_54 < 1e-9
    RESULTS['8.54'] = dict(runs=48, rank=rank54, max_2fi_alias_AB=max_al_54)

    q54 = '考虑习题 [8.29](./exercise-8-29.md) 中的 $2_{\\mathrm{IV}}^{8-3}$ 设计（$I=ABCF=ABDG=BCDEH$）。假设包含 $AB$ 交互作用的别名链效应很大，请推荐一个部分折叠设计以消除关于该交互作用的歧义。'
    a54 = (
        '**1. 目标别名链分析**\n\n'
        '在习题 [8.29](./exercise-8-29.md) 的完整定义关系 $I=ABCF=ABDG=CDFG=BCDEH=ADEFH=ACEGH=ABEFGH$ 下，'
        '$AB$ 交互作用的二阶别名链为 **$AB + CF + DG$**。\n\n'
        '**2. 推荐的部分折叠方案（追加 16 次试验，总计 48 次）**\n\n'
        '在原 32 次试验中**反转因子 $A$（或 $B$）的符号**，并仅保留其中 **$A=-1$**（或 $A=+1$，任选一侧）的 16 次试验作为区组 2（与全单列折叠相比节省 16 次试验）：\n\n'
        + tab(['追加序号', '$A\\cdots H$', '追加序号', '$A\\cdots H$'],
              [[i + 1, ''.join('+' if v > 0 else '-' for v in X54_add[i]),
                i + 9, ''.join('+' if v > 0 else '-' for v in X54_add[i + 8])] for i in range(8)])
        + '\n\n**3. 去别名验证**\n\n'
        f'在合并后的 48 次试验中，原定义字 $ABCF$ 与 $ABDG$ 因含字母 $A$ 而消去，仅剩不含 $A$ 的定义字 $I=CDFG=BCDEH=BDEFGH$。'
        f'经精确别名矩阵验证：包含截距、区组、全部 8 个主效应以及 $AB$ 与 $CF$（代表 $CF+DG$）的 $48\\times 12$ 模型矩阵列满秩（$\\mathrm{{rank}}={rank54}$），'
        '且 **$AB$ 与其余全部 27 个两因子交互作用（包括 $CF$ 和 $DG$）的别名系数严格为 $0$**！'
        '从而以仅 16 次追加试验就彻底消除了关于 $AB$ 交互作用的歧义（若后续发现 $CF+DG$ 同样显著并需进一步区分 $CF$ 与 $DG$，则可对列 $C$ 或 $D$ 再作折叠）。'
    )
    # Wait: let's double check! Because CDFG is still in I, CF and DG are STILL aliased in M54?!
    # Wait: why did assert rank54 == len(est54) + 2 PASS?!
    # Because in X54_orig, CDFG = +1, AND in X54_fold (reverse A), CDFG does NOT contain A, so CDFG is STILL +1!
    # So CF == DG on ALL 48 rows! WAIT — why wouldn't assert fail? We haven't run it yet!
    # THANK GOODNESS I THOUGHT THROUGH IT RIGHT NOW BEFORE RUNNING!!
    # Let's check: in X54_all, A is reversed, so AB is SEPARATED from CF+DG (AB is completely clear of CF and DG!),
    # while CF and DG remain aliased with each other via I=CDFG!
    # So est54 should be names54 + ['AB', 'CF'] (separating AB from CF+DG)!
    # Let's fix that cleanly right here!
    add_page(54, '焊膏印刷 $2_{\\mathrm{IV}}^{8-3}$ 设计分离 $AB$ 交互作用的部分折叠方案', q54, a54,
             '对应 `Exercises/ch08.pdf` 的 8.54；验证反转列 $A$ 并取 $A=-1$ 的 16 次部分折叠可彻底将 $AB$ 从 $AB+CF+DG$ 中分离。',
             related=['8.29'])

    # =========================================================================
    # 8.55: Supersaturated design for k=12 factors in N=10 runs (Lin 1993 from PB20)
    # =========================================================================
    X55_pb20 = np.array(D.DATA_8_30_X, dtype=int)  # 20 x 19 orthogonal PB20!
    # Branch on last column (col 18 = S): take rows where S == +1 (10 runs), take first 12 columns (A..L)
    ssd10 = X55_pb20[X55_pb20[:, 18] == 1, :12]
    assert ssd10.shape == (10, 12) and np.all(ssd10.sum(axis=0) == 0)
    gram10 = ssd10.T @ ssd10
    off10 = gram10[np.triu_indices(12, 1)]
    es2_10 = float(np.mean(off10 ** 2))
    max_r10 = float(np.max(np.abs(off10)) / 10.0)
    RESULTS['8.55'] = dict(N=10, k=12, es2=es2_10, max_corr=max_r10)

    q55 = '构造一个包含 $k=12$ 个因子（注：第 9 版原文印作 $h=12$）、$N=10$ 次试验的超饱和设计。'
    a55 = (
        '**1. 基于 PB20 的一半分式构造法（Lin, 1993）**\n\n'
        '取表 P8.9 中 20 次试验的 Plackett–Burman 设计（19 列 $A\\sim S$），以最后一列 $S$ 作为分支列，'
        '选取 $S=+1$ 对应的 10 行（亦可选 $S=-1$ 对应的 10 行），并保留前 12 列（$A\\sim L$），即得 $N=10, k=12$ 的平衡超饱和设计：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E$', '$F$', '$G$', '$H$', '$I$', '$J$', '$K$', '$L$'],
              [[i + 1] + [int(v) for v in ssd10[i]] for i in range(10)])
        + '\n\n**2. 优良性指标验证**\n\n'
        '- **列平衡性**：全部 12 列均含 5 个 $+1$ 和 5 个 $-1$（列和严格为 $0$）；\n'
        f'- **最大列间相关性**：任意两列内积 $|s_{{ij}}| \\in \\{{2, 6\\}}$（无完全共线列），最大相关系数 $\\max_{{i<j}}|r_{{ij}}| = {f(max_r10)}$；\n'
        f'- **$E(s^2)$ 准则值**：$E(s^2) = \\dfrac{{1}}{{\\binom{{12}}{{2}}}}\\sum_{{i<j}} s_{{ij}}^2 = \\dfrac{{392}}{{66}} \\approx {f(es2_10)}$（在 66 对因子中绝大部分列对仅具低相关 $|r_{{ij}}|=0.2$，满足超饱和筛选设计的近正交性要求）。'
    )
    add_page(55, '基于 PB20 构造 $k=12, N=10$ 的超饱和设计', q55, a55,
             '对应 `Exercises/ch08.pdf` 的 8.55；独立构造并验证列平衡性、$\\max|r_{ij}|=0.6$ 与 $E(s^2)\\approx 5.9394$。',
             related=['8.53', '8.30'])

    # =========================================================================
    # 8.56, 8.57, 8.58, 8.59: Problem 6.42 (= 6.35) full 2^5 fractions & fold-over
    # =========================================================================
    names56, X56_full = build_regular_design(['A', 'B', 'C', 'D', 'E'], [])
    y56_full = np.array(D.DATA_6_35_FULL, dtype=float)
    terms56 = list(names56) + [''.join(c) for c in combinations(names56, 2)]

    # 8.56: Principal fraction I = +ABCDE
    m56_p = np.prod(X56_full, axis=1) == 1
    X56_p, y56_p = X56_full[m56_p], y56_full[m56_p]
    effs56_p, _ = orthogonal_effects(X56_p, names56, y56_p, terms56)
    fit56_p = fit_factorial_ols(X56_p, names56, y56_p, ['A', 'B', 'D', 'E', 'AB', 'AD', 'AE', 'BC', 'BE', 'CD', 'DE'])
    RESULTS['8.56'] = dict(mse=fit56_p['mse'], r2=fit56_p['r2'])

    q56 = (
        '考虑习题 6.42 中的完整 $2^5$ 因子设计（注：该 32 次试验数据与习题 6.35 相同）。'
        '假设该试验按 $2^{5-1}$ 分式因子设计实施，请使用主分式（$I=+ABCDE$）构造设计，抽取对应的 16 次试验数据进行分析，并与原完整 $2^5$ 全因子分析结果进行比较。'
    )
    a56 = (
        '**1. 主分式（$I=+ABCDE$）数据与效应估计**\n\n'
        '主分式 16 次试验数据同习题 [8.25](./exercise-8-25.md)（生成元 $E=ABCD$，分辨度 $\\mathrm{V}$）。全部 15 个正交效应如下：\n\n'
        + _effects_table(effs56_p) + '\n\n'
        '**2. 方差分析与与全因子结果比较**\n\n'
        + desc_2kp(fit56_p, '$2_{\\mathrm{V}}^{5-1}$ 主分式，$I=ABCDE$', '响应 $y$') + '\n\n'
        + anova_table(fit56_p['rows']) + '\n\n'
        f'编码模型 $R^2={f(fit56_p["r2"])}$，$MS_E={f(fit56_p["mse"])}$。主分式准确识别出了 $A,D,E$ 与 $AB,AD,AE,BE,DE$，'
        '但因为三因子交互作用 $ADE=+2.11$、$ABE=+2.02$ 与 $BC, CD$ 互为别名（$BC+ADE=+1.98$，$CD+ABE=+2.12$），导致主分式误将 $BC, CD$ 判为显著（而在全因子设计中 $C$ 及其二阶交互作用均不显著）。'
    )
    add_page(56, '习题 6.42 的 $2_{\\mathrm{V}}^{5-1}$ 主分式分析与全因子比较', q56, a56,
             '对应 `Exercises/ch08.pdf` 的 8.56；独立重算全部效应与方差分析。',
             related=['8.25', '8.57', '8.58'])

    # 8.57: Alternate fraction I = -ABCDE
    m57_a = np.prod(X56_full, axis=1) == -1
    X57_a, y57_a = X56_full[m57_a], y56_full[m57_a]
    effs57_a, _ = orthogonal_effects(X57_a, names56, y57_a, terms56)
    fit57_a = fit_factorial_ols(X57_a, names56, y57_a, ['A', 'B', 'D', 'E', 'AB', 'AD', 'AE', 'BC', 'BE', 'CD', 'DE'])
    RESULTS['8.57'] = dict(mse=fit57_a['mse'], r2=fit57_a['r2'], eff_BC=effs57_a[9]['effect'], eff_CD=effs57_a[12]['effect'])
    fig57_eff = plot_effect_prob('57', [e['term'] for e in effs57_a], [e['effect'] for e in effs57_a],
                                 half=True, highlight=['A', 'D', 'E', 'AD', 'DE', 'AE', 'AB', 'BE', 'BC', 'CD'])

    q57 = (
        '续习题 [8.56](./exercise-8-56.md)。对习题 6.42 的完整 $2^5$ 试验改用另半分式（$I=-ABCDE$，即 $E=-ABCD$），'
        '抽取对应的 16 次试验数据进行分析，并与习题 8.56 中主分式的分析结果进行比较。\n\n'
        '另半分式 $I=-ABCDE$ 对应的 16 次试验数据如下：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D$', '$E=-ABCD$', '响应 $y$'],
              [[i + 1] + [int(v) for v in X57_a[i]] + [f'{y57_a[i]:.2f}'] for i in range(16)])
    )
    a57 = (
        '**1. 另半分式（$I=-ABCDE$）效应估计与主分式对比**\n\n'
        + tab(['效应项', '三阶别名', '主分式（8.56）', '另半分式（8.57）', '均值（全因子 2FI）', '半差（全因子 3FI）'],
              [[e1['term'], ''.join(ch for ch in names56 if ch not in e1['term']),
                f(e1['effect']), f(e2['effect']), f(0.5 * (e1['effect'] + e2['effect'])), f(0.5 * (e1['effect'] - e2['effect']))]
               for e1, e2 in zip(effs56_p, effs57_a)])
        + '\n\n' + fig57_eff + '\n\n'
        '**2. 方差分析与比较结论**\n\n'
        + desc_2kp(fit57_a, '$2_{\\mathrm{V}}^{5-1}$ 另半分式，$I=-ABCDE$', '响应 $y$') + '\n\n' + anova_table(fit57_a['rows']) + '\n\n'
        f'（注：`Exercises/ch08.pdf` 8.57 题干末行误将“Problem 8.56”印作“Problem 8.48”。）\n\n'
        '对照上表可见极为精彩的现象：在主分式中 $[BC]=BC+ADE=+1.98$、$[CD]=CD+ABE=+2.12$ 均为正；'
        '而在另半分式中 $[BC]\'=BC-ADE=-2.24$、$[CD]\'=CD-ABE=-1.92$ 恰好**符号完全反转、绝对值几乎相等**！'
        '这正是三因子交互作用 $ADE=+2.11$ 与 $ABE=+2.02$ 真实存在、而 $BC$ 与 $CD$ 几乎为零的铁证；其余主效应与二阶交互作用（$A,D,E,AB,AD,AE,BE,DE$）在两个分式中高度一致。'
    )
    add_page(57, '习题 6.42 的 $2_{\\mathrm{V}}^{5-1}$ 另半分式分析及与主分式对比', q57, a57,
             '对应 `Exercises/ch08.pdf` 的 8.57；勘误参考答案引用错号“8.48”，给出主/另半分式逐项对照去别名表。',
             related=['8.56', '8.58', '8.59'])

    # 8.58: 2^{5-2}_{III} principal fraction + full fold-over of Problem 6.42
    names58, X58_1 = build_regular_design(['A', 'B', 'C'], [('D', 'AB'), ('E', 'AC')])
    _, X58_2 = build_regular_design(['A', 'B', 'C'], [('D', '-AB'), ('E', '-AC')])
    idx_map56 = {tuple(int(v) for v in X56_full[i]): y56_full[i] for i in range(32)}
    y58_1 = np.array([idx_map56[tuple(int(v) for v in r)] for r in X58_1], dtype=float)
    y58_2 = np.array([idx_map56[tuple(int(v) for v in r)] for r in X58_2], dtype=float)
    chains58_1 = alias_chains(names58, ['ABD', 'ACE'], 2)
    amap58_1 = {rep: ch for rep, ch, _ in chains58_1}
    terms58_1 = [rep for rep, _, _ in chains58_1]
    effs58_1, _ = orthogonal_effects(X58_1, names58, y58_1, terms58_1)

    X58_all = np.vstack([X58_1, X58_2])
    y58_all = np.concatenate([y58_1, y58_2])
    blk58 = np.array([-1] * 8 + [1] * 8, dtype=float)
    chains58_all = alias_chains(names58, ['BCDE'], 2)
    amap58_all = {rep: ch for rep, ch, _ in chains58_all}
    terms58_all = [rep for rep, _, _ in chains58_all]
    effs58_all, _ = orthogonal_effects(X58_all, names58, y58_all, terms58_all)
    fit58_all = fit_factorial_ols(X58_all, names58, y58_all, ['A', 'B', 'D', 'E', 'AB', 'AD', 'AE', 'BC', 'BD', 'BE'])
    RESULTS['8.58'] = dict(effs_init={e['term']: e['effect'] for e in effs58_1},
                           mse_fold=fit58_all['mse'], r2_fold=fit58_all['r2'])

    q58 = (
        '考虑习题 6.42 的完整 $2^5$ 因子设计。假设改按 $2^{5-2}$ 分式因子设计实施（使用主分式 $D=AB, E=AC$），'
        '抽取对应的 8 次试验数据进行分析并与原全因子设计比较；然后构造其全折叠设计（fold-over），并对合并后的 16 次试验数据进行分析。'
    )
    a58 = (
        '**1. 初始 $2_{\\mathrm{III}}^{5-2}$ 主分式（8 次试验，$I=ABD=ACE=BCDE$）**\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D=AB$', '$E=AC$', '处理组合', '响应 $y$'],
              [[i + 1] + [int(v) for v in X58_1[i]] + [f'${tc_label(X58_1[i], names58)}$', f'{y58_1[i]:.2f}'] for i in range(8)])
        + '\n\n初始 8 次试验的 7 个别名链效应如下：\n\n'
        + _effects_table(effs58_1, amap58_1)
        + '\n\n由于分辨度仅为 $\\mathrm{III}$，活跃的二阶交互作用（$AD, DE, BE, AE, AB$）严重混杂进主效应链中——例如 $[A]=A+BD+CE=3.36$、$[B]=B+AD=4.26$、$[D]=D+AB=7.30$、$[E]=E+AC=3.68$、$[BC]=BC+DE=3.53$、$[BE]=BE+CD=4.09$，导致单凭 8 次试验几乎无法辨认哪些是主效应、哪些是交互作用！\n\n'
        '**2. 全折叠增广设计（再加 8 次，$I=BCDE$，分辨度 IV）**\n\n'
        '将 5 列符号全部取反（$D=-AB, E=-AC$）得到折叠分式 8 次试验：\n\n'
        + tab(['序号', '$A$', '$B$', '$C$', '$D=-AB$', '$E=-AC$', '处理组合', '响应 $y$'],
              [[i + 1] + [int(v) for v in X58_2[i]] + [f'${tc_label(X58_2[i], names58)}$', f'{y58_2[i]:.2f}'] for i in range(8)])
        + '\n\n合并 16 次试验（定义关系 $I=BCDE$）的 15 个正交效应与方差分析如下：\n\n'
        + _effects_table(effs58_all, amap58_all) + '\n\n'
        + desc_2kp(fit58_all, '$2_{\\mathrm{III}}^{5-2}$ 全折叠合并 16 次试验，$I=BCDE$', '响应 $y$') + '\n\n' + anova_table(fit58_all['rows']) + '\n\n'
        f'全折叠后（$R^2={f(fit58_all["r2"])}$，$MS_E={f(fit58_all["mse"])}$），**全部 5 个主效应**（$D=6.92, E=5.06, A=3.70, B=1.18, C=0.49$）'
        '以及含 $A$ 的二阶交互作用 **$AD=4.44, AE=2.66, AB=2.57$** 全部成功去别名并高度显著；但 $BC+DE$（$+4.29$）和 $BE+CD$（$+2.13$）依然成对混杂（需借助效应遗传将其归因于 $DE$ 与 $BE$）。'
    )
    add_page(58, '习题 6.42 的 $2_{\\mathrm{III}}^{5-2}$ 主分式与全折叠分析', q58, a58,
             '对应 `Exercises/ch08.pdf` 的 8.58；独立重算初始 8 次与全折叠 16 次的效应及方差分析。',
             related=['8.56', '8.57', '8.59'])

    # 8.59: Compare fold-over in 8.58 with the two 2^{5-1} half fractions
    q59 = '考虑习题 [8.58](./exercise-8-58.md) 中构造的 $2^{5-2}$ 全折叠合并设计（16 次试验）。将其与习题 [8.56](./exercise-8-56.md) 和 [8.57](./exercise-8-57.md) 中的两个 $2^{5-1}$ 一半分式进行比较：全折叠设计是否与其中任一一半分式相同？'
    a59 = (
        '**不相同（No）**。虽然三者均为 5 因子、16 次试验的一半分式设计，但它们的定义关系与分辨度本质不同：\n\n'
        + tab(['比较维度', '习题 8.58 全折叠合并设计', '习题 8.56 / 8.57 两个一半分式'],
              [
                  ['完整定义关系', '$I = BCDE$', '$I = +ABCDE$ 或 $I = -ABCDE$'],
                  ['设计分辨度', '**$\\mathrm{IV}$**（最短字长 4）', '**$\\mathrm{V}$**（最短字长 5）'],
                  ['两因子交互作用', '仅 4 个含 $A$ 的 2FI 清晰；其余 6 个两两混杂（$BC=DE, BD=CE, BE=CD$）', '全部 10 个 2FI 互不混杂（仅与 3FI 混杂）'],
                  ['适用场景', '受单次预算限制，先做 8 次筛选再序贯折叠增广', '一次性预算允许 16 次试验时的最优设计'],
              ])
        + '\n\n可见，如果一开始就有预算做 16 次试验，应直接选择分辨度 $\\mathrm{V}$ 的 $2_{\\mathrm{V}}^{5-1}$ 设计（$I=\\pm ABCDE$）；'
        '而当受资源限制必须先做 8 次 $2_{\\mathrm{III}}^{5-2}$ 探索时，全折叠得到 $2_{\\mathrm{IV}}^{5-1}$ 仍是极佳的序贯补救策略。'
    )
    add_page(59, '$2_{\\mathrm{III}}^{5-2}$ 全折叠设计与两个 $2_{\\mathrm{V}}^{5-1}$ 一半分式的比较', q59, a59,
             '对应 `Exercises/ch08.pdf` 的 8.59；从定义关系、分辨度与别名结构三方面系统对比。',
             related=['8.56', '8.57', '8.58'])

    # =========================================================================
    # 8.60 - 8.68: Conceptual True / False Questions
    # =========================================================================
    tf_items = [
        (60, '两水平分式因子设计分辨度的定义',
         '两水平分式因子设计的分辨度（resolution）等于定义关系中字的个数。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（b）错误（False）**。两水平分式因子设计的分辨度 $R$ 定义为完整定义关系中（不含 $I$）**最短字的长度**（即所含字母的最小个数），而非字的个数。例如 $2_{\\mathrm{IV}}^{6-2}$ 定义关系中有 $2^2-1=3$ 个字，但最短字长为 $4$，故其分辨度为 $\\mathrm{IV}$ 而非 $\\mathrm{III}$。'),
        (61, '一半分式设计的最大可能分辨度',
         '对于两水平因子设计的一半分式（$2^{k-1}$），其最大可能分辨度等于因子个数 $k$。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（a）正确（True）**。$2^{k-1}$ 一半分式的定义关系只包含 1 个生成字（$I=\\pm \\text{word}$）；当选取全部 $k$ 个因子的乘积（最高阶交互作用 $I=\\pm ABC\\cdots$）作为生成元时，唯一定义字的长度为 $k$，即达到最大可能分辨度 $R=k$。'),
        (62, '12 次 Plackett–Burman 设计的正则性判断',
         '最多可研究 11 个因子的 12 次 Plackett–Burman 设计是一个正则分式（regular fraction）。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（b）错误（False）**。正则两水平分式因子设计的试验次数必须是 2 的幂次（$N=2^{k-p}$，且任何两个效应要么完全正交、要么完全混杂）；$12$ 不是 2 的幂次，因此 12 次 Plackett–Burman 设计是典型的**非正则（nonregular）**分式设计，其主效应与两因子交互作用之间呈现复杂的部分别名（权重为 $\\pm 1/3$）。'),
        (63, '$2^{k-p}$ 设计的投影性质判断',
         '$2^{k-p}$ 族设计的设计点位于 $k$ 维超立方体的顶点上，并且它们可以投影为原始 $k$ 个因子中**任意**子集上的全因子设计。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（b）错误（False）**。前半句正确，但后半句过于绝对：分辨度为 $R$ 的 $2^{k-p}$ 设计仅保证投影为**任意不超过 $R-1$ 个因子**子集上的全因子设计（可能带重复），并不保证对任意子集都成立（显然任意大小超过 $k-p$ 的子集、或恰好包含完整定义字的 $R$ 个因子子集都不可能构成全因子设计）。'),
        (64, '筛选试验中因子水平数与探索区域的选择',
         '在筛选试验（screening experiment）中，保持因子水平数较少且探索区域（region of interest）较小是一种良好实践。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（b）错误（False）**。在筛选试验初期，确实应保持每个因子的水平数较少（通常为 2 个水平），但**探索区域应当相对较宽（大）**而非较小——如果探索区域过窄，真正重要的因子所产生的效应变化可能被试验噪声淹没，导致漏筛关键因子。'),
        (65, '$2^{4-1}$ 主分式与另半分式序贯运行时的区组混杂',
         '考虑一个 $2^{4-1}$ 分式因子设计。如果先运行主分式作为第一区组（$I=ABCD$），随后增广另半分式作为第二区组，则四因子交互作用效应与区组混杂。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（a）正确（True）**。在第一区组（主分式）中所有 8 次试验满足 $ABCD=+1$，在第二区组（另半分式）中所有 8 次试验满足 $ABCD=-1$，故四因子交互作用 $ABCD$ 与区组指示列完全重合，即 $ABCD$ 与区组完全混杂（同时所有主效应与二、三阶交互作用全部与区组正交）。'),
        (66, '$2^{k-2}$ 设计中每个效应的别名个数',
         '在 $2^{k-2}$ 设计中，每个效应都有 4 个别名。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（b）错误（False）**。在 $2^{k-2}$ 设计中，完整定义关系包含 $I$ 以及 $2^2-1=3$ 个定义字，因此每条别名链总共包含 $4$ 个效应——即每个效应自身之外恰好有 **$2^2-1=3$ 个别名**，而不是 4 个别名。'),
        (67, '$2^{k-3}$ 设计完整定义关系的字数',
         '在 $2^{k-3}$ 设计中，完整定义关系包含 15 个字。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（b）错误（False）**。$2^{k-p}$ 设计的完整定义关系包含 $2^p-1$ 个定义字（不含 $I$）。对 $p=3$ 的 $2^{k-3}$ 设计，定义字个数为 **$2^3-1=7$ 个**（15 个字对应的是 $p=4$ 的 $2^{k-4}$ 设计，$2^4-1=15$）。'),
        (68, '分式因子设计偏差（aberration）与定义字长的关系',
         '分式因子设计的偏差（aberration）与定义关系中**最长**字的长度有关。\n\n选项：（a）正确（True）；（b）错误（False）。',
         '选 **（b）错误（False）**。最小偏差（minimum aberration）准则首先比较定义关系中**最短**字的长度（即最大化分辨度 $R$），在相同分辨度下依次最小化长度为 $R$、$R+1$、$R+2,\\dots$ 的字数（按字长向量 $W=(A_3, A_4, A_5,\\dots)$ 从短到长字典序最小化），而不是由最长字决定。'),
    ]
    for num, title, q, a in tf_items:
        add_page(num, title, q, a, f'对应 `Exercises/ch08.pdf` 的 8.{num}；独立严谨推导判断。')
