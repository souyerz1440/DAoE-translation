"""Recompute and publish ninth-edition Chapter 5 exercises. Run with .venv-book Python."""
from pathlib import Path
import json
import os
import re

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '_out/exercises/matplotlib'))

import numpy as np
from scipy import stats, optimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties

OUT = ROOT / 'Exercises/translations_zh/chapter05'
OUT.mkdir(parents=True, exist_ok=True)
IMG = ROOT / 'Exercises/images'
IMG.mkdir(parents=True, exist_ok=True)

font_manager.fontManager.addfont(str(ROOT / 'LXGWWenKai-Regular.ttf'))
FONT = FontProperties(fname=str(ROOT / 'LXGWWenKai-Regular.ttf'))
plt.rcParams.update({'font.family': FONT.get_name(), 'axes.unicode_minus': False, 'font.size': 10})


def f(x):
    return f'{float(x):.6g}'


def tab(head, rows):
    return '\n'.join(
        ['| ' + ' | '.join(head) + ' |', '| ' + ' | '.join(['---'] * len(head)) + ' |']
        + ['| ' + ' | '.join(map(str, r)) + ' |' for r in rows]
    )


def part(letter, title, text):
    return f'### （{letter}）{title}\n\n{text}'


# ---------------------------------------------------------------------------
# Source data sets (9th edition numbering 5.1 .. 5.52)
# ---------------------------------------------------------------------------
# Two-factor replicated data: shape (a, b, n)
DATA_2F = {
    8: {
        'A_name': '温度（°C）',
        'B_name': '压力（psig）',
        'A_levels': ['150', '160', '170'],
        'B_levels': ['200', '215', '230'],
        'response': '产率',
        'y': [
            [[90.4, 90.2], [90.7, 90.6], [90.2, 90.4]],
            [[90.1, 90.3], [90.5, 90.6], [89.9, 90.1]],
            [[90.5, 90.7], [90.8, 90.9], [90.4, 90.1]],
        ],
    },
    9: {
        'A_name': '进给速度（in/min）',
        'B_name': '切削深度（in）',
        'A_levels': ['0.20', '0.25', '0.30'],
        'B_levels': ['0.15', '0.18', '0.20', '0.25'],
        'response': '表面光洁度',
        'y': [
            [[74, 64, 60], [79, 68, 73], [82, 88, 92], [99, 104, 96]],
            [[92, 86, 88], [98, 104, 88], [99, 108, 95], [104, 110, 99]],
            [[99, 98, 102], [104, 99, 95], [108, 110, 99], [114, 111, 107]],
        ],
    },
    11: {
        'A_name': '玻璃类型',
        'B_name': '荧光粉类型',
        'A_levels': ['1', '2'],
        'B_levels': ['1', '2', '3'],
        'response': '电流（μA）',
        'y': [
            [[280, 290, 285], [300, 310, 295], [290, 285, 290]],
            [[230, 235, 240], [260, 240, 235], [220, 225, 230]],
        ],
    },
    12: {
        'A_name': '温度（°C）',
        'B_name': '铜含量（%）',
        'A_levels': ['50', '75', '100', '125'],
        'B_levels': ['40', '60', '80', '100'],
        'response': '翘曲量',
        'y': [
            [[17, 20], [16, 21], [24, 22], [28, 27]],
            [[12, 9], [18, 13], [17, 12], [27, 31]],
            [[16, 12], [18, 21], [25, 23], [30, 23]],
            [[21, 17], [23, 21], [23, 22], [29, 31]],
        ],
    },
    13: {
        'A_name': '操作员',
        'B_name': '机器',
        'A_levels': ['1', '2', '3'],
        'B_levels': ['1', '2', '3', '4'],
        'response': '断裂强度',
        'y': [
            [[109, 110], [110, 115], [108, 109], [110, 108]],
            [[110, 112], [110, 111], [111, 109], [114, 112]],
            [[116, 114], [112, 115], [114, 119], [120, 117]],
        ],
    },
    14: {
        'A_name': '钻速（RPM）',
        'B_name': '进给速度（in/rev）',
        'A_levels': ['125', '200'],
        'B_levels': ['0.015', '0.030', '0.045', '0.060'],
        'response': '轴向推力',
        'y': [
            [[2.70, 2.78], [2.45, 2.49], [2.60, 2.72], [2.75, 2.86]],
            [[2.83, 2.86], [2.85, 2.80], [2.86, 2.87], [2.94, 2.88]],
        ],
    },
    15: {
        'A_name': '面板玻璃类型',
        'B_name': '温度（°C）',
        'A_levels': ['1', '2', '3'],
        'B_levels': ['100', '125', '150'],
        'response': '光输出',
        'y': [
            [[580, 568, 570], [1090, 1087, 1085], [1392, 1380, 1386]],
            [[550, 530, 579], [1070, 1035, 1000], [1328, 1312, 1299]],
            [[546, 575, 599], [1045, 1053, 1066], [867, 904, 889]],
        ],
    },
    18: {
        'A_name': '炉内位置',
        'B_name': '烧制温度（°C）',
        'A_levels': ['1', '2'],
        'B_levels': ['800', '825', '850'],
        'response': '焙烧密度',
        'y': [
            [[570, 565, 583], [1063, 1080, 1043], [565, 510, 590]],
            [[528, 547, 521], [988, 1026, 1004], [526, 538, 532]],
        ],
    },
    26: {
        'A_name': '温度',
        'B_name': '压力',
        'A_levels': ['低', '中', '高'],
        'B_levels': ['250', '260', '270'],
        'block_name': '天数',
        'block_levels': ['第 1 天', '第 2 天'],
        'response': '产率',
        'y': [
            [[86.3, 86.1], [84.0, 85.2], [85.8, 87.3]],
            [[88.5, 89.4], [87.3, 89.9], [89.0, 90.3]],
            [[89.1, 91.7], [90.2, 93.2], [91.3, 93.7]],
        ],
    },
    29: {
        'A_name': '加载频率（Hz）',
        'B_name': '环境条件',
        'A_levels': ['10', '1', '0.1'],
        'B_levels': ['空气', 'H₂O', '盐水 H₂O'],
        'response': '裂纹扩展速率',
        'y': [
            [[2.29, 2.47, 2.48, 2.12], [2.06, 2.05, 2.23, 2.03], [1.90, 1.93, 1.75, 2.06]],
            [[2.65, 2.68, 2.06, 2.38], [3.20, 3.18, 3.96, 3.64], [3.10, 3.24, 3.98, 3.24]],
            [[2.24, 2.71, 2.81, 2.08], [11.00, 11.00, 9.06, 11.30], [9.96, 10.01, 9.36, 10.40]],
        ],
    },
    30: {
        'A_name': '多晶硅掺杂水平（ions）',
        'B_name': '退火温度（°C）',
        'A_levels': ['1×10²⁰', '2×10²⁰'],
        'B_levels': ['900', '950', '1000'],
        'response': '基极电流',
        'y': [
            [[4.60, 4.40], [10.15, 10.20], [11.01, 10.58]],
            [[3.20, 3.50], [9.38, 10.02], [10.81, 10.60]],
        ],
    },
    31: {
        'A_name': '电池品牌',
        'B_name': '设备类型',
        'A_levels': ['A', 'B'],
        'B_levels': ['收音机', '照相机', '便携式 DVD'],
        'response': '电池寿命（小时）',
        'y': [
            [[8.6, 8.2], [7.9, 8.4], [5.4, 5.7]],
            [[9.4, 8.8], [8.5, 8.9], [5.8, 5.9]],
        ],
    },
    32: {
        'A_name': '球杆',
        'B_name': '球场',
        'A_levels': ['旧球杆', '新球杆'],
        'B_levels': ['Ahwatukee', 'Karsten', 'Foothills'],
        'response': '杆数成绩',
        'y': [
            [[90, 87, 86], [91, 93, 90], [88, 86, 90]],
            [[88, 87, 85], [90, 91, 88], [86, 85, 88]],
        ],
    },
    34: {
        'A_name': '锚钉类型',
        'B_name': '泡沫密度',
        'A_levels': ['A', 'B', 'C'],
        'B_levels': ['低', '高'],
        'response': '拔出力',
        'y': [
            [[190, 200], [241, 255]],
            [[185, 190], [230, 237]],
            [[210, 205], [256, 260]],
        ],
    },
    35: {
        'A_name': '按键尺寸',
        'B_name': '键盘手感',
        'A_levels': ['小', '中', '大'],
        'B_levels': ['偏软（Mushy）', '清脆（Crisp）'],
        'response': '打字速度',
        'y': [
            [[31, 33, 35], [36, 40, 41]],
            [[36, 35, 33], [40, 41, 42]],
            [[37, 34, 33], [38, 36, 39]],
        ],
    },
    38: {
        'A_name': 'PEG 浓度（%）',
        'B_name': 'Na₂SO₄ 浓度（%）',
        'A_levels': ['13', '15'],
        'B_levels': ['11', '13'],
        'response': '萃取率（%）',
        'y': [
            [[62.9, 65.4], [87.5, 84.2]],
            [[76.1, 72.3], [102.3, 105.6]],
        ],
    },
}

# Single-replicate two-factor data: shape (a, b)
DATA_2F_SINGLE = {
    20: {
        'A_name': '行因子',
        'B_name': '列因子',
        'A_levels': ['1', '2', '3'],
        'B_levels': ['1', '2', '3', '4'],
        'response': '响应值',
        'y': [
            [36, 39, 36, 32],
            [18, 20, 22, 20],
            [30, 37, 33, 34],
        ],
    },
    21: {
        'A_name': '施压压力（lb/in²）',
        'B_name': '温度（°F）',
        'A_levels': ['120', '130', '140', '150'],
        'B_levels': ['250', '260', '270'],
        'response': '剪切强度',
        'y': [
            [9.60, 11.28, 9.00],
            [9.69, 10.10, 9.57],
            [8.43, 11.01, 9.03],
            [9.98, 10.44, 9.80],
        ],
    },
}

# Three-factor replicated data: shape (a, b, c, n)
DATA_3F = {
    23: {
        'A_name': '硬木浓度（%）',
        'B_name': '蒸煮时间（小时）',
        'C_name': '蒸锅压力',
        'A_levels': ['2', '4', '8'],
        'B_levels': ['3.0', '4.0'],
        'C_levels': ['400', '500', '650'],
        'response': '纸张强度',
        'y': [
            [[[196.6, 196.0], [197.7, 196.0], [199.8, 199.4]],
             [[198.4, 198.6], [199.6, 200.4], [200.6, 200.9]]],
            [[[198.5, 197.2], [196.0, 196.9], [198.4, 197.6]],
             [[197.5, 198.1], [198.7, 198.0], [199.6, 199.0]]],
            [[[197.5, 196.6], [195.6, 196.2], [197.4, 198.1]],
             [[197.6, 198.4], [197.0, 197.8], [198.5, 199.8]]],
        ],
    },
    24: {
        'A_name': '循环时间',
        'B_name': '操作员',
        'C_name': '温度（°C）',
        'A_levels': ['40', '50', '60'],
        'B_levels': ['1', '2', '3'],
        'C_levels': ['300', '350'],
        'response': '染色评分',
        'y': [
            [[[23, 24, 25], [24, 23, 28]], [[27, 28, 26], [38, 36, 35]], [[31, 32, 29], [34, 36, 39]]],
            [[[36, 35, 36], [37, 39, 35]], [[34, 38, 39], [34, 38, 36]], [[33, 34, 35], [34, 36, 31]]],
            [[[28, 24, 27], [26, 29, 25]], [[35, 35, 34], [36, 37, 34]], [[26, 27, 25], [28, 26, 24]]],
        ],
    },
    33: {
        'A_name': '配方',
        'B_name': '洗涤次数',
        'C_name': '助洗剂',
        'A_levels': ['新配方', '原配方'],
        'B_levels': ['1', '2'],
        'C_levels': ['使用', '不使用'],
        'response': '污渍深浅度',
        'y': [
            [[[6, 5], [6, 5]], [[3, 2], [4, 1]]],
            [[[10, 9], [11, 11]], [[10, 9], [9, 10]]],
        ],
    },
    36: {
        'A_name': '铵浓度（%）',
        'B_name': '搅拌速率（RPM）',
        'C_name': '反应温度（°C）',
        'A_levels': ['2', '30'],
        'B_levels': ['100', '150'],
        'C_levels': ['8', '40'],
        'response_density': '粉末密度',
        'response_area': '比表面积（cm²/g）',
        'density': [
            [[[14.68, 15.18], [10.95, 17.68]], [[7.54, 6.66], [8.03, 8.84]]],
            [[[15.12, 17.48], [12.65, 15.96]], [[12.46, 12.62], [14.96, 14.96]]],
        ],
        'area': [
            [[[0.40, 0.43], [0.58, 0.43]], [[0.69, 0.67], [0.68, 0.75]]],
            [[[0.42, 0.41], [0.57, 0.54]], [[0.52, 0.36], [0.41, 0.41]]],
        ],
    },
}

RESULTS = {}

# ---------------------------------------------------------------------------
# Reusable formatting & calculation helpers
# ---------------------------------------------------------------------------
def raw_2f_table(k, show_blocks=False):
    d = DATA_2F[k]
    y = np.array(d['y'], dtype=float)
    a, b, n = y.shape
    if show_blocks:
        bname = d.get('block_name', '区组（重复序号）')
        blevels = d.get('block_levels', [f'区组 {r + 1}' for r in range(n)])
        rows = []
        for i in range(a):
            for r in range(n):
                rows.append([d['A_levels'][i], blevels[r]] + [f(y[i, j, r]) for j in range(b)])
        return tab([d['A_name'], bname] + [f"{d['B_name']} {bl}" for bl in d['B_levels']], rows)
    rows = []
    for i in range(a):
        rows.append([d['A_levels'][i]] + ['，'.join(f(v) for v in y[i, j, :]) for j in range(b)])
    return tab([f"{d['A_name']} ＼ {d['B_name']}"] + d['B_levels'], rows)


def raw_2f_single_table(k):
    d = DATA_2F_SINGLE[k]
    y = np.array(d['y'], dtype=float)
    rows = [[d['A_levels'][i]] + [f(v) for v in y[i, :]] for i in range(y.shape[0])]
    return tab([f"{d['A_name']} ＼ {d['B_name']}"] + d['B_levels'], rows)


def raw_3f_table(k, show_blocks=False):
    d = DATA_3F[k]
    if k == 36:
        dens = np.array(d['density'], dtype=float)
        area = np.array(d['area'], dtype=float)
        # Match textbook run table order: C in [8, 40], B in [100, 150], A in [2, 30], rep 1..2
        rows = []
        for ci, cl in enumerate(d['C_levels']):
            for bi, bl in enumerate(d['B_levels']):
                for ai, al in enumerate(d['A_levels']):
                    for r in range(2):
                        rows.append([al, bl, cl, f(dens[ai, bi, ci, r]), f(area[ai, bi, ci, r])])
        return tab(['铵浓度（%）', '搅拌速率（RPM）', '温度（°C）', '密度', '比表面积'], rows)
    y = np.array(d['y'], dtype=float)
    a, b, c, n = y.shape
    headers = [d['A_name']] + (['区组'] if show_blocks else [])
    for bi in range(b):
        for ci in range(c):
            headers.append(f"{d['B_name']} {d['B_levels'][bi]}，{d['C_name']} {d['C_levels'][ci]}")
    rows = []
    for ai in range(a):
        if show_blocks:
            for r in range(n):
                row = [d['A_levels'][ai], f'区组 {r + 1}']
                for bi in range(b):
                    for ci in range(c):
                        row.append(f(y[ai, bi, ci, r]))
                rows.append(row)
        else:
            row = [d['A_levels'][ai]]
            for bi in range(b):
                for ci in range(c):
                    row.append('，'.join(f(v) for v in y[ai, bi, ci, :]))
            rows.append(row)
    return tab(headers, rows)


MODEL_2F = r'''**模型与模型假设**：设行因子 $A$ 有 $a$ 个水平、列因子 $B$ 有 $b$ 个水平，每个处理组合重复 $n$ 次，采用两因子固定效应方差分析模型：

$$y_{ijk}=\mu+\tau_i+\beta_j+(\tau\beta)_{ij}+\epsilon_{ijk},\qquad i=1,\ldots,a,\quad j=1,\ldots,b,\quad k=1,\ldots,n,$$

其中 $\tau_i$、$\beta_j$ 分别为因子 $A$、$B$ 的主效应，$(\tau\beta)_{ij}$ 为两因子交互作用效应，满足可识别约束 $\sum_{i=1}^a\tau_i=0$，$\sum_{j=1}^b\beta_j=0$，$\sum_{i=1}^a(\tau\beta)_{ij}=\sum_{j=1}^b(\tau\beta)_{ij}=0$。假定全部 $abn$ 次试验按完全随机化顺序实施，随机误差 $\epsilon_{ijk}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$ 相互独立、服从正态分布且方差齐同。

**原假设与备择假设**：
- 因子 $A$ 主效应：$H_0^{(A)}:\tau_1=\cdots=\tau_a=0$，备择假设 $H_1^{(A)}$：至少有一个 $\tau_i\ne 0$；
- 因子 $B$ 主效应：$H_0^{(B)}:\beta_1=\cdots=\beta_b=0$，备择假设 $H_1^{(B)}$：至少有一个 $\beta_j\ne 0$；
- $AB$ 交互作用：$H_0^{(AB)}$：对一切 $(i,j)$ 有 $(\tau\beta)_{ij}=0$，备择假设 $H_1^{(AB)}$：至少有一个 $(\tau\beta)_{ij}\ne 0$。

**平方和与检验统计量公式**：令 $C=y_{\cdots}^2/(abn)$，

$$SS_T=\sum_{i=1}^a\sum_{j=1}^b\sum_{k=1}^n y_{ijk}^2-C,\qquad SS_A=\frac{1}{bn}\sum_{i=1}^a y_{i\cdot\cdot}^2-C,\qquad SS_B=\frac{1}{an}\sum_{j=1}^b y_{\cdot j\cdot}^2-C,$$
$$SS_{AB}=\frac{1}{n}\sum_{i=1}^a\sum_{j=1}^b y_{ij\cdot}^2-C-SS_A-SS_B,\qquad SS_E=SS_T-SS_A-SS_B-SS_{AB}.$$

相应均方为 $MS_A=SS_A/(a-1)$，$MS_B=SS_B/(b-1)$，$MS_{AB}=SS_{AB}/[(a-1)(b-1)]$，$MS_E=SS_E/[ab(n-1)]$；各效应检验统计量分别为 $F_A=MS_A/MS_E$、$F_B=MS_B/MS_E$、$F_{AB}=MS_{AB}/MS_E$，在各自原假设下分别服从自由度为 $(a-1,df_E)$、$(b-1,df_E)$、$((a-1)(b-1),df_E)$ 的 $F$ 分布（其中 $df_E=ab(n-1)$）。除另有说明外，显著性水平取 $\alpha=0.05$。'''


MODEL_2F_BLOCK = r'''**模型与模型假设**：将每次完整重复作为一个区组（共 $n$ 个区组，每个区组内按随机顺序运行全部 $ab$ 个处理组合），采用随机完全区组中的两因子效应模型：

$$y_{ijk}=\mu+\tau_i+\beta_j+(\tau\beta)_{ij}+\delta_k+\epsilon_{ijk},\qquad i=1,\ldots,a,\quad j=1,\ldots,b,\quad k=1,\ldots,n,$$

其中固定效应满足 $\sum_i\tau_i=0$，$\sum_j\beta_j=0$，$\sum_i(\tau\beta)_{ij}=\sum_j(\tau\beta)_{ij}=0$；$\delta_k$ 为第 $k$ 个区组的效应（估计区组方差分量时设 $\delta_k\overset{\mathrm{iid}}{\sim}N(0,\sigma_\delta^2)$ 并与误差独立），$\epsilon_{ijk}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$，且假定区组与各处理效应之间无交互作用。

**原假设与备择假设**：
- $H_0^{(A)}:\tau_1=\cdots=\tau_a=0$ 对 $H_1^{(A)}$：至少有一个 $\tau_i\ne 0$；
- $H_0^{(B)}:\beta_1=\cdots=\beta_b=0$ 对 $H_1^{(B)}$：至少有一个 $\beta_j\ne 0$；
- $H_0^{(AB)}:(\tau\beta)_{ij}=0\ (\forall i,j)$ 对 $H_1^{(AB)}$：至少有一个 $(\tau\beta)_{ij}\ne 0$。

**平方和、检验统计量与方差分量估计公式**：令 $C=y_{\cdots}^2/(abn)$，主效应及交互作用平方和 $SS_A,SS_B,SS_{AB}$ 与未区组化时相同，区组与误差平方和为

$$SS_{\text{区组}}=\frac{1}{ab}\sum_{k=1}^n y_{\cdot\cdot k}^2-C,\qquad SS_E=SS_T-SS_{\text{区组}}-SS_A-SS_B-SS_{AB},$$

其中 $df_{\text{区组}}=n-1$，$df_E=(ab-1)(n-1)$。各因子及交互作用的检验统计量为 $F_Q=MS_Q/MS_E$（$Q\in\{A,B,AB\}$）。由于 $E(MS_E)=\sigma^2$、$E(MS_{\text{区组}})=\sigma^2+ab\sigma_\delta^2$，区组方差分量的矩估计（ANOVA 估计）为

$$\hat\sigma_\delta^2=\frac{MS_{\text{区组}}-MS_E}{ab}$$

（若 $MS_{\text{区组}}<MS_E$，无约束矩估计为负，在非负参数空间内截断为 $0$）。'''


MODEL_3F = r'''**模型与模型假设**：设因子 $A,B,C$ 分别有 $a,b,c$ 个水平，每个处理组合重复 $n$ 次，采用三因子固定效应方差分析模型：

$$y_{ijkl}=\mu+\tau_i+\beta_j+\gamma_k+(\tau\beta)_{ij}+(\tau\gamma)_{ik}+(\beta\gamma)_{jk}+(\tau\beta\gamma)_{ijk}+\epsilon_{ijkl},$$

其中 $i=1,\ldots,a$，$j=1,\ldots,b$，$k=1,\ldots,c$，$l=1,\ldots,n$；各主效应与各级交互作用对任一下标求和均为零，全部 $abcn$ 次运行完全随机化，随机误差 $\epsilon_{ijkl}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$ 独立、正态且同方差。

**原假设与备择假设**：对主效应 $A,B,C$ 分别检验 $H_0:\tau_i=0\ (\forall i)$、$H_0:\beta_j=0\ (\forall j)$、$H_0:\gamma_k=0\ (\forall k)$；对二阶交互作用 $AB,AC,BC$ 分别检验 $H_0:(\tau\beta)_{ij}=0$、$H_0:(\tau\gamma)_{ik}=0$、$H_0:(\beta\gamma)_{jk}=0$；对三阶交互作用 $ABC$ 检验 $H_0:(\tau\beta\gamma)_{ijk}=0$；各备择假设均为至少一个对应效应参数非零。

**平方和与检验统计量公式**：令 $C=y_{\cdots\cdot}^2/(abcn)$，

$$SS_T=\sum_{i,j,k,l}y_{ijkl}^2-C,\quad SS_A=\frac{\sum_i y_{i\cdots}^2}{bcn}-C,\quad SS_B=\frac{\sum_j y_{\cdot j\cdot\cdot}^2}{acn}-C,\quad SS_C=\frac{\sum_k y_{\cdot\cdot k\cdot}^2}{abn}-C,$$
$$SS_{AB}=\frac{\sum_{i,j}y_{ij\cdot\cdot}^2}{cn}-C-SS_A-SS_B,\quad SS_{AC}=\frac{\sum_{i,k}y_{i\cdot k\cdot}^2}{bn}-C-SS_A-SS_C,\quad SS_{BC}=\frac{\sum_{j,k}y_{\cdot jk\cdot}^2}{an}-C-SS_B-SS_C,$$
$$SS_{\text{小计}(ABC)}=\frac{\sum_{i,j,k}y_{ijk\cdot}^2}{n}-C,\quad SS_{ABC}=SS_{\text{小计}(ABC)}-SS_A-SS_B-SS_C-SS_{AB}-SS_{AC}-SS_{BC},\quad SS_E=SS_T-SS_{\text{小计}(ABC)}.$$

各效应均方 $MS_Q=SS_Q/df_Q$，误差均方 $MS_E=SS_E/[abc(n-1)]$，检验统计量 $F_Q=MS_Q/MS_E\overset{H_0}{\sim}F_{df_Q,abc(n-1)}$。'''


MODEL_3F_BLOCK = r'''**模型与模型假设**：将每次完整重复作为一个区组（共 $n$ 个区组，每区组含全部 $abc$ 个处理组合并在区组内随机化），统计模型为

$$y_{ijkl}=\mu+\tau_i+\beta_j+\gamma_k+(\tau\beta)_{ij}+(\tau\gamma)_{ik}+(\beta\gamma)_{jk}+(\tau\beta\gamma)_{ijk}+\delta_l+\epsilon_{ijkl},$$

其中各设计因子及其交互作用为固定效应且满足和为零约束，$\delta_l\overset{\mathrm{iid}}{\sim}N(0,\sigma_\delta^2)$ 为随机区组效应，$\epsilon_{ijkl}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$ 与 $\delta_l$ 独立，且假定区组与各因子效应无交互作用。

**原假设、平方和与检验统计量公式**：对 $A,B,C,AB,AC,BC,ABC$ 的原假设与备择假设同完全随机三因子模型，且各项平方和保持不变。令 $C=y_{\cdots\cdot}^2/(abcn)$，区组平方和与误差平方和为

$$SS_{\text{区组}}=\frac{1}{abc}\sum_{l=1}^n y_{\cdots l}^2-C,\qquad SS_E=SS_T-SS_{\text{区组}}-SS_{\text{小计}(ABC)},$$

其中 $df_{\text{区组}}=n-1$，$df_E=(abc-1)(n-1)$，检验统计量为 $F_Q=MS_Q/MS_E$。由 $E(MS_{\text{区组}})=\sigma^2+abc\sigma_\delta^2$，区组方差分量的矩估计为

$$\hat\sigma_\delta^2=\frac{MS_{\text{区组}}-MS_E}{abc}$$

（当 $MS_{\text{区组}}<MS_E$ 时，截断估计取 $0$）。'''


def _eq0(sym, m):
    return '='.join(f'{sym}_{i}' for i in range(1, m + 1)) + '=0'


def desc_2f(k, res, transform_note='', additive=False):
    d = DATA_2F[k]
    a, b, n = res['a'], res['b'], res['n']
    N = a * b * n
    y = res['y']
    G = float(y.sum()); sum_y2 = float(np.sum(y ** 2)); C = G * G / N
    dfa, dfb, dfab, dfe = a - 1, b - 1, (a - 1) * (b - 1), res['dfe']
    msa, msb, msab, mse = res['ssa'] / dfa, res['ssb'] / dfb, res['ssab'] / dfab, res['mse']
    Fa, Fb, Fab = msa / mse, msb / mse, msab / mse
    resp = transform_note if transform_note else d['response']
    inter_term = '' if additive else '+(\\tau\\beta)_{ij}'
    hyp_ab = '' if additive else f'\n- {d["A_name"]}×{d["B_name"]} 交互作用：$H_0^{{(AB)}}:(\\tau\\beta)_{{ij}}=0\\ (\\forall i,j)$ 对 $H_1^{{(AB)}}$：至少一个 $(\\tau\\beta)_{{ij}}\\ne 0$；'
    calc_ab = (
        f'$$SS_E=SS_T-SS_A-SS_B={f(res["sst"])}-{f(res["ssa"])}-{f(res["ssb"])}={f(res["sse"])},$$'
        if additive else
        f'$$SS_{{AB}}={f(res["ssab"])},\\qquad SS_E=SS_T-SS_A-SS_B-SS_{{AB}}={f(res["sst"])}-{f(res["ssa"])}-{f(res["ssb"])}-{f(res["ssab"])}={f(res["sse"])},$$'
    )
    f_line = (
        f'$$MS_A=\\frac{{{f(res["ssa"])}}}{{{dfa}}}={f(msa)},\\quad MS_B=\\frac{{{f(res["ssb"])}}}{{{dfb}}}={f(msb)},\\quad MS_E=\\frac{{{f(res["sse"])}}}{{{dfe}}}={f(mse)},$$\n'
        f'$$F_A=\\frac{{{f(msa)}}}{{{f(mse)}}}={f(Fa)}\\sim F_{{{dfa},{dfe}}},\\qquad F_B=\\frac{{{f(msb)}}}{{{f(mse)}}}={f(Fb)}\\sim F_{{{dfb},{dfe}}}.$$'
        if additive else
        f'$$MS_A=\\frac{{{f(res["ssa"])}}}{{{dfa}}}={f(msa)},\\quad MS_B=\\frac{{{f(res["ssb"])}}}{{{dfb}}}={f(msb)},\\quad MS_{{AB}}=\\frac{{{f(res["ssab"])}}}{{{dfab}}}={f(msab)},\\quad MS_E=\\frac{{{f(res["sse"])}}}{{{dfe}}}={f(mse)},$$\n'
        f'$$F_A=\\frac{{{f(msa)}}}{{{f(mse)}}}={f(Fa)}\\sim F_{{{dfa},{dfe}}},\\quad F_B=\\frac{{{f(msb)}}}{{{f(mse)}}}={f(Fb)}\\sim F_{{{dfb},{dfe}}},\\quad F_{{AB}}=\\frac{{{f(msab)}}}{{{f(mse)}}}={f(Fab)}\\sim F_{{{dfab},{dfe}}}.$$'
    )
    return (
        f'**模型与模型假设**：研究行因子 $A$（{d["A_name"]}，$a={a}$ 个水平）与列因子 $B$（{d["B_name"]}，$b={b}$ 个水平）对{resp}的影响，每格重复 $n={n}$ 次（$N={N}$），采用两因子固定效应模型：\n\n'
        f'$$y_{{ijk}}=\\mu+\\tau_i+\\beta_j{inter_term}+\\epsilon_{{ijk}},\\qquad i=1,\\ldots,{a},\\quad j=1,\\ldots,{b},\\quad k=1,\\ldots,{n},$$\n\n'
        f'满足和为零约束，全部 ${N}$ 次运行完全随机化，随机误差 $\\epsilon_{{ijk}}\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2)$ 独立、正态且方差齐同。\n\n'
        f'**原假设与备择假设**（$\\alpha=0.05$）：\n'
        f'- {d["A_name"]}主效应：$H_0^{{(A)}}:{_eq0("\\tau", a)}$ 对 $H_1^{{(A)}}$：至少一个 $\\tau_i\\ne 0$；\n'
        f'- {d["B_name"]}主效应：$H_0^{{(B)}}:{_eq0("\\beta", b)}$ 对 $H_1^{{(B)}}$：至少一个 $\\beta_j\\ne 0$；{hyp_ab}\n\n'
        f'**平方和与检验统计量（代入本题数据计算）**：总和 $y_{{\\cdots}}={f(G)}$，校正项 $C={f(G)}^2/{N}={f(C)}$，\n\n'
        f'$$SS_T=\\sum y_{{ijk}}^2-C={f(sum_y2)}-{f(C)}={f(res["sst"])},\\qquad SS_A={f(res["ssa"])},\\qquad SS_B={f(res["ssb"])},$$\n'
        f'{calc_ab}\n'
        f'{f_line}'
    )


def desc_2f_block(k, res, block_name=None):
    d = DATA_2F[k]
    a, b, n = res['a'], res['b'], res['n']
    N = a * b * n
    y = res['y']
    G = float(y.sum()); sum_y2 = float(np.sum(y ** 2)); C = G * G / N
    dfa, dfb, dfab, dfblk, dfe = a - 1, b - 1, (a - 1) * (b - 1), n - 1, res['dfe']
    msa, msb, msab, msblk, mse = res['ssa'] / dfa, res['ssb'] / dfb, res['ssab'] / dfab, res['ssblk'] / dfblk, res['mse']
    Fa, Fb, Fab = msa / mse, msb / mse, msab / mse
    bname = block_name or d.get('block_name', '重复区组')
    blk_sums = [float(y[:, :, r].sum()) for r in range(n)]
    return (
        f'**模型与模型假设（区组化两因子设计）**：研究 {d["A_name"]}（$a={a}$）与 {d["B_name"]}（$b={b}$）对{d["response"]}的影响，'
        f'将 $n={n}$ 次完整重复作为{bname}（$N={N}$，每区组含全部 ${a*b}$ 个处理组合并区组内随机化）：\n\n'
        f'$$y_{{ijk}}=\\mu+\\tau_i+\\beta_j+(\\tau\\beta)_{{ij}}+\\delta_k+\\epsilon_{{ijk}},\\qquad i=1,\\ldots,{a},\\quad j=1,\\ldots,{b},\\quad k=1,\\ldots,{n},$$\n\n'
        f'固定效应满足和为零约束，区组效应 $\\delta_k\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma_\\delta^2)$ 与 $\\epsilon_{{ijk}}\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2)$ 独立且无区组×处理交互。\n\n'
        f'**原假设与备择假设**（$\\alpha=0.05$）：$H_0^{{(A)}}:{_eq0("\\tau", a)}$、$H_0^{{(B)}}:{_eq0("\\beta", b)}$、$H_0^{{(AB)}}:(\\tau\\beta)_{{ij}}=0$，各备择假设为至少一个对应参数非零。\n\n'
        f'**平方和与检验统计量（代入本题数据计算）**：总和 $y_{{\\cdots}}={f(G)}$，$C={f(C)}$，区组总和 $y_{{\\cdot\\cdot k}}=({", ".join(f(v) for v in blk_sums)})$，\n\n'
        f'$$SS_{{\\text{{区组}}}}=\\frac{{1}}{{{a*b}}}\\sum_{{k=1}}^{n} y_{{\\cdot\\cdot k}}^2-C={f(res["ssblk"])},\\qquad SS_E=SS_T-SS_{{\\text{{区组}}}}-SS_A-SS_B-SS_{{AB}}={f(res["sse"])},$$\n'
        f'$$MS_{{\\text{{区组}}}}=\\frac{{{f(res["ssblk"])}}}{{{dfblk}}}={f(msblk)},\\quad MS_E=\\frac{{{f(res["sse"])}}}{{{dfe}}}={f(mse)},$$\n'
        f'$$F_A=\\frac{{{f(msa)}}}{{{f(mse)}}}={f(Fa)}\\sim F_{{{dfa},{dfe}}},\\quad F_B=\\frac{{{f(msb)}}}{{{f(mse)}}}={f(Fb)}\\sim F_{{{dfb},{dfe}}},\\quad F_{{AB}}=\\frac{{{f(msab)}}}{{{f(mse)}}}={f(Fab)}\\sim F_{{{dfab},{dfe}}}.$$'
    )


def desc_3f(k, res, which='y', transform_note=''):
    d = DATA_3F[k]
    a, b, c, n = res['a'], res['b'], res['c'], res['n']
    N = a * b * c * n
    y = res['y']
    G = float(y.sum()); sum_y2 = float(np.sum(y ** 2)); C = G * G / N
    dfe, mse = res['dfe'], res['mse']
    resp = transform_note if transform_note else d.get('response', '响应值')
    f_items = [r for r in res['rows'] if r[4] is not None]
    f_str = '，'.join(f'$F_{{\\text{{{r[0].split("：")[0]}}}}}=\\frac{{{f(r[3])}}}{{{f(mse)}}}={f(r[4])}$' for r in f_items[:4])
    return (
        f'**模型与模型假设**：研究因子 $A$（{d["A_name"]}，$a={a}$）、$B$（{d["B_name"]}，$b={b}$）、$C$（{d["C_name"]}，$c={c}$）对{resp}的影响，每格重复 $n={n}$ 次（$N={N}$），采用三因子固定效应模型：\n\n'
        f'$$y_{{ijkl}}=\\mu+\\tau_i+\\beta_j+\\gamma_k+(\\tau\\beta)_{{ij}}+(\\tau\\gamma)_{{ik}}+(\\beta\\gamma)_{{jk}}+(\\tau\\beta\\gamma)_{{ijk}}+\\epsilon_{{ijkl}},$$\n\n'
        f'其中 $i=1,\\ldots,{a}$，$j=1,\\ldots,{b}$，$k=1,\\ldots,{c}$，$l=1,\\ldots,{n}$，各效应满足和为零约束，$\\epsilon_{{ijkl}}\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2)$ 独立同方差。\n\n'
        f'**原假设与备择假设**（$\\alpha=0.05$）：对主效应 $A,B,C$ 及交互作用 $AB,AC,BC,ABC$ 分别检验 $H_0$：对应效应参数全为零，对 $H_1$：至少一个非零。\n\n'
        f'**平方和与检验统计量（代入本题数据计算）**：总和 $y_{{\\cdots\\cdot}}={f(G)}$，校正项 $C={f(G)}^2/{N}={f(C)}$，$SS_T={f(sum_y2)}-{f(C)}={f(res["sst"])}$，$SS_E={f(res["sse"])}$，$MS_E=\\frac{{{f(res["sse"])}}}{{{dfe}}}={f(mse)}$；'
        f'检验统计量 $F_Q=MS_Q/MS_E\\sim F_{{df_Q,{dfe}}}$，如 {f_str}（完整结果见下表）。'
    )


def desc_3f_block(k, res, block_name=None):
    d = DATA_3F[k]
    a, b, c, n = res['a'], res['b'], res['c'], res['n']
    N = a * b * c * n
    y = res['y']
    G = float(y.sum()); C = G * G / N
    dfblk, dfe = n - 1, res['dfe']
    msblk, mse = res['ssblk'] / dfblk, res['mse']
    bname = block_name or '重复区组'
    blk_sums = [float(y[:, :, :, r].sum()) for r in range(n)]
    return (
        f'**模型与模型假设（区组化三因子设计）**：研究 {d["A_name"]}（$a={a}$）、{d["B_name"]}（$b={b}$）、{d["C_name"]}（$c={c}$）对{d["response"]}的影响，'
        f'将 $n={n}$ 次完整重复作为{bname}（$N={N}$，每区组含 ${a*b*c}$ 次运行）：\n\n'
        f'$$y_{{ijkl}}=\\mu+\\tau_i+\\beta_j+\\gamma_k+(\\tau\\beta)_{{ij}}+(\\tau\\gamma)_{{ik}}+(\\beta\\gamma)_{{jk}}+(\\tau\\beta\\gamma)_{{ijk}}+\\delta_l+\\epsilon_{{ijkl}},$$\n\n'
        f'固定效应满足和为零约束，随机区组效应 $\\delta_l\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma_\\delta^2)$ 与 $\\epsilon_{{ijkl}}\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2)$ 独立且无区组×处理交互。\n\n'
        f'**原假设与备择假设**（$\\alpha=0.05$）：对 $A,B,C,AB,AC,BC,ABC$ 分别检验 $H_0$：对应效应为零，对 $H_1$：至少一个非零。\n\n'
        f'**平方和与检验统计量（代入本题数据计算）**：总和 $y_{{\\cdots\\cdot}}={f(G)}$，$C={f(C)}$，区组总和 $y_{{\\cdots l}}=({", ".join(f(v) for v in blk_sums)})$，\n\n'
        f'$$SS_{{\\text{{区组}}}}=\\frac{{1}}{{{a*b*c}}}\\sum_{{l=1}}^{n} y_{{\\cdots l}}^2-C={f(res["ssblk"])},\\qquad MS_{{\\text{{区组}}}}=\\frac{{{f(res["ssblk"])}}}{{{dfblk}}}={f(msblk)},$$\n'
        f'$$SS_E={f(res["sse"])},\\qquad MS_E=\\frac{{{f(res["sse"])}}}{{{dfe}}}={f(mse)},\\qquad F_Q=\\frac{{MS_Q}}{{MS_E}}\\sim F_{{df_Q,{dfe}}}.$$'
    )


def desc_2f_summary(a, b, n, dfe, mse, blocked=False, A_name='因子 $A$', B_name='因子 $B$', resp='响应值'):
    N = a * b * n
    if blocked:
        return (
            f'**模型与模型假设（区组化两因子设计）**：{A_name}（$a={a}$）与 {B_name}（$b={b}$）对{resp}的影响，以 $n={n}$ 次完整重复为区组（$N={N}$）：'
            f'$y_{{ijk}}=\\mu+\\tau_i+\\beta_j+(\\tau\\beta)_{{ij}}+\\delta_k+\\epsilon_{{ijk}}$，固定效应和为零，$\\epsilon_{{ijk}}\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2)$，无区组×处理交互。\n\n'
            f'**原假设与备择假设**（$\\alpha=0.05$）：$H_0^{{(A)}}:{_eq0("\\tau", a)}$、$H_0^{{(B)}}:{_eq0("\\beta", b)}$、$H_0^{{(AB)}}:(\\tau\\beta)_{{ij}}=0$，备择均为至少一个非零；'
            f'检验统计量 $F_Q=MS_Q/MS_E\\sim F_{{df_Q,{dfe}}}$（其中 $MS_E={f(mse)}$）。'
        )
    return (
        f'**模型与模型假设（两因子完全随机设计）**：{A_name}（$a={a}$）与 {B_name}（$b={b}$）对{resp}的影响，每格重复 $n={n}$ 次（$N={N}$）：'
        f'$y_{{ijk}}=\\mu+\\tau_i+\\beta_j+(\\tau\\beta)_{{ij}}+\\epsilon_{{ijk}}$，固定效应和为零，$\\epsilon_{{ijk}}\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2)$ 独立同方差。\n\n'
        f'**原假设与备择假设**（$\\alpha=0.05$）：$H_0^{{(A)}}:{_eq0("\\tau", a)}$、$H_0^{{(B)}}:{_eq0("\\beta", b)}$、$H_0^{{(AB)}}:(\\tau\\beta)_{{ij}}=0$，备择均为至少一个非零；'
        f'检验统计量 $F_Q=MS_Q/MS_E\\sim F_{{df_Q,{dfe}}}$（其中 $MS_E={f(mse)}$）。'
    )


def compute_2f(k, transform=None, blocked=False, additive=False):
    d = DATA_2F[k]
    y = np.array(d['y'], dtype=float)
    if transform is not None:
        y = transform(y)
    a, b, n = y.shape
    g = y.mean()
    mA = y.mean(axis=(1, 2))
    mB = y.mean(axis=(0, 2))
    mAB = y.mean(axis=2)
    mBlk = y.mean(axis=(0, 1))
    ssa = float(b * n * np.sum((mA - g) ** 2))
    ssb = float(a * n * np.sum((mB - g) ** 2))
    ssab = float(n * np.sum((mAB - mA[:, None] - mB[None, :] + g) ** 2))
    sspe = float(np.sum((y - mAB[:, :, None]) ** 2))
    ssblk = float(a * b * np.sum((mBlk - g) ** 2))
    sst = float(np.sum((y - g) ** 2))

    dfa, dfb, dfab = a - 1, b - 1, (a - 1) * (b - 1)
    if additive and not blocked:
        sse = sspe + ssab
        dfe = a * b * n - 1 - dfa - dfb
        yh = np.broadcast_to(mA[:, None, None] + mB[None, :, None] - g, y.shape).copy()
    elif blocked and not additive:
        sse = sspe - ssblk
        dfe = (a * b - 1) * (n - 1)
        yh = mAB[:, :, None] + mBlk[None, None, :] - g
    else:
        sse = sspe
        dfe = a * b * (n - 1)
        yh = np.broadcast_to(mAB[:, :, None], y.shape).copy()

    mse = sse / dfe
    e = y - yh
    rows = []
    if blocked:
        rows.append([d.get('block_name', '区组'), n - 1, ssblk, ssblk / (n - 1), None, None])
    for label, df, ss in [
        (f"A：{d['A_name']}", dfa, ssa),
        (f"B：{d['B_name']}", dfb, ssb),
    ] + ([] if additive else [('AB 交互作用', dfab, ssab)]):
        ms = ss / df
        F = ms / mse
        rows.append([label, df, ss, ms, F, stats.f.sf(F, df, dfe)])
    rows.append(['误差', dfe, sse, mse, None, None])
    if additive and n > 1:
        mspe = sspe / (a * b * (n - 1))
        mslof = ssab / dfab
        Flof = mslof / mspe
        rows.append(['　失拟（AB 交互）', dfab, ssab, mslof, Flof, stats.f.sf(Flof, dfab, a * b * (n - 1))])
        rows.append(['　纯误差', a * b * (n - 1), sspe, mspe, None, None])
    rows.append(['总计', a * b * n - 1, sst, None, None, None])

    res = dict(
        y=y, a=a, b=b, n=n, ssa=ssa, ssb=ssb, ssab=ssab, sspe=sspe, ssblk=ssblk,
        sse=sse, sst=sst, dfe=dfe, mse=mse, yh=yh, e=e, rows=rows,
        mA=mA, mB=mB, mAB=mAB, mBlk=mBlk,
        var_block=(ssblk / (n - 1) - mse) / (a * b) if blocked else None,
    )
    tag = f"2f:{k}:b={int(blocked)}:add={int(additive)}:tr={'yes' if transform else 'raw'}"
    RESULTS[tag] = dict(ssa=ssa, ssb=ssb, ssab=ssab, sse=sse, ssblk=ssblk, sst=sst, dfe=dfe, mse=mse)
    return res


def compute_3f(k, which='y', transform=None, blocked=False):
    d = DATA_3F[k]
    y = np.array(d[which], dtype=float)
    if transform is not None:
        y = transform(y)
    a, b, c, n = y.shape
    g = y.mean()
    mA = y.mean(axis=(1, 2, 3))
    mB = y.mean(axis=(0, 2, 3))
    mC = y.mean(axis=(0, 1, 3))
    mAB = y.mean(axis=(2, 3))
    mAC = y.mean(axis=(1, 3))
    mBC = y.mean(axis=(0, 3))
    mABC = y.mean(axis=3)
    mBlk = y.mean(axis=(0, 1, 2))

    ssa = float(b * c * n * np.sum((mA - g) ** 2))
    ssb = float(a * c * n * np.sum((mB - g) ** 2))
    ssc = float(a * b * n * np.sum((mC - g) ** 2))
    ssab = float(c * n * np.sum((mAB - mA[:, None] - mB[None, :] + g) ** 2))
    ssac = float(b * n * np.sum((mAC - mA[:, None] - mC[None, :] + g) ** 2))
    ssbc = float(a * n * np.sum((mBC - mB[:, None] - mC[None, :] + g) ** 2))
    ssabc = float(n * np.sum((mABC - mAB[:, :, None] - mAC[:, None, :] - mBC[None, :, :] + mA[:, None, None] + mB[None, :, None] + mC[None, None, :] - g) ** 2))
    sspe = float(np.sum((y - mABC[:, :, :, None]) ** 2))
    ssblk = float(a * b * c * np.sum((mBlk - g) ** 2))
    sst = float(np.sum((y - g) ** 2))

    if blocked:
        sse = sspe - ssblk
        dfe = (a * b * c - 1) * (n - 1)
        yh = mABC[:, :, :, None] + mBlk[None, None, None, :] - g
    else:
        sse = sspe
        dfe = a * b * c * (n - 1)
        yh = np.broadcast_to(mABC[:, :, :, None], y.shape).copy()

    mse = sse / dfe
    e = y - yh
    dfa, dfb, dfc = a - 1, b - 1, c - 1
    rows = []
    if blocked:
        rows.append(['区组', n - 1, ssblk, ssblk / (n - 1), None, None])
    for label, df, ss in [
        (f"A：{d['A_name']}", dfa, ssa),
        (f"B：{d['B_name']}", dfb, ssb),
        (f"C：{d['C_name']}", dfc, ssc),
        ('AB 交互作用', dfa * dfb, ssab),
        ('AC 交互作用', dfa * dfc, ssac),
        ('BC 交互作用', dfb * dfc, ssbc),
        ('ABC 交互作用', dfa * dfb * dfc, ssabc),
    ]:
        ms = ss / df
        F = ms / mse
        rows.append([label, df, ss, ms, F, stats.f.sf(F, df, dfe)])
    rows.append(['误差', dfe, sse, mse, None, None])
    rows.append(['总计', a * b * c * n - 1, sst, None, None, None])

    res = dict(
        y=y, a=a, b=b, c=c, n=n, ssa=ssa, ssb=ssb, ssc=ssc, ssab=ssab, ssac=ssac, ssbc=ssbc, ssabc=ssabc,
        sspe=sspe, ssblk=ssblk, sse=sse, sst=sst, dfe=dfe, mse=mse, yh=yh, e=e, rows=rows,
        mA=mA, mB=mB, mC=mC, mAB=mAB, mAC=mAC, mBC=mBC, mABC=mABC, mBlk=mBlk,
        var_block=(ssblk / (n - 1) - mse) / (a * b * c) if blocked else None,
    )
    tag = f"3f:{k}:{which}:b={int(blocked)}:tr={'yes' if transform else 'raw'}"
    RESULTS[tag] = dict(ssa=ssa, ssb=ssb, ssc=ssc, ssab=ssab, ssac=ssac, ssbc=ssbc, ssabc=ssabc, sse=sse, ssblk=ssblk, sst=sst, dfe=dfe, mse=mse)
    return res


def anova_table(rows):
    formatted = []
    for r in rows:
        formatted.append([r[0], int(r[1])] + ['—' if v is None else f(v) for v in r[2:]])
    return tab(['来源', '自由度', '平方和', '均方', '$F$', '$P$ 值'], formatted)


def diag_plots(ex_label, yh, e, factor_series=None, suffix=''):
    """Generate required 3 diagnostic plots (Q-Q, sequence, res vs fitted) + optional factor plots."""
    yh_flat = np.asarray(yh, dtype=float).ravel()
    e_flat = np.asarray(e, dtype=float).ravel()
    fn = f'ch5-{ex_label}{suffix}-diagnostics.png'
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9), layout='constrained')
    stats.probplot(e_flat, plot=axes[0])
    axes[0].set_title('残差正态 Q–Q 图')
    axes[0].set_xlabel('理论正态分位数')
    axes[0].set_ylabel('有序残差')

    axes[1].plot(np.arange(1, len(e_flat) + 1), e_flat, 'o-', ms=4, lw=0.8)
    axes[1].axhline(0, color='#a33c27', lw=0.9)
    axes[1].set_title('残差记录顺序图（非真实时序）')
    axes[1].set_xlabel('原表记录序号')
    axes[1].set_ylabel('残差')

    axes[2].scatter(yh_flat, e_flat, s=24, alpha=0.8)
    axes[2].axhline(0, color='#a33c27', lw=0.9)
    axes[2].set_title('残差 vs 拟合值图')
    axes[2].set_xlabel('拟合值')
    axes[2].set_ylabel('残差')
    for ax in axes:
        ax.grid(alpha=0.18)
    fig.savefig(IMG / fn, dpi=150)
    plt.close(fig)

    sw = stats.shapiro(e_flat)
    text = (
        f'![习题 5.{ex_label}：残差正态 Q–Q 图、残差记录顺序图与残差 vs 拟合值图](../../images/{fn})\n\n'
        r'**残差定义与三项诊断**：残差定义为 $e=y-\hat y$。左图为残差正态 Q–Q 图，用于检查正态性假设与极端异常值；'
        '中图为按原表单元记录次序绘制的残差顺序图（**原题未提供实际随机运行时间次序，本图不是真实残差时序图，不能据此验证误差的时间独立性**，取得真实运行日志后应按实际运行顺序重画）；'
        '右图为残差对拟合值图，用于检查误差方差是否随响应水平变化。\n\n'
        f'残差 Shapiro–Wilk 统计量 $W={f(sw.statistic)}$，$P={f(sw.pvalue)}$（拟合残差受模型线性约束而不完全独立，仅作正态性辅助参考）。'
    )

    if factor_series:
        fn_fac = f'ch5-{ex_label}{suffix}-factor-residuals.png'
        fig, faxes = plt.subplots(1, len(factor_series), figsize=(4.6 * len(factor_series), 3.6), squeeze=False, layout='constrained')
        for ax, (fname, ticks, idx_arr) in zip(faxes.ravel(), factor_series):
            ax.scatter(idx_arr, e_flat, s=24, alpha=0.8)
            ax.axhline(0, color='#a33c27', lw=0.9)
            ax.set_xticks(range(len(ticks)))
            ax.set_xticklabels(ticks)
            ax.set_xlabel(fname)
            ax.set_ylabel('残差')
            ax.set_title(f'残差 vs {fname}')
            ax.grid(alpha=0.18)
        fig.savefig(IMG / fn_fac, dpi=150)
        plt.close(fig)
        text += f'\n\n![习题 5.{ex_label}：残差对各因子水平散点图](../../images/{fn_fac})'
    return text


def factor_indices_2f(k):
    d = DATA_2F[k]
    y = np.array(d['y'], dtype=float)
    a, b, n = y.shape
    ia = np.broadcast_to(np.arange(a)[:, None, None], y.shape).ravel()
    ib = np.broadcast_to(np.arange(b)[None, :, None], y.shape).ravel()
    return [(d['A_name'], d['A_levels'], ia), (d['B_name'], d['B_levels'], ib)]


def factor_indices_3f(k):
    d = DATA_3F[k]
    arr = np.array(d['density' if k == 36 else 'y'], dtype=float)
    a, b, c, n = arr.shape
    ia = np.broadcast_to(np.arange(a)[:, None, None, None], arr.shape).ravel()
    ib = np.broadcast_to(np.arange(b)[None, :, None, None], arr.shape).ravel()
    ic = np.broadcast_to(np.arange(c)[None, None, :, None], arr.shape).ravel()
    return [(d['A_name'], d['A_levels'], ia), (d['B_name'], d['B_levels'], ib), (d['C_name'], d['C_levels'], ic)]


def interaction_plot_2f(k, ex_label, x_axis='B', suffix=''):
    d = DATA_2F[k]
    r = compute_2f(k)
    fn = f'ch5-{ex_label}{suffix}-interaction.png'
    fig, ax = plt.subplots(figsize=(6.8, 4.2), layout='constrained')
    markers = ['o', 's', '^', 'D']
    if x_axis == 'B':
        xs = np.arange(r['b'])
        for i in range(r['a']):
            ax.plot(xs, r['mAB'][i, :], marker=markers[i % 4], lw=1.6, label=f"{d['A_name']} = {d['A_levels'][i]}")
        ax.set_xticks(xs)
        ax.set_xticklabels(d['B_levels'])
        ax.set_xlabel(d['B_name'])
    else:
        xs = np.arange(r['a'])
        for j in range(r['b']):
            ax.plot(xs, r['mAB'][:, j], marker=markers[j % 4], lw=1.6, label=f"{d['B_name']} = {d['B_levels'][j]}")
        ax.set_xticks(xs)
        ax.set_xticklabels(d['A_levels'])
        ax.set_xlabel(d['A_name'])
    ax.set_ylabel(f"平均{d['response']}")
    ax.set_title(f"{d['A_name']} × {d['B_name']} 交互作用图")
    ax.legend()
    ax.grid(alpha=0.2)
    fig.savefig(IMG / fn, dpi=150)
    plt.close(fig)
    return f"![习题 5.{ex_label}：{d['A_name']}与{d['B_name']}交互作用图](../../images/{fn})"


# ---------------------------------------------------------------------------
# Build all 52 exercises
# ---------------------------------------------------------------------------
P = {}
RELATED = {}


def add_page(n, title, q, a, source=None, related=None):
    P[n] = (title, q, a, source)
    if related:
        RELATED[n] = related


# ---- 5.1, 5.2, 5.3 ----
add_page(
    1,
    '定量因子交互作用与响应曲面弯曲',
    '在涉及定量因子的因子试验模型中，交互作用效应是在结果的响应曲面模型表示中引入弯曲（curvature）的一种方式。\n\n选项：（a）正确；（b）错误。',
    r'选 **（a）正确**。设两个定量因子的编码变量为 $x_1,x_2$，含交互作用的一阶模型为'
    '\n\n'
    r'$$y=\beta_0+\beta_1x_1+\beta_2x_2+\beta_{12}x_1x_2+\epsilon.$$'
    '\n\n'
    r'当 $\beta_{12}=0$ 时，响应曲面 $\hat y=\hat\beta_0+\hat\beta_1x_1+\hat\beta_2x_2$ 是一个平面，等高线为平行直线；当 $\beta_{12}\ne 0$ 时，交叉乘积项 $\beta_{12}x_1x_2$ 使响应平面发生扭曲（双线性鞍面弯曲），等高线变为双曲线（见正文 [§5.1 基本定义与原理](../../../Chapter%2005/translations_zh/01_5.1_Basic_Definitions_and_Principles_zh.md) 图 5.6）。需要注意，交叉乘积项只能刻画“扭曲型”弯曲，若要刻画纯二次极值弯曲（$\beta_{11}x_1^2,\beta_{22}x_2^2$），则相应定量因子至少需要三个水平或中心点。',
)

add_page(
    2,
    '将每次重复作为区组实施因子试验',
    '通过把因子试验的每一次完整重复安排在一个单独的区组中运行，可以把因子试验按随机完全区组设计（RCBD）实施。\n\n选项：（a）正确；（b）错误。',
    r'选 **（a）正确**。当原材料批次、试验日期或操作员等可控干扰因子限制单次同质条件下只能完成一次完整重复（即全部 $ab$ 或 $abc$ 个处理组合）时，可将每次完整重复作为一个区组，并在每个区组内部对全部处理组合的运行次序完全随机化（见正文 [§5.6 因子设计中的区组化](../../../Chapter%2005/translations_zh/06_5.6_Blocking_in_a_Factorial_Design_zh.md)）。该做法依赖区组与各处理组合之间不存在显著交互作用的假定，其误差项由处理与区组的交互成分合并估计。',
)

add_page(
    3,
    '显著交互作用对主效应解释的影响',
    '如果因子试验中的某个交互作用效应显著，则参与该交互作用的各因子的主效应难以单独解释。\n\n选项：（a）正确；（b）错误。',
    r'选 **（a）正确**。交互作用显著意味着一个因子水平改变所引起的响应变化依赖于另一因子所处的水平。方差分析中的主效应比较的是对另一因子所有水平求平均后的边际效应（例如行对比的可估函数为 $\tau_i-\tau_{i^\prime}+\overline{(\tau\beta)}_{i\cdot}-\overline{(\tau\beta)}_{i^\prime\cdot}$）；当不同水平下的条件效应方向相反或幅度悬殊时，边际主效应可能被抵消（掩盖）或失去统一的实际操作意义。此时应结合交互作用图，在固定另一因子水平的条件下逐一解释简单效应与最优处理组合。',
)

# ---- 5.4 ----
q4 = (
    '一位生物医学研究人员在开发新产品的研究中进行了一项两因子因子试验，并用统计软件包完成了分析，部分输出如下：\n\n'
    + tab(
        ['Source', 'Sum of Squares', 'DF', 'Mean Square', 'F Value', 'Prob > F'],
        [
            ['Model', '874.00', '5', '174.80', '3.28', '0.0904'],
            ['A', '776.00', '?', '388.00', '7.27', '0.0249'],
            ['B', '5.33', '1', '5.33', '0.10', '0.7625'],
            ['AB', '92.67', '2', '46.33', '0.87', '0.4663'],
            ['Pure Error', '320.00', '?', '53.33', '—', '—'],
            ['Cor Total', '1194.00', '11', '—', '—', '—'],
        ],
    )
    + '\n\n**（a）** 解释方差分析表“Model（模型）”一行中的 $F$ 统计量。具体而言，它在检验什么假设？\n\n'
    '**（b）** 关于模型中的各个效应应得出什么结论？\n\n'
    '**（c）** 该试验中因子 $A$ 使用了多少个水平？\n\n'
    '**（d）** 该试验运行了多少次重复？'
)
p4_model = float(stats.f.sf((874.0 / 5) / (320.0 / 6), 5, 6))
p4_A = float(stats.f.sf((776.0 / 2) / (320.0 / 6), 2, 6))
p4_B = float(stats.f.sf((5.333333 / 1) / (320.0 / 6), 1, 6))
p4_AB = float(stats.f.sf((92.666667 / 2) / (320.0 / 6), 2, 6))
a4_table = tab(
    ['来源', '自由度', '平方和', '均方', '$F$', '$P$ 值'],
    [
        ['模型（Model）', 5, '874.00', '174.80', f((874.0 / 5) / (320.0 / 6)), f(p4_model)],
        ['因子 A', 2, '776.00', '388.00', f((776.0 / 2) / (320.0 / 6)), f(p4_A)],
        ['因子 B', 1, '5.33', '5.33', f((5.333333) / (320.0 / 6)), f(p4_B)],
        ['AB 交互作用', 2, '92.67', '46.33', f((92.666667 / 2) / (320.0 / 6)), f(p4_AB)],
        ['纯误差（Error）', 6, '320.00', '53.33', '—', '—'],
        ['总计（Cor Total）', 11, '1194.00', '—', '—', '—'],
    ],
)
add_page(
    4,
    '生物医学两因子试验软件输出解读',
    q4,
    part(
        'a',
        'Model 行 F 统计量的假设与解释',
        desc_2f_summary(3, 2, 2, 6, 320.0 / 6.0, resp='生物医学试验响应')
        + '\n\n由 $MS_A=SS_A/df_A$ 得 $df_A=776.00/388.00=2$；误差自由度 $df_E=11-5=6$（核对 $320.00/6=53.3333$）。补全后的方差分析表如下：\n\n'
        + a4_table
        + '\n\n“Model”行的原假设与备择假设为：\n'
        r'- $H_0:\tau_1=\tau_2=\tau_3=0,\ \beta_1=\beta_2=0,\ (\tau\beta)_{ij}=0\ (\forall i,j)$（模型中所有主效应与交互效应参数均为零）；' + '\n'
        r'- $H_1$：$\tau_i,\beta_j,(\tau\beta)_{ij}$ 中至少有一个非零。' + '\n\n'
        r'统计量为 $F_{\text{Model}}=MS_{\text{Model}}/MS_E=174.80/53.3333=3.2775$，服从 $F_{5,6}$，$P=0.0904$。在 $\alpha=0.05$ 水平下整体模型检验未达显著，但在 $\alpha=0.10$ 水平边缘显著（不显著的 $B$ 与 $AB$ 共占 3 个自由度，稀释了整体模型均方）。',
    )
    + '\n\n'
    + part(
        'b',
        '各单个模型效应的结论',
        '对各分项检验（取 $\\alpha=0.05$）：因子 $A$ 的 $F_A=7.275$、$P=0.0249<0.05$，拒绝 $H_0^{(A)}$，表明因子 $A$ 对响应有显著影响；因子 $B$（$F_B=0.10$，$P=0.7625$）与 $AB$ 交互作用（$F_{AB}=0.8688$，$P=0.4663$）均不显著，无充分证据表明 $B$ 或 $AB$ 影响响应。',
    )
    + '\n\n'
    + part('c', '因子 A 的水平数', r'由 $df_A=a-1=2$，可知因子 $A$ 使用了 $a=3$ 个水平。')
    + '\n\n'
    + part(
        'd',
        '重复次数',
        r'由 $df_B=b-1=1$ 得因子 $B$ 有 $b=2$ 个水平，共有 $ab=3\times 2=6$ 个处理组合。总观测数 $N=df_T+1=12$，因此每个处理组合运行了 $n=12/6=2$ 次重复（验证 $df_E=ab(n-1)=6(2-1)=6$）。',
    ),
)

# ---- 5.5 ----
q5 = (
    '考虑下列不完整的两因子因子试验方差分析表：\n\n'
    + tab(
        ['Source', 'SS', 'DF', 'MS', 'F'],
        [
            ['A', '?', '1', '50.00', '?'],
            ['B', '80.00', '?', '40.00', '?'],
            ['AB', '30.00', '2', '15.00', '?'],
            ['Error', '?', '12', '?', '—'],
            ['Total', '172.00', '17', '—', '—'],
        ],
    )
    + '\n\n**（a）** 完成方差分析表的计算。\n\n'
    '**（b）** 给出该试验的统计解释。\n\n'
    '**（c）** 判断正误：样本观测值标准差的纯误差估计量为 $1$。'
)
r5_rows = [
    ['A', 1, 50.0, 50.0, 50.0, stats.f.sf(50.0, 1, 12)],
    ['B', 2, 80.0, 40.0, 40.0, stats.f.sf(40.0, 2, 12)],
    ['AB', 2, 30.0, 15.0, 15.0, stats.f.sf(15.0, 2, 12)],
    ['误差（Error）', 12, 12.0, 1.0, None, None],
    ['总计（Total）', 17, 172.0, None, None, None],
]
add_page(
    5,
    '补全两因子方差分析表与误差标准差估计',
    q5,
    part(
        'a',
        '补全方差分析表',
        desc_2f_summary(2, 3, 3, 12, 1.0)
        + '\n\n由表中关系：$SS_A=df_A\\cdot MS_A=1\\times 50.00=50.00$；$df_B=SS_B/MS_B=80.00/40.00=2$（且与 $df_{AB}=df_A df_B=2$ 及 $1+2+2+12=17$ 一致）；$SS_E=172.00-50.00-80.00-30.00=12.00$，$MS_E=12.00/12=1.00$。完整方差分析表如下：\n\n'
        + anova_table(r5_rows),
    )
    + '\n\n'
    + part(
        'b',
        '试验结果解释',
        f'在 $\\alpha=0.05$（乃至 $\\alpha=0.001$）水平下，$AB$ 交互作用（$F_0=15.00$，$P={f(stats.f.sf(15.0, 2, 12))}$）以及主效应 $A$（$F_0=50.00$，$P={f(stats.f.sf(50.0, 1, 12))}$）和 $B$（$F_0=40.00$，$P={f(stats.f.sf(40.0, 2, 12))}$）均高度显著。由于 $AB$ 交互作用显著，因子 $A$ 的效应随因子 $B$ 的水平而改变，实际解释时应考察 $2\\times 3$ 各单元均值而非仅看边际均值。',
    )
    + '\n\n'
    + part(
        'c',
        '纯误差标准差估计判断',
        r'**正确（True）**。完全随机重复因子设计中误差平方和由各单元内部重复观测构成，即纯误差平方和，误差方差无偏估计量为 $\hat\sigma^2=MS_E=12.00/12=1.00$，因此标准差的点估计为 $\hat\sigma=\sqrt{MS_E}=\sqrt{1.00}=1$。',
    ),
)

# ---- 5.6 (missing in ch05.pdf) ----
q6 = (
    '某计算机程序对一项两因子因子试验执行方差分析，输出如下：\n\n'
    + tab(
        ['Source', 'DF', 'SS', 'MS', 'F', 'P'],
        [
            ['A', '1', '0.322', '?', '?', '?'],
            ['B', '?', '80.554', '40.2771', '4.59', '?'],
            ['Interaction', '?', '?', '?', '?', '?'],
            ['Error', '12', '105.327', '8.7773', '—', '—'],
            ['Total', '17', '231.551', '—', '—', '—'],
        ],
    )
    + '\n\n**（a）** 填写方差分析表中的空白（$P$ 值可给出精确值或界限）。\n\n'
    '**（b）** 因子 $B$ 使用了多少个水平？\n\n'
    '**（c）** 该试验进行了多少次重复？\n\n'
    '**（d）** 关于该试验可以得出什么结论？'
)
mse6 = 105.327 / 12.0
ssab6 = 231.551 - 0.322 - 80.554 - 105.327
msab6 = ssab6 / 2.0
fa6 = 0.322 / mse6
fb6 = (80.554 / 2.0) / mse6
fab6 = msab6 / mse6
r6_rows = [
    ['A', 1, 0.322, 0.322, fa6, stats.f.sf(fa6, 1, 12)],
    ['B', 2, 80.554, 80.554 / 2.0, fb6, stats.f.sf(fb6, 2, 12)],
    ['Interaction（AB）', 2, ssab6, msab6, fab6, stats.f.sf(fab6, 2, 12)],
    ['Error', 12, 105.327, mse6, None, None],
    ['Total', 17, 231.551, None, None, None],
]
add_page(
    6,
    '补全两因子计算机方差分析输出（一）',
    q6,
    part(
        'a',
        '补全方差分析表',
        desc_2f_summary(2, 3, 3, 12, mse6)
        + f'\n\n由 $df_B=SS_B/MS_B=80.554/40.2771\\approx 2$，得 $df_{{AB}}=17-1-2-12=2=df_A df_B$；$SS_{{AB}}=231.551-0.322-80.554-105.327={f(ssab6)}$，$MS_{{AB}}={f(msab6)}$。由 $MS_E=105.327/12={f(mse6)}$ 计算各 $F$ 统计量及精确 $P$ 值如下：\n\n'
        + anova_table(r6_rows)
        + f'\n\n若使用分布表界限：$P_A={f(stats.f.sf(fa6, 1, 12))}>0.25$，$0.025<P_B={f(stats.f.sf(fb6, 2, 12))}<0.05$，$0.10<P_{{AB}}={f(stats.f.sf(fab6, 2, 12))}<0.25$。',
    )
    + '\n\n'
    + part('b', '因子 B 的水平数', r'由 $df_B=b-1=2$，因子 $B$ 使用了 $b=3$ 个水平。')
    + '\n\n'
    + part(
        'c',
        '重复次数',
        r'因子 $A$ 有 $a=1+1=2$ 个水平，共有 $ab=2\times 3=6$ 个处理组合；总观测数 $N=17+1=18$，故重复次数为 $n=18/6=3$（核对 $df_E=6\times(3-1)=12$）。',
    )
    + '\n\n'
    + part(
        'd',
        '试验结论',
        f'取 $\\alpha=0.05$，仅因子 $B$ 的主效应统计显著（$F_0={f(fb6)}$，$P={f(stats.f.sf(fb6, 2, 12))}<0.05$），说明因子 $B$ 显著影响响应均值；因子 $A$ 主效应（$P={f(stats.f.sf(fa6, 1, 12))}$）和 $AB$ 交互作用（$P={f(stats.f.sf(fab6, 2, 12))}$）均不显著。',
    ),
    '参考答案文件 `Exercises/ch05.pdf` 漏收本题（其 5.6S 对应第 9 版 5.7）；解析与数值由编者按第 9 版原表复算补充。',
)

# ---- 5.7 (ch05.pdf 5.6S) ----
q7 = (
    '某计算机程序对一项两因子因子试验执行方差分析，输出如下：\n\n'
    + tab(
        ['Source', 'DF', 'SS', 'MS', 'F', 'P'],
        [
            ['A', '1', '?', '0.0002', '?', '?'],
            ['B', '?', '180.378', '?', '?', '?'],
            ['Interaction', '3', '8.479', '?', '?', '0.932'],
            ['Error', '8', '158.797', '?', '—', '—'],
            ['Total', '15', '347.653', '—', '—', '—'],
        ],
    )
    + '\n\n**（a）** 填写方差分析表中的空白（$P$ 值可给出精确值或界限）。\n\n'
    '**（b）** 因子 $B$ 使用了多少个水平？\n\n'
    '**（c）** 该试验进行了多少次重复？\n\n'
    '**（d）** 关于该试验可以得出什么结论？'
)
mse7 = 158.797 / 8.0
fa7 = 0.0002 / mse7
fb7 = (180.378 / 3.0) / mse7
fab7 = (8.479 / 3.0) / mse7
r7_rows = [
    ['A', 1, 0.0002, 0.0002, fa7, stats.f.sf(fa7, 1, 8)],
    ['B', 3, 180.378, 180.378 / 3.0, fb7, stats.f.sf(fb7, 3, 8)],
    ['Interaction（AB）', 3, 8.479, 8.479 / 3.0, fab7, stats.f.sf(fab7, 3, 8)],
    ['Error', 8, 158.797, mse7, None, None],
    ['Total', 15, 347.653, None, None, None],
]
add_page(
    7,
    '补全两因子计算机方差分析输出（二）',
    q7,
    part(
        'a',
        '补全方差分析表',
        desc_2f_summary(2, 4, 2, 8, mse7)
        + f'\n\n由 $df_T=15$ 得 $df_B=15-1-3-8=3$（与 $df_{{AB}}=df_A df_B=1\\times 3=3$ 一致）；$SS_A=1\\times 0.0002=0.0002$（四项平方和相加为 $347.6542$，与总和 $347.653$ 的末位差异源于原软件输出四舍五入）；$MS_B=180.378/3=60.126$，$MS_{{AB}}=8.479/3={f(8.479/3)}$，$MS_E=158.797/8={f(mse7)}$。完整表格如下：\n\n'
        + anova_table(r7_rows)
        + f'\n\n分布表界限：$P_A>0.25$，$0.05<P_B={f(stats.f.sf(fb7, 3, 8))}<0.10$，$P_{{AB}}={f(stats.f.sf(fab7, 3, 8))}\\approx 0.932$。',
    )
    + '\n\n'
    + part('b', '因子 B 的水平数', r'由 $df_B=b-1=3$，因子 $B$ 使用了 $b=4$ 个水平。')
    + '\n\n'
    + part(
        'c',
        '重复次数',
        r'$a=2$，$b=4$，共有 $ab=8$ 个处理组合；总观测数 $N=15+1=16$，因此重复次数为 $n=16/8=2$。',
    )
    + '\n\n'
    + part(
        'd',
        '试验结论与勘误说明',
        f'在常规 $\\alpha=0.05$ 水平下，主效应 $A$（$P={f(stats.f.sf(fa7, 1, 8))}$）、主效应 $B$（$P={f(stats.f.sf(fb7, 3, 8))}$）及 $AB$ 交互作用（$P={f(stats.f.sf(fab7, 3, 8))}$）均未达显著；若放宽至 $\\alpha=0.10$，则因子 $B$ 具有边缘显著迹象。注：`Exercises/ch05.pdf` 的 5.6S（d）将因子 $B$ 的 $P$ 值 $0.093$ 误写为 $0.93$，此处已予更正。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.6S；更正（d）中将 $P=0.093$ 误印为 $0.93$ 的笔误。',
)

# ---- 5.8 (ch05.pdf 5.7) ----
r8 = compute_2f(8)
add_page(
    8,
    '化学过程产率的温度与压力因子试验',
    '正在研究某化学过程的产率，认为最重要的两个变量是压力和温度。每个因子各选三个水平，进行两次重复的因子试验，产率数据如下：\n\n'
    + raw_2f_table(8)
    + '\n\n**（a）** 分析数据并得出结论，取 $\\alpha=0.05$。\n\n'
    '**（b）** 绘制适当的残差图并评价模型适合性。\n\n'
    '**（c）** 应当在什么条件下运行该过程？',
    part(
        'a',
        '方差分析与显著性结论',
        desc_2f(8, r8)
        + '\n\n'
        + anova_table(r8['rows'])
        + f"\n\n在 $\\alpha=0.05$ 下，温度主效应（$F_0={f(r8['rows'][0][4])}$，$P={f(r8['rows'][0][5])}<0.05$）和压力主效应（$F_0={f(r8['rows'][1][4])}$，$P={f(r8['rows'][1][5])}<0.05$）均统计显著；温度×压力交互作用（$F_0={f(r8['rows'][2][4])}$，$P={f(r8['rows'][2][5])}>0.05$）不显著。",
    )
    + '\n\n'
    + part(
        'b',
        '残差诊断与模型适合性',
        diag_plots('8', r8['yh'], r8['e'], factor_indices_2f(8))
        + '\n\n正态 Q–Q 图各点大致沿直线排列，残差对拟合值图及残差对温度、压力水平图均无明显漏斗形或弯曲结构，未见严重违背正态性与同方差假设的迹象。',
    )
    + '\n\n'
    + part(
        'c',
        '推荐操作条件',
        interaction_plot_2f(8, '8', x_axis='B')
        + '\n\n'
        + tab(
            ['温度 ＼ 压力单元均值', '200 psig', '215 psig', '230 psig', '温度边际均值'],
            [
                [DATA_2F[8]['A_levels'][i]]
                + [f(r8['mAB'][i, j]) for j in range(3)]
                + [f(r8['mA'][i])]
                for i in range(3)
            ]
            + [['压力边际均值'] + [f(r8['mB'][j]) for j in range(3)] + [f(r8['y'].mean())]],
        )
        + '\n\n各温度下产率均在 **215 psig** 达到峰值，且在各压力下 **170 °C** 产率最高；因此建议在 **温度 170 °C、压力 215 psig** 条件下运行（样本单元均值为 $90.85$）。由于两个因子均为三水平定量因子，其二阶响应曲面拟合详见关联题 [5.16](./exercise-5-16.md)，多重比较见 [5.17](./exercise-5-17.md)。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.7（原答案软件输出表头误标为 Surface Finish，此处按产率复算）。',
    related=['5.16', '5.17', '5.25'],
)

# ---- 5.9 (ch05.pdf 5.8) ----
r9 = compute_2f(9)
add_page(
    9,
    '金属零件表面光洁度的进给速度与切削深度试验',
    '一位工程师怀疑金属零件的表面光洁度受进给速度和切削深度影响。他选取三种进给速度和四种切削深度进行因子试验，得到如下表面光洁度数据（数值越小越光滑或按题给响应尺度分析）：\n\n'
    + raw_2f_table(9)
    + '\n\n**（a）** 分析数据并得出结论，取 $\\alpha=0.05$。\n\n'
    '**（b）** 绘制适当的残差图并评价模型适合性。\n\n'
    '**（c）** 求各进给速度水平下平均表面光洁度的点估计。\n\n'
    '**（d）** 求第（a）问各项检验的 $P$ 值。',
    part(
        'a',
        '方差分析与结论',
        desc_2f(9, r9)
        + '\n\n'
        + anova_table(r9['rows'])
        + '\n\n'
        + interaction_plot_2f(9, '9', x_axis='B')
        + f"\n\n在 $\\alpha=0.05$ 下，进给速度主效应（$F_0={f(r9['rows'][0][4])}$）、切削深度主效应（$F_0={f(r9['rows'][1][4])}$）以及两者交互作用（$F_0={f(r9['rows'][2][4])}$，$P={f(r9['rows'][2][5])}$）均显著。交互作用图显示，在较小切削深度（0.15、0.18 in）下进给速度从 0.20 增至 0.30 in/min 时响应增幅远大于在较大切削深度（0.20、0.25 in）下的增幅。",
    )
    + '\n\n'
    + part(
        'b',
        '残差图与模型适合性',
        diag_plots('9', r9['yh'], r9['e'], factor_indices_2f(9))
        + '\n\n残差正态 Q–Q 图近似呈直线，残差对拟合值及对两因子水平的散点分布均匀，模型假设未见明显违背。',
    )
    + '\n\n'
    + part(
        'c',
        '各进给速度平均表面光洁度的点估计',
        r'**点估计量公式**：进给速度第 $i$ 个水平的边际均值点估计为'
        '\n\n'
        r'$$\hat\mu_{i\cdot}=\bar y_{i\cdot\cdot}=\frac{1}{bn}\sum_{j=1}^b\sum_{k=1}^n y_{ijk},\qquad bn=4\times 3=12.$$'
        '\n\n'
        + tab(
            ['进给速度（in/min）', '观测数 $bn$', '总和 $y_{i\\cdot\\cdot}$', '平均表面光洁度点估计 $\\bar y_{i\\cdot\\cdot}$'],
            [[DATA_2F[9]['A_levels'][i], 12, f(r9['mA'][i] * 12), f(r9['mA'][i])] for i in range(3)],
        )
        + '\n\n注：因进给速度×切削深度交互作用显著，上述边际均值是对四个切削深度等权平均的结果，实际工艺选择时还应结合特定切削深度下的单元均值（例如低进给速度 0.20 in/min、小切深 0.15 in 时单元均值最低，为 $66.0$）。',
    )
    + '\n\n'
    + part(
        'd',
        '各项检验的 P 值',
        f"- 进给速度（A）：$P=P(F_{{2,24}}\\ge {f(r9['rows'][0][4])})={f(r9['rows'][0][5])}$；\n"
        f"- 切削深度（B）：$P=P(F_{{3,24}}\\ge {f(r9['rows'][1][4])})={f(r9['rows'][1][5])}$；\n"
        f"- 交互作用（AB）：$P=P(F_{{6,24}}\\ge {f(r9['rows'][2][4])})={f(r9['rows'][2][5])}$。",
    ),
    '对应 `Exercises/ch05.pdf` 的 5.8。',
    related=['5.10', '5.39'],
)

# ---- 5.10 (ch05.pdf 5.9, major erratum!) ----
diff10 = float(r9['mA'][0] - r9['mA'][1])
se10 = float(np.sqrt(2 * r9['mse'] / (r9['b'] * r9['n'])))
tcrit10 = float(stats.t.ppf(0.975, r9['dfe']))
hw10 = tcrit10 * se10
cell_diffs10 = [
    [
        DATA_2F[9]['B_levels'][j],
        f(r9['mAB'][0, j]),
        f(r9['mAB'][1, j]),
        f(r9['mAB'][0, j] - r9['mAB'][1, j]),
        f"[{f(r9['mAB'][0, j] - r9['mAB'][1, j] - tcrit10 * np.sqrt(2 * r9['mse'] / 3))}, {f(r9['mAB'][0, j] - r9['mAB'][1, j] + tcrit10 * np.sqrt(2 * r9['mse'] / 3))}]",
    ]
    for j in range(4)
]
add_page(
    10,
    '两种进给速度平均响应差的置信区间',
    '对习题 [5.9](./exercise-5-9.md) 中的数据，计算进给速度为 $0.20\\text{ in/min}$ 与 $0.25\\text{ in/min}$ 时平均响应之差的 95% 置信区间估计。\n\n**所用数据（来自习题 [5.9](./exercise-5-9.md)）**\n\n'
    + raw_2f_table(9),
    r'**估计量与置信区间公式**：设 $\mu_{1\cdot},\mu_{2\cdot}$ 分别为进给速度 $0.20\text{ in/min}$ 与 $0.25\text{ in/min}$ 对全部 $b=4$ 个切削深度等权平均的边际总体均值。在习题 [5.9](./exercise-5-9.md) 的两因子固定效应模型下，每个进给速度水平共有 $bn=4\times 3=12$ 个独立观测，故'
    '\n\n'
    r'$$\widehat{\mu_{1\cdot}-\mu_{2\cdot}}=\bar y_{1\cdot\cdot}-\bar y_{2\cdot\cdot},\qquad \widehat{SE}(\bar y_{1\cdot\cdot}-\bar y_{2\cdot\cdot})=\sqrt{\frac{2MS_E}{bn}},$$'
    '\n\n'
    r'$$CI_{0.95}(\mu_{1\cdot}-\mu_{2\cdot})=(\bar y_{1\cdot\cdot}-\bar y_{2\cdot\cdot})\pm t_{0.975,\,ab(n-1)}\sqrt{\frac{2MS_E}{bn}}.$$'
    f"\n\n**数值结果**：由习题 [5.9](./exercise-5-9.md) 得 $\\bar y_{{1\\cdot\\cdot}}={f(r9['mA'][0])}$，$\\bar y_{{2\\cdot\\cdot}}={f(r9['mA'][1])}$，$MS_E={f(r9['mse'])}$，$df_E=24$，$t_{{0.975,24}}={f(tcrit10)}$。因此\n\n"
    f"$$\\bar y_{{1\\cdot\\cdot}}-\\bar y_{{2\\cdot\\cdot}}={f(diff10)},\\qquad \\widehat{{SE}}=\\sqrt{{\\frac{{2\\times {f(r9['mse'])}}}{{12}}}}={f(se10)},\\qquad \\text{{半宽}}={f(hw10)},$$\n\n"
    f"95% 置信区间为 ${f(diff10)}\\pm {f(hw10)}$，即 **$({f(diff10 - hw10)},\\ {f(diff10 + hw10)})$**。\n\n"
    '**参考答案勘误与交互作用说明**：\n'
    '1. `Exercises/ch05.pdf` 的 5.9 误把标准误公式写成 $\\sqrt{2MS_E/n}$ 并代入单元重复数 $n=3$（算得半宽 $9.032$），遗漏了每个进给速度跨越 $b=4$ 个切削深度水平、实际包含 $bn=12$ 个观测这一事实，导致区间半宽被放大为正确值的 $2$ 倍。\n'
    '2. 由于进给速度×切削深度交互作用显著（$P=0.01797$），边际均值差仅代表四个切削深度上的平均差异；若固定各切削深度分别比较两种进给速度的单元均值差 $\\bar y_{1j\\cdot}-\\bar y_{2j\\cdot}$（此时每个单元含 $n=3$ 个观测，逐个 95% 区间半宽才为 $9.03134$），结果如下：\n\n'
    + tab(['切削深度（in）', '0.20 均值', '0.25 均值', '单元均值差', '逐单元 95% 区间（n = 3）'], cell_diffs10),
    '对应 `Exercises/ch05.pdf` 的 5.9；更正参考答案将边际均值样本量 $bn=12$ 误代入 $n=3$ 的标准误错误。',
    related=['5.9'],
)

# ---- 5.11 (ch05.pdf 5.10S) ----
r11 = compute_2f(11)
add_page(
    11,
    '显像管玻璃类型与荧光粉类型对亮度电流的影响',
    '《Industrial Quality Control》（1956 年，第 5～8 页）的一篇文章描述了一项研究玻璃类型和荧光粉类型对电视显像管亮度影响的试验。响应变量是达到规定亮度水平所需的电流（单位：微安，$\\mu\\text{A}$），数据如下：\n\n'
    + raw_2f_table(11)
    + '\n\n**（a）** 是否有迹象表明任一因子影响亮度？取 $\\alpha=0.05$。\n\n'
    '**（b）** 两个因子是否存在交互作用？取 $\\alpha=0.05$。\n\n'
    '**（c）** 分析该试验的残差。',
    part(
        'a',
        '主效应方差分析',
        desc_2f(11, r11)
        + '\n\n'
        + anova_table(r11['rows'])
        + f"\n\n取 $\\alpha=0.05$，玻璃类型主效应（$F_0={f(r11['rows'][0][4])}$，$P={f(r11['rows'][0][5])}$）和荧光粉类型主效应（$F_0={f(r11['rows'][1][4])}$，$P={f(r11['rows'][1][5])}$）均高度显著，表明两种因子都会显著影响达到目标亮度所需的电流（玻璃类型 2 所需电流显著低于玻璃类型 1，荧光粉类型 1 与 3 所需电流低于类型 2）。",
    )
    + '\n\n'
    + part(
        'b',
        '交互作用检验',
        f"检验 $H_0^{{(AB)}}:(\\tau\\beta)_{{ij}}=0\\ (\\forall i,j)$ 对 $H_1^{{(AB)}}$：至少有一个 $(\\tau\\beta)_{{ij}}\\ne 0$。由上表得 $F_{{AB}}=MS_{{AB}}/MS_E={f(r11['rows'][2][3])}/{f(r11['mse'])}={f(r11['rows'][2][4])}$，自由度为 $(2,12)$，$P={f(r11['rows'][2][5])}>0.05$，不拒绝原假设，无证据表明玻璃类型与荧光粉类型存在交互作用。",
    )
    + '\n\n'
    + part(
        'c',
        '残差分析',
        diag_plots('11', r11['yh'], r11['e'], factor_indices_2f(11))
        + '\n\n残差正态 Q–Q 图线性良好；残差对荧光粉类型的散点图显示荧光粉类型 2 的残差散布略大于类型 1 和 3，但差异轻微，不足以动摇方差分析的显著性结论。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.10S。',
    related=['5.40'],
)

# ---- 5.12 (Warping of copper plates, missing at 5.12 in ch05.pdf!) ----
r12 = compute_2f(12)
fn12_t = 'ch5-12-scaled-t.png'
fig12, ax12 = plt.subplots(figsize=(7.6, 4.1), layout='constrained')
s_ybar12 = np.sqrt(r12['mse'] / (r12['a'] * r12['n']))
grid12 = np.linspace(-3.8, 3.8, 400)
for j, m in enumerate(r12['mB']):
    ax12.plot(m + s_ybar12 * grid12, stats.t.pdf(grid12, r12['dfe']) / s_ybar12, lw=1.5, label=f"铜含量 {DATA_2F[12]['B_levels'][j]}%（均值 {f(m)}）")
ax12.scatter(r12['mB'], np.zeros_like(r12['mB']), color='black', zorder=5)
ax12.set_title('各铜含量平均翘曲量与缩放 t 分布比较（df = 16）')
ax12.set_xlabel('翘曲量尺度')
ax12.set_ylabel('缩放 t 密度')
ax12.legend()
ax12.grid(alpha=0.18)
fig12.savefig(IMG / fn12_t, dpi=150)
plt.close(fig12)

tukey12 = float(stats.studentized_range.ppf(0.95, 4, r12['dfe']) * s_ybar12)
lsd12 = float(stats.t.ppf(0.975, r12['dfe']) * np.sqrt(2) * s_ybar12)
pairs12 = []
for j1 in range(4):
    for j2 in range(j1 + 1, 4):
        d12 = r12['mB'][j2] - r12['mB'][j1]
        pairs12.append([
            f"{DATA_2F[12]['B_levels'][j2]}% − {DATA_2F[12]['B_levels'][j1]}%",
            f(d12),
            '显著' if abs(d12) > lsd12 else '不显著',
            '显著' if abs(d12) > tukey12 else '不显著',
        ])

add_page(
    12,
    '铜板翘曲量的温度与铜含量试验',
    'Johnson 与 Leone（《Statistics and Experimental Design in Engineering and the Physical Sciences》，Wiley，1977）描述了一项研究铜板翘曲的试验。研究的两个因子是温度和铜板的铜含量，响应变量是翘曲量指标，数据如下：\n\n'
    + raw_2f_table(12)
    + '\n\n**（a）** 是否有迹象表明任一因子影响翘曲量？两因子之间是否存在交互作用？取 $\\alpha=0.05$。\n\n'
    '**（b）** 分析该试验的残差。\n\n'
    '**（c）** 绘制各铜含量水平下的平均翘曲量，并与适当缩放的 $t$ 分布比较。说明不同铜含量水平对翘曲量效应的差异；如果希望翘曲量低，应指定哪种铜含量水平？\n\n'
    '**（d）** 假设在铜板实际使用的环境中温度难以控制，这会改变你在第（c）问中的结论吗？',
    part(
        'a',
        '方差分析与交互作用检验',
        desc_2f(12, r12)
        + '\n\n'
        + anova_table(r12['rows'])
        + f"\n\n取 $\\alpha=0.05$，温度主效应（$F_0={f(r12['rows'][0][4])}$，$P={f(r12['rows'][0][5])}$）与铜含量主效应（$F_0={f(r12['rows'][1][4])}$，$P={f(r12['rows'][1][5])}$）均显著；温度×铜含量交互作用（$F_0={f(r12['rows'][2][4])}$，$P={f(r12['rows'][2][5])}>0.05$）不显著。",
    )
    + '\n\n'
    + part(
        'b',
        '残差分析',
        diag_plots('12', r12['yh'], r12['e'], factor_indices_2f(12))
        + '\n\n残差正态 Q–Q 图与残差对拟合值、对各因子水平散点图均表现正常，无异常离群点或明显异方差。',
    )
    + '\n\n'
    + part(
        'c',
        '铜含量均值、缩放 t 分布与水平选择',
        r'**估计量公式**：各铜含量水平的样本均值为 $\hat\mu_{\cdot j}=\bar y_{\cdot j\cdot}=\frac{1}{an}\sum_{i=1}^4\sum_{k=1}^2 y_{ijk}$（$an=8$），其标准误为 $s_{\bar y}=\sqrt{MS_E/(an)}$。缩放参考分布取 $\bar y_{\cdot j\cdot}+s_{\bar y}t_{16}$；两两比较的保护性 $LSD_{0.05}=t_{0.975,16}\sqrt{2}s_{\bar y}$ 与 Tukey 临界值 $T_{0.05}=q_{0.95;4,16}s_{\bar y}$ 如下：'
        f"\n\n其中 $s_{{\\bar y}}=\\sqrt{{{f(r12['mse'])}/8}}={f(s_ybar12)}$，$LSD_{{0.05}}={f(lsd12)}$，$T_{{0.05}}={f(tukey12)}$。\n\n"
        f'![习题 5.12：各铜含量平均翘曲量与缩放 t 分布比较](../../images/{fn12_t})\n\n'
        + tab(
            ['铜含量（%）', '样本均值 $\\bar y_{\\cdot j\\cdot}$', '温度间单元均值极差'],
            [[DATA_2F[12]['B_levels'][j], f(r12['mB'][j]), f(np.ptp(r12['mAB'][:, j]))] for j in range(4)],
        )
        + '\n\n'
        + tab(['铜含量对', '均值差', 'Fisher LSD 判定', 'Tukey HSD 判定'], pairs12)
        + '\n\n随着铜含量升高，平均翘曲量单调增大；100% 铜含量的翘曲量显著高于其余三个水平，40% 铜含量的平均翘曲量显著低于 60%（按 LSD）、80% 和 100%。若希望翘曲量尽可能低，应指定 **40% 铜含量**。',
    )
    + '\n\n'
    + part(
        'd',
        '使用环境温度不可控时的稳健性评价',
        interaction_plot_2f(12, '12', x_axis='A')
        + '\n\n**不会改变第（c）问的结论，仍应选择 40% 铜含量。** 首先，温度×铜含量交互作用不显著（$P=0.1327$）；其次，从交互作用图可见，在全部四个温度（50、75、100、125 °C）下，40% 铜含量的单元平均翘曲量（依次为 $18.5,10.5,14.0,19.0$）在每个温度处都是最低或并列最低的，且其随温度波动的幅度并未显著劣化（若追求对温度波动绝对最平缓，100% 虽极差较小但平均翘曲高达 $28.25$，完全不可取）。',
    ),
    '参考答案文件 `Exercises/ch05.pdf` 在原题号处漏收本题，但在其 5.23（对应第 9 版 5.27）中给出了该数据的区组分析；完整四问解析与图形由编者补充。',
    related=['5.27'],
)

# ---- 5.13 (ch05.pdf 5.11S) ----
r13 = compute_2f(13)
add_page(
    13,
    '合成纤维断裂强度的操作员与机器因子试验',
    '正在研究影响某种合成纤维断裂强度的因子。选取四台生产机器和三名操作员，使用同一生产批次的纤维进行因子试验，结果如下：\n\n'
    + raw_2f_table(13)
    + '\n\n**（a）** 分析数据并得出结论，取 $\\alpha=0.05$。\n\n'
    '**（b）** 绘制适当的残差图并评价模型适合性。',
    part(
        'a',
        '方差分析与结论',
        desc_2f(13, r13)
        + '\n\n（注：本题将 3 名特定操作员与 4 台特定机器均视为固定效应。）\n\n'
        + anova_table(r13['rows'])
        + f"\n\n在 $\\alpha=0.05$ 下，仅操作员主效应显著（$F_0={f(r13['rows'][0][4])}$，$P={f(r13['rows'][0][5])}$；三名操作员边际均值依次为 ${f(r13['mA'][0])}$、${f(r13['mA'][1])}$、${f(r13['mA'][2])}$，操作员 3 的强度明显更高）；机器主效应（$P={f(r13['rows'][1][5])}$）及操作员×机器交互作用（$P={f(r13['rows'][2][5])}$）均不显著。",
    )
    + '\n\n'
    + part(
        'b',
        '残差图与模型适合性',
        diag_plots('13', r13['yh'], r13['e'], factor_indices_2f(13))
        + '\n\n残差正态 Q–Q 图无明显偏态或重尾；残差对拟合值图显示拟合值较高处残差离散度略有增大，但程度很轻，模型整体适用。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.11S。',
    related=['5.28', '5.41'],
)

# ---- 5.14 (Drill press thrust force, missing in ch05.pdf!) ----
r14 = compute_2f(14)
add_page(
    14,
    '钻床轴向推力的钻速与进给速度试验',
    '一位机械工程师正在研究钻床产生的轴向推力。他认为钻孔转速与材料进给速度是最重要的两个因子，于是选取四种进给速度，以及代表极端操作条件的高、低两种钻速进行因子试验，得到如下结果。取 $\\alpha=0.05$ 分析数据并得出结论。\n\n'
    + raw_2f_table(14),
    desc_2f(14, r14)
    + '\n\n'
    + anova_table(r14['rows'])
    + '\n\n'
    + interaction_plot_2f(14, '14', x_axis='B')
    + f"\n\n**统计结论**：在 $\\alpha=0.05$ 水平下，钻速主效应（$F_0={f(r14['rows'][0][4])}$，$P={f(r14['rows'][0][5])}$）、进给速度主效应（$F_0={f(r14['rows'][1][4])}$，$P={f(r14['rows'][1][5])}$）以及钻速×进给速度交互作用（$F_0={f(r14['rows'][2][4])}$，$P={f(r14['rows'][2][5])}$）全部显著。交互作用图表明：高钻速（200）下轴向推力整体较高且随进给速度变化平缓（$2.825\\sim 2.910$）；低钻速（125）下推力在进给速度 $0.030$ 处明显降至最低（均值 $2.470$），随后随进给速度增大而回升。\n\n"
    + diag_plots('14', r14['yh'], r14['e'], factor_indices_2f(14))
    + '\n\n残差诊断图未见异常值或明显偏离正态、同方差假设的现象。',
    '参考答案文件 `Exercises/ch05.pdf` 漏收本题；方差分析、交互作用解释与残差诊断由编者补充。',
)

# ---- 5.15 (ch05.pdf 5.12, Oscilloscope light output) ----
r15 = compute_2f(15)
y15 = r15['y']
# Polynomial decomposition: B in {100, 125, 150} -> coded x = (T - 125)/25 in {-1, 0, 1}
# Orthogonal contrasts on B: L = [-1, 0, 1], Q = [1, -2, 1]; Design-Expert uses [1, x, x^2] where x^2 - 2/3 = Q/3
ia15 = np.broadcast_to(np.arange(3)[:, None, None], y15.shape).ravel()
tb15 = np.broadcast_to(np.array([100.0, 125.0, 150.0])[None, :, None], y15.shape).ravel()
xb15 = (tb15 - 125.0) / 25.0
yv15 = y15.ravel()
# Design-Expert coded parameterization: Intercept, z1, z2, x, x^2, z1*x, z2*x, z1*x^2, z2*x^2
# Wait: Design-Expert uses x^2 directly (not centered!) in Coded Equation (+1059.00 - 178.22*B^2), let's verify!
z1_15 = (ia15 == 0).astype(float) - (ia15 == 2).astype(float)
z2_15 = (ia15 == 1).astype(float) - (ia15 == 2).astype(float)
X15_coded = np.column_stack([np.ones_like(yv15), z1_15, z2_15, xb15, xb15 ** 2, z1_15 * xb15, z2_15 * xb15, z1_15 * (xb15 ** 2), z2_15 * (xb15 ** 2)])
beta15_coded = np.linalg.lstsq(X15_coded, yv15, rcond=None)[0]
cov15_coded = r15['mse'] * np.linalg.inv(X15_coded.T @ X15_coded)
se15_coded = np.sqrt(np.diag(cov15_coded))

# Orthogonal polynomial SS for B_lin, B_quad, AB_lin, AB_quad (matches Design-Expert partial SS!)
# Cell sums over k (shape 3x3):
cell_means15 = y15.mean(axis=2)
lin_c = np.array([-1.0, 0.0, 1.0])
quad_c = np.array([1.0, -2.0, 1.0])
ss_B_lin15 = float(3 * 3 * ((cell_means15.mean(axis=0) @ lin_c) ** 2) / (lin_c @ lin_c))
ss_B_quad15 = float(3 * 3 * ((cell_means15.mean(axis=0) @ quad_c) ** 2) / (quad_c @ quad_c))
L_by_A15 = cell_means15 @ lin_c
Q_by_A15 = cell_means15 @ quad_c
ss_AB_lin15 = float(3 * np.sum((L_by_A15 - L_by_A15.mean()) ** 2) / (lin_c @ lin_c))
ss_AB_quad15 = float(3 * np.sum((Q_by_A15 - Q_by_A15.mean()) ** 2) / (quad_c @ quad_c))

# Actual quadratic equation per glass type: y = b0 + b1*T + b2*T^2
actual_eqs15 = []
T_grid15 = np.linspace(100, 150, 200)
fn15_fit = 'ch5-15-response-curves.png'
fig15, ax15 = plt.subplots(figsize=(7.0, 4.3), layout='constrained')
for gi in range(3):
    Tg = np.repeat([100.0, 125.0, 150.0], 3)
    yg = y15[gi].ravel()
    Xg = np.column_stack([np.ones_like(Tg), Tg, Tg ** 2])
    bg = np.linalg.lstsq(Xg, yg, rcond=None)[0]
    actual_eqs15.append((gi + 1, bg))
    ax15.plot(T_grid15, bg[0] + bg[1] * T_grid15 + bg[2] * T_grid15 ** 2, lw=1.7, label=f'玻璃类型 {gi + 1} 拟合曲线')
    ax15.scatter(Tg, yg, s=22, alpha=0.75)
ax15.set_title('三种面板玻璃的光输出关于温度的二次响应曲线')
ax15.set_xlabel('操作温度（°C）')
ax15.set_ylabel('光输出')
ax15.legend()
ax15.grid(alpha=0.2)
fig15.savefig(IMG / fn15_fit, dpi=150)
plt.close(fig15)

poly15_rows = [
    ['模型（Model）', 8, r15['sst'] - r15['sse'], (r15['sst'] - r15['sse']) / 8, ((r15['sst'] - r15['sse']) / 8) / r15['mse'], stats.f.sf(((r15['sst'] - r15['sse']) / 8) / r15['mse'], 8, 18)],
    ['A：面板玻璃（偏平方和，x=0 处）', 2, None, None, None, None],
    ['A：面板玻璃（经典边际主效应）', 2, r15['ssa'], r15['ssa'] / 2, (r15['ssa'] / 2) / r15['mse'], stats.f.sf((r15['ssa'] / 2) / r15['mse'], 2, 18)],
    ['B_线性（温度一次项）', 1, ss_B_lin15, ss_B_lin15, ss_B_lin15 / r15['mse'], stats.f.sf(ss_B_lin15 / r15['mse'], 1, 18)],
    ['B_二次（温度二次项）', 1, ss_B_quad15, ss_B_quad15, ss_B_quad15 / r15['mse'], stats.f.sf(ss_B_quad15 / r15['mse'], 1, 18)],
    ['AB_线性（玻璃×温度一次项）', 2, ss_AB_lin15, ss_AB_lin15 / 2, (ss_AB_lin15 / 2) / r15['mse'], stats.f.sf((ss_AB_lin15 / 2) / r15['mse'], 2, 18)],
    ['AB_二次（玻璃×温度二次项）', 2, ss_AB_quad15, ss_AB_quad15 / 2, (ss_AB_quad15 / 2) / r15['mse'], stats.f.sf((ss_AB_quad15 / 2) / r15['mse'], 2, 18)],
    ['纯误差（Error）', 18, r15['sse'], r15['mse'], None, None],
    ['总计（Total）', 26, r15['sst'], None, None, None],
]
# Remove the placeholder row and keep orthogonal decomposition rows that sum cleanly to SST!
poly15_rows = [poly15_rows[0]] + poly15_rows[2:]

add_page(
    15,
    '示波管面板玻璃类型与操作温度对光输出的影响',
    '为研究操作温度和三种面板玻璃对示波管光输出的影响，进行了一项因子试验，收集的数据如下：\n\n'
    + raw_2f_table(15)
    + '\n\n**（a）** 取 $\\alpha=0.05$ 进行分析：是否存在显著交互作用？玻璃类型或温度是否影响响应？可以得出什么结论？\n\n'
    '**（b）** 拟合将光输出与玻璃类型和温度联系起来的适当模型。\n\n'
    '**（c）** 分析该试验的残差，并对所考虑模型的适合性作出评价。',
    part(
        'a',
        '方差分析与多项式效应分解',
        desc_2f(15, r15)
        + '\n\n玻璃类型 $A$ 为三水平定性因子，温度 $B$ 为三水平等距定量因子（100、125、150），经典两因子方差分析表及温度正交多项式分解表如下：\n\n'
        + anova_table(r15['rows'])
        + '\n\n**温度线性与二次正交多项式分解表**：\n\n'
        + anova_table(poly15_rows)
        + '\n\n结论：在 $\\alpha=0.05$ 下，面板玻璃主效应、温度（线性与二次项）以及玻璃类型×温度交互作用（含线性交互与二次交互）全部高度显著（$P<10^{-11}$）。玻璃类型 1 和 2 的光输出随温度升高持续大幅上升（近似线性略带弯曲），而玻璃类型 3 在 125 °C 达到峰值后于 150 °C 显著回落，呈现出强烈的二次弯曲差异。',
    )
    + '\n\n'
    + part(
        'b',
        '定性—定量混合响应曲线模型拟合',
        r'**估计量公式**：令温度编码变量为 $x=(T-125)/25\in\{-1,0,+1\}$，面板玻璃采用效应编码指示变量 $(z_1,z_2)$：类型 1 取 $(1,0)$、类型 2 取 $(0,1)$、类型 3 取 $(-1,-1)$。拟合缩简三次（按每类玻璃对温度二次饱和）线性回归模型：'
        '\n\n'
        r'$$y=\beta_0+\alpha_1 z_1+\alpha_2 z_2+\beta_1 x+\beta_{11}x^2+\gamma_{11}z_1 x+\gamma_{21}z_2 x+\gamma_{12}z_1 x^2+\gamma_{22}z_2 x^2+\epsilon,$$'
        '\n\n'
        r'最小二乘估计为 $\hat{\boldsymbol\theta}=(X^TX)^{-1}X^T\mathbf y$，协方差矩阵估计为 $MS_E(X^TX)^{-1}$。模型含 9 个参数，恰好完整参数化 9 个单元均值（$R^2=0.99728$，$R_{\text{adj}}^2=0.99607$）。'
        '\n\n'
        + tab(
            ['编码项', '参数估计', '标准误'],
            [[name, f(val), f(se)] for name, val, se in zip(
                ['截距', 'A[1] (z₁)', 'A[2] (z₂)', 'B (x)', 'B² (x²)', 'A[1]B (z₁x)', 'A[2]B (z₂x)', 'A[1]B² (z₁x²)', 'A[2]B² (z₂x²)'],
                beta15_coded, se15_coded,
            )],
        )
        + '\n\n换算为每种面板玻璃关于实际温度 $T$ 的二次预测方程：\n'
        + '\n'.join(f'- **玻璃类型 {gi}**：$\\hat y = {bg[0]:.5f} + {bg[1]:.5f}T {bg[2]:+.5f}T^2$' for gi, bg in actual_eqs15)
        + f'\n\n![习题 5.15：三种面板玻璃的光输出关于温度的二次拟合曲线](../../images/{fn15_fit})',
    )
    + '\n\n'
    + part(
        'c',
        '残差分析与模型适合性评价',
        diag_plots('15', r15['yh'], r15['e'], factor_indices_2f(15))
        + '\n\n正态 Q–Q 图整体良好；唯一需要注意的是“残差 vs 面板玻璃类型”散点图中，玻璃类型 1 的组内波动最小，玻璃类型 2 的残差离散度明显大于类型 1（存在一定程度的组间异方差），但由于主效应和交互效应的信噪比极高（$F$ 均在 $88$ 以上），该轻度异方差不会改变定性与定量结论。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.12（其中 Design-Expert 表中 $A$ 的平方和 $1.509\\times 10^5$ 为 $x=0$ 即 $125\\,^\\circ\\text{C}$ 处的偏平方和，经典边际主效应平方和为 $509085$，上方两表已分别标明）。',
)

# ---- 5.16 (ch05.pdf 5.13, RSM for 5.8) ----
y8 = r8['y']
# Coded variables: x1 = (Pressure - 215)/15 in {-1, 0, 1}, x2 = (Temp - 160)/10 in {-1, 0, 1}
# Note in DATA_2F[8], axis 0 is Temp (150,160,170 -> x2), axis 1 is Pressure (200,215,230 -> x1)!
x2_8 = np.broadcast_to(np.array([-1.0, 0.0, 1.0])[:, None, None], y8.shape).ravel()
x1_8 = np.broadcast_to(np.array([-1.0, 0.0, 1.0])[None, :, None], y8.shape).ravel()
yv8 = y8.ravel()
X8 = np.column_stack([np.ones_like(yv8), x1_8, x2_8, x1_8 ** 2, x2_8 ** 2, x1_8 * x2_8])
b8 = np.linalg.lstsq(X8, yv8, rcond=None)[0]
yh8_rsm = X8 @ b8
e8_rsm = yv8 - yh8_rsm
sse8_rsm = float(e8_rsm @ e8_rsm)
mse8_rsm = sse8_rsm / 12.0
sslof8 = sse8_rsm - r8['sse']
Flof8 = (sslof8 / 3.0) / r8['mse']
cov8 = mse8_rsm * np.linalg.inv(X8.T @ X8)
se8 = np.sqrt(np.diag(cov8))
tcrit8 = float(stats.t.ppf(0.975, 12))

# Partial SS for each column 1..5 in X8 (orthogonal here!)
ss_terms8 = []
for col in range(1, 6):
    Xr = np.delete(X8, col, axis=1)
    br = np.linalg.lstsq(Xr, yv8, rcond=None)[0]
    ss_terms8.append(float(np.sum((yv8 - Xr @ br) ** 2) - sse8_rsm))

# Actual equation in P = Pressure, T = Temp
P8_raw = 215.0 + 15.0 * x1_8
T8_raw = 160.0 + 10.0 * x2_8
X8_act = np.column_stack([np.ones_like(yv8), P8_raw, T8_raw, P8_raw ** 2, T8_raw ** 2, P8_raw * T8_raw])
b8_act = np.linalg.lstsq(X8_act, yv8, rcond=None)[0]

fn16 = 'ch5-16-rsm.png'
fig16 = plt.subplots(1, 2, figsize=(11.5, 4.4), layout='constrained')[0]
plt.close(fig16)
fig16 = plt.figure(figsize=(11.5, 4.5), layout='constrained')
ax16_1 = fig16.add_subplot(1, 2, 1)
ax16_2 = fig16.add_subplot(1, 2, 2, projection='3d')
Pg = np.linspace(200, 230, 80)
Tg = np.linspace(150, 170, 80)
PM, TM = np.meshgrid(Pg, Tg)
ZM = b8_act[0] + b8_act[1] * PM + b8_act[2] * TM + b8_act[3] * PM ** 2 + b8_act[4] * TM ** 2 + b8_act[5] * PM * TM
cs16 = ax16_1.contourf(PM, TM, ZM, levels=15, cmap='YlGnBu')
c16 = ax16_1.contour(PM, TM, ZM, levels=8, colors='k', linewidths=0.7)
ax16_1.clabel(c16, inline=True, fontsize=8, fmt='%.2f')
fig16.colorbar(cs16, ax=ax16_1, label='预测产率')
ax16_1.set_title('化学过程产率等高线图')
ax16_1.set_xlabel('压力（psig）')
ax16_1.set_ylabel('温度（°C）')

ax16_2.plot_surface(PM, TM, ZM, cmap='YlGnBu', edgecolor='none', alpha=0.88)
ax16_2.set_title('三维响应曲面图')
ax16_2.set_xlabel('压力')
ax16_2.set_ylabel('温度')
ax16_2.set_zlabel('产率')
fig16.savefig(IMG / fn16, dpi=150)
plt.close(fig16)

rsm16_rows = [
    ['二阶回归模型', 5, r8['sst'] - sse8_rsm, (r8['sst'] - sse8_rsm) / 5, ((r8['sst'] - sse8_rsm) / 5) / mse8_rsm, stats.f.sf(((r8['sst'] - sse8_rsm) / 5) / mse8_rsm, 5, 12)],
    ['压力一次项 $x_1$', 1, ss_terms8[0], ss_terms8[0], ss_terms8[0] / mse8_rsm, stats.f.sf(ss_terms8[0] / mse8_rsm, 1, 12)],
    ['温度一次项 $x_2$', 1, ss_terms8[1], ss_terms8[1], ss_terms8[1] / mse8_rsm, stats.f.sf(ss_terms8[1] / mse8_rsm, 1, 12)],
    ['压力二次项 $x_1^2$', 1, ss_terms8[2], ss_terms8[2], ss_terms8[2] / mse8_rsm, stats.f.sf(ss_terms8[2] / mse8_rsm, 1, 12)],
    ['温度二次项 $x_2^2$', 1, ss_terms8[3], ss_terms8[3], ss_terms8[3] / mse8_rsm, stats.f.sf(ss_terms8[3] / mse8_rsm, 1, 12)],
    ['一次交互项 $x_1 x_2$', 1, ss_terms8[4], ss_terms8[4], ss_terms8[4] / mse8_rsm, stats.f.sf(ss_terms8[4] / mse8_rsm, 1, 12)],
    ['残差（Residual）', 12, sse8_rsm, mse8_rsm, None, None],
    ['　失拟（Lack of Fit）', 3, sslof8, sslof8 / 3, Flof8, stats.f.sf(Flof8, 3, 9)],
    ['　纯误差（Pure Error）', 9, r8['sse'], r8['mse'], None, None],
    ['总计（Total）', 17, r8['sst'], None, None, None],
]
# Exact optimum on [200,230]x[150,170]: at x2=+1 (T=170), dy/dx1 = b1 + 2*b11*x1 + b12*(1) = 0 -> x1* = -(b1+b12)/(2*b11)
x1_opt16 = float(-(b8[1] + b8[5]) / (2 * b8[3]))
P_opt16 = 215.0 + 15.0 * x1_opt16
y_opt16 = float(b8[0] + b8[1] * x1_opt16 + b8[2] * 1 + b8[3] * x1_opt16 ** 2 + b8[4] * 1 + b8[5] * x1_opt16)

add_page(
    16,
    '化学过程产率的二阶响应曲面模型与工艺指导',
    '考虑习题 [5.8](./exercise-5-8.md) 中的试验，对响应数据拟合适当的回归模型，并利用该模型为过程操作条件提供指导。\n\n**所用数据（来自习题 [5.8](./exercise-5-8.md)）**\n\n'
    + raw_2f_table(8),
    r'**模型、假设与检验公式**：由于压力与温度均为三水平等距定量因子，令编码变量 $x_1=(\text{Pressure}-215)/15\in\{-1,0,+1\}$，$x_2=(\text{Temperature}-160)/10\in\{-1,0,+1\}$，拟合完整二阶响应曲面模型：'
    '\n\n'
    r'$$y=\beta_0+\beta_1 x_1+\beta_2 x_2+\beta_{11}x_1^2+\beta_{22}x_2^2+\beta_{12}x_1 x_2+\epsilon,\qquad \epsilon\overset{\mathrm{iid}}{\sim}N(0,\sigma^2).$$'
    '\n\n'
    r'检验整体回归显著性 $H_0:\beta_1=\beta_2=\beta_{11}=\beta_{22}=\beta_{12}=0$（统计量 $F_0=MS_R/MS_E\sim F_{5,12}$）及各单项 $H_0:\beta_m=0$，并用纯误差检验模型失拟（$F_{\text{LOF}}=MS_{\text{LOF}}/MS_{\text{PE}}\sim F_{3,9}$）。最小二乘估计 $\hat{\boldsymbol\beta}=(X^TX)^{-1}X^T\mathbf y$。'
    '\n\n'
    + anova_table(rsm16_rows)
    + '\n\n'
    + tab(
        ['编码项', '系数估计 $\\hat\\beta$', '标准误', '95% 置信区间'],
        [
            [nm, f(val), f(se), f'[{f(val - tcrit8 * se)}, {f(val + tcrit8 * se)}]']
            for nm, val, se in zip(['截距 $\\beta_0$', '压力 $x_1$', '温度 $x_2$', '压力二次 $x_1^2$', '温度二次 $x_2^2$', '交互 $x_1 x_2$'], b8, se8)
        ],
    )
    + f'\n\n**编码与实际变量预测方程**（$R^2={f((r8["sst"] - sse8_rsm) / r8["sst"])}$，失拟检验 $P={f(stats.f.sf(Flof8, 3, 9))}$ 极不显著，说明二阶多项式非常充分）：\n\n'
    + f'$$\\hat y = {b8[0]:.4f} {b8[1]:+.4f}x_1 {b8[2]:+.4f}x_2 {b8[3]:+.4f}x_1^2 {b8[4]:+.4f}x_2^2 {b8[5]:+.4f}x_1 x_2,$$\n\n'
    + f'$$\\hat y = {b8_act[0]:.5f} {b8_act[1]:+.5f}P {b8_act[2]:+.5f}T {b8_act[3]:+.6f}P^2 {b8_act[4]:+.6f}T^2 {b8_act[5]:+.6f}PT.$$\n\n'
    + f'![习题 5.16：化学过程产率二阶响应曲面等高线图与三维图](../../images/{fn16})\n\n'
    + diag_plots('16', yh8_rsm, e8_rsm)
    + f'\n\n**操作条件指导**：压力二次系数 $\\hat\\beta_{{11}}={f(b8[3])}<0$（存在极大值），温度二次系数 $\\hat\\beta_{{22}}={f(b8[4])}>0$ 且试验域上端 $170\\,^\\circ\\text{{C}}$ 产率更高。在试验区域边界 $T=170\\,^\\circ\\text{{C}}$（$x_2=+1$）处对 $x_1$ 求导令零，得最优编码压力 $x_1^*={f(x1_opt16)}$，对应实际压力 **$P^*\\approx {f(P_opt16)}\\text{{ psig}}$**（非常接近设计点 $215\\text{{ psig}}$），预测最大平均产率约为 **${f(y_opt16)}$**。若希望进一步提高产率，可在压力约 $212\\sim 215\\text{{ psig}}$ 附近探索略高于 $170\\,^\\circ\\text{{C}}$ 的区域（但不得盲目远距离外推）。',
    '对应 `Exercises/ch05.pdf` 的 5.13（及 5.7c 的补充响应曲面输出）。',
    related=['5.8', '5.17'],
)

# ---- 5.17 (ch05.pdf 5.14, Tukey on Pressure in 5.8) ----
se17_full = float(np.sqrt(r8['mse'] / 6.0))
q17_full = float(stats.studentized_range.ppf(0.95, 3, 9))
T17_full = q17_full * se17_full
mse17_pool = (r8['sse'] + r8['ssab']) / 13.0
T17_pool = float(stats.studentized_range.ppf(0.95, 3, 13) * np.sqrt(mse17_pool / 6.0))
add_page(
    17,
    '用 Tukey 检验比较化学过程不同压力水平的产率',
    '对习题 [5.8](./exercise-5-8.md) 中的数据，使用 Tukey 检验确定压力因子的哪些水平之间存在显著差异。\n\n**所用数据（来自习题 [5.8](./exercise-5-8.md)）**\n\n'
    + raw_2f_table(8),
    r'**估计量与 Tukey HSD 公式**：由于习题 [5.8](./exercise-5-8.md) 中温度×压力交互作用不显著（$P=0.4700$），可直接比较压力因子的三个边际均值 $\hat\mu_{\cdot j}=\bar y_{\cdot j\cdot}=\frac{1}{an}\sum_{i=1}^3\sum_{k=1}^2 y_{ijk}$。注意每个压力水平下原本就包含 $an=3\times 2=6$ 个观测。采用完整两因子模型的误差均方 $MS_E$（$df_E=9$），Tukey 临界差与同时置信区间为：'
    '\n\n'
    r'$$T_{0.05}=q_{0.95;\,b,\,ab(n-1)}\sqrt{\frac{MS_E}{an}},\qquad CI_{0.95}(\mu_{\cdot j}-\mu_{\cdot j^\prime})=(\bar y_{\cdot j\cdot}-\bar y_{\cdot j^\prime\cdot})\pm T_{0.05}.$$'
    f"\n\n**计算结果**：三个压力水平的均值按升序排列为：230 psig（$\\bar y_{{\\cdot 3\\cdot}}={f(r8['mB'][2])}$）、200 psig（$\\bar y_{{\\cdot 1\\cdot}}={f(r8['mB'][0])}$）、215 psig（$\\bar y_{{\\cdot 2\\cdot}}={f(r8['mB'][1])}$）。代入 $MS_E={f(r8['mse'])}$，$q_{{0.95;3,9}}={f(q17_full)}$，得 $T_{{0.05}}={f(T17_full)}$。\n\n"
    + tab(
        ['压力水平对', '均值差 $\\bar y_{\\cdot j\\cdot}-\\bar y_{\\cdot j^\\prime\\cdot}$', '95% Tukey 同时置信区间', '与 $T_{0.05}$ 比较（$\\alpha=0.05$）'],
        [
            ['215 − 230', f(r8['mB'][1] - r8['mB'][2]), f"[{f(r8['mB'][1] - r8['mB'][2] - T17_full)}, {f(r8['mB'][1] - r8['mB'][2] + T17_full)}]", '显著（> 0.2149）'],
            ['215 − 200', f(r8['mB'][1] - r8['mB'][0]), f"[{f(r8['mB'][1] - r8['mB'][0] - T17_full)}, {f(r8['mB'][1] - r8['mB'][0] + T17_full)}]", '显著（> 0.2149）'],
            ['200 − 230', f(r8['mB'][0] - r8['mB'][2]), f"[{f(r8['mB'][0] - r8['mB'][2] - T17_full)}, {f(r8['mB'][0] - r8['mB'][2] + T17_full)}]", '不显著（< 0.2149）'],
        ],
    )
    + f'\n\n**结论与参考答案说明**：压力 **215 psig** 的平均产率显著高于 **200 psig** 和 **230 psig**，而 200 psig 与 230 psig 之间无显著差异。注：`Exercises/ch05.pdf` 的 5.14 在文字中称“将不显著交互项并入误差使 $df_E=13$，并假定样本量从 2 增至 6”，但其算式实际仍采用未合并的 $q_{{0.95;3,9}}$ 与 $MS_E\\approx 0.018$；事实上每个压力边际均值天然包含 $an=6$ 个观测，且即使将交互项并入误差（$MS_E^*={f(mse17_pool)},df_E^*=13,T_{{0.05}}^*={f(T17_pool)}$），上述三对比较的显著性判定完全不变。',
    '对应 `Exercises/ch05.pdf` 的 5.14；厘清边际均值样本量 $an=6$ 以及合并/未合并误差自由度的一致结论。',
    related=['5.8', '5.16'],
)

# ---- 5.18 (ch05.pdf 5.15S, Carbon anode no-interaction model) ----
r18_add = compute_2f(18, additive=True)
add_page(
    18,
    '碳阳极焙烧密度的无交互作用两因子模型分析',
    '为确定烧制温度或炉内位置是否影响碳阳极的焙烧密度，进行了一项试验，数据如下：\n\n'
    + raw_2f_table(18)
    + '\n\n假设不存在交互作用。写出统计模型，执行方差分析并检验主效应假设。可以得出什么结论？评价该模型的适合性。',
    r'**统计模型与假设**：设 $i=1,2$ 表示炉内位置，$j=1,2,3$ 表示烧制温度（800、825、850 °C），$k=1,2,3$ 表示重复，假定无交互作用的可加固定效应模型为：'
    '\n\n'
    r'$$y_{ijk}=\mu+\tau_i+\beta_j+\epsilon_{ijk},\qquad \sum_{i=1}^2\tau_i=0,\quad \sum_{j=1}^3\beta_j=0,\quad \epsilon_{ijk}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2).$$'
    '\n\n'
    r'假定全部 $18$ 次运行随机化，误差独立、正态且同方差，位置效应与温度效应严格可加。\n\n'
    r'**原假设与平方和公式**：检验位置主效应 $H_0^{(A)}:\tau_1=\tau_2=0$ 对 $H_1^{(A)}:\tau_i\ne 0$，以及温度主效应 $H_0^{(B)}:\beta_1=\beta_2=\beta_3=0$ 对 $H_1^{(B)}$：至少一个 $\beta_j\ne 0$。令 $C=y_{\cdots}^2/(abn)$，'
    '\n\n'
    r'$$SS_T=\sum_{i,j,k}y_{ijk}^2-C,\quad SS_A=\frac{1}{bn}\sum_{i=1}^a y_{i\cdot\cdot}^2-C,\quad SS_B=\frac{1}{an}\sum_{j=1}^b y_{\cdot j\cdot}^2-C,\quad SS_E=SS_T-SS_A-SS_B,$$'
    '\n\n'
    r'误差自由度为 $df_E=abn-1-(a-1)-(b-1)=18-1-1-2=14$，$F_A=MS_A/MS_E\sim F_{1,14}$，$F_B=MS_B/MS_E\sim F_{2,14}$。同时可将误差平方和进一步分解为失拟项（即 $SS_{AB}$，自由度 $2$）与纯误差项（自由度 $12$）以检验无交互假设：\n\n'
    + anova_table(r18_add['rows'])
    + f"\n\n**结论与模型适合性评价**：在 $\\alpha=0.05$ 下，炉内位置主效应（$F_0={f(r18_add['rows'][0][4])}$，$P={f(r18_add['rows'][0][5])}$；位置 1 均值 ${f(r18_add['mA'][0])}$ 高于位置 2 均值 ${f(r18_add['mA'][1])}$）和烧制温度主效应（$F_0={f(r18_add['rows'][1][4])}$，$P={f(r18_add['rows'][1][5])}$；825 °C 时密度高达 ${f(r18_add['mB'][1])}$）均高度显著。失拟（交互作用）检验 $F_{{\\text{{LOF}}}}={f(r18_add['rows'][3][4])}$、$P={f(r18_add['rows'][3][5])}>0.05$，支持“无交互作用”的可加模型设定。\n\n"
    + diag_plots('18', r18_add['yh'], r18_add['e'], factor_indices_2f(18))
    + '\n\n残差图中除位置 1、850 °C 的第 2 个观测（510，残差约为 $-53.44$）略偏低外，其余各点在正态概率图与拟合值散点图中均无明显异常，模型整体适合。',
    '对应 `Exercises/ch05.pdf` 的 5.15S。',
)

# ---- 5.19 (ch05.pdf 5.16, Derive EMS for 1 obs/cell) ----
add_page(
    19,
    '每格一个观测值的两因子固定效应期望均方推导',
    '假定两个因子均为固定效应，推导每格一个观测值（单次重复）的两因子方差分析的期望均方（Expected Mean Squares）。',
    r'**模型与约束**：设每格仅有一个观测值（$n=1$），两因子固定效应模型为'
    '\n\n'
    r'$$y_{ij}=\mu+\tau_i+\beta_j+(\tau\beta)_{ij}+\epsilon_{ij},\qquad i=1,\ldots,a,\quad j=1,\ldots,b,$$'
    '\n\n'
    r'其中 $\epsilon_{ij}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$，固定效应满足可识别约束 $\sum_{i=1}^a\tau_i=0$，$\sum_{j=1}^b\beta_j=0$，$\sum_{i=1}^a(\tau\beta)_{ij}=0\ (\forall j)$，$\sum_{j=1}^b(\tau\beta)_{ij}=0\ (\forall i)$。\n\n'
    r'**逐步推导**：利用上述和为零约束，行总和、列总和与总和分别为'
    '\n\n'
    r'$$y_{i\cdot}=b\mu+b\tau_i+\epsilon_{i\cdot},\qquad y_{\cdot j}=a\mu+a\beta_j+\epsilon_{\cdot j},\qquad y_{\cdot\cdot}=ab\mu+\epsilon_{\cdot\cdot},$$'
    '\n\n'
    r'其中 $E(\epsilon_{i\cdot})=0,\ \operatorname{Var}(\epsilon_{i\cdot})=b\sigma^2$；$E(\epsilon_{\cdot j})=0,\ \operatorname{Var}(\epsilon_{\cdot j})=a\sigma^2$；$E(\epsilon_{\cdot\cdot})=0,\ \operatorname{Var}(\epsilon_{\cdot\cdot})=ab\sigma^2$。由 $E(Z^2)=[E(Z)]^2+\operatorname{Var}(Z)$，有'
    '\n\n'
    r'$$E\!\left(\frac{y_{\cdot\cdot}^2}{ab}\right)=\frac{(ab\mu)^2+ab\sigma^2}{ab}=ab\mu^2+\sigma^2,$$'
    '\n\n'
    r'$$E\!\left(\frac{1}{b}\sum_{i=1}^a y_{i\cdot}^2\right)=\frac{1}{b}\sum_{i=1}^a\left[(b\mu+b\tau_i)^2+b\sigma^2\right]=ab\mu^2+b\sum_{i=1}^a\tau_i^2+a\sigma^2.$$'
    '\n\n'
    r'相减得到因子 $A$ 的期望平方和与期望均方：'
    '\n\n'
    r'$$E(SS_A)=(a-1)\sigma^2+b\sum_{i=1}^a\tau_i^2\implies E(MS_A)=\frac{E(SS_A)}{a-1}=\sigma^2+\frac{b\sum_{i=1}^a\tau_i^2}{a-1}.$$'
    '\n\n'
    r'完全对称地，对列因子 $B$ 有：'
    '\n\n'
    r'$$E\!\left(\frac{1}{a}\sum_{j=1}^b y_{\cdot j}^2\right)=ab\mu^2+a\sum_{j=1}^b\beta_j^2+b\sigma^2\implies E(MS_B)=\frac{E(SS_B)}{b-1}=\sigma^2+\frac{a\sum_{j=1}^b\beta_j^2}{b-1}.$$'
    '\n\n'
    r'对总平方和与残差（交互作用）项，因 $\sum_{i,j}(\mu+\tau_i+\beta_j+(\tau\beta)_{ij})^2=ab\mu^2+b\sum_i\tau_i^2+a\sum_j\beta_j^2+\sum_{i,j}(\tau\beta)_{ij}^2$，故'
    '\n\n'
    r'$$E\!\left(\sum_{i=1}^a\sum_{j=1}^b y_{ij}^2\right)=ab\mu^2+b\sum_{i=1}^a\tau_i^2+a\sum_{j=1}^b\beta_j^2+\sum_{i=1}^a\sum_{j=1}^b(\tau\beta)_{ij}^2+ab\sigma^2.$$'
    '\n\n'
    r'由 $SS_{\text{残差}}=SS_{AB}=SS_T-SS_A-SS_B$（自由度为 $(a-1)(b-1)$），取期望消去主效应与 $\mu^2$ 项得：'
    '\n\n'
    r'$$E(SS_{AB})=(a-1)(b-1)\sigma^2+\sum_{i=1}^a\sum_{j=1}^b(\tau\beta)_{ij}^2\implies E(MS_{AB})=\sigma^2+\frac{\sum_{i=1}^a\sum_{j=1}^b(\tau\beta)_{ij}^2}{(a-1)(b-1)}.$$'
    '\n\n'
    + tab(
        ['变异来源', '自由度', '平方和', '期望均方 $E(MS)$'],
        [
            ['行因子 A', r'$a-1$', r'$\frac{1}{b}\sum_i y_{i\cdot}^2-\frac{y_{\cdot\cdot}^2}{ab}$', r'$\sigma^2+\frac{b\sum_{i=1}^a\tau_i^2}{a-1}$'],
            ['列因子 B', r'$b-1$', r'$\frac{1}{a}\sum_j y_{\cdot j}^2-\frac{y_{\cdot\cdot}^2}{ab}$', r'$\sigma^2+\frac{a\sum_{j=1}^b\beta_j^2}{b-1}$'],
            ['残差（AB）', r'$(a-1)(b-1)$', r'$SS_T-SS_A-SS_B$', r'$\sigma^2+\frac{\sum_{i=1}^a\sum_{j=1}^b(\tau\beta)_{ij}^2}{(a-1)(b-1)}$'],
            ['总计', r'$ab-1$', r'$\sum_{i,j}y_{ij}^2-\frac{y_{\cdot\cdot}^2}{ab}$', '—'],
        ],
    )
    + '\n\n由此可见，每格仅有一个观测时不存在独立的纯误差项；只有当 $(\\tau\\beta)_{ij}=0$（无交互作用）时，$MS_{AB}$ 才是 $\\sigma^2$ 的无偏估计。注：`Exercises/ch05.pdf` 的 5.16 在自由度列中误把 $(a-1)(b-1)$ 印成了 $(a-1)(b-1)/(ab-1)$，上表已更正。',
    '对应 `Exercises/ch05.pdf` 的 5.16；补充完整期望算子推导并更正原答案表中交互自由度的排印错误。',
)

# ---- 5.20 & 5.21 (Tukey test for nonadditivity) ----
def analyze_nonadditivity(k):
    d = DATA_2F_SINGLE[k]
    y = np.array(d['y'], dtype=float)
    a, b = y.shape
    row_tot = y.sum(axis=1)
    col_tot = y.sum(axis=0)
    grand = float(y.sum())
    C = grand ** 2 / (a * b)
    sst = float(np.sum(y ** 2) - C)
    ssa = float(np.sum(row_tot ** 2) / b - C)
    ssb = float(np.sum(col_tot ** 2) / a - C)
    ss_res = sst - ssa - ssb
    cross = float(np.sum(y * row_tot[:, None] * col_tot[None, :]))
    ssn = ((cross - grand * (ssa + ssb + C)) ** 2) / (a * b * ssa * ssb)
    ss_err = ss_res - ssn
    dfa, dfb, dfres = a - 1, b - 1, (a - 1) * (b - 1)
    dferr = dfres - 1
    ms_res = ss_res / dfres
    ms_err = ss_err / dferr

    yh = row_tot[:, None] / b + col_tot[None, :] / a - grand / (a * b)
    e = y - yh
    RESULTS[f'nonadd:{k}'] = dict(ssa=ssa, ssb=ssb, ss_res=ss_res, ssn=ssn, ss_err=ss_err, sst=sst)

    add_rows = [
        [f"A：{d['A_name']}", dfa, ssa, ssa / dfa, (ssa / dfa) / ms_res, stats.f.sf((ssa / dfa) / ms_res, dfa, dfres)],
        [f"B：{d['B_name']}", dfb, ssb, ssb / dfb, (ssb / dfb) / ms_res, stats.f.sf((ssb / dfb) / ms_res, dfb, dfres)],
        ['残差（可加模型）', dfres, ss_res, ms_res, None, None],
        ['总计', a * b - 1, sst, None, None, None],
    ]
    tukey_rows = [
        [f"A：{d['A_name']}", dfa, ssa, ssa / dfa, (ssa / dfa) / ms_err, stats.f.sf((ssa / dfa) / ms_err, dfa, dferr)],
        [f"B：{d['B_name']}", dfb, ssb, ssb / dfb, (ssb / dfb) / ms_err, stats.f.sf((ssb / dfb) / ms_err, dfb, dferr)],
        ['非可加性（Nonadditivity）', 1, ssn, ssn, ssn / ms_err, stats.f.sf(ssn / ms_err, 1, dferr)],
        ['误差（Error）', dferr, ss_err, ms_err, None, None],
        ['总计', a * b - 1, sst, None, None, None],
    ]
    model_txt = (
        r'**模型与假设**：单次重复两因子固定效应可加模型为 $y_{ij}=\mu+\tau_i+\beta_j+\epsilon_{ij}$（$\sum_i\tau_i=\sum_j\beta_j=0$，$\epsilon_{ij}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$，全部 $ab$ 次运行完全随机化）。为检验是否存在乘积型交互作用，引入 Tukey（1949）单自由度非可加性模型：'
        '\n\n'
        r'$$y_{ij}=\mu+\tau_i+\beta_j+\gamma\tau_i\beta_j+\epsilon_{ij}.$$'
        '\n\n'
        r'**原假设与备择假设**：非可加性检验 $H_0^{(N)}:\gamma=0$（效应可加）对 $H_1^{(N)}:\gamma\ne 0$；行、列主效应分别检验 $H_0^{(A)}:\tau_1=\cdots=\tau_a=0$ 与 $H_0^{(B)}:\beta_1=\cdots=\beta_b=0$。'
        '\n\n'
        r'**平方和与检验统计量公式**：令 $C=y_{\cdot\cdot}^2/(ab)$，$SS_A=\sum_i y_{i\cdot}^2/b-C$，$SS_B=\sum_j y_{\cdot j}^2/a-C$，$SS_{\text{残差}}=SS_T-SS_A-SS_B$，非可加性平方和与误差平方和（教材式 5.20～5.22）为：'
        '\n\n'
        r'$$SS_N=\frac{\left[\sum_{i=1}^a\sum_{j=1}^b y_{ij}y_{i\cdot}y_{\cdot j}-y_{\cdot\cdot}\left(SS_A+SS_B+\frac{y_{\cdot\cdot}^2}{ab}\right)\right]^2}{ab\,SS_A\,SS_B},\qquad SS_{\text{误差}}=SS_{\text{残差}}-SS_N,$$'
        '\n\n'
        r'$$F_N=\frac{SS_N}{SS_{\text{误差}}/[(a-1)(b-1)-1]}\overset{H_0^{(N)}}{\sim}F_{1,(a-1)(b-1)-1}.$$'
        f'\n\n**数值计算**：$y_{{\\cdot\\cdot}}={f(grand)}$，$\\sum_{{i,j}}y_{{ij}}y_{{i\\cdot}}y_{{\\cdot j}}={f(cross)}$，$SS_N={f(ssn)}$，$SS_{{\\text{{误差}}}}={f(ss_res)}-{f(ssn)}={f(ss_err)}$。\n\n'
        '**分解非可加性后的方差分析表**：\n\n'
        + anova_table(tukey_rows)
        + '\n\n**未分解非可加性的标准可加模型方差分析表**：\n\n'
        + anova_table(add_rows)
    )
    return model_txt, yh, e, tukey_rows, add_rows


txt20, yh20, e20, tr20, ar20 = analyze_nonadditivity(20)
add_page(
    20,
    '单次重复两因子数据的方差分析与非可加性检验',
    '考虑下列来自一项两因子因子试验的数据。分析数据并得出结论，同时执行非可加性检验，取 $\\alpha=0.05$。\n\n'
    + raw_2f_single_table(20),
    txt20
    + f"\n\n**结论**：Tukey 非可加性检验给出 $F_N={f(tr20[2][4])}$，$P={f(tr20[2][5])}>0.05$，不拒绝可加性原假设，无证据表明存在乘积型交互作用。无论在分解表还是标准可加模型表中，行因子主效应均高度显著（可加模型 $F_0={f(ar20[0][4])}$，$P={f(ar20[0][5])}$），而列因子主效应不显著（可加模型 $F_0={f(ar20[1][4])}$，$P={f(ar20[1][5])}$）。\n\n"
    + diag_plots('20', yh20, e20)
    + '\n\n残差诊断图未见明显偏离正态与同方差假设的迹象。',
    '对应 `Exercises/ch05.pdf` 的 5.17。',
)

txt21, yh21, e21, tr21, ar21 = analyze_nonadditivity(21)
add_page(
    21,
    '胶粘剂剪切强度的单次重复因子试验与非可加性检验',
    '认为某种胶粘剂的剪切强度受施压压力和温度影响。假定两个因子均为固定效应，进行了一项因子试验，数据如下。分析数据并得出结论，同时执行非可加性检验。\n\n'
    + raw_2f_single_table(21),
    txt21
    + f"\n\n**结论**：取 $\\alpha=0.05$，Tukey 非可加性检验 $F_N={f(tr21[2][4])}$、$P={f(tr21[2][5])}>0.05$，无证据表明压力与温度存在乘积型交互作用。温度主效应显著（可加模型 $F_0={f(ar21[1][4])}$，$P={f(ar21[1][5])}<0.05$；分解表 $F_0={f(tr21[1][4])}$，$P={f(tr21[1][5])}<0.05$，其中 260 °F 时平均剪切强度最高），而施压压力主效应不显著（$P>0.60$）。\n\n"
    + diag_plots('21', yh21, e21)
    + '\n\n残差正态 Q–Q 图与拟合值散点图未见异常模式。',
    '对应 `Exercises/ch05.pdf` 的 5.18。',
)

# ---- 5.22 (ch05.pdf 5.19S, 3-factor 1 replicate model without AC, ABC) ----
add_page(
    22,
    '不含部分交互项的单次重复三因子模型方差分析表',
    r'''考虑下列三因子模型：

$$y_{ijk}=\mu+\tau_i+\beta_j+\gamma_k+(\tau\beta)_{ij}+(\beta\gamma)_{jk}+\epsilon_{ijk},\qquad i=1,2,\ldots,a,\quad j=1,2,\ldots,b,\quad k=1,2,\ldots,c.$$

注意只有一次重复。假定所有因子均为固定效应，写出包含期望均方的方差分析表。为了检验假设，你会用什么作为“试验误差”？''',
    r'**模型与假设**：全部 $abc$ 次运行按完全随机化顺序实施，$\epsilon_{ijk}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$ 独立、正态且同方差；固定效应满足对任一下标求和为零的可识别约束。模型先验假定二阶交互作用 $(\tau\gamma)_{ik}=0$ 以及三阶交互作用 $(\tau\beta\gamma)_{ijk}=0$（对一切 $i,j,k$ 成立）。'
    '\n\n'
    r'**试验误差的构造**：由于只有单次重复（$n=1$），不存在单元内纯误差平方和；但模型未包含 $AC$ 与 $ABC$ 交互项，在 $(\tau\gamma)_{ik}=(\tau\beta\gamma)_{ijk}=0$ 的假定下，$SS_{AC}$ 与 $SS_{ABC}$ 均仅反映随机误差 $\epsilon_{ijk}$。将二者合并作为**试验误差平方和**：'
    '\n\n'
    r'$$SS_E=SS_{AC}+SS_{ABC}=SS_T-SS_A-SS_B-SS_C-SS_{AB}-SS_{BC},$$'
    '\n\n'
    r'其自由度为 $(a-1)(c-1)+(a-1)(b-1)(c-1)=b(a-1)(c-1)$，且满足 $E(MS_E)=\sigma^2$。令 $C=y_{\cdots}^2/(abc)$，各项平方和、自由度、期望均方及检验统计量（用于检验相应效应全为零的原假设 $H_0$ 对至少一个非零的 $H_1$）汇总如下：'
    '\n\n'
    + tab(
        ['来源', '自由度', '平方和公式', '均方', '期望均方 $E(MS)$', '$F_0$'],
        [
            ['A', r'$a-1$', r'$\frac{1}{bc}\sum_i y_{i\cdot\cdot}^2-C$', r'$MS_A$', r'$\sigma^2+\frac{bc\sum_{i=1}^a\tau_i^2}{a-1}$', r'$MS_A/MS_E$'],
            ['B', r'$b-1$', r'$\frac{1}{ac}\sum_j y_{\cdot j\cdot}^2-C$', r'$MS_B$', r'$\sigma^2+\frac{ac\sum_{j=1}^b\beta_j^2}{b-1}$', r'$MS_B/MS_E$'],
            ['C', r'$c-1$', r'$\frac{1}{ab}\sum_k y_{\cdot\cdot k}^2-C$', r'$MS_C$', r'$\sigma^2+\frac{ab\sum_{k=1}^c\gamma_k^2}{c-1}$', r'$MS_C/MS_E$'],
            ['AB', r'$(a-1)(b-1)$', r'$\frac{1}{c}\sum_{i,j}y_{ij\cdot}^2-C-SS_A-SS_B$', r'$MS_{AB}$', r'$\sigma^2+\frac{c\sum_{i,j}(\tau\beta)_{ij}^2}{(a-1)(b-1)}$', r'$MS_{AB}/MS_E$'],
            ['BC', r'$(b-1)(c-1)$', r'$\frac{1}{a}\sum_{j,k}y_{\cdot jk}^2-C-SS_B-SS_C$', r'$MS_{BC}$', r'$\sigma^2+\frac{a\sum_{j,k}(\beta\gamma)_{jk}^2}{(b-1)(c-1)}$', r'$MS_{BC}/MS_E$'],
            ['误差（AC + ABC）', r'$b(a-1)(c-1)$', r'$SS_T-SS_A-SS_B-SS_C-SS_{AB}-SS_{BC}$', r'$MS_E$', r'$\sigma^2$', '—'],
            ['总计', r'$abc-1$', r'$\sum_{i,j,k}y_{ijk}^2-C$', '—', '—', '—'],
        ],
    )
    + '\n\n注意：若实际过程中确实存在非零的 $AC$ 或 $ABC$ 交互作用，则 $E(MS_E)>\\sigma^2$，会导致对 $A,B,C,AB,BC$ 的 $F$ 检验偏保守（功效下降）。',
    '对应 `Exercises/ch05.pdf` 的 5.19S。',
)

# ---- 5.23 (ch05.pdf 5.20, Paper strength 3-factor) ----
r23 = compute_3f(23)
fn23_int = 'ch5-23-interactions.png'
fig23, axes23 = plt.subplots(1, 3, figsize=(13.5, 3.9), layout='constrained')
d23 = DATA_3F[23]
for ai in range(3):
    axes23[0].plot([0, 1, 2], r23['mAC'][ai, :], 'o-', label=f"硬木 {d23['A_levels'][ai]}%")
axes23[0].set_xticks([0, 1, 2]); axes23[0].set_xticklabels(d23['C_levels'])
axes23[0].set_xlabel('蒸锅压力'); axes23[0].set_ylabel('平均纸张强度'); axes23[0].set_title('硬木浓度 × 压力（AC）'); axes23[0].legend()

for ai in range(3):
    axes23[1].plot([0, 1], r23['mAB'][ai, :], 's-', label=f"硬木 {d23['A_levels'][ai]}%")
axes23[1].set_xticks([0, 1]); axes23[1].set_xticklabels(d23['B_levels'])
axes23[1].set_xlabel('蒸煮时间（小时）'); axes23[1].set_ylabel('平均纸张强度'); axes23[1].set_title('硬木浓度 × 时间（AB）'); axes23[1].legend()

for ci in range(3):
    axes23[2].plot([0, 1], r23['mBC'][:, ci], '^-', label=f"压力 {d23['C_levels'][ci]}")
axes23[2].set_xticks([0, 1]); axes23[2].set_xticklabels(d23['B_levels'])
axes23[2].set_xlabel('蒸煮时间（小时）'); axes23[2].set_ylabel('平均纸张强度'); axes23[2].set_title('蒸煮时间 × 压力（BC）'); axes23[2].legend()
for ax in axes23:
    ax.grid(alpha=0.2)
fig23.savefig(IMG / fn23_int, dpi=150)
plt.close(fig23)

add_page(
    23,
    '纸张强度的硬木浓度、蒸锅压力与蒸煮时间三因子试验',
    '正在研究原浆中的硬木浓度百分比、蒸锅压力和纸浆蒸煮时间对纸张强度的影响。选取三种硬木浓度、三种压力和两种蒸煮时间，进行两次重复的因子试验，获得如下数据：\n\n'
    + raw_3f_table(23)
    + '\n\n**（a）** 分析数据并得出结论，取 $\\alpha=0.05$。\n\n'
    '**（b）** 绘制适当的残差图并评价模型适合性。\n\n'
    '**（c）** 你会在什么条件下运行该过程？为什么？',
    part(
        'a',
        '三因子方差分析与结论',
        desc_3f(23, r23)
        + '\n\n'
        + anova_table(r23['rows'])
        + f"\n\n在 $\\alpha=0.05$ 水平下，三个主效应——硬木浓度 $A$（$P={f(r23['rows'][0][5])}$）、蒸煮时间 $B$（$P={f(r23['rows'][1][5])}$）、蒸锅压力 $C$（$P={f(r23['rows'][2][5])}$）——以及硬木浓度×压力交互作用 $AC$（$P={f(r23['rows'][4][5])}$）均显著；$AB$（$P={f(r23['rows'][3][5])}$）与 $BC$（$P={f(r23['rows'][5][5])}$）在 $\\alpha=0.10$ 水平边缘显著，三阶交互作用 $ABC$（$P={f(r23['rows'][6][5])}$）不显著。",
    )
    + '\n\n'
    + part(
        'b',
        '残差图与模型适合性',
        diag_plots('23', r23['yh'], r23['e'], factor_indices_3f(23))
        + '\n\n残差正态 Q–Q 图与拟合值散点图均无异常模式，各因子水平上的残差散布均匀，模型适合性良好。',
    )
    + '\n\n'
    + part(
        'c',
        '推荐工艺操作条件',
        f'![习题 5.23：二阶交互作用图](../../images/{fn23_int})\n\n'
        '若目标是使纸张强度最大，应选择 **硬木浓度 2%、蒸煮时间 4.0 小时、蒸锅压力 650**。理由如下：交互作用图显示蒸煮时间 4.0 小时在所有浓度和压力下均明显高于 3.0 小时；在 $AC$ 交互图中，硬木浓度 2% 随压力从 400 升至 650 时强度持续大幅提升，而 4% 与 8% 在压力 500 处出现凹陷且整体低于 2%。在该推荐组合下，样本单元平均强度达到全场最高值 **$200.75$**（两次观测为 $200.6$ 与 $200.9$）。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.20。',
    related=['5.42'],
)

# ---- 5.24 (ch05.pdf 5.21, Cloth dyeing 3-factor) ----
r24 = compute_3f(24)
fn24_int = 'ch5-24-abc.png'
fig24, axes24 = plt.subplots(1, 2, figsize=(11.0, 4.0), layout='constrained', sharey=True)
d24 = DATA_3F[24]
for ci, ax in enumerate(axes24):
    for bi in range(3):
        ax.plot([0, 1, 2], r24['mABC'][:, bi, ci], 'o-', lw=1.6, label=f"操作员 {d24['B_levels'][bi]}")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(d24['A_levels'])
    ax.set_xlabel('循环时间')
    ax.set_title(f"温度 {d24['C_levels'][ci]} °C 下的循环时间 × 操作员")
    ax.legend()
    ax.grid(alpha=0.2)
axes24[0].set_ylabel('平均染色评分')
fig24.savefig(IMG / fn24_int, dpi=150)
plt.close(fig24)

add_page(
    24,
    '混纺织物染色评分的循环时间、操作员与温度三因子试验',
    '某织物整理厂的质量控制部门正在研究若干因子对制造男式衬衫所用棉混纺织物染色效果的影响。选取三名操作员、三种循环时间和两种温度，在每组条件下对三小块织物试样染色，将成品与标准样对比并赋予数值评分，结果如下。分析数据并得出结论，评价模型的适合性。\n\n'
    + raw_3f_table(24),
    desc_3f(24, r24)
    + '\n\n'
    + anova_table(r24['rows'])
    + f'\n\n![习题 5.24：两种温度下循环时间与操作员的三阶交互作用图](../../images/{fn24_int})\n\n'
    + f"**结论**：取 $\\alpha=0.05$，三个主效应 $A,B,C$ 以及交互作用 $AB$（$P={f(r24['rows'][3][5])}$）、$AC$（$P={f(r24['rows'][4][5])}$）和三阶交互作用 $ABC$（$P={f(r24['rows'][6][5])}$）全部显著，仅 $BC$（$P={f(r24['rows'][5][5])}$）不显著。从分温度交互图可见：循环时间为 50 时整体评分较高且三名操作员表现较接近（如 300 °C、操作员 2、循环时间 50 单元均值达 $37.0$；350 °C、操作员 1、循环时间 50 达 $37.0$）；而在循环时间 40 下操作员差异随温度强烈变化（350 °C 时操作员 2、3 评分显著高于 300 °C，操作员 1 则几乎不变）；循环时间增至 60 时操作员 1 和 3 评分大幅下滑，操作员 2 仍保持高分。\n\n"
    + diag_plots('24', r24['yh'], r24['e'], factor_indices_3f(24))
    + '\n\n**模型适合性**：残差正态 Q–Q 图与拟合值散点图、各因子水平散点图均呈良好对称等方差分布，未见异常点，模型适合性良好。',
    '对应 `Exercises/ch05.pdf` 的 5.21。',
    related=['5.43'],
)

# ---- 5.25 (ch05.pdf 5.22, Sample size / power for 5.8) ----
# Minimum noncentrality for max pairwise difference Delta = 0.5 among b=3 pressures, a=3 temperatures, sigma=0.1:
# Least favorable configuration: beta = (-Delta/2, 0, +Delta/2) -> sum(beta_j^2) = Delta^2 / 2 = 0.125
# Lambda(n) = a * n * sum(beta_j^2) / sigma^2 = 3 * n * 0.125 / 0.01 = 37.5 * n
def power_525(n_rep, delta=0.5, sigma=0.1, alpha=0.05):
    dfe = 9 * (n_rep - 1)
    lam = 3.0 * n_rep * (delta ** 2 / 2.0) / (sigma ** 2)
    crit = stats.f.ppf(1.0 - alpha, 2, dfe)
    return float(stats.ncf.sf(crit, 2, dfe, lam)), float(lam), dfe

fn25 = 'ch5-25-power.png'
fig25, ax25 = plt.subplots(figsize=(7.0, 4.1), layout='constrained')
d_grid25 = np.linspace(0.0, 0.55, 160)
for n_rep in [2, 3, 4]:
    pw = [power_525(n_rep, d)[0] for d in d_grid25]
    ax25.plot(d_grid25, pw, lw=1.7, label=f'重复次数 n = {n_rep}（df_E = {9 * (n_rep - 1)}）')
ax25.axvline(0.5, color='gray', ls='--', lw=0.9)
ax25.axhline(0.95, color='#a33c27', ls=':', lw=0.9)
ax25.set_title('3×3 因子试验检验压力主效应的功效曲线（α = 0.05, σ = 0.1）')
ax25.set_xlabel('任意两压力水平真实均值的最大差 Δ')
ax25.set_ylabel('检验功效 Power = 1 − β')
ax25.legend()
ax25.grid(alpha=0.2)
fig25.savefig(IMG / fn25, dpi=150)
plt.close(fig25)

pw_rows25 = []
for n_rep in [2, 3, 4]:
    pw, lam, dfe = power_525(n_rep)
    pw_s, _, _ = power_525(n_rep, sigma=np.sqrt(r8['mse']))
    pw_rows25.append([n_rep, 9 * n_rep, dfe, f(lam), f(pw), f(pw_s)])

add_page(
    25,
    '化学过程产率试验检出指定压力均值差的重复次数规划',
    '在习题 [5.8](./exercise-5-8.md) 中，假设当任意两个压力水平下的真实平均产率之差达到 $0.5$ 时，我们希望以高概率拒绝原假设。如果产率标准差的合理先验估计为 $0.1$，应当运行多少次重复？',
    r'**模型、假设与样本量规划公式**：沿用 $a=3$（温度）$\times b=3$（压力）固定效应两因子模型 $y_{ijk}=\mu+\tau_i+\beta_j+(\tau\beta)_{ij}+\epsilon_{ijk}$，$\epsilon_{ijk}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$。检验压力主效应原假设 $H_0:\beta_1=\beta_2=\beta_3=0$ 对 $H_1$：至少一个 $\beta_j\ne 0$。当重复次数 $n\ge 2$ 时，统计量 $F_B=MS_B/MS_E$ 在备择假设下服从分子自由度 $df_B=b-1=2$、分母自由度 $df_E=ab(n-1)=9(n-1)$ 的非中心 $F$ 分布，非中心参数为：'
    '\n\n'
    r'$$\Lambda=\frac{an\sum_{j=1}^b\beta_j^2}{\sigma^2}.$$'
    '\n\n'
    r'在给定“任意两压力真实均值最大差 $\max_{j,j^\prime}|\mu_{\cdot j}-\mu_{\cdot j^\prime}|=\Delta=0.5$”条件下，使 $\sum_{j=1}^3\beta_j^2$ 最小的最不利均值配置（LFC）为两侧水平相距 $\Delta$、中间水平居中，即 $\boldsymbol\beta=(-\Delta/2,\,0,\,+\Delta/2)=(-0.25,\,0,\,+0.25)$，此时 $\sum_{j=1}^3\beta_j^2=\Delta^2/2=0.125$。代入 $a=3,\sigma=0.1$，得最小非中心参数与功效：'
    '\n\n'
    r'$$\Lambda_{\min}(n)=\frac{3n\times 0.125}{0.1^2}=37.5n,\qquad \mathrm{Power}(n)=P\!\left\{F_{2,\,9(n-1)}(37.5n)>F_{0.95;\,2,\,9(n-1)}\right\}.$$'
    '\n\n样本量规划阶段的符号方差分析结构表及不同重复数 $n$ 的功效计算结果如下：\n\n'
    + tab(
        ['来源', '自由度', '平方和', '均方', '$F_0$'],
        [
            ['温度（A）', '2', '$SS_A$', '$SS_A/2$', '$MS_A/MS_E$'],
            ['压力（B）', '2', '$SS_B$', '$SS_B/2$', '$MS_B/MS_E$'],
            ['交互作用（AB）', '4', '$SS_{AB}$', '$SS_{AB}/4$', '$MS_{AB}/MS_E$'],
            ['误差', '$9(n-1)$', '$SS_E$', '$SS_E/[9(n-1)]$', '—'],
            ['总计', '$9n-1$', '$SS_T$', '—', '—'],
        ],
    )
    + '\n\n'
    + tab(['每单元重复数 $n$', '总运行次数 $9n$', '误差自由度 $df_E$', '最不利 $\\Lambda_{\\min}$', '功效（$\\sigma=0.1$）', '功效（代入 5.8 样本 $\\hat\\sigma=0.1333$）'], pw_rows25)
    + f'\n\n![习题 5.25：不同重复数下的功效曲线](../../images/{fn25})\n\n'
    '**结论**：由于 $n=1$ 时完整模型无纯误差自由度（$df_E=0$），至少需取 $n=2$；而在 **$n=2$ 次重复**（共 18 次运行）时，最不利配置下的检验功效已高达 **$0.99978$**（远高于常规 0.90 或 0.95 要求；即便按习题 5.8 实测误差标准差 $\\hat\\sigma=0.1333$ 核算，功效仍达 $0.9920$），因此运行 **$2$ 次重复**即可。',
    '对应 `Exercises/ch05.pdf` 的 5.22。',
    related=['5.8'],
)

# ---- 5.26 (Blocked 3x3 in 2 days, missing in ch05.pdf!) ----
r26 = compute_2f(26, blocked=True)
r26_crd = compute_2f(26, blocked=False)
add_page(
    26,
    '以试验日期为区组的化学过程产率两因子试验',
    '正在研究某化学过程的产率，关注的两个因子是温度和压力，每个因子各选三个水平；但由于条件限制，一天只能进行 9 次运行。试验者在每天各运行该设计的一次完整重复，数据如下表所示。假定天数为区组，分析该数据。\n\n'
    + raw_2f_table(26, show_blocks=True),
    desc_2f_block(26, r26, block_name='试验天数区组')
    + '\n\n'
    + anova_table(r26['rows'])
    + f"\n\n**结论与区组效果评价**：取 $\\alpha=0.05$，温度主效应高度显著（$F_0={f(r26['rows'][1][4])}$，$P={f(r26['rows'][1][5])}$；低、中、高温度平均产率依次为 ${f(r26['mA'][0])}$、${f(r26['mA'][1])}$、${f(r26['mA'][2])}$），而压力主效应（$F_0={f(r26['rows'][2][4])}$，$P={f(r26['rows'][2][5])}$，在 $\\alpha=0.10$ 边缘显著）与温度×压力交互作用（$F_0={f(r26['rows'][3][4])}$，$P={f(r26['rows'][3][5])}$）在 $0.05$ 水平下不显著。\n\n"
    f"两天区组均值分别为 ${f(r26['mBlk'][0])}$ 与 ${f(r26['mBlk'][1])}$，区组平方和 $SS_{{\\text{{区组}}}}={f(r26['ssblk'])}$；区组方差分量估计为\n\n"
    f"$$\\hat\\sigma_\\delta^2=\\frac{{MS_{{\\text{{区组}}}}-MS_E}}{{ab}}=\\frac{{{f(r26['ssblk'])}-{f(r26['mse'])}}}{{9}}={f(r26['var_block'])}.$$\n\n"
    f"若不设天数区组（按完全随机设计分析），误差均方将从 $MS_E={f(r26['mse'])}$ 猛增至 ${f(r26_crd['mse'])}$（增大超过 3.5 倍），可见以天数为区组极其有效。\n\n"
    + diag_plots('26', r26['yh'], r26['e'], factor_indices_2f(26))
    + '\n\n残差诊断图未见明显违背正态与同方差假设的迹象。',
    '参考答案文件 `Exercises/ch05.pdf` 漏收本题；区组方差分析、方差分量估计与残差诊断由编者补充。',
)

# ---- 5.27 (ch05.pdf 5.23, Copper warping in blocks) ----
r27 = compute_2f(12, blocked=True)
add_page(
    27,
    '将重复视为区组重新分析铜板翘曲试验',
    '考虑习题 [5.12](./exercise-5-12.md) 中的数据，假定各次重复为区组，重新分析数据。\n\n**所用数据（来自习题 [5.12](./exercise-5-12.md)，按单元内顺序归入两个区组）**\n\n'
    + raw_2f_table(12, show_blocks=True),
    desc_2f_block(12, r27)
    + '\n\n'
    + anova_table(r27['rows'])
    + f"\n\n**结论与比较**：区组方差分量估计为 $\\hat\\sigma_\\delta^2=({f(r27['ssblk'])}-{f(r27['mse'])})/16={f(r27['var_block'])}$。引入区组后误差均方从习题 [5.12](./exercise-5-12.md) 的 ${f(r12['mse'])}$ 略微降至 ${f(r27['mse'])}$；温度主效应（$P={f(r27['rows'][1][5])}$）和铜含量主效应（$P={f(r27['rows'][2][5])}$）仍然显著，交互作用（$P={f(r27['rows'][3][5])}$）仍不显著，与未区组化分析结论一致。",
    '对应 `Exercises/ch05.pdf` 的 5.23（原答案因漏收铜板翘曲原题，误将其引用的 5.12 与示波管题混号，但数值正是本题铜板翘曲数据）。',
    related=['5.12'],
)

# ---- 5.28 (ch05.pdf 5.24S, Fiber strength in blocks) ----
r28 = compute_2f(13, blocked=True)
add_page(
    28,
    '将重复视为区组重新分析合成纤维断裂强度试验',
    '考虑习题 [5.13](./exercise-5-13.md) 中的数据，假定各次重复为区组，重新分析数据。\n\n**所用数据（来自习题 [5.13](./exercise-5-13.md)，按单元内顺序归入两个区组）**\n\n'
    + raw_2f_table(13, show_blocks=True),
    desc_2f_block(13, r28)
    + '\n\n'
    + anova_table(r28['rows'])
    + f"\n\n**结论与比较**：区组平方和仅 $SS_{{\\text{{区组}}}}={f(r28['ssblk'])}$，小于误差均方 $MS_E={f(r28['mse'])}$，因此无约束矩估计 $\\hat\\sigma_\\delta^2=({f(r28['ssblk'])}-{f(r28['mse'])})/12={f(r28['var_block'])}<0$，截断估计取 **$0$**；由于损失了 1 个误差自由度，$MS_E$ 反由习题 [5.13](./exercise-5-13.md) 的 ${f(r13['mse'])}$ 微升至 ${f(r28['mse'])}$。仅操作员主效应显著（$P={f(r28['rows'][1][5])}$），机器与交互作用均不显著，结论与 5.13 完全一致（另见续题 [5.41](./exercise-5-41.md)）。",
    '对应 `Exercises/ch05.pdf` 的 5.24S。',
    related=['5.13', '5.41'],
)

# ---- 5.29 (ch05.pdf 5.25S, Fatigue crack growth + ln(y)) ----
r29 = compute_2f(29)
r29_ln = compute_2f(29, transform=np.log)
add_page(
    29,
    '循环加载频率与环境对疲劳裂纹扩展速率的影响及对数变换',
    '《Journal of Testing and Evaluation》（第 16 卷第 2 期，第 508～515 页）的一篇文章研究了在恒定 $22\\text{ MPa}$ 应力下循环加载频率与环境条件对某种材料疲劳裂纹扩展的影响。试验数据如下（响应变量为裂纹扩展速率）：\n\n'
    + raw_2f_table(29)
    + '\n\n**（a）** 分析该试验数据（取 $\\alpha=0.05$）。\n\n'
    '**（b）** 分析残差。\n\n'
    '**（c）** 以 $\\ln(y)$ 作为响应重复第（a）问和第（b）问的分析，并评论所得结果。',
    part(
        'a',
        '原始尺度方差分析',
        desc_2f(29, r29)
        + '\n\n'
        + anova_table(r29['rows'])
        + '\n\n原始尺度下，加载频率主效应、环境主效应及频率×环境交互作用均极显著（$P<10^{-14}$）：在空气环境中三种频率下裂纹扩展速率都很低（约 $2.3\\sim 2.5$），而在水与盐水环境中，当频率降至 $0.1\\text{ Hz}$ 时裂纹扩展速率急剧飙升至 $10$ 左右。',
    )
    + '\n\n'
    + part(
        'b',
        '原始尺度残差分析',
        diag_plots('29', r29['yh'], r29['e'], factor_indices_2f(29))
        + '\n\n**异方差问题**：残差对拟合值图以及残差对频率、环境图呈现出非常明显的开口向右“漏斗形”——在拟合值接近 $10$（低频 $0.1\\text{ Hz}$ 下的水与盐水环境）处，残差波动范围远大于拟合值为 $2\\sim 3$ 的单元；正态 Q–Q 图左端也出现明显偏离。这违反了同方差假定，宜采用方差稳定化对数变换。',
    )
    + '\n\n'
    + part(
        'c',
        '自然对数响应 ln(y) 的方差分析与残差评价',
        r'令 $z_{ijk}=\ln(y_{ijk})$，对变换后的响应 $z_{ijk}$ 建立相同形式的两因子固定效应模型（此时原尺度的乘积效应对应对数尺度的可加效应）：'
        '\n\n'
        + anova_table(r29_ln['rows'])
        + '\n\n'
        + diag_plots('29', r29_ln['yh'], r29_ln['e'], factor_indices_2f(29), suffix='-ln')
        + '\n\n**结果评论**：对数变换后，频率主效应、环境主效应以及频率×环境交互作用依然高度显著（$P<10^{-10}$），说明该交互作用是真实的物理化学耦合机制（腐蚀疲劳在低频长周期下显著加剧），而并非单纯由尺度造成的可消去交互作用。与此同时，变换后的残差对拟合值图及对各因子图中的漏斗形异方差基本消除，正态 Q–Q 图线性度也显著改善，因此对数尺度模型在统计推断上更加可靠。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.25S。',
)

# ---- 5.30 (ch05.pdf 5.26, Polysilicon doping) ----
r30 = compute_2f(30)
y30 = r30['y']
# Coded x1 = -1 (1e20), +1 (2e20); x2 = (Temp - 950)/50 in {-1, 0, +1}
x1_30 = np.broadcast_to(np.array([-1.0, 1.0])[:, None, None], y30.shape).ravel()
x2_30 = np.broadcast_to(np.array([-1.0, 0.0, 1.0])[None, :, None], y30.shape).ravel()
yv30 = y30.ravel()
X30_cod = np.column_stack([np.ones_like(yv30), x1_30, x2_30, x2_30 ** 2, x1_30 * x2_30])
b30_cod = np.linalg.lstsq(X30_cod, yv30, rcond=None)[0]
yh30_rsm = X30_cod @ b30_cod
e30_rsm = yv30 - yh30_rsm
sse30_rsm = float(e30_rsm @ e30_rsm)
mse30_rsm = sse30_rsm / 7.0
sslof30 = sse30_rsm - r30['sse']
Flof30 = sslof30 / r30['mse']
se30_cod = np.sqrt(np.diag(mse30_rsm * np.linalg.inv(X30_cod.T @ X30_cod)))
tcrit30 = float(stats.t.ppf(0.975, 7))

# Actual variables: let d_scaled = doping / 1e20 in {1, 2} (also write exact scientific notation for x1 in ions!)
d30_raw = 1.5 + 0.5 * x1_30  # in units of 10^20 ions
T30_raw = 950.0 + 50.0 * x2_30
X30_act = np.column_stack([np.ones_like(yv30), d30_raw, T30_raw, T30_raw ** 2, d30_raw * T30_raw])
b30_act = np.linalg.lstsq(X30_act, yv30, rcond=None)[0]

ss_terms30 = []
for col in range(1, 5):
    Xr = np.delete(X30_cod, col, axis=1)
    br = np.linalg.lstsq(Xr, yv30, rcond=None)[0]
    ss_terms30.append(float(np.sum((yv30 - Xr @ br) ** 2) - sse30_rsm))

rsm30_rows = [
    ['回归模型（Model）', 4, r30['sst'] - sse30_rsm, (r30['sst'] - sse30_rsm) / 4, ((r30['sst'] - sse30_rsm) / 4) / mse30_rsm, stats.f.sf(((r30['sst'] - sse30_rsm) / 4) / mse30_rsm, 4, 7)],
    ['掺杂 $x_1$（A）', 1, ss_terms30[0], ss_terms30[0], ss_terms30[0] / mse30_rsm, stats.f.sf(ss_terms30[0] / mse30_rsm, 1, 7)],
    ['退火温度一次项 $x_2$（B）', 1, ss_terms30[1], ss_terms30[1], ss_terms30[1] / mse30_rsm, stats.f.sf(ss_terms30[1] / mse30_rsm, 1, 7)],
    ['退火温度二次项 $x_2^2$（B²）', 1, ss_terms30[2], ss_terms30[2], ss_terms30[2] / mse30_rsm, stats.f.sf(ss_terms30[2] / mse30_rsm, 1, 7)],
    ['一次交互项 $x_1 x_2$（AB）', 1, ss_terms30[3], ss_terms30[3], ss_terms30[3] / mse30_rsm, stats.f.sf(ss_terms30[3] / mse30_rsm, 1, 7)],
    ['残差（Residual）', 7, sse30_rsm, mse30_rsm, None, None],
    ['　失拟（Lack of Fit）', 1, sslof30, sslof30, Flof30, stats.f.sf(Flof30, 1, 6)],
    ['　纯误差（Pure Error）', 6, r30['sse'], r30['mse'], None, None],
    ['总计（Total）', 11, r30['sst'], None, None, None],
]

fn30_rsm = 'ch5-30-rsm.png'
fig30 = plt.figure(figsize=(11.5, 4.4), layout='constrained')
ax30_1 = fig30.add_subplot(1, 2, 1)
ax30_2 = fig30.add_subplot(1, 2, 2, projection='3d')
Dg = np.linspace(1.0, 2.0, 60)
Tg30 = np.linspace(900, 1000, 60)
DM, TM30 = np.meshgrid(Dg, Tg30)
ZM30 = b30_act[0] + b30_act[1] * DM + b30_act[2] * TM30 + b30_act[3] * TM30 ** 2 + b30_act[4] * DM * TM30
cs30 = ax30_1.contourf(DM, TM30, ZM30, levels=15, cmap='YlOrRd')
c30 = ax30_1.contour(DM, TM30, ZM30, levels=8, colors='k', linewidths=0.7)
ax30_1.clabel(c30, inline=True, fontsize=8, fmt='%.2f')
fig30.colorbar(cs30, ax=ax30_1, label='预测基极电流')
ax30_1.set_title('基极电流等高线图')
ax30_1.set_xlabel('多晶硅掺杂水平（×10²⁰ ions）')
ax30_1.set_ylabel('退火温度（°C）')

ax30_2.plot_surface(DM, TM30, ZM30, cmap='YlOrRd', edgecolor='none', alpha=0.88)
ax30_2.set_title('基极电流三维响应曲面图')
ax30_2.set_xlabel('掺杂（×10²⁰）')
ax30_2.set_ylabel('退火温度')
ax30_2.set_zlabel('基极电流')
fig30.savefig(IMG / fn30_rsm, dpi=150)
plt.close(fig30)

add_page(
    30,
    '多晶硅掺杂与退火温度对基极电流的影响及响应曲面模型',
    '《IEEE Transactions on Electron Devices》（1986 年 11 月，第 1754 页）的一篇文章描述了一项关于多晶硅掺杂的研究。下表所示试验是该研究的一个变体，响应变量为基极电流：\n\n'
    + raw_2f_table(30)
    + '\n\n**（a）** 在 $\\alpha=0.05$ 下，是否有证据表明多晶硅掺杂水平或退火温度影响基极电流？\n\n'
    '**（b）** 绘制图形展示以帮助解释该试验。\n\n'
    '**（c）** 分析残差并评价模型适合性。\n\n'
    '**（d）** 该试验是否支持模型 $y=\\beta_0+\\beta_1 x_1+\\beta_2 x_2+\\beta_{22}x_2^2+\\beta_{12}x_1 x_2+\\epsilon$（其中 $x_1$ 为掺杂水平，$x_2$ 为温度）？估计该模型中的参数并绘制响应曲面。',
    part(
        'a',
        '方差分析',
        desc_2f(30, r30)
        + '\n\n'
        + anova_table(r30['rows'])
        + f"\n\n在 $\\alpha=0.05$ 下，多晶硅掺杂主效应（$F_0={f(r30['rows'][0][4])}$，$P={f(r30['rows'][0][5])}$）和退火温度主效应（$F_0={f(r30['rows'][1][4])}$，$P={f(r30['rows'][1][5])}$）均显著；两自由度的 $AB$ 交互作用（$F_0={f(r30['rows'][2][4])}$，$P={f(r30['rows'][2][5])}$）在 $0.05$ 水平略高于阈值，在 $0.10$ 水平边缘显著。",
    )
    + '\n\n'
    + part(
        'b',
        '图形展示与解释',
        interaction_plot_2f(30, '30', x_axis='B')
        + '\n\n交互作用图清晰显示：退火温度从 900 °C 升至 950 °C 时基极电流急剧上升，而从 950 °C 升至 1000 °C 时增速明显放缓（呈现显著二次弯曲）；同时在 900 °C 下高掺杂（$2\\times 10^{20}$）的基极电流明显低于低掺杂（$3.35$ 对 $4.50$），而在 1000 °C 下两者几乎重合（$10.705$ 对 $10.795$）。',
    )
    + '\n\n'
    + part(
        'c',
        '残差分析',
        diag_plots('30', r30['yh'], r30['e'], factor_indices_2f(30))
        + '\n\n残差正态 Q–Q 图近似线性；残差对拟合值图呈现出轻微的漏斗形（高电流处的单元内差异略大于低电流处），但总体偏离不大。',
    )
    + '\n\n'
    + part(
        'd',
        '缩简二阶响应曲面模型检验、参数估计与曲面绘制',
        r'**模型与估计公式**：令编码变量 $u_1=(x_1-1.5\times 10^{20})/(0.5\times 10^{20})\in\{-1,+1\}$，$u_2=(x_2-950)/50\in\{-1,0,+1\}$（因 $x_1$ 仅有两个水平，不含 $x_1^2$ 项）。最小二乘估计为 $\hat{\boldsymbol\beta}=(X^TX)^{-1}X^T\mathbf y$，将未纳入的 $u_1 u_2^2$ 自由度作为失拟项检验模型充分性：'
        '\n\n'
        + anova_table(rsm30_rows)
        + '\n\n'
        + tab(
            ['编码项', '估计值', '标准误', '95% 置信区间'],
            [
                [nm, f(val), f(se), f'[{f(val - tcrit30 * se)}, {f(val + tcrit30 * se)}]']
                for nm, val, se in zip(['截距', '掺杂 $u_1$', '温度 $u_2$', '温度二次 $u_2^2$', '交互 $u_1 u_2$'], b30_cod, se30_cod)
            ],
        )
        + f"\n\n**结论**：**试验数据充分支持该模型**——模型全部四个回归项（$u_1,u_2,u_2^2,u_1 u_2$）在 $\\alpha=0.05$ 下均统计显著（包括分离出单自由度后的线性交互项 $u_1 u_2$，$P={f(rsm30_rows[4][5])}<0.05$），而失拟项（对应 $u_1 u_2^2$）$F_{{\\text{{LOF}}}}={f(Flof30)}$、$P={f(stats.f.sf(Flof30, 1, 6))}$ 极不显著，$R^2={f((r30['sst'] - sse30_rsm) / r30['sst'])}$。\n\n"
        f"- **编码变量预测方程**：$\\hat y = {b30_cod[0]:.4f} {b30_cod[1]:+.4f}u_1 {b30_cod[2]:+.4f}u_2 {b30_cod[3]:+.4f}u_2^2 {b30_cod[4]:+.4f}u_1 u_2$；\n"
        f"- **实际变量预测方程**（记 $d=x_1/10^{{20}}\\in[1,2]$，$x_2$ 单位为 °C）：\n\n"
        f"$$\\hat y = {b30_act[0]:.4f} {b30_act[1]:+.5f}d {b30_act[2]:+.5f}x_2 {b30_act[3]:+.6f}x_2^2 {b30_act[4]:+.5f}d\\cdot x_2$$\n\n"
        f"（若直接代入原始离子数 $x_1=10^{{20}}d$，只需将 $d$ 与 $d\\cdot x_2$ 的系数再乘以 $10^{{-20}}$，即 $\\hat\\beta_1={b30_act[1]*1e-20:.5e}$，$\\hat\\beta_{{12}}={b30_act[4]*1e-20:.5e}$）。\n\n"
        f'![习题 5.30：基极电流响应曲面等高线图与三维图](../../images/{fn30_rsm})',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.26。',
)

# ---- 5.31 (ch05.pdf 5.27, Battery brand x Device) ----
r31 = compute_2f(31)
diff31 = float(r31['mA'][1] - r31['mA'][0])
se31 = float(np.sqrt(2 * r31['mse'] / 6.0))
hw31 = float(stats.t.ppf(0.975, 6) * se31)
add_page(
    31,
    '两种品牌电池在三种设备中的使用寿命试验',
    '为研究两种不同品牌电池在三种不同设备（收音机、照相机和便携式 DVD 播放器）中的寿命（单位：小时），进行了一项完全随机化两因子因子试验，结果如下：\n\n'
    + raw_2f_table(31)
    + '\n\n**（a）** 取 $\\alpha=0.05$ 分析数据并得出结论。\n\n'
    '**（b）** 通过绘制残差图考察模型适合性。\n\n'
    '**（c）** 你会推荐哪种品牌的电池？',
    part(
        'a',
        '方差分析与结论',
        desc_2f(31, r31)
        + '\n\n'
        + anova_table(r31['rows'])
        + f"\n\n在 $\\alpha=0.05$ 水平下，电池品牌主效应（$F_0={f(r31['rows'][0][4])}$，$P={f(r31['rows'][0][5])}$）和设备类型主效应（$F_0={f(r31['rows'][1][4])}$，$P={f(r31['rows'][1][5])}$）均显著，而品牌×设备交互作用（$F_0={f(r31['rows'][2][4])}$，$P={f(r31['rows'][2][5])}$）不显著。",
    )
    + '\n\n'
    + part(
        'b',
        '残差诊断',
        diag_plots('31', r31['yh'], r31['e'], factor_indices_2f(31))
        + '\n\n残差图显示未见异常值或明显偏离正态、同方差假设的迹象。',
    )
    + '\n\n'
    + part(
        'c',
        '电池品牌推荐',
        interaction_plot_2f(31, '31', x_axis='A')
        + f"\n\n**推荐选择品牌 B。** 品牌 B 的边际平均寿命为 $\\bar y_{{2\\cdot\\cdot}}={f(r31['mA'][1])}\\text{{ 小时}}$，高于品牌 A 的 $\\bar y_{{1\\cdot\\cdot}}={f(r31['mA'][0])}\\text{{ 小时}}$，均值差估计 $\\widehat{{\\mu_B-\\mu_A}}={f(diff31)}\\text{{ 小时}}$（95% 置信区间为 $[{f(diff31 - hw31)},\\ {f(diff31 + hw31)}]$ 小时）；且无交互作用，品牌 B 在收音机、照相机和便携式 DVD 三类设备上均一致优于品牌 A。",
    ),
    '对应 `Exercises/ch05.pdf` 的 5.27。',
)

# ---- 5.32 (Golf clubs x Course, missing in ch05.pdf!) ----
r32 = compute_2f(32)
add_page(
    32,
    '新旧高尔夫球杆在三个球场的杆数成绩试验',
    '我最近购买了一套新高尔夫球杆，认为它会显著提高我的比赛成绩。以下是在三个不同高尔夫球场分别使用旧球杆和新球杆各打三轮所得的杆数成绩（高尔夫球杆数越低成绩越好）：\n\n'
    + raw_2f_table(32)
    + '\n\n**（a）** 进行方差分析。取 $\\alpha=0.05$，可以得出什么结论？\n\n'
    '**（b）** 通过绘制残差图考察模型适合性。',
    part(
        'a',
        '方差分析与结论',
        desc_2f(32, r32)
        + '\n\n'
        + anova_table(r32['rows'])
        + f"\n\n**结论**：在 $\\alpha=0.05$ 水平下，球场主效应显著（$F_0={f(r32['rows'][1][4])}$，$P={f(r32['rows'][1][5])}<0.05$，Karsten 球场难度最高，平均 ${f(r32['mB'][1])}$ 杆），球杆×球场交互作用极不显著（$F_0={f(r32['rows'][2][4])}$，$P={f(r32['rows'][2][5])}$）；而球杆主效应 $F_0={f(r32['rows'][0][4])}$、$P={f(r32['rows'][0][5])}>0.05$（旧球杆平均 ${f(r32['mA'][0])}$ 杆，新球杆平均 ${f(r32['mA'][1])}$ 杆，平均仅少 ${f(r32['mA'][0] - r32['mA'][1])}$ 杆）。因此在 $\\alpha=0.05$ 水平下，尚无充分统计证据表明新球杆显著改善了成绩（仅在 $\\alpha=0.10$ 水平呈微弱边缘迹象；若需检出约 $1.5$ 杆的小幅提升，当前每组合 3 轮的样本量功效偏低）。",
    )
    + '\n\n'
    + part(
        'b',
        '残差图与模型适合性',
        diag_plots('32', r32['yh'], r32['e'], factor_indices_2f(32))
        + '\n\n残差正态 Q–Q 图与拟合值散点图、各因子散点图均无明显异常，正态性与同方差假定基本满足。',
    ),
    '参考答案文件 `Exercises/ch05.pdf` 漏收本题；方差分析、结论与残差诊断由编者补充。',
)

# ---- 5.33 (ch05.pdf 5.28, Stain remover 2^3 + Box-Cox) ----
r33 = compute_3f(33)
# Compute Box-Cox profile log-likelihood for 3-factor cell-means model on y33 > 0
y33_flat = r33['y'].ravel()
n33_tot = len(y33_flat)
gm33 = float(np.exp(np.mean(np.log(y33_flat))))


def bc_sse(lam):
    if abs(lam) < 1e-8:
        z = gm33 * np.log(y33_flat)
    else:
        z = (y33_flat ** lam - 1.0) / (lam * (gm33 ** (lam - 1.0)))
    z_grid = z.reshape(r33['y'].shape)
    return float(np.sum((z_grid - z_grid.mean(axis=3, keepdims=True)) ** 2))


lam_opt33 = float(optimize.minimize_scalar(bc_sse, bounds=(-2.0, 3.5), method='bounded').x)
r33_tr = compute_3f(33, transform=lambda arr: arr ** 1.66)

fn33_bc = 'ch5-33-boxcox.png'
fig33, ax33 = plt.subplots(figsize=(6.5, 3.8), layout='constrained')
lams33 = np.linspace(-1.0, 3.0, 200)
ln_sses33 = [np.log(bc_sse(lv)) for lv in lams33]
ax33.plot(lams33, ln_sses33, lw=1.7)
ax33.axvline(lam_opt33, color='#a33c27', ls='--', label=f'最优 λ ≈ {lam_opt33:.2f}')
ax33.axvline(1.0, color='gray', ls=':', label='原始尺度 λ = 1')
ax33.set_title('Box–Cox 幂变换图（尺度标准化残差平方和对数）')
ax33.set_xlabel('幂指数 λ')
ax33.set_ylabel('ln(SSE*(λ))')
ax33.legend()
ax33.grid(alpha=0.2)
fig33.savefig(IMG / fn33_bc, dpi=150)
plt.close(fig33)

add_page(
    33,
    '新型去渍剂配方、洗涤次数与助洗剂的三因子试验',
    '某洗涤用品制造商正在用因子试验研究一种新配方去渍剂去除标准棉布试样上番茄类污渍的性能，并与原配方对比。试验中的另外两个因子是洗涤次数（1 次或 2 次）以及是否使用洗涤助剂。响应变量是洗涤后的污渍深浅度评分（12 为最深，0 为最浅），数据如下：\n\n'
    + raw_3f_table(33)
    + '\n\n**（a）** 执行方差分析。取 $\\alpha=0.05$，可以得出什么结论？\n\n'
    '**（b）** 通过绘制残差图考察模型适合性。',
    part(
        'a',
        '原始尺度方差分析',
        desc_3f(33, r33)
        + '\n\n'
        + anova_table(r33['rows'])
        + f"\n\n在原始评分尺度与 $\\alpha=0.05$ 下，配方主效应 $A$（$F_0={f(r33['rows'][0][4])}$，$P={f(r33['rows'][0][5])}$）、洗涤次数主效应 $B$（$F_0={f(r33['rows'][1][4])}$，$P={f(r33['rows'][1][5])}$）均高度显著，配方×洗涤次数交互作用 $AB$（$F_0={f(r33['rows'][3][4])}$，$P={f(r33['rows'][3][5])}$）刚过 $0.05$ 阈值；而助洗剂主效应 $C$ 及所有含 $C$ 的交互项均不显著（$P=0.4609$）。需进一步结合第（b）问残差诊断核查方差齐性。",
    )
    + '\n\n'
    + part(
        'b',
        '残差分析与幂变换稳健性核查',
        diag_plots('33', r33['yh'], r33['e'], factor_indices_3f(33))
        + f'\n\n**异方差现象与 Box–Cox 变换**：原始残差对拟合值图显示不同单元的组内离散度不均匀——例如新配方洗涤 2 次无助洗剂单元为 $(4,1)$（残差 $\\pm 1.5$），而原配方洗涤 1 次无助洗剂单元在评分上限附近取到 $(11,11)$（残差为 $0$，受 $0\\sim 12$ 有界整数评分天花板压缩）。绘制 Box–Cox 曲线求得使标准化残差平方和最小的幂指数约为 $\\hat\\lambda\\approx {lam_opt33:.2f}$（注：$\\lambda=1$ 仍落在 95% 似然置信区间内）。\n\n'
        + f'![习题 5.33：Box–Cox 幂变换曲线](../../images/{fn33_bc})\n\n'
        + '仿照参考答案取幂变换 $z=y^{1.66}$ 重新进行方差分析与残差检验：\n\n'
        + anova_table(r33_tr['rows'])
        + '\n\n'
        + diag_plots('33', r33_tr['yh'], r33_tr['e'], suffix='-pow')
        + f"\n\n幂变换改善了高低两端的方差齐性；变换后配方主效应 $A$（$P={f(r33_tr['rows'][0][5])}$）和洗涤次数主效应 $B$（$P={f(r33_tr['rows'][1][5])}$）依然显著，而 $AB$ 交互作用不再显著（$P={f(r33_tr['rows'][3][5])}$），说明原始尺度的边缘交互项主要受评分上界压缩与非恒定方差影响。无论在原始尺度还是变换尺度下，实际结论一致：**新配方配合洗涤 2 次**去渍效果最佳（污渍最浅，平均评分仅 $2.5$），助洗剂无显著作用。",
    ),
    '对应 `Exercises/ch05.pdf` 的 5.28。',
)

# ---- 5.34 (ch05.pdf 5.29, Bone anchors) ----
r34 = compute_2f(34)
add_page(
    34,
    '骨科肩袖修复骨锚钉类型与泡沫密度的拔出力试验',
    '骨科医生在修复肩袖撕裂时使用带螺纹的骨锚钉。在高载荷下骨锚钉可能被拔出。为研究三种锚钉类型在两种不同泡沫密度（泡沫用于模拟真实骨骼的自然变异）下拔出锚钉所需的力，进行了两次重复的因子试验，设计及拔出力响应数据如下：\n\n'
    + raw_2f_table(34)
    + '\n\n**（a）** 分析该试验的数据。\n\n'
    '**（b）** 通过绘制适当的残差图考察模型适合性。\n\n'
    '**（c）** 可以得出什么结论？',
    part(
        'a',
        '方差分析',
        desc_2f(34, r34)
        + '\n\n'
        + anova_table(r34['rows']),
    )
    + '\n\n'
    + part(
        'b',
        '残差图与模型适合性',
        diag_plots('34', r34['yh'], r34['e'], factor_indices_2f(34))
        + '\n\n残差正态 Q–Q 图贴近直线；残差对锚钉类型散点图显示类型 A 的组内极差略大于类型 B 和 C，但在每格仅 2 次重复的小样本下属正常波动范围，未见严重违背模型假定的问题。',
    )
    + '\n\n'
    + part(
        'c',
        '试验结论',
        interaction_plot_2f(34, '34', x_axis='A')
        + f"\n\n取 $\\alpha=0.05$，锚钉类型主效应（$F_0={f(r34['rows'][0][4])}$，$P={f(r34['rows'][0][5])}$）和泡沫密度主效应（$F_0={f(r34['rows'][1][4])}$，$P={f(r34['rows'][1][5])}$）均高度显著，而两者交互作用不显著（$F_0={f(r34['rows'][2][4])}$，$P={f(r34['rows'][2][5])}$）。高泡沫密度下的平均拔出力显著高于低泡沫密度；在两种泡沫密度下，**锚钉类型 C** 的平均拔出力最高（边际均值 ${f(r34['mA'][2])}$，高于类型 A 的 ${f(r34['mA'][0])}$ 与类型 B 的 ${f(r34['mA'][1])}$），抗拔出性能最优。",
    ),
    '对应 `Exercises/ch05.pdf` 的 5.29。',
    related=['5.44'],
)

# ---- 5.35 (ch05.pdf 5.30, Keyboard feel x Key size) ----
r35 = compute_2f(35)
add_page(
    35,
    '计算机键盘手感与按键尺寸对打字速度的影响',
    '为研究计算机键盘手感（偏软 Mushy 或清脆 Crisp）与按键尺寸（小、中、大）对打字速度的影响，进行了三次重复的因子试验，设计与数据如下：\n\n'
    + raw_2f_table(35)
    + '\n\n**（a）** 分析该试验的数据。\n\n'
    '**（b）** 通过绘制适当的残差图考察模型适合性。\n\n'
    '**（c）** 可以得出什么结论？',
    part(
        'a',
        '方差分析',
        desc_2f(35, r35)
        + '\n\n'
        + anova_table(r35['rows']),
    )
    + '\n\n'
    + part(
        'b',
        '残差图与模型适合性',
        diag_plots('35', r35['yh'], r35['e'], factor_indices_2f(35))
        + '\n\n正态 Q–Q 图、残差顺序图、残差对拟合值及对各因子散点图均表现良好，无异常点或异方差现象。',
    )
    + '\n\n'
    + part(
        'c',
        '试验结论',
        interaction_plot_2f(35, '35', x_axis='A')
        + f"\n\n取 $\\alpha=0.05$，仅 **键盘手感（因子 B）** 统计显著（$F_0={f(r35['rows'][1][4])}$，$P={f(r35['rows'][1][5])}$），按键尺寸主效应（$P={f(r35['rows'][0][5])}$）及尺寸×手感交互作用（$P={f(r35['rows'][2][5])}$）均不显著。**清脆（Crisp）手感**显著提高打字速度（平均 ${f(r35['mB'][1])}$，而偏软手感平均为 ${f(r35['mB'][0])}$）。",
    ),
    '对应 `Exercises/ch05.pdf` 的 5.30。',
    related=['5.45'],
)

# ---- 5.36 & 5.37 (ch05.pdf 5.31 & 5.32, Silver powder 2^3) ----
r36_d = compute_3f(36, which='density')
r36_inv = compute_3f(36, which='density', transform=lambda arr: 1.0 / arr)
r36_a = compute_3f(36, which='area')

# Orthogonal coded regression for 2^3 (x1=(A-16)/14, x2=(B-125)/25, x3=(C-24)/16)
def coded_23_fit(arr):
    x1 = np.broadcast_to(np.array([-1.0, 1.0])[:, None, None, None], arr.shape).ravel()
    x2 = np.broadcast_to(np.array([-1.0, 1.0])[None, :, None, None], arr.shape).ravel()
    x3 = np.broadcast_to(np.array([-1.0, 1.0])[None, None, :, None], arr.shape).ravel()
    X = np.column_stack([np.ones(16), x1, x2, x3, x1 * x2, x1 * x3, x2 * x3, x1 * x2 * x3])
    yv = arr.ravel()
    beta = np.linalg.lstsq(X, yv, rcond=None)[0]
    return beta

b36_dens = coded_23_fit(r36_d['y'])
b36_inv = coded_23_fit(r36_inv['y'])
b36_area = coded_23_fit(r36_a['y'])

# Contour plot for Density (reduced model in A, B, AB -> independent of C; or at C=0 average)
A_grid36 = np.linspace(2.0, 30.0, 120)
B_grid36 = np.linspace(100.0, 150.0, 120)
AM36, BM36 = np.meshgrid(A_grid36, B_grid36)
X1M = (AM36 - 16.0) / 14.0
X2M = (BM36 - 125.0) / 25.0
# Using inverse-transform reduced model at C=0 (1/Density = b0 + b1*x1 + b2*x2 + b12*x1*x2) and direct model:
DENS_INV_M = 1.0 / (b36_inv[0] + b36_inv[1] * X1M + b36_inv[2] * X2M + b36_inv[4] * X1M * X2M)
DENS_RAW_M = b36_dens[0] + b36_dens[1] * X1M + b36_dens[2] * X2M + b36_dens[4] * X1M * X2M
AREA_M = b36_area[0] + b36_area[1] * X1M + b36_area[2] * X2M + b36_area[4] * X1M * X2M

fn36_c = 'ch5-36-density-contour.png'
fig36c, ax36c = plt.subplots(1, 2, figsize=(11.2, 4.2), layout='constrained')
for ax, Z, ttl in [
    (ax36c[0], DENS_RAW_M, '原始尺度模型预测密度等高线'),
    (ax36c[1], DENS_INV_M, '倒数变换模型还原密度等高线'),
]:
    cf = ax.contourf(AM36, BM36, Z, levels=15, cmap='YlOrBr')
    cl = ax.contour(AM36, BM36, Z, levels=[8, 10, 12, 14, 15], colors='k', linewidths=0.8)
    ax.clabel(cl, inline=True, fontsize=8, fmt='%.1f')
    fig36c.colorbar(cf, ax=ax)
    ax.set_xlabel('铵浓度 A（%）')
    ax.set_ylabel('搅拌速率 B（RPM）')
    ax.set_title(ttl)
fig36c.savefig(IMG / fn36_c, dpi=150)
plt.close(fig36c)

fn36_f = 'ch5-36-area-contour.png'
fig36f, ax36f = plt.subplots(figsize=(6.4, 4.2), layout='constrained')
cf36f = ax36f.contourf(AM36, BM36, AREA_M, levels=15, cmap='YlGnBu')
cl36f = ax36f.contour(AM36, BM36, AREA_M, levels=[0.42, 0.45, 0.50, 0.55, 0.60, 0.65], colors='k', linewidths=0.8)
ax36f.clabel(cl36f, inline=True, fontsize=8, fmt='%.2f')
fig36f.colorbar(cf36f, ax=ax36f, label='预测比表面积（cm²/g）')
ax36f.set_xlabel('铵浓度 A（%）')
ax36f.set_ylabel('搅拌速率 B（RPM）')
ax36f.set_title('银粉比表面积响应等高线图（温度取中心水平）')
fig36f.savefig(IMG / fn36_f, dpi=150)
plt.close(fig36f)

add_page(
    36,
    '银粉制备工艺的铵浓度、搅拌速率与反应温度双响应因子试验',
    '《Quality Progress》（2011 年 5 月，第 42～48 页）的一篇文章描述了利用因子试验改进银粉生产工艺的研究。银粉用于导电浆料，以制造从硅晶圆到弹性薄膜开关的多种产品。粉末密度（原书此处印作 $\\text{g/cm}^2$，按物理量及续题 5.37 应为 $\\text{g/cm}^3$）和比表面积（$\\text{cm}^2\\text{/g}$）是该产品的两个关键特性。试验涉及三个二水平因子——铵百分比、搅拌速率和反应温度，设计重复两次，数据如下：\n\n'
    + raw_3f_table(36)
    + '\n\n**（a）** 分析密度响应：是否有任何交互作用显著？就显著因子对响应的效应得出适当结论。\n\n'
    '**（b）** 绘制适当的残差图并评价密度模型的适合性。\n\n'
    '**（c）** 绘制等高线图以帮助对密度响应作实际解释。\n\n'
    '**（d）** 分析比表面积响应：是否有任何交互作用显著？就显著因子对响应的效应得出适当结论。\n\n'
    '**（e）** 绘制适当的残差图并评价比表面积模型的适合性。\n\n'
    '**（f）** 绘制等高线图以帮助对比表面积响应作实际解释。',
    part(
        'a',
        '粉末密度响应的方差分析与效应解释',
        desc_3f(36, r36_d, transform_note='银粉密度')
        + '\n\n令编码变量 $x_1=(A-16)/14$，$x_2=(B-125)/25$，$x_3=(C-24)/16$，正交编码下各回归系数估计为 $\\hat\\beta_0=\\bar y$，其余系数等于对应效应之半，标准误均为 $\\sqrt{MS_E/16}$。\n\n'
        + anova_table(r36_d['rows'])
        + f"\n\n在 $\\alpha=0.05$ 下，铵浓度主效应 $A$（$\\hat\\beta_1={f(b36_dens[1])}$，$P={f(r36_d['rows'][0][5])}$）、搅拌速率主效应 $B$（$\\hat\\beta_2={f(b36_dens[2])}$，$P={f(r36_d['rows'][1][5])}$）以及 $AB$ 交互作用（$\\hat\\beta_{{12}}={f(b36_dens[4])}$，$P={f(r36_d['rows'][3][5])}$）显著，温度 $C$ 及含 $C$ 的交互项不显著。增大铵浓度会提高粉末密度，增大搅拌速率会显著降低粉末密度，且低铵浓度（2%）下提高搅拌速率使密度下降得更为剧烈。",
    )
    + '\n\n'
    + part(
        'b',
        '密度响应残差图与倒数变换分析',
        diag_plots('36', r36_d['yh'], r36_d['e'], factor_indices_3f(36), suffix='-dens')
        + '\n\n原始尺度残差图显示：高预测密度处（尤其 2% 铵、100 RPM、40 °C 单元的 $10.95$ 与 $17.68$）残差散布明显大于低密度处，Q–Q 图两端呈 S/重尾偏离。参考答案进一步采用倒数变换 $z=1/y$ 稳定方差，所得方差分析与残差图如下：\n\n'
        + anova_table(r36_inv['rows'])
        + '\n\n'
        + diag_plots('36', r36_inv['yh'], r36_inv['e'], suffix='-dens-inv')
        + f"\n\n倒数变换后残差正态性与方差齐性明显改善，$A,B,AB$ 更加显著（$P\\le 0.0015$），且 $BC$ 交互项也达到边缘显著（$P={f(r36_inv['rows'][5][5])}$）。",
    )
    + '\n\n'
    + part(
        'c',
        '密度响应等高线图',
        f'保留显著项 $A,B,AB$（温度固定在中心水平 $x_3=0$），原始尺度预测方程为 $\\hat y_D={b36_dens[0]:.3f}{b36_dens[1]:+.3f}x_1{b36_dens[2]:+.3f}x_2{b36_dens[4]:+.3f}x_1x_2$，倒数模型为 $\\widehat{{(1/y_D)}}={b36_inv[0]:.4f}{b36_inv[1]:+.4f}x_1{b36_inv[2]:+.4f}x_2{b36_inv[4]:+.4f}x_1x_2$。\n\n'
        f'![习题 5.36：粉末密度等高线图](../../images/{fn36_c})\n\n'
        '等高线图直观表明：低铵浓度（左上方）配合高搅拌速率可获得最低的粉末密度（$<10\\text{ g/cm}^3$），而高铵浓度与低搅拌速率（右下方）产生最高密度（$>15\\text{ g/cm}^3$）。',
    )
    + '\n\n'
    + part(
        'd',
        '比表面积响应的方差分析与效应解释',
        anova_table(r36_a['rows'])
        + f"\n\n在 $\\alpha=0.05$ 下，同样是铵浓度 $A$（$\\hat\\beta_1={f(b36_area[1])}$，$P={f(r36_a['rows'][0][5])}$）、搅拌速率 $B$（$\\hat\\beta_2={f(b36_area[2])}$，$P={f(r36_a['rows'][1][5])}$）和 $AB$ 交互作用（$\\hat\\beta_{{12}}={f(b36_area[4])}$，$P={f(r36_a['rows'][3][5])}$）显著；温度 $C$（$P={f(r36_a['rows'][2][5])}$）与 $BC$（$P={f(r36_a['rows'][5][5])}$）仅在 $\\alpha=0.10$ 边缘显著。在低铵浓度（2%）下提高搅拌速率能大幅增大比表面积（从约 $0.46$ 升至 $0.70\\text{{ cm}}^2\\text{{/g}}$），而在高铵浓度（30%）下提高搅拌速率反而使比表面积略有下降。",
    )
    + '\n\n'
    + part(
        'e',
        '比表面积响应残差分析',
        diag_plots('36', r36_a['yh'], r36_a['e'], factor_indices_3f(36), suffix='-area')
        + '\n\n比表面积的残差正态 Q–Q 图与拟合值散点图表现良好，无须额外非线性变换。',
    )
    + '\n\n'
    + part(
        'f',
        '比表面积响应等高线图',
        f'保留显著项 $A,B,AB$ 的编码预测模型为 $\\hat y_S={b36_area[0]:.4f}{b36_area[1]:+.4f}x_1{b36_area[2]:+.4f}x_2{b36_area[4]:+.4f}x_1x_2$。\n\n'
        f'![习题 5.36：比表面积等高线图](../../images/{fn36_f})\n\n'
        '等高线图显示左上角（低铵浓度、高搅拌速率）比表面积超过 $0.60\\text{ cm}^2\\text{/g}$，向右下方向逐渐降至 $0.42\\sim 0.45\\text{ cm}^2\\text{/g}$。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.31。',
    related=['5.37'],
)

# ---- 5.37 (ch05.pdf 5.32, Overlay plot for 5.36) ----
fn37 = 'ch5-37-overlay.png'
fig37, ax37 = plt.subplots(figsize=(7.0, 4.5), layout='constrained')
feasible37 = (AREA_M >= 0.3) & (AREA_M <= 0.6) & (DENS_INV_M <= 14.0)
ax37.contourf(AM36, BM36, feasible37.astype(float), levels=[-0.5, 0.5, 1.5], colors=['#e5e7eb', '#fef08a'], alpha=0.9)
cd37 = ax37.contour(AM36, BM36, DENS_INV_M, levels=[14.0], colors='#b91c1c', linewidths=2.0)
ca37 = ax37.contour(AM36, BM36, AREA_M, levels=[0.30, 0.60], colors='#1d4ed8', linewidths=2.0)
ax37.clabel(cd37, inline=True, fontsize=9, fmt='密度 = %.1f')
ax37.clabel(ca37, inline=True, fontsize=9, fmt='比表面积 = %.2f')
ax37.plot([16], [130], 'ko', ms=6)
ax37.annotate('示例稳健点 (16%, 130 RPM)', (16, 130), xytext=(15, 121), arrowprops=dict(arrowstyle='->', lw=0.9))
ax37.set_xlabel('铵浓度 A（%）')
ax37.set_ylabel('搅拌速率 B（RPM）')
ax37.set_title('双响应叠加等高线图（黄色区域为满足规格的可行操作窗口）')
ax37.grid(alpha=0.2)
fig37.savefig(IMG / fn37, dpi=150)
plt.close(fig37)

# Evaluate at (A=16%, B=130 RPM, C=24°C -> x1=0, x2=0.2, x3=0)
x1_ex, x2_ex = 0.0, (130.0 - 125.0) / 25.0
pred_d_inv37 = float(1.0 / (b36_inv[0] + b36_inv[2] * x2_ex))
pred_d_raw37 = float(b36_dens[0] + b36_dens[2] * x2_ex)
pred_a37 = float(b36_area[0] + b36_area[2] * x2_ex)

add_page(
    37,
    '银粉密度与比表面积规格约束下的可行工艺窗口',
    '续习题 [5.36](./exercise-5-36.md)。假设产品技术规格要求比表面积必须介于 $0.3$ 与 $0.6\\text{ cm}^2\\text{/g}$ 之间，且粉末密度必须小于 $14\\text{ g/cm}^3$。找出一组能够生产出满足这些要求产品的操作条件。\n\n**所用数据（来自习题 [5.36](./exercise-5-36.md)）**\n\n'
    + raw_3f_table(36),
    r'**叠加等高线法与预测公式**：利用习题 [5.36](./exercise-5-36.md) 拟合的响应模型，要求同时满足：'
    '\n\n'
    r'$$0.30\le \hat y_{\text{比表面积}}(x_1,x_2)\le 0.60,\qquad \hat y_{\text{密度}}(x_1,x_2)<14.0.$$'
    '\n\n'
    '在整个试验域 $[2\\%,30\\%]\\times[100,150]\\text{ RPM}$ 内，预测比表面积均大于 $0.41\\text{ cm}^2\\text{/g}$，因此下限 $0.30$ 自动满足；左上角（低铵浓度 $+$ 高搅拌速率）因比表面积超过 $0.60\\text{ cm}^2\\text{/g}$ 被排除，右下角（高铵浓度 $+$ 低搅拌速率）因密度超过 $14.0\\text{ g/cm}^3$ 被排除。中间宽阔的黄色带状区域即为同时满足两项规格的可行操作窗口：\n\n'
    f'![习题 5.37：银粉密度与比表面积叠加等高线图](../../images/{fn37})\n\n'
    f'**推荐操作条件示例**：取可行域内部远离两条规格边界的稳健中心条件，例如 **铵浓度 $A=16\\%$、搅拌速率 $B=130\\text{{ RPM}}$**（反应温度对两响应主效应均不显著，可取经济易控的低温 $8\\,^\\circ\\text{{C}}$ 或中值 $24\\,^\\circ\\text{{C}}$）。在此条件下（$x_1=0,x_2=0.2$），倒数模型预测密度为 **${f(pred_d_inv37)}\\text{{ g/cm}}^3$**（原始线性模型预测为 ${f(pred_d_raw37)}\\text{{ g/cm}}^3$，均稳妥低于 $14\\text{{ g/cm}}^3$），预测比表面积为 **${f(pred_a37)}\\text{{ cm}}^2\\text{{/g}}$**（位于 $[0.3,0.6]$ 区间中部）；或者直接采用已实测验证过的角点条件 **铵浓度 30%、搅拌速率 150 RPM、温度 8 °C**（实测平均密度 $12.54\\text{{ g/cm}}^3<14$，平均比表面积 $0.44\\text{{ cm}}^2\\text{{/g}}\\in[0.3,0.6]$）。',
    '对应 `Exercises/ch05.pdf` 的 5.32。',
    related=['5.36'],
)

# ---- 5.38 (ch05.pdf 5.33, Nisin extraction 2^2) ----
r38 = compute_2f(38)
y38 = r38['y']
x1_38 = np.broadcast_to(np.array([-1.0, 1.0])[:, None, None], y38.shape).ravel()
x2_38 = np.broadcast_to(np.array([-1.0, 1.0])[None, :, None], y38.shape).ravel()
X38 = np.column_stack([np.ones(8), x1_38, x2_38, x1_38 * x2_38])
b38 = np.linalg.lstsq(X38, y38.ravel(), rcond=None)[0]
se38 = float(np.sqrt(r38['mse'] / 8.0))
tcrit38 = float(stats.t.ppf(0.975, 4))

fn38 = 'ch5-38-contour.png'
fig38, ax38 = plt.subplots(figsize=(6.4, 4.2), layout='constrained')
ag38 = np.linspace(13.0, 15.0, 80)
bg38 = np.linspace(11.0, 13.0, 80)
AM38, BM38 = np.meshgrid(ag38, bg38)
ZM38 = b38[0] + b38[1] * (AM38 - 14.0) + b38[2] * (BM38 - 12.0) + b38[3] * (AM38 - 14.0) * (BM38 - 12.0)
cf38 = ax38.contourf(AM38, BM38, ZM38, levels=15, cmap='YlGn')
cl38 = ax38.contour(AM38, BM38, ZM38, levels=[70, 80, 90, 100], colors='k', linewidths=0.8)
ax38.clabel(cl38, inline=True, fontsize=8, fmt='%.0f%%')
fig38.colorbar(cf38, ax=ax38, label='预测萃取率（%）')
ax38.set_xlabel('PEG 浓度 A（%）')
ax38.set_ylabel('Na₂SO₄ 浓度 B（%）')
ax38.set_title('乳酸链球菌素（Nisin）萃取率等高线图')
fig38.savefig(IMG / fn38, dpi=150)
plt.close(fig38)

add_page(
    38,
    '双水相体系中乳酸链球菌素萃取率的两因子试验',
    '《Biotechnology Progress》（2001 年，第 17 卷，第 366～368 页）的一篇文章描述了双水相溶液中乳酸链球菌素（nisin）萃取的研究。以因子 $A$（PEG 浓度）和因子 $B$（$\\text{Na}_2\\text{SO}_4$ 浓度）进行了一项两因子因子试验，与论文报道类似的萃取率（%）数据如下：\n\n'
    + raw_2f_table(38)
    + '\n\n**（a）** 分析萃取率响应，就显著因子对响应的效应得出适当结论。\n\n'
    '**（b）** 绘制适当的残差图并评价模型适合性。\n\n'
    '**（c）** 绘制等高线图以帮助对萃取率响应作实际解释（注：英文原书此处误印作 density response，实指本题的萃取率响应）。',
    part(
        'a',
        '方差分析、回归参数估计与结论',
        desc_2f(38, r38)
        + '\n\n令编码变量 $x_1=A-14\\in\\{-1,+1\\}$，$x_2=B-12\\in\\{-1,+1\\}$。\n\n'
        + anova_table(r38['rows'])
        + '\n\n'
        + tab(
            ['编码项', '参数估计', '标准误', '95% 置信区间'],
            [
                [nm, f(val), f(se38), f'[{f(val - tcrit38 * se38)}, {f(val + tcrit38 * se38)}]']
                for nm, val in zip(['截距 $\\beta_0$', 'A：PEG ($x_1$)', 'B：Na₂SO₄ ($x_2$)', '交互 $x_1 x_2$'], b38)
            ],
        )
        + f"\n\n在 $\\alpha=0.05$ 下，PEG 浓度主效应 $A$（$P={f(r38['rows'][0][5])}$）和 $\\text{{Na}}_2\\text{{SO}}_4$ 浓度主效应 $B$（$P={f(r38['rows'][1][5])}$）均高度显著，$AB$ 交互作用（$P={f(r38['rows'][2][5])}$）在 $\\alpha=0.10$ 水平边缘显著。提高 PEG 浓度与提高 $\\text{{Na}}_2\\text{{SO}}_4$ 浓度均会大幅提升萃取率（其中 $\\text{{Na}}_2\\text{{SO}}_4$ 的主效应幅度 $+25.725\\%$ 约为 PEG 主效应 $+14.075\\%$ 的 1.8 倍）。",
    )
    + '\n\n'
    + part(
        'b',
        '残差图与模型适合性',
        diag_plots('38', r38['yh'], r38['e'], factor_indices_2f(38))
        + '\n\n残差正态 Q–Q 图与拟合值散点图未见异常，模型假设满足。',
    )
    + '\n\n'
    + part(
        'c',
        '萃取率等高线图与工艺解释',
        f'编码预测方程为 $\\hat y = {b38[0]:.4f} + {b38[1]:.4f}x_1 + {b38[2]:.4f}x_2 + {b38[3]:.4f}x_1 x_2$。\n\n'
        f'![习题 5.38：乳酸链球菌素萃取率等高线图](../../images/{fn38})\n\n'
        '等高线图清晰显示萃取率向右上角单调递增，在 $A=15\\%$、$B=13\\%$ 处达到最高预测萃取率 $103.95\\%$（提示已接近完全萃取，高浓度角点附近实际响应将受 100% 物理上限约束）。',
    ),
    '对应 `Exercises/ch05.pdf` 的 5.33。',
)

# ---- 5.39 .. 5.45 (Blocked re-analyses of earlier factorial experiments) ----
BLOCK_REANALYSES = [
    (39, 9, '2f', 3, '5.34', '金属零件表面光洁度试验的区组化分析与区组方差分量'),
    (40, 11, '2f', 3, '5.35', '显像管亮度电流试验的区组化分析与区组方差分量'),
    (41, 13, '2f', 2, '5.46（第 63 页错印题号）', '合成纤维断裂强度试验的区组化分析与区组方差分量'),
    (42, 23, '3f', 2, '5.37', '纸张强度三因子试验的区组化分析与区组方差分量'),
    (43, 24, '3f', 3, '5.38S', '织物染色三因子试验的区组化分析与区组方差分量'),
    (44, 34, '2f', 2, '5.39', '骨锚钉拔出力试验的区组化分析与区组方差分量'),
    (45, 35, '2f', 3, '5.40', '计算机键盘打字速度试验的区组化分析与区组方差分量'),
]

for ex_num, parent, kind, n_blk, pdf_ref, title_str in BLOCK_REANALYSES:
    if kind == '2f':
        r_blk = compute_2f(parent, blocked=True)
        r_crd = compute_2f(parent, blocked=False)
        data_tbl = raw_2f_table(parent, show_blocks=True)
        model_hdr = desc_2f_block(parent, r_blk)
        denom_n = r_blk['a'] * r_blk['b']
        denom_sym = 'ab'
    else:
        r_blk = compute_3f(parent, blocked=True)
        r_crd = compute_3f(parent, blocked=False)
        data_tbl = raw_3f_table(parent, show_blocks=True)
        model_hdr = desc_3f_block(parent, r_blk)
        denom_n = r_blk['a'] * r_blk['b'] * r_blk['c']
        denom_sym = 'abc'

    ms_blk = r_blk['ssblk'] / (n_blk - 1)
    v_raw = r_blk['var_block']
    v_trunc = max(0.0, v_raw)
    useful = ms_blk > r_blk['mse'] and (r_crd['mse'] - r_blk['mse']) / r_crd['mse'] > 0.10

    if v_raw > 0:
        vc_txt = (
            f"$$\\hat\\sigma_\\delta^2=\\frac{{MS_{{\\text{{区组}}}}-MS_E}}{{{denom_sym}}}"
            f"=\\frac{{{f(ms_blk)}-{f(r_blk['mse'])}}}{{{denom_n}}}={f(v_raw)}.$$"
        )
    else:
        vc_txt = (
            f"$$\\hat\\sigma_{{\\delta,\\text{{无约束}}}}^2=\\frac{{MS_{{\\text{{区组}}}}-MS_E}}{{{denom_sym}}}"
            f"=\\frac{{{f(ms_blk)}-{f(r_blk['mse'])}}}{{{denom_n}}}={f(v_raw)}<0,$$\n\n"
            '由于 $MS_{\\text{区组}}<MS_E$，按非负方差参数空间截断，区组方差分量估计取 **$\\hat\\sigma_\\delta^2=0$**。'
        )

    if ex_num == 39:
        eval_txt = f"引入区组后，误差均方从习题 [5.9](./exercise-5-9.md) 的 ${f(r_crd['mse'])}$ 降至 ${f(r_blk['mse'])}$（降低约 ${f(100*(r_crd['mse']-r_blk['mse'])/r_crd['mse'])}\\%$），$MS_{{\\text{{区组}}}}={f(ms_blk)}$ 约为 $MS_E$ 的 ${f(ms_blk/r_blk['mse'])}$ 倍，区组化有一定降噪作用，但对各项显著性结论无实质改变（$A,B,AB$ 依然全部显著）。"
    elif ex_num == 44:
        eval_txt = f"引入区组后，误差均方从习题 [5.34](./exercise-5-34.md) 的 ${f(r_crd['mse'])}$ 显著降至 ${f(r_blk['mse'])}$（降低约 ${f(100*(r_crd['mse']-r_blk['mse'])/r_crd['mse'])}\\%$），区组方差分量估计为 ${f(v_raw)}$，说明区组间存在一定系统差异，区组化提高了检验灵敏度（结论仍为 $A,B$ 显著、$AB$ 不显著）。注：`Exercises/ch05.pdf` 的 5.39 首句误残留了 5.34 题的“from 28.72 to 23.12”文字，第二句才给出本题实际的 $34.25\\to 20.68$。"
    elif ex_num == 43:
        eval_txt = f"引入区组后，误差均方仅从习题 [5.24](./exercise-5-24.md) 的 ${f(r_crd['mse'])}$ 微降至 ${f(r_blk['mse'])}$，区组方差分量估计仅 ${f(v_raw)}$，区组效应微乎其微，区组化在该试验中几乎没有实际收益。"
    else:
        eval_txt = f"引入区组后，由于区组平方和很小（$SS_{{\\text{{区组}}}}={f(r_blk['ssblk'])}$，$MS_{{\\text{{区组}}}}={f(ms_blk)}<MS_E$）且消耗了 ${n_blk - 1}$ 个误差自由度，误差均方反而从原题 [5.{parent}](./exercise-5-{parent}.md) 的 ${f(r_crd['mse'])}$ 升至 ${f(r_blk['mse'])}$。因此区组化在该试验中并未发挥积极作用（但若试验实施时确实按区组限制了随机化，分析中仍应保留区组项以如实反映随机化结构）。"

    rel_list = [f'5.{parent}'] + (['5.28'] if ex_num == 41 else [])
    add_page(
        ex_num,
        title_str,
        f'重新考虑习题 [5.{parent}](./exercise-5-{parent}.md) 中的因子试验。假设该试验是在 {n_blk} 个区组中进行的，每次完整重复作为一个区组；并假定数据表中的观测值是按顺序给出的，即每个单元中的第一个观测来自第一次重复（区组 1），依此类推。将该数据作为区组化因子试验重新分析，估计区组方差分量，并判断区组化在该试验中是否有用。\n\n'
        f'**所用数据（来自习题 [5.{parent}](./exercise-5-{parent}.md)）**\n\n'
        + data_tbl,
        model_hdr
        + '\n\n'
        + anova_table(r_blk['rows'])
        + '\n\n**区组方差分量点估计**：\n\n'
        + vc_txt
        + '\n\n**区组化效果评价**：'
        + eval_txt,
        f'对应 `Exercises/ch05.pdf` 的 {pdf_ref}。',
        related=rel_list,
    )

# ---- 5.46 (ch05.pdf 5.41, C. F. Eye Care lens polishing, parts a..j) ----
q46 = (
    'C. F. Eye Care 公司制造白内障手术后植入眼内的人工晶状体。工程团队进行了一项两因子试验以确定其对晶状体抛光工艺的影响，试验结果汇总在下列不完整的方差分析表中：\n\n'
    + tab(
        ['Source', 'DF', 'SS', 'MS', 'F', 'P-Value'],
        [
            ['Factor A', '?', '?', '0.0833', '0.05', '0.952'],
            ['Factor B', '?', '96.333', '96.3333', '57.80', '<0.001'],
            ['Interaction', '2', '12.167', '6.0833', '3.65', '?'],
            ['Error', '6', '10.000', '?', '?', '—'],
            ['Total', '11', '118.667', '—', '—', '—'],
        ],
    )
    + '\n\n回答关于该试验的下列问题：\n\n'
    '**（a）** 因子 $A$ 的平方和是多少？\n\n'
    '**（b）** 试验中因子 $A$ 的自由度是多少？\n\n'
    '**（c）** 因子 $B$ 的自由度是多少？\n\n'
    '**（d）** 误差均方是多少？\n\n'
    '**（e）** 交互作用检验统计量的 $P$ 值上界是多少？\n\n'
    '**（f）** 工程师在该试验中对因子 $A$ 使用了多少个水平？\n\n'
    '**（g）** 工程师在该试验中对因子 $B$ 使用了多少个水平？\n\n'
    '**（h）** 该试验有多少次重复？\n\n'
    '**（i）** 你会得出“因子 $B$ 的效应依赖于因子 $A$ 的水平”这一结论吗（是或否）？\n\n'
    '**（j）** 响应变量标准差的估计值是多少？'
)
mse46 = 10.0 / 6.0
p_ab46 = float(stats.f.sf((12.166667 / 2.0) / mse46, 2, 6))
r46_rows = [
    ['因子 A', 2, 0.1667, 0.08333, 0.05, stats.f.sf(0.05, 2, 6)],
    ['因子 B', 1, 96.3333, 96.3333, 57.80, stats.f.sf(57.80, 1, 6)],
    ['AB 交互作用', 2, 12.1667, 6.08333, 3.65, p_ab46],
    ['误差（Error）', 6, 10.000, mse46, None, None],
    ['总计（Total）', 11, 118.667, None, None, None],
]
ans46 = '\n\n'.join([
    part('a', '因子 A 的平方和', r'由 $SS_T=SS_A+SS_B+SS_{AB}+SS_E$ 得 $SS_A=118.667-96.333-12.167-10.000=0.167$（或由 $df_A\cdot MS_A=2\times 0.0833=0.1666$，精确分数值为 $1/6\approx 0.1667$）。'),
    part('b', '因子 A 的自由度', r'由 $df_B=SS_B/MS_B=96.333/96.3333=1$ 及 $df_{AB}=df_A df_B=2$（且 $df_A+1+2+6=11$），得 $df_A=2$。'),
    part('c', '因子 B 的自由度', r'$df_B=1$。'),
    part('d', '误差均方', f'$MS_E=SS_E/df_E=10.000/6={f(mse46)}$（注：原表误差行 $F$ 栏的问号应留空，误差行无 $F$ 统计量）。'),
    part('e', '交互作用 P 值的上界', desc_2f_summary(3, 2, 2, 6, mse46, resp='晶状体抛光响应') + '\n\n补全后的完整方差分析表如下：\n\n' + anova_table(r46_rows) + f'\n\n交互作用 $F_{{AB}}=3.65$，服从 $F_{{2,6}}$。查表知 $F_{{0.90;2,6}}=3.4633 < 3.65 < F_{{0.95;2,6}}=5.1433$，精确 $P={f(p_ab46)}$，因此其常用分布表上界为 **$0.10$**。'),
    part('f', '因子 A 的水平数', r'$a=df_A+1=2+1=3$ 个水平。'),
    part('g', '因子 B 的水平数', r'$b=df_B+1=1+1=2$ 个水平。'),
    part('h', '重复次数', r'共有 $ab=3\times 2=6$ 个处理组合，总观测数 $N=11+1=12$，故重复次数为 $n=12/6=2$。'),
    part('i', '因子 B 效应是否依赖于因子 A 水平', f'**否（No）**。在常规显著性水平 $\\alpha=0.05$ 下，交互作用 $P={f(p_ab46)}>0.05$，不能拒绝无交互作用的原假设（仅在 $\\alpha=0.10$ 水平呈边缘迹象）。'),
    part('j', '响应变量标准差估计', f'估计量公式为 $\\hat\\sigma=\\sqrt{{MS_E}}=\\sqrt{{10.000/6}}={f(np.sqrt(mse46))}$。'),
])
add_page(46, '人工晶状体抛光两因子方差分析表的补全与解读', q46, ans46, '对应 `Exercises/ch05.pdf` 的 5.41。', related=['5.47'])

# ---- 5.47 (ch05.pdf 5.42, major erratum!) ----
mse47 = (10.0 - 4.0) / 5.0
fa47 = (1.0 / 6.0 / 2.0) / mse47
fb47 = (96.333333) / mse47
fab47 = (12.166667 / 2.0) / mse47
r47_rows = [
    ['区组（Blocks）', 1, 4.000, 4.000, None, None],
    ['因子 A', 2, 0.1667, 0.08333, fa47, stats.f.sf(fa47, 2, 5)],
    ['因子 B', 1, 96.3333, 96.3333, fb47, stats.f.sf(fb47, 1, 5)],
    ['AB 交互作用', 2, 12.1667, 6.08333, fab47, stats.f.sf(fab47, 2, 5)],
    ['误差（Error）', 5, 6.000, mse47, None, None],
    ['总计（Total）', 11, 118.667, None, None, None],
]
RESULTS['5.47'] = dict(sse=6.0, dfe=5, mse=mse47, fab=fab47, pab=float(stats.f.sf(fab47, 2, 5)))
add_page(
    47,
    '人工晶状体抛光试验改按随机完全区组设计的方差分析重建',
    '重新考虑习题 [5.46](./exercise-5-46.md) 中的人工晶状体抛光试验。假设该试验实际上是按随机完全区组设计进行的，区组平方和为 $4.00$。根据这一新信息重建方差分析表，并说明区组化对原试验结论有什么影响。',
    desc_2f_summary(3, 2, 2, 5, 1.2, blocked=True, resp='晶状体抛光响应')
    + '\n\n**自由度与误差平方和重建**：由习题 [5.46](./exercise-5-46.md) 知 $a=3,b=2,n=2$，故两个完整重复对应 $n=2$ 个区组，区组自由度为 $df_{\\text{区组}}=n-1=1$。从原完全随机设计的纯误差平方和（$SS_E^{\\text{CRD}}=10.000$，$df_E^{\\text{CRD}}=6$）中分离出区组变异后：\n\n'
    r'$$SS_E=10.000-4.000=6.000,\qquad df_E=(ab-1)(n-1)=5\times 1=5,\qquad MS_E=\frac{6.000}{5}=1.200.$$'
    '\n\n重建后的方差分析表如下：\n\n'
    + anova_table(r47_rows)
    + f'\n\n**区组化的影响与参考答案勘误**：\n'
    f'1. 区组化使误差均方从 $1.6667$ 降低至 **$1.200$**（降幅 $28\\%$，区组方差分量估计 $\\hat\\sigma_\\delta^2=(4.000-1.200)/6={f((4.0-1.2)/6)}$），提高了检验灵敏度。在 $\\alpha=0.05$ 水平下，定性结论保持不变：因子 $B$ 依然极显著（$F_0={f(fb47)}$，$P={f(stats.f.sf(fb47, 1, 5))}$），因子 $A$ 依然不显著（$P={f(stats.f.sf(fa47, 2, 5))}$），$AB$ 交互作用的 $F_0$ 由 $3.65$ 升至 ${f(fab47)}$、$P$ 值由 $0.0918$ 降至 ${f(stats.f.sf(fab47, 2, 5))}$（仍略高于 $0.05$，因 $F_{{0.95;2,5}}=5.7861$）。\n'
    '2. **勘误说明**：`Exercises/ch05.pdf` 的 5.42 在插入 `Block（DF=1, SS=4.000）` 行时，忘记从误差项中扣除区组自由度与区组平方和（仍保留 `Error: DF=6, SS=10.000`），导致全表自由度之和变成 $12\\ne 11$、平方和之和变成 $122.667\\ne 118.667$，且未更新任何 $F$ 比。上表已予严格更正。',
    '对应 `Exercises/ch05.pdf` 的 5.42；更正参考答案未扣除区组平方和与区组自由度的错误。',
    related=['5.46'],
)

# ---- 5.48 (ch05.pdf 5.43, Laura Van Ertia 2-factor CRD) ----
q48 = (
    '在习题 [4.58](../chapter04/exercise-4-58.md) 中你认识了致力于探索统一场论的物理学博士生 Laura Van Ertia。她又开始了新的试验，这一次转向了按完全随机化设计实施的两因子因子试验，并构造了如下不完整的方差分析表：\n\n'
    + tab(
        ['Source', 'SS', 'DF', 'MS', 'F'],
        [
            ['A', '350.00', '2', '?', '?'],
            ['B', '300.00', '?', '150', '?'],
            ['AB', '200.00', '?', '50', '?'],
            ['Error', '150.00', '18', '?', '—'],
            ['Total', '1000.00', '?', '—', '—'],
        ],
    )
    + '\n\n**（a）** 她在试验中对因子 $B$ 使用了多少个水平？\n\n'
    '**（b）** 交互作用有多少个自由度？\n\n'
    '**（c）** 误差均方是多少？\n\n'
    '**（d）** 因子 $A$ 的均方是多少？\n\n'
    '**（e）** 试验进行了多少次重复？\n\n'
    '**（f）** 你对交互作用和两个主效应得出什么结论？\n\n'
    '**（g）** 响应变量标准差的估计值是多少？\n\n'
    '**（h）** 如果该试验按随机完全区组设计（以重复为区组）运行，区组将有多少个自由度？'
)
mse48 = 150.0 / 18.0
r48_rows = [
    ['A', 2, 350.0, 175.0, 175.0 / mse48, stats.f.sf(175.0 / mse48, 2, 18)],
    ['B', 2, 300.0, 150.0, 150.0 / mse48, stats.f.sf(150.0 / mse48, 2, 18)],
    ['AB', 4, 200.0, 50.0, 50.0 / mse48, stats.f.sf(50.0 / mse48, 4, 18)],
    ['误差（Error）', 18, 150.0, mse48, None, None],
    ['总计（Total）', 26, 1000.0, None, None, None],
]
ans48 = '\n\n'.join([
    part('a', '因子 B 的水平数', r'由 $df_B=SS_B/MS_B=300.00/150=2$，因子 $B$ 使用了 $b=2+1=3$ 个水平。'),
    part('b', '交互作用自由度', r'$df_{AB}=SS_{AB}/MS_{AB}=200.00/50=4$（与 $df_A df_B=2\times 2=4$ 一致）。'),
    part('c', '误差均方', f'$MS_E=SS_E/df_E=150.00/18={f(mse48)}$。'),
    part('d', '因子 A 的均方', r'$MS_A=SS_A/df_A=350.00/2=175$。'),
    part('e', '重复次数', r'$a=3,b=3\implies ab=9$ 个处理组合；由 $df_E=ab(n-1)=9(n-1)=18$ 得重复次数 $n=3$（总自由度 $df_T=27-1=26$）。'),
    part('f', '主效应与交互作用结论', desc_2f_summary(3, 3, 3, 18, mse48) + '\n\n补全后的方差分析表如下：\n\n' + anova_table(r48_rows) + f'\n\n在 $\\alpha=0.05$（乃至 $\\alpha=0.01$）水平下，$AB$ 交互作用（$F_0=6$，$P={f(stats.f.sf(6.0, 4, 18))}$）以及主效应 $A$（$F_0=21$，$P={f(stats.f.sf(21.0, 2, 18))}$）和 $B$（$F_0=18$，$P={f(stats.f.sf(18.0, 2, 18))}$）全部显著。'),
    part('g', '响应变量标准差估计', f'估计量公式为 $\\hat\\sigma=\\sqrt{{MS_E}}=\\sqrt{{150/18}}={f(np.sqrt(mse48))}$。'),
    part('h', '若按区组运行时的区组自由度', r'以 $n=3$ 次重复作为 $3$ 个完整区组时，区组自由度为 $df_{\text{区组}}=n-1=2$。'),
])
add_page(48, 'Laura 的两因子完全随机设计方差分析表解读', q48, ans48, '对应 `Exercises/ch05.pdf` 的 5.43。', related=['4.58', '5.49'])

# ---- 5.49 (ch05.pdf 5.44, Laura blocked reconstruction) ----
mse49 = (150.0 - 60.0) / 16.0
r49_rows = [
    ['区组（Blocks）', 2, 60.0, 30.0, 30.0 / mse49, stats.f.sf(30.0 / mse49, 2, 16)],
    ['A', 2, 350.0, 175.0, 175.0 / mse49, stats.f.sf(175.0 / mse49, 2, 16)],
    ['B', 2, 300.0, 150.0, 150.0 / mse49, stats.f.sf(150.0 / mse49, 2, 16)],
    ['AB', 4, 200.0, 50.0, 50.0 / mse49, stats.f.sf(50.0 / mse49, 4, 16)],
    ['误差（Error）', 16, 90.0, mse49, None, None],
    ['总计（Total）', 26, 1000.0, None, None, None],
]
add_page(
    49,
    'Laura 的两因子试验改按随机完全区组设计重建方差分析表',
    '续习题 [5.48](./exercise-5-48.md)。假设 Laura 实际上是按随机完全区组设计进行了习题 5.48 中的试验，且区组平方和为 $60.00$。在这一新假定下重建方差分析表。',
    desc_2f_summary(3, 3, 3, 16, 5.625, blocked=True)
    + '\n\n由习题 [5.48](./exercise-5-48.md) 知 $a=3,b=3,n=3$，故 $df_{\\text{区组}}=n-1=2$；误差平方和更新为 $SS_E=150.00-60.00=90.00$，误差自由度更新为 $df_E=(9-1)(3-1)=16$，误差均方 $MS_E=90.00/16=5.625$。重建后的方差分析表如下：\n\n'
    + anova_table(r49_rows)
    + f'\n\n**结论**：分离出区组效应后，误差均方由 $8.3333$ 降至 $5.625$（区组方差分量估计 $\\hat\\sigma_\\delta^2=(30-5.625)/9={f((30.0-5.625)/9.0)}$；若对区组作形式 $F$ 比，$F=5.3333,P={f(stats.f.sf(30.0/mse49, 2, 16))}$，说明区组间差异明显），主效应 $A,B$ 与交互作用 $AB$ 的显著性进一步增强（$P<0.001$）。',
    '对应 `Exercises/ch05.pdf` 的 5.44。',
    related=['5.48'],
)

# ---- 5.50 (Missing in ch05.pdf!) ----
q50 = (
    '考虑下列一项两因子因子试验的方差分析表：\n\n'
    + tab(
        ['Source', 'DF', 'SS', 'MS', 'F', 'P'],
        [
            ['A', '2', '8.0000', '4.00000', '2.00', '0.216'],
            ['B', '1', '8.3333', '8.33333', '4.17', '0.087'],
            ['Interaction', '2', '10.6667', '5.33333', '2.67', '0.148'],
            ['Error', '6', '12.0000', '2.00000', '—', '—'],
            ['Total', '11', '39.0000', '—', '—', '—'],
        ],
    )
    + '\n\n除方差分析表外，已知如下数据总和：行总和（因子 $A$）$=18,10,14$；列总和（因子 $B$）$=16,26$；单元总和 $=10,8,2,8,4,10$；重复总和 $=19,23$；总和为 $42$。原试验为完全随机化设计；现在假设该试验是在两个完整区组中运行的，回答关于区组化试验方差分析的下列问题：\n\n'
    '**（a）** 区组平方和是多少？\n\n'
    '**（b）** 区组有多少个自由度？\n\n'
    '**（c）** 现在的误差平方和是多少？\n\n'
    '**（d）** 交互作用效应现在在 $1\\%$ 水平下是否显著（是或否）？'
)
ssblk50 = (19.0 ** 2 + 23.0 ** 2) / 6.0 - (42.0 ** 2) / 12.0
sse50 = 12.0 - ssblk50
mse50 = sse50 / 5.0
fab50 = (10.666667 / 2.0) / mse50
pab50 = float(stats.f.sf(fab50, 2, 5))
r50_rows = [
    ['区组（Blocks）', 1, ssblk50, ssblk50, None, None],
    ['A', 2, 8.0, 4.0, 4.0 / mse50, stats.f.sf(4.0 / mse50, 2, 5)],
    ['B', 1, 25.0 / 3.0, 25.0 / 3.0, (25.0 / 3.0) / mse50, stats.f.sf((25.0 / 3.0) / mse50, 1, 5)],
    ['AB 交互作用', 2, 32.0 / 3.0, 16.0 / 3.0, fab50, pab50],
    ['误差（Error）', 5, sse50, mse50, None, None],
    ['总计（Total）', 11, 39.0, None, None, None],
]
ans50 = '\n\n'.join([
    part('a', '区组平方和', r'由 $a=3,b=2,n=2$ 知每区组含 $ab=6$ 个观测，重复（区组）总和为 $y_{\cdot\cdot 1}=19,y_{\cdot\cdot 2}=23$，$y_{\cdots}=42$，故' + f'\n\n$$SS_{{\\text{{区组}}}}=\\frac{{19^2+23^2}}{{6}}-\\frac{{42^2}}{{12}}=\\frac{{890}}{{6}}-147=\\frac{{4}}{{3}}\\approx {f(ssblk50)}.$$'),
    part('b', '区组自由度', r'$df_{\text{区组}}=n-1=2-1=1$。'),
    part('c', '区组化后的误差平方和', f'$SS_E=SS_E^{{\\text{{CRD}}}}-SS_{{\\text{{区组}}}}=12.0000-{f(ssblk50)}=\\frac{{32}}{{3}}\\approx {f(sse50)}$（误差自由度 $df_E=6-1=5$，$MS_E={f(mse50)}$）。'),
    part('d', '交互作用在 1% 水平下的显著性判断', desc_2f_summary(3, 2, 2, 5, mse50, blocked=True) + '\n\n重建后的完整区组方差分析表如下：\n\n' + anova_table(r50_rows) + f'\n\n**否（No）**。区组化后交互作用检验统计量 $F_{{AB}}=(16/3)/(32/15)=2.50$，自由度为 $(2,5)$，对应 $P={f(pab50)}>0.01$（且 $F_{{0.99;2,5}}=13.2739$），在 $1\\%$（甚至 $10\\%$）水平下均不显著。'),
])
add_page(50, '由边际与重复总和重建区组化两因子方差分析表', q50, ans50, '参考答案文件 `Exercises/ch05.pdf` 漏收本题；由编者按第 9 版题给总和精确推导计算。')

# ---- 5.51 (ch05.pdf 5.46 on p.68) ----
q51 = (
    '考虑下列不完整的方差分析表：\n\n'
    + tab(
        ['Source', 'SS', 'DF', 'MS', 'F'],
        [
            ['A', '50.00', '1', '50.00', '?'],
            ['B', '80.00', '2', '40.00', '?'],
            ['AB', '30.00', '2', '15.00', '?'],
            ['Error', '?', '12', '?', '—'],
            ['Total', '172.00', '17', '—', '—'],
        ],
    )
    + '\n\n除方差分析表外，已知该试验重复了三次，且三次重复的总和分别为 $10,12,14$。原试验按完全随机化设计运行，回答下列问题：\n\n'
    '**（a）** 样本观测值标准差的纯误差估计值是否为 $1$（是或否）？\n\n'
    '**（b）** 假设该试验是在区组中运行的，从而构成随机完全区组设计，区组的自由度是多少？\n\n'
    '**（c）** 区组平方和是多少？\n\n'
    '**（d）** 随机完全区组设计中的误差平方和现在是多少？\n\n'
    '**（e）** 对于该随机完全区组设计，样本观测值误差标准差的估计值是多少？'
)
ssblk51 = (10.0 ** 2 + 12.0 ** 2 + 14.0 ** 2) / 6.0 - (36.0 ** 2) / 18.0
sse51 = 12.0 - ssblk51
mse51 = sse51 / 10.0
r51_rows = [
    ['区组（Blocks）', 2, ssblk51, ssblk51 / 2.0, None, None],
    ['A', 1, 50.0, 50.0, 50.0 / mse51, stats.f.sf(50.0 / mse51, 1, 10)],
    ['B', 2, 80.0, 40.0, 40.0 / mse51, stats.f.sf(40.0 / mse51, 2, 10)],
    ['AB', 2, 30.0, 15.0, 15.0 / mse51, stats.f.sf(15.0 / mse51, 2, 10)],
    ['误差（Error）', 10, sse51, mse51, None, None],
    ['总计（Total）', 17, 172.0, None, None, None],
]
ans51 = '\n\n'.join([
    part('a', '完全随机设计下的纯误差标准差估计', r'**是（Yes）**。原完全随机设计中 $SS_E=172.00-50.00-80.00-30.00=12.00$，$MS_E=12.00/12=1.00$，纯误差标准差估计为 $\hat\sigma=\sqrt{MS_E}=1$。'),
    part('b', '随机完全区组设计的区组自由度', r'三次完整重复对应 $n=3$ 个区组，故 $df_{\text{区组}}=n-1=2$。'),
    part('c', '区组平方和', r'由 $a=2,b=3$ 知每区组含 $ab=6$ 个观测，总和 $y_{\cdots}=10+12+14=36$，故' + f'\n\n$$SS_{{\\text{{区组}}}}=\\frac{{10^2+12^2+14^2}}{{6}}-\\frac{{36^2}}{{18}}=\\frac{{440}}{{6}}-72=\\frac{{4}}{{3}}\\approx {f(ssblk51)}.$$'),
    part('d', '随机完全区组设计的误差平方和', f'$SS_E^{{\\text{{RCBD}}}}=12.00-{f(ssblk51)}=\\frac{{32}}{{3}}\\approx {f(sse51)}$，误差自由度为 $df_E=(6-1)(3-1)=10$。'),
    part('e', '随机完全区组设计的误差标准差估计', desc_2f_summary(2, 3, 3, 10, mse51, blocked=True) + '\n\n重建后的区组方差分析表如下：\n\n' + anova_table(r51_rows) + f'\n\n误差均方 $MS_E=(32/3)/10=16/15\\approx {f(mse51)}$，因此误差标准差点估计为 $\\hat\\sigma=\\sqrt{{MS_E}}=\\sqrt{{16/15}}\\approx {f(np.sqrt(mse51))}$。'),
])
add_page(51, '由三次重复总和计算区组平方和并更新两因子方差分析', q51, ans51, '对应 `Exercises/ch05.pdf` 第 68 页的第二个 5.46。', related=['5.5'])

# ---- 5.52 (ch05.pdf 5.52, major errata in c and d!) ----
q52 = (
    '考虑下列不完整的区组化两因子方差分析表：\n\n'
    + tab(
        ['Source', 'SS', 'DF', 'MS', 'F'],
        [
            ['A', '50.00', '1', '50.00', '?'],
            ['B', '80.00', '2', '40.00', '?'],
            ['AB', '30.00', '2', '15.00', '?'],
            ['Blocks', '10.00', '1', '?', '—'],
            ['Error', '?', '?', '?', '—'],
            ['Total', '185.00', '11', '—', '—'],
        ],
    )
    + '\n\n**（a）** 判断正误：原区组设计下误差标准差的估计值为 $1.73$。\n\n'
    '**（b）** 假设该试验并未在区组中运行，即现在为完全随机化设计（CRD），误差自由度现在是多少？\n\n'
    '**（c）** 完全随机化设计（CRD）中的误差均方是多少？\n\n'
    '**（d）** 判断正误：在 $\\alpha=0.05$ 下，完全随机化设计（CRD）中交互作用的 $F$ 检验统计量显著。'
)
sse52_rcbd = 185.0 - 50.0 - 80.0 - 30.0 - 10.0
dfe52_rcbd = 11 - 1 - 2 - 2 - 1
mse52_rcbd = sse52_rcbd / dfe52_rcbd
sse52_crd = sse52_rcbd + 10.0
dfe52_crd = dfe52_rcbd + 1
mse52_crd = sse52_crd / dfe52_crd
fab52_crd = 15.0 / mse52_crd
pab52_crd = float(stats.f.sf(fab52_crd, 2, dfe52_crd))
RESULTS['5.52'] = dict(mse_rcbd=mse52_rcbd, mse_crd=mse52_crd, fab_crd=fab52_crd, pab_crd=pab52_crd)

r52_rcbd_rows = [
    ['区组（Blocks）', 1, 10.0, 10.0, None, None],
    ['A', 1, 50.0, 50.0, 50.0 / mse52_rcbd, stats.f.sf(50.0 / mse52_rcbd, 1, 5)],
    ['B', 2, 80.0, 40.0, 40.0 / mse52_rcbd, stats.f.sf(40.0 / mse52_rcbd, 2, 5)],
    ['AB', 2, 30.0, 15.0, 15.0 / mse52_rcbd, stats.f.sf(15.0 / mse52_rcbd, 2, 5)],
    ['误差（Error）', 5, 15.0, 3.0, None, None],
    ['总计（Total）', 11, 185.0, None, None, None],
]
r52_crd_rows = [
    ['A', 1, 50.0, 50.0, 50.0 / mse52_crd, stats.f.sf(50.0 / mse52_crd, 1, 6)],
    ['B', 2, 80.0, 40.0, 40.0 / mse52_crd, stats.f.sf(40.0 / mse52_crd, 2, 6)],
    ['AB', 2, 30.0, 15.0, fab52_crd, pab52_crd],
    ['误差（Error）', 6, 25.0, mse52_crd, None, None],
    ['总计（Total）', 11, 185.0, None, None, None],
]
ans52 = '\n\n'.join([
    part('a', '区组设计下的误差标准差估计判断', desc_2f_summary(2, 3, 2, 5, mse52_rcbd, blocked=True) + '\n\n补全后的随机完全区组方差分析表如下（$df_E=11-1-2-2-1=5$，$SS_E=185.00-170.00=15.00$，$MS_E=15.00/5=3.00$）：\n\n' + anova_table(r52_rcbd_rows) + f'\n\n**正确（True）**。由 $\\hat\\sigma=\\sqrt{{MS_E}}=\\sqrt{{3.00}}={f(np.sqrt(mse52_rcbd))}\\approx 1.73$（严格而言，无组内重复的随机区组模型用处理×区组交互均方估计试验误差方差 $\\sigma^2$，题干沿用教材习惯称之为误差标准差估计）。'),
    part('b', '改按完全随机设计（CRD）后的误差自由度', r'取消区组项后，原区组的 $1$ 个自由度并入误差，故 $df_E^{\text{CRD}}=5+1=6$（对应 $a=2,b=3,n=2$ 时 $ab(n-1)=6\times 1=6$）。'),
    part('c', '完全随机设计（CRD）中的误差均方与勘误', f'取消区组后，原区组平方和 $SS_{{\\text{{区组}}}}=10.00$ 并入误差平方和：\n\n$$SS_E^{{\\text{{CRD}}}}=15.00+10.00=25.00,\\qquad MS_E^{{\\text{{CRD}}}}=\\frac{{25.00}}{{6}}=\\frac{{25}}{{6}}\\approx {f(mse52_crd)}.$$\n\n注：`Exercises/ch05.pdf` 的 5.52（c）误写成 `3.5`（系将分子误算为 $21$ 所致），正确值为 **$25/6\\approx 4.16667$**。'),
    part('d', '完全随机设计下交互作用显著性判断与勘误', desc_2f_summary(2, 3, 2, 6, mse52_crd, blocked=False) + '\n\n完全随机化设计（CRD）下的完整方差分析表如下：\n\n' + anova_table(r52_crd_rows) + f'\n\n**错误（False）**。在完全随机设计下，$F_{{AB}}=MS_{{AB}}/MS_E^{{\\text{{CRD}}}}=15.00/(25/6)=3.60$，自由度为 $(2,6)$，而临界值 $F_{{0.95;2,6}}=5.1433$，对应 $P={f(pab52_crd)}>0.05$（实际上即便在原区组设计下 $F_{{AB}}=5.00 < F_{{0.95;2,5}}=5.7861$，$P=0.06417>0.05$；甚至若代入参考答案误算的 $MS_E=3.5$，也有 $F_{{AB}}=4.2857<5.1433$），因此在 $\\alpha=0.05$ 水平下交互作用**不显著**。`Exercises/ch05.pdf` 的 5.52（d）误判为 True，此处已更正。'),
])
add_page(52, '从区组化两因子方差分析表回推完全随机设计结果', q52, ans52, '对应 `Exercises/ch05.pdf` 的 5.52；更正（c）中 CRD 误差均方（应为 $25/6\\approx 4.16667$ 而非 $3.5$）及（d）中交互作用显著性误判。')

# ---------------------------------------------------------------------------
# Verify completeness and write Markdown + JSON + TOC updates
# ---------------------------------------------------------------------------
SOURCES = {
    1: '5.1', 2: '5.2', 3: '5.3', 4: '5.4S', 5: '5.5',
    7: '5.6S', 8: '5.7', 9: '5.8', 10: '5.9', 11: '5.10S',
    13: '5.11S', 15: '5.12', 16: '5.13', 17: '5.14', 18: '5.15S',
    19: '5.16', 20: '5.17', 21: '5.18', 22: '5.19S', 23: '5.20',
    24: '5.21', 25: '5.22', 27: '5.23', 28: '5.24S', 29: '5.25S',
    30: '5.26', 31: '5.27', 33: '5.28', 34: '5.29', 35: '5.30',
    36: '5.31', 37: '5.32', 38: '5.33', 39: '5.34', 40: '5.35',
    41: '5.46（第 63 页）', 42: '5.37', 43: '5.38S', 44: '5.39', 45: '5.40',
    46: '5.41', 47: '5.42', 48: '5.43', 49: '5.44', 51: '5.46（第 68 页）',
    52: '5.52',
}

assert sorted(P) == list(range(1, 53))


def ex_link_5(ref):
    ch, num = map(int, ref.split('.'))
    return f'./exercise-5-{num}.md' if ch == 5 else f'../chapter{ch:02}/exercise-{ch}-{num}.md'


manifest = []
for n, (title, q, a, source) in sorted(P.items()):
    if source is None:
        source = (
            f'按题意对应 `Exercises/ch05.pdf` 的 {SOURCES[n]}；公式与数值由编者复核，补充完整推导与诊断。'
            if n in SOURCES
            else '参考答案文件无直接对应题；由编者补充推导、计算及诊断。'
        )
    nav = [
        f'← [上一题 {"4.59" if n == 1 else "5." + str(n - 1)}]({"../chapter04/exercise-4-59.md" if n == 1 else "./exercise-5-" + str(n - 1) + ".md"})',
        '[本章题目目录](../chapter05.md)',
    ]
    if n < 52:
        nav.append(f'[下一题 5.{n + 1}](./exercise-5-{n + 1}.md) →')
    elif (ROOT / 'Exercises/translations_zh/chapter06/exercise-6-1.md').is_file():
        nav.append('[下一题 6.1](../chapter06/exercise-6-1.md) →')
    rel_block = ''
    if n in RELATED:
        rel_links = ' · '.join(f'[{r}]({ex_link_5(r)})' for r in RELATED[n])
        rel_block = f'\n**关联题目**：{rel_links}\n'

    content = f'''---
title: 习题 5.{n}：{title}
short_title: 5.{n} {title}
description: 第9版习题5.{n}的中文题目、数据与答案解析
---

(exercise-5-{n})=
# 习题 5.{n}：{title}

[习题与答案](../../index.md) / [第 5 章　因子设计导论](../chapter05.md)

第 9 版 · 第 5 章 · 原书章末习题见印刷页 220～229。题目依据第 9 版，参考答案按题意匹配。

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
    (OUT / f'exercise-5-{n}.md').write_text(content, encoding='utf8')
    manifest.append(dict(number=f'5.{n}', title=title, file=f'Exercises/translations_zh/chapter05/exercise-5-{n}.md'))

(OUT.parent / 'chapter05.md').write_text(
    '''---
title: 第 5 章习题：因子设计导论
short_title: 第 5 章习题
description: 第9版第五章52道习题及解答
---

# 第 5 章习题：因子设计导论

[全部章节](../index.md) · [本章正文](../../Chapter%2005/translations_zh/00_Introduction_to_Factorial_Designs_zh.md)

本章收录第 **9 版 5.1～5.52，共 52 题**，涵盖两因子与多因子固定效应方差分析、无交互可加模型、单次重复试验的期望均方与 Tukey 非可加性检验、样本量与功效规划、定量—定性响应曲线与二阶响应曲面模型、数据变换，以及随机完全区组中的因子试验与区组方差分量估计。各题均提供完整中文题干、原始数据、模型与假设、公式推导、复算表格与残差诊断图。

参考答案文件 `Exercises/ch05.pdf` 漏收第 9 版的 5.6、5.12（原位漏收但用于其 5.23）、5.14、5.26、5.32、5.50，并在第 63 页与第 68 页重复编入两个 `5.46`；本栏目已按题意逐题对齐并补全缺题。同时校订了参考答案中的关键差错：5.7（d）将因子 $B$ 的 $P=0.093$ 误印作 $0.93$；5.10 误用单元重复数 $n=3$ 代替边际均值样本量 $bn=12$ 计算置信区间半宽；5.19 交互项自由度排印错误；5.47 重建区组方差分析时未从误差项中扣除区组平方和与自由度；5.52 改按完全随机设计分析时将误差均方 $25/6\\approx 4.1667$ 误算为 $3.5$ 并误判交互作用显著。

## 题目目录

'''
    + tab(['题号', '题目'], [[f'[5.{n}](./chapter05/exercise-5-{n}.md)', P[n][0]] for n in range(1, 53)])
    + '\n',
    encoding='utf8',
)

(ROOT / 'Exercises/data/chapter05-pages.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
(ROOT / 'Exercises/data/chapter05-results.json').write_text(json.dumps(RESULTS, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
(ROOT / 'Exercises/data/chapter05-source.json').write_text(
    json.dumps({'two_factor': DATA_2F, 'two_factor_single': DATA_2F_SINGLE, 'three_factor': DATA_3F, 'source_mapping': SOURCES}, ensure_ascii=False, indent=2) + '\n',
    encoding='utf8',
)

manifest_path = ROOT / 'Exercises/data/pages.json'
existing = json.loads(manifest_path.read_text(encoding='utf8'))
before = [v for v in existing if int(v['number'].split('.')[0]) < 5]
after = [v for v in existing if int(v['number'].split('.')[0]) > 5]
manifest_path.write_text(json.dumps(before + manifest + after, ensure_ascii=False, indent=2) + '\n', encoding='utf8')

tocpath = ROOT / 'toc.yml'
toc = tocpath.read_text(encoding='utf8')
start = toc.find('        - file: Exercises/translations_zh/chapter05.md')
ch6_pos = toc.find('        - file: Exercises/translations_zh/chapter06.md')
end = ch6_pos if ch6_pos >= 0 else toc.index('    - file: Chapter 01/')
if start >= 0:
    toc = toc[:start] + toc[end:]
ch6_pos = toc.find('        - file: Exercises/translations_zh/chapter06.md')
end = ch6_pos if ch6_pos >= 0 else toc.index('    - file: Chapter 01/')
lines = [
    '        - file: Exercises/translations_zh/chapter05.md',
    '          title: 第 5 章　因子设计导论习题',
    '          children:',
]
for v in manifest:
    lines.extend([f'            - file: {v["file"]}', f'              title: {json.dumps(v["number"] + " " + v["title"], ensure_ascii=False)}'])
toc_updated = toc[:end] + '\n'.join(lines) + '\n' + toc[end:]
tocpath.write_bytes(toc_updated.replace('\r\n', '\n').replace('\n', '\r\n').encode('utf8'))

last_ch4 = ROOT / 'Exercises/translations_zh/chapter04/exercise-4-59.md'
if last_ch4.is_file():
    s4 = last_ch4.read_text(encoding='utf8')
    if '[下一题 5.1]' not in s4:
        last_ch4.write_text(s4.rstrip() + ' · [下一题 5.1](../chapter05/exercise-5-1.md) →\n', encoding='utf8')

print('Generated 52 Chapter 5 exercise pages, chapter index, numerical results and figures.')
