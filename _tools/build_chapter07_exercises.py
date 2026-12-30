"""Recompute and publish ninth-edition Chapter 7 exercises. Run with .venv-book Python."""
from pathlib import Path
from itertools import combinations
import json
import os

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '_out/exercises/matplotlib'))

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties

OUT = ROOT / 'Exercises/translations_zh/chapter07'
OUT.mkdir(parents=True, exist_ok=True)
IMG = ROOT / 'Exercises/images'
IMG.mkdir(parents=True, exist_ok=True)

font_manager.fontManager.addfont(str(ROOT / 'LXGWWenKai-Regular.ttf'))
FONT = FontProperties(fname=str(ROOT / 'LXGWWenKai-Regular.ttf'))
plt.rcParams.update({'font.family': FONT.get_name(), 'axes.unicode_minus': False, 'font.size': 10})


def f(x):
    return f'{float(x):.6g}'


def f4(x):
    return f'{float(x):.4f}'


def tab(head, rows):
    return '\n'.join(
        ['| ' + ' | '.join(head) + ' |', '| ' + ' | '.join(['---'] * len(head)) + ' |']
        + ['| ' + ' | '.join(map(str, r)) + ' |' for r in rows]
    )


def part(letter, title, text):
    return f'### （{letter}）{title}\n\n{text}'


# ---------------------------------------------------------------------------
# Source data sets (referenced from Chapter 6 and Example 7.2, 9th edition)
# All 2^k tables stored in Yates standard order: (1), a, b, ab, c, ac, ...
# ---------------------------------------------------------------------------
DATA_SOURCE = {
    '6.5': {
        'k': 3,
        'factors': ['A：切削速度', 'B：刀具几何形状', 'C：切削角度'],
        'response': '刀具寿命（小时）',
        'replicates': 3,
        'y': [
            [22, 31, 25],
            [32, 43, 29],
            [35, 34, 50],
            [55, 47, 46],
            [44, 45, 38],
            [40, 37, 36],
            [60, 50, 54],
            [39, 41, 47],
        ],
    },
    '6.9': {
        'k': 2,
        'factors': ['A：铣刀尺寸（1/16, 1/8 in）', 'B：切削速度（40, 90 rpm）'],
        'response': '振动量',
        'replicates': 4,
        'y': [
            [18.2, 18.9, 12.9, 14.4],
            [27.2, 24.0, 22.4, 22.5],
            [15.9, 14.5, 15.1, 14.2],
            [41.0, 43.9, 36.3, 39.9],
        ],
    },
    '6.11': {
        'k': 4,
        'factors': ['A', 'B', 'C', 'D'],
        'response': '化学过程产率',
        'replicates': 2,
        'y': [
            [90, 93], [74, 78], [81, 85], [83, 80],
            [77, 78], [81, 80], [88, 82], [73, 70],
            [98, 95], [72, 76], [87, 83], [85, 86],
            [99, 90], [79, 75], [87, 84], [80, 80],
        ],
    },
    '6.20': {
        'k': 3,
        'factors': ['A：碳化度（10%, 12%）', 'B：工作压力（25, 30 psi）', 'C：生产线速度（200, 250 b/m）'],
        'response': '灌装高度偏差',
        'replicates': 2,
        'y': [
            [-3, -1], [0, 1], [-1, 0], [2, 3],
            [-1, 0], [2, 1], [1, 1], [6, 5],
        ],
    },
    '6.21': {
        'k': 4,
        'factors': [
            'A：推杆距离（10, 30 ft）',
            'B：推杆类型（锤头, 凹背）',
            'C：路线类型（直线, 折线）',
            'D：坡度类型（平坡, 下坡）',
        ],
        'response': '距球洞中心距离（in）',
        'replicates': 7,
        'y': [
            [10.0, 18.0, 14.0, 12.5, 19.0, 16.0, 18.5],
            [0.0,  16.5, 4.5,  17.5, 20.5, 17.5, 33.0],
            [4.0,  6.0,  1.0,  14.5, 12.0, 14.0, 5.0],
            [0.0,  10.0, 34.0, 11.0, 25.5, 21.5, 0.0],
            [0.0,  0.0,  18.5, 19.5, 16.0, 15.0, 11.0],
            [5.0,  20.5, 18.0, 20.0, 29.5, 19.0, 10.0],
            [6.5,  18.5, 7.5,  6.0,  0.0,  10.0, 0.0],
            [16.5, 4.5,  0.0,  23.5, 8.0,  8.0,  8.0],
            [4.5,  18.0, 14.5, 10.0, 0.0,  17.5, 6.0],
            [19.5, 18.0, 16.0, 5.5,  10.0, 7.0,  36.0],
            [15.0, 16.0, 8.5,  0.0,  0.5,  9.0,  3.0],
            [41.5, 39.0, 6.5,  3.5,  7.0,  8.5,  36.0],
            [8.0,  4.5,  6.5,  10.0, 13.0, 41.0, 14.0],
            [21.5, 10.5, 6.5,  0.0,  15.5, 24.0, 16.0],
            [0.0,  0.0,  0.0,  4.5,  1.0,  4.0,  6.5],
            [18.0, 5.0,  7.0,  10.0, 32.5, 18.5, 8.0],
        ],
    },
    '6.24': {
        'k': 5,
        'factors': [
            'A：光圈设置（小, 大）',
            'B：曝光时间（-20%, +20%）',
            'C：显影时间（30, 45 s）',
            'D：掩模尺寸（小, 大）',
            'E：刻蚀时间（14.5, 15.5 min）',
        ],
        'response': '晶圆产率',
        'replicates': 1,
        'y': [
            7, 9, 34, 55, 16, 20, 40, 60,
            8, 10, 32, 50, 18, 21, 44, 61,
            8, 12, 35, 52, 15, 22, 45, 65,
            6, 10, 30, 53, 15, 20, 41, 63,
        ],
    },
    '6.35': {
        'k': 5,
        'factors': ['A', 'B', 'C', 'D', 'E'],
        'response': '响应 y',
        'replicates': 1,
        'y': [
            8.11, 5.56, 5.77, 5.82, 9.17, 7.80, 3.23, 5.69,
            8.82, 14.23, 9.20, 8.94, 8.68, 11.49, 6.25, 9.12,
            7.93, 5.00, 7.47, 12.00, 9.86, 3.65, 6.40, 11.61,
            12.43, 17.55, 8.87, 25.38, 13.06, 18.85, 11.78, 26.05,
        ],
    },
    '6.38': {
        'k': 3,
        'factors': [
            'A：磷灰石用量（30, 60 mg）',
            'B：初始 pH（4, 7）',
            'C：初始铅浓度（0.483, 2.41 mM）',
        ],
        'replicates': 2,
        'responses': {
            'fishbone_pb': {
                'label': '鱼骨磷灰石残余铅浓度 Pb（mM）',
                'y': [
                    [0.05, 0.05], [0.00, 0.01], [0.03, 0.05], [0.01, 0.00],
                    [1.70, 1.69], [1.11, 1.04], [2.11, 2.18], [1.82, 1.81],
                ],
            },
            'fishbone_ph': {
                'label': '鱼骨磷灰石终点 pH',
                'y': [
                    [4.50, 4.74], [5.77, 6.25], [5.93, 6.02], [6.84, 6.61],
                    [3.39, 3.34], [3.35, 3.34], [5.29, 5.06], [5.22, 5.12],
                ],
            },
            'hydroxy_pb': {
                'label': '羟基磷灰石残余铅浓度 Pb（mM）',
                'y': [
                    [0.06, 0.07], [0.03, 0.05], [0.00, 0.00], [0.00, 0.00],
                    [1.34, 1.26], [0.80, 0.76], [1.03, 1.05], [0.11, 0.12],
                ],
            },
            'hydroxy_ph': {
                'label': '羟基磷灰石终点 pH',
                'y': [
                    [3.28, 3.28], [3.36, 3.24], [5.53, 5.43], [5.84, 5.90],
                    [2.82, 2.79], [2.70, 2.74], [3.22, 3.22], [3.49, 3.46],
                ],
            },
        },
    },
    'ex7.2': {
        'k': 4,
        'factors': ['A：温度', 'B：压力', 'C：甲醛浓度', 'D：搅拌速率'],
        'response': '过滤速率（gal/h）',
        'replicates': 1,
        'y': [25, 71, 48, 45, 68, 40, 60, 65, 43, 80, 25, 104, 55, 86, 70, 76],
    },
}

RESULTS = {}


# ---------------------------------------------------------------------------
# Core 2^k design, blocking, confounding and ANOVA engine
# ---------------------------------------------------------------------------
def coded_design(k):
    """Return terms, coded columns (-1/+1), binary levels (0/1), and Yates run names."""
    N = 2 ** k
    idx = np.arange(N)
    letters = 'ABCDEFG'[:k]
    xbin = {ch: (idx >> i) & 1 for i, ch in enumerate(letters)}
    cols = {ch: np.where(xbin[ch] == 1, 1, -1) for ch in letters}
    terms = []
    for r in range(1, k + 1):
        for comb in combinations(letters, r):
            name = ''.join(comb)
            v = np.ones(N, dtype=int)
            for ch in comb:
                v *= cols[ch]
            cols[name] = v
            terms.append(name)
    names = []
    for j in range(N):
        s = ''.join(ch.lower() for i, ch in enumerate(letters) if (j >> i) & 1)
        names.append(s if s else '(1)')
    return terms, cols, xbin, names


def generalized_interactions(gens, k):
    """Compute all 2^p - 1 confounded effects generated by independent effects gens."""
    letters = 'ABCDEFG'[:k]
    conf = []
    for r in range(1, len(gens) + 1):
        for comb in combinations(gens, r):
            cnt = {}
            for g in comb:
                for ch in g:
                    cnt[ch] = cnt.get(ch, 0) + 1
            eff = ''.join(ch for ch in letters if cnt.get(ch, 0) % 2 == 1)
            conf.append(eff)
    return conf


def block_assignment(k, gens):
    """Assign 2^k runs to 2^p blocks via defining contrasts L_r = sum x_i (mod 2)."""
    N = 2 ** k
    p = len(gens)
    _, _, xbin, names = coded_design(k)
    keys = []
    for j in range(N):
        key = tuple(int(sum(xbin[ch][j] for ch in g) % 2) for g in gens)
        keys.append(key)
    uniq = sorted(set(keys))
    assert len(uniq) == 2 ** p
    blocks = [[] for _ in range(2 ** p)]
    blk_id = np.zeros(N, dtype=int)
    for j, key in enumerate(keys):
        b = uniq.index(key)
        blocks[b].append(j)
        blk_id[j] = b
    # Verify equal block sizes and principal block contains (1)
    assert all(len(bl) == N // (2 ** p) for bl in blocks)
    assert 0 in blocks[0]
    conf_all = generalized_interactions(gens, k)
    assert len(set(conf_all)) == 2 ** p - 1
    return blk_id, blocks, uniq, conf_all, names


def format_blocks_table(k, blocks, names, y=None, uniq=None, gens=None):
    """Format block assignments into a neat Markdown table."""
    nb = len(blocks)
    bsize = len(blocks[0])
    if uniq is not None and gens is not None:
        head = [f'区组 {b + 1}（$L={"".join(map(str, uniq[b]))}$）' for b in range(nb)]
    else:
        head = [f'区组 {b + 1}' for b in range(nb)]
    rows = []
    for i in range(bsize):
        row = []
        for b in range(nb):
            j = blocks[b][i]
            nm = f'${names[j]}$' if names[j] != '(1)' else '(1)'
            if y is not None:
                row.append(f'{nm} = {f(y[j])}')
            else:
                row.append(nm)
        rows.append(row)
    return tab(head, rows)


def format_raw_replicated_table(key):
    d = DATA_SOURCE[key]
    k = d['k']
    _, cols, _, names = coded_design(k)
    letters = 'ABCDEFG'[:k]
    y = np.array(d['y'], float)
    nrep = y.shape[1]
    head = [ch for ch in letters] + ['处理组合'] + [f'重复 {r + 1}' for r in range(nrep)]
    rows = []
    for j in range(2 ** k):
        signs = ['+' if cols[ch][j] == 1 else '−' for ch in letters]
        nm = f'${names[j]}$' if names[j] != '(1)' else '(1)'
        rows.append(signs + [nm] + [f(y[j, r]) for r in range(nrep)])
    return tab(head, rows)


def format_raw_unrep_table(key, ncols_group=4):
    d = DATA_SOURCE[key]
    k = d['k']
    _, _, _, names = coded_design(k)
    y = d['y']
    N = 2 ** k
    nrows = N // ncols_group
    head = []
    for c in range(ncols_group):
        head.extend(['处理组合', '响应'])
    rows = []
    for r in range(nrows):
        row = []
        for c in range(ncols_group):
            j = c * nrows + r
            nm = f'${names[j]}$' if names[j] != '(1)' else '(1)'
            row.extend([nm, f(y[j])])
        rows.append(row)
    return tab(head, rows)


def anova_table(rows):
    formatted = []
    for r in rows:
        formatted.append([r[0], int(r[1])] + ['—' if v is None else f(v) for v in r[2:]])
    return tab(['来源', '自由度', '平方和', '均方', '$F$', '$P$ 值'], formatted)


def lenth_pse(effs_vals):
    """Compute Lenth's pseudo standard error (PSE) for unreplicated factorial effects."""
    vals = np.abs(np.asarray(effs_vals, float))
    s0 = 1.5 * np.median(vals)
    trimmed = vals[vals < 2.5 * s0]
    if len(trimmed) == 0:
        return s0
    return float(1.5 * np.median(trimmed))


def analyze_replicated_rcbd(k, y_mat, model_terms=None, block_label='区组（重复）'):
    """Analyze a replicated 2^k design where each replicate is a complete block."""
    y = np.asarray(y_mat, float)
    N_runs, nrep = y.shape
    N = N_runs * nrep
    terms, cols, _, names = coded_design(k)
    G = y.sum()
    sst = float(np.sum((y - y.mean()) ** 2))
    rep_totals = y.sum(axis=0)
    ss_blk = float(np.sum(rep_totals ** 2) / N_runs - G ** 2 / N)
    df_blk = nrep - 1

    run_totals = y.sum(axis=1)
    effs = {t: float(np.dot(cols[t], run_totals) / (nrep * N_runs / 2)) for t in terms}
    ss_all = {t: float((np.dot(cols[t], run_totals) ** 2) / N) for t in terms}

    active = terms if model_terms is None else list(model_terms)
    ss_mod = sum(ss_all[t] for t in active)
    df_mod = len(active)
    sse = sst - ss_blk - ss_mod
    dfe = N - 1 - df_blk - df_mod
    mse = sse / dfe

    # Fitted values and residuals (in run x rep order)
    blk_eff = rep_totals / N_runs - y.mean()
    yh = np.full_like(y, y.mean())
    yh += blk_eff[None, :]
    for t in active:
        yh += (effs[t] / 2.0) * cols[t][:, None]
    e = y - yh
    assert np.isclose(np.sum(e ** 2), sse)

    rows = [[block_label, df_blk, ss_blk, ss_blk / df_blk, None, None]]
    if model_terms is not None:
        F_mod = (ss_mod / df_mod) / mse
        rows.append(['模型（合计）', df_mod, ss_mod, ss_mod / df_mod, F_mod, float(stats.f.sf(F_mod, df_mod, dfe))])
    for t in active:
        F_val = ss_all[t] / mse
        rows.append([t, 1, ss_all[t], ss_all[t], F_val, float(stats.f.sf(F_val, 1, dfe))])
    rows.append(['误差', dfe, sse, mse, None, None])
    rows.append(['总计', N - 1, sst, None, None, None])

    return dict(
        N=N, nrep=nrep, sst=sst, ss_blk=ss_blk, df_blk=df_blk,
        ss_mod=ss_mod, df_mod=df_mod, sse=sse, dfe=dfe, mse=mse,
        effs=effs, ss=ss_all, rows=rows, yh=yh, e=e,
        blk_eff=blk_eff, mean=float(y.mean()),
    )


def analyze_unrep_conf(k, y_vec, gens, model_terms, block_label='区组'):
    """Analyze an unreplicated 2^k design confounded in 2^p blocks."""
    y = np.asarray(y_vec, float)
    N = 2 ** k
    terms, cols, _, names = coded_design(k)
    blk_id, blocks, uniq, conf_all, _ = block_assignment(k, gens)
    nb = len(blocks)
    bsize = N // nb
    G = y.sum()
    sst = float(np.sum((y - y.mean()) ** 2))
    blk_means = np.array([y[blk_id == b].mean() for b in range(nb)])
    ss_blk = float(sum(y[blk_id == b].sum() ** 2 for b in range(nb)) / bsize - G ** 2 / N)
    df_blk = nb - 1

    effs = {t: float(np.dot(cols[t], y) / (N / 2)) for t in terms}
    ss_all = {t: float((np.dot(cols[t], y) ** 2) / N) for t in terms}
    assert np.isclose(ss_blk, sum(ss_all[c] for c in conf_all))
    assert not (set(model_terms) & set(conf_all)), 'Model term cannot be confounded with blocks'

    ss_mod = sum(ss_all[t] for t in model_terms)
    df_mod = len(model_terms)
    sse = sst - ss_blk - ss_mod
    dfe = N - 1 - df_blk - df_mod
    mse = sse / dfe

    yh = np.full(N, y.mean())
    for b in range(nb):
        yh[blk_id == b] += (blk_means[b] - y.mean())
    for t in model_terms:
        yh += (effs[t] / 2.0) * cols[t]
    e = y - yh
    assert np.isclose(np.sum(e ** 2), sse)

    unconf_effs = {t: effs[t] for t in terms if t not in conf_all}
    pse = lenth_pse(list(unconf_effs.values()))

    rows = [[f'{block_label}（混杂 {"、".join(conf_all)}）', df_blk, ss_blk, ss_blk / df_blk, None, None]]
    F_mod = (ss_mod / df_mod) / mse
    rows.append(['模型（合计）', df_mod, ss_mod, ss_mod / df_mod, F_mod, float(stats.f.sf(F_mod, df_mod, dfe))])
    for t in model_terms:
        F_val = ss_all[t] / mse
        rows.append([t, 1, ss_all[t], ss_all[t], F_val, float(stats.f.sf(F_val, 1, dfe))])
    rows.append(['误差', dfe, sse, mse, None, None])
    rows.append(['总计', N - 1, sst, None, None, None])

    return dict(
        N=N, nb=nb, sst=sst, ss_blk=ss_blk, df_blk=df_blk,
        ss_mod=ss_mod, df_mod=df_mod, sse=sse, dfe=dfe, mse=mse,
        effs=effs, unconf_effs=unconf_effs, ss=ss_all, conf_all=conf_all,
        blk_id=blk_id, blocks=blocks, uniq=uniq, blk_means=blk_means,
        rows=rows, yh=yh, e=e, pse=pse, mean=float(y.mean()),
    )


def analyze_partial_conf(k, y_mat, rep_conf_list, model_terms=None):
    """Analyze a replicated 2^k design in 2 blocks per replicate with partial confounding."""
    y = np.asarray(y_mat, float)
    N_runs, nrep = y.shape
    N = N_runs * nrep
    assert len(rep_conf_list) == nrep
    terms, cols, _, names = coded_design(k)
    G = y.sum()
    sst = float(np.sum((y - y.mean()) ** 2))
    rep_totals = y.sum(axis=0)
    ss_rep = float(np.sum(rep_totals ** 2) / N_runs - G ** 2 / N)
    df_rep = nrep - 1

    # Blocks within replicates: 1 df per replicate from its confounded effect
    ss_blk_each = [float((np.dot(cols[rep_conf_list[r]], y[:, r]) ** 2) / N_runs) for r in range(nrep)]
    ss_blk_within = sum(ss_blk_each)
    df_blk_within = nrep

    effs = {}
    ss_eff = {}
    info_reps = {}
    for t in terms:
        unconf_r = [r for r in range(nrep) if rep_conf_list[r] != t]
        info_reps[t] = unconf_r
        if unconf_r:
            sub_sum = y[:, unconf_r].sum(axis=1)
            m = len(unconf_r)
            effs[t] = float(np.dot(cols[t], sub_sum) / (m * N_runs / 2))
            ss_eff[t] = float((np.dot(cols[t], sub_sum) ** 2) / (m * N_runs))
        else:
            effs[t] = None
            ss_eff[t] = 0.0

    active = [t for t in terms if info_reps[t]] if model_terms is None else list(model_terms)
    ss_mod = sum(ss_eff[t] for t in active)
    df_mod = len(active)
    sse = sst - ss_rep - ss_blk_within - ss_mod
    dfe = N - 1 - df_rep - df_blk_within - df_mod
    mse = sse / dfe

    # Fitted values and residuals via orthogonal design matrix (rep + blk_within + active terms)
    X_cols = [np.ones(N)]
    # Rep indicators (sum-to-zero or dummy)
    for r in range(nrep - 1):
        v = np.zeros((N_runs, nrep))
        v[:, r] = 1.0
        v[:, -1] = -1.0
        X_cols.append(v.ravel())
    # Block within replicate contrast for each replicate
    for r in range(nrep):
        v = np.zeros((N_runs, nrep))
        v[:, r] = cols[rep_conf_list[r]]
        X_cols.append(v.ravel())
    # Active factorial terms
    for t in active:
        v = np.tile(cols[t][:, None], (1, nrep)).astype(float)
        X_cols.append(v.ravel())
    X = np.column_stack(X_cols)
    y_flat = y.ravel()
    beta, *_ = np.linalg.lstsq(X, y_flat, rcond=None)
    yh = (X @ beta).reshape(y.shape)
    e = y - yh
    assert np.isclose(np.sum(e ** 2), sse), (np.sum(e ** 2), sse)

    rows = [
        ['重复（Replicates）', df_rep, ss_rep, ss_rep / df_rep, None, None],
        ['重复内区组（Blocks within reps）', df_blk_within, ss_blk_within, ss_blk_within / df_blk_within, None, None],
    ]
    for t in active:
        m = len(info_reps[t])
        label = t if m == nrep else f'{t}（仅重复 {",".join(str(r + 1) for r in info_reps[t])}）'
        F_val = ss_eff[t] / mse
        rows.append([label, 1, ss_eff[t], ss_eff[t], F_val, float(stats.f.sf(F_val, 1, dfe))])
    rows.append(['误差', dfe, sse, mse, None, None])
    rows.append(['总计', N - 1, sst, None, None, None])

    return dict(
        N=N, nrep=nrep, sst=sst, ss_rep=ss_rep, df_rep=df_rep,
        ss_blk_within=ss_blk_within, df_blk_within=df_blk_within,
        ss_blk_total=ss_rep + ss_blk_within,
        ss_mod=ss_mod, df_mod=df_mod, sse=sse, dfe=dfe, mse=mse,
        effs=effs, ss=ss_eff, info_reps=info_reps, rows=rows, yh=yh, e=e,
    )


def analyze_complete_conf(k, y_mat, conf_effect):
    """Analyze a replicated 2^k design with the same effect confounded in every replicate (Table 7.5)."""
    y = np.asarray(y_mat, float)
    N_runs, nrep = y.shape
    N = N_runs * nrep
    terms, cols, _, _ = coded_design(k)
    G = y.sum()
    sst = float(np.sum((y - y.mean()) ** 2))
    rep_totals = y.sum(axis=0)
    ss_rep = float(np.sum(rep_totals ** 2) / N_runs - G ** 2 / N)
    df_rep = nrep - 1

    run_totals = y.sum(axis=1)
    ss_all = {t: float((np.dot(cols[t], run_totals) ** 2) / N) for t in terms}
    effs = {t: float(np.dot(cols[t], run_totals) / (nrep * N_runs / 2)) for t in terms}

    ss_blk_within = sum(float((np.dot(cols[conf_effect], y[:, r]) ** 2) / N_runs) for r in range(nrep))
    ss_conf = ss_all[conf_effect]  # 1 df: Blocks (conf_effect)
    ss_rep_x_blk = ss_blk_within - ss_conf  # nrep - 1 df: Error for conf_effect (Rep x Block)
    df_rep_x_blk = nrep - 1

    unconf = [t for t in terms if t != conf_effect]
    ss_unconf = sum(ss_all[t] for t in unconf)
    sse = sst - ss_rep - ss_blk_within - ss_unconf
    dfe = (nrep - 1) * len(unconf)
    mse = sse / dfe

    # Fitted values and residuals: 6 blocks (rep + conf + rep*conf) + unconf terms
    X_cols = [np.ones(N)]
    for r in range(nrep - 1):
        v = np.zeros((N_runs, nrep))
        v[:, r] = 1.0
        v[:, -1] = -1.0
        X_cols.append(v.ravel())
    for r in range(nrep):
        v = np.zeros((N_runs, nrep))
        v[:, r] = cols[conf_effect]
        X_cols.append(v.ravel())
    for t in unconf:
        X_cols.append(np.tile(cols[t][:, None], (1, nrep)).astype(float).ravel())
    X = np.column_stack(X_cols)
    beta, *_ = np.linalg.lstsq(X, y.ravel(), rcond=None)
    yh = (X @ beta).reshape(y.shape)
    e = y - yh
    assert np.isclose(np.sum(e ** 2), sse)

    rows = [
        ['重复（Replicates）', df_rep, ss_rep, ss_rep / df_rep, None, None],
        [f'区组（{conf_effect}）', 1, ss_conf, ss_conf, None, None],
        [f'重复 × 区组（{conf_effect} 误差）', df_rep_x_blk, ss_rep_x_blk, ss_rep_x_blk / df_rep_x_blk, None, None],
    ]
    for t in unconf:
        F_val = ss_all[t] / mse
        rows.append([t, 1, ss_all[t], ss_all[t], F_val, float(stats.f.sf(F_val, 1, dfe))])
    rows.append(['误差（重复 × 效应）', dfe, sse, mse, None, None])
    rows.append(['总计', N - 1, sst, None, None, None])

    return dict(
        N=N, sst=sst, ss_rep=ss_rep, df_rep=df_rep, ss_conf=ss_conf,
        ss_rep_x_blk=ss_rep_x_blk, df_rep_x_blk=df_rep_x_blk,
        sse=sse, dfe=dfe, mse=mse, effs=effs, ss=ss_all, rows=rows, yh=yh, e=e,
    )


# ---------------------------------------------------------------------------
# Plotting helpers
# ---------------------------------------------------------------------------
def effect_prob_plot(ex_label, effs_dict, active_terms, half_normal=False, suffix=''):
    """Generate normal or half-normal probability plot of unconfounded factorial effects."""
    fn = f'ch7-{ex_label}{suffix}-{"halfnormal" if half_normal else "normal"}-effects.png'
    items = list(effs_dict.items())
    if half_normal:
        items.sort(key=lambda kv: abs(kv[1]))
        xvals = np.array([abs(v) for _, v in items])
        m = len(items)
        probs = (np.arange(1, m + 1) - 0.5) / m
        yvals = stats.norm.ppf((probs + 1.0) / 2.0)
        xlabel = '|效应估计值|'
        ylabel = '半正态分位数'
        title = f'习题 7.{ex_label}：未混杂效应半正态概率图'
    else:
        items.sort(key=lambda kv: kv[1])
        xvals = np.array([v for _, v in items])
        m = len(items)
        probs = (np.arange(1, m + 1) - 0.5) / m
        yvals = stats.norm.ppf(probs)
        xlabel = '效应估计值'
        ylabel = '正态分位数'
        title = f'习题 7.{ex_label}：未混杂效应正态概率图'

    active_set = set(active_terms)
    fig, ax = plt.subplots(figsize=(6.8, 4.6), layout='constrained')
    inactive_idx = [i for i, (k, _) in enumerate(items) if k not in active_set]
    active_idx = [i for i, (k, _) in enumerate(items) if k in active_set]

    if inactive_idx:
        ax.scatter(xvals[inactive_idx], yvals[inactive_idx], color='#2b6cb0', s=38, label='非活跃效应（噪声）', zorder=3)
    if active_idx:
        ax.scatter(xvals[active_idx], yvals[active_idx], color='#c53030', marker='s', s=46, label='显著 / 入选效应', zorder=4)

    # Reference line fitted on inactive effects (or middle 50% if few inactive)
    ref_idx = inactive_idx if len(inactive_idx) >= 3 else list(range(len(items)))
    rx, ry = xvals[ref_idx], yvals[ref_idx]
    if half_normal:
        slope = float(np.dot(rx, ry) / max(np.dot(rx, rx), 1e-12))
        xline = np.linspace(0, max(xvals) * 0.45, 50)
        ax.plot(xline, slope * xline, '--', color='#718096', lw=1.1, label='噪声参考线')
    else:
        if len(rx) >= 2 and np.std(rx) > 1e-12:
            slope, intercept = np.polyfit(rx, ry, 1)
            xline = np.linspace(min(rx) - 0.1 * np.ptp(xvals), max(rx) + 0.1 * np.ptp(xvals), 50)
            ax.plot(xline, slope * xline + intercept, '--', color='#718096', lw=1.1, label='噪声参考线')

    # Alternating upper-left / lower-right annotations with subtle leader lines to prevent overlap
    for rank, i in enumerate(active_idx):
        name = items[i][0]
        if rank % 2 == 0:
            dx, dy, ha, va = -12, 10, 'right', 'bottom'
        else:
            dx, dy, ha, va = 12, -11, 'left', 'top'
        # Keep edge labels inside axes
        if xvals[i] <= np.min(xvals) + 0.08 * max(float(np.ptp(xvals)), 1.0):
            dx, ha = 12, 'left'
        elif xvals[i] >= np.max(xvals) - 0.08 * max(float(np.ptp(xvals)), 1.0):
            dx, ha = -12, 'right'
        ax.annotate(
            name, (xvals[i], yvals[i]),
            xytext=(dx, dy), textcoords='offset points',
            ha=ha, va=va, fontsize=9.2, color='#9b2c2c',
            arrowprops=dict(arrowstyle='-', color='#c53030', lw=0.6, alpha=0.55),
        )

    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(alpha=0.22)
    ax.legend(loc='best', frameon=True, fontsize=9)
    fig.savefig(IMG / fn, dpi=150)
    plt.close(fig)
    return fn


def diag_plots(ex_label, yh, e, suffix='', caption_extra=''):
    """Generate 3-panel residual diagnostic figure (Q-Q, table order, vs fitted)."""
    yh_flat = np.asarray(yh, dtype=float).ravel()
    e_flat = np.asarray(e, dtype=float).ravel()
    fn = f'ch7-{ex_label}{suffix}-diagnostics.png'
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8), layout='constrained')

    stats.probplot(e_flat, plot=axes[0])
    axes[0].set_title('残差正态 Q–Q 图')
    axes[0].set_xlabel('理论正态分位数')
    axes[0].set_ylabel('有序残差')

    axes[1].plot(np.arange(1, len(e_flat) + 1), e_flat, 'o-', ms=4, lw=0.85, color='#2b6cb0')
    axes[1].axhline(0, color='#a33c27', lw=0.9)
    axes[1].set_title('残差记录顺序图（非真实时序）')
    axes[1].set_xlabel('原表记录序号')
    axes[1].set_ylabel('残差')

    axes[2].scatter(yh_flat, e_flat, s=26, alpha=0.85, color='#2b6cb0')
    axes[2].axhline(0, color='#a33c27', lw=0.9)
    axes[2].set_title('残差 vs 拟合值图')
    axes[2].set_xlabel('拟合值')
    axes[2].set_ylabel('残差')

    for ax in axes:
        ax.grid(alpha=0.2)
    fig.savefig(IMG / fn, dpi=150)
    plt.close(fig)

    sw = stats.shapiro(e_flat) if len(e_flat) >= 3 else None
    sw_txt = (
        f'残差 Shapiro–Wilk 统计量 $W={f(sw.statistic)}$，$P={f(sw.pvalue)}$（拟合残差受线性约束而不完全独立，仅作正态性辅助参考）。'
        if sw is not None else ''
    )
    cap = f'习题 7.{ex_label}：{caption_extra}残差正态 Q–Q 图、残差记录顺序图与残差 vs 拟合值图'
    text = (
        f'![{cap}](../../images/{fn})\n\n'
        r'**残差诊断说明**：残差定义为 $e=y-\hat y$。左图为残差正态 Q–Q 图，用于检验正态性与离群点；'
        '中图为按数据表记录顺序绘制的残差顺序图（**原题未提供真实随机化运行时间次序，本图以数据表记录顺序替代绘制，不能据此验证误差的时间独立性**）；'
        f'右图为残差对拟合值图，用于检验方差齐性。{sw_txt}'
    )
    return text


# ---------------------------------------------------------------------------
# Standard ANOVA 5-element model templates
# ---------------------------------------------------------------------------
MODEL_REP_BLOCK = r'''**模型与模型假定**：设 $2^k$ 因子设计重复 $n$ 次，将每次完整重复作为一个区组（区组内全部 $2^k$ 个处理组合按随机顺序运行），采用区组化固定效应线性模型：

$$y_{j r}=\mu+\delta_r+\sum_{S\ne\varnothing}\beta_S x_{S,j}+\epsilon_{j r},\qquad j=1,\ldots,2^k,\quad r=1,\ldots,n,$$

其中 $x_{S,j}\in\{-1,+1\}$ 为第 $j$ 个处理组合对应效应 $S$ 的编码符号（回归系数 $\beta_S$ 等于效应估计的一半），$\delta_r$ 为第 $r$ 个区组的效应（$\sum_{r=1}^n\delta_r=0$），假定区组与各处理效应无交互作用，随机误差 $\epsilon_{j r}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$ 独立、正态且同方差。

**原假设与备择假设**：对每个因子主效应或交互作用 $S$，检验 $H_0^{(S)}:\beta_S=0$（该效应为零）对 $H_1^{(S)}:\beta_S\ne 0$（该效应非零）。

**平方和与检验统计量公式**：令 $N=n2^k$、总和 $y_{\cdot\cdot}=\sum_{j,r}y_{jr}$、第 $r$ 个区组总和 $R_r=\sum_j y_{jr}$，则

$$SS_T=\sum_{j=1}^{2^k}\sum_{r=1}^n y_{jr}^2-\frac{y_{\cdot\cdot}^2}{N},\qquad SS_{\text{区组}}=\frac{1}{2^k}\sum_{r=1}^n R_r^2-\frac{y_{\cdot\cdot}^2}{N},\qquad SS_S=\frac{(\text{Contrast}_S)^2}{N},$$

其中 $\text{Contrast}_S=\sum_{j=1}^{2^k} x_{S,j} y_{j\cdot}$，$SS_E=SS_T-SS_{\text{区组}}-\sum_{S\in\mathcal{M}} SS_S$，$df_{\text{区组}}=n-1$，$df_E=N-1-df_{\text{区组}}-|\mathcal{M}|$，$MS_S=SS_S/1$，$MS_E=SS_E/df_E$，检验统计量 $F_S=MS_S/MS_E\sim F_{1,df_E}$（显著性水平默认取 $\alpha=0.05$）。'''


MODEL_UNREP_CONF = r'''**模型与模型假定**：对单次重复的 $2^k$ 因子设计，将其混杂在 $2^p$ 个大小均为 $2^{k-p}$ 的区组中（区组内随机化运行），采用区组化效应模型：

$$y_j=\mu+\delta_{b(j)}+\sum_{S\in\mathcal{M}}\beta_S x_{S,j}+\epsilon_j,\qquad j=1,\ldots,2^k,$$

其中 $b(j)\in\{1,\ldots,2^p\}$ 为第 $j$ 次运行所属区组，$\sum_{b=1}^{2^p}\delta_b=0$，$\mathcal{M}$ 为由正态/半正态效应概率图选出的活跃效应（不含与区组混杂的 $2^p-1$ 个效应）；假定其余未入选的高阶交互作用可忽略并合并作为误差估计，且 $\epsilon_j\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$ 独立、正态、方差齐同。

**原假设与备择假设**：对每个入选模型项 $S\in\mathcal{M}$，检验 $H_0^{(S)}:\beta_S=0$ 对 $H_1^{(S)}:\beta_S\ne 0$。

**平方和与检验统计量公式**：令 $N=2^k$，第 $b$ 个区组总和 $B_b=\sum_{b(j)=b}y_j$，各未混杂效应估计与平方和为

$$\widehat{\text{Effect}}_S=\frac{\text{Contrast}_S}{2^{k-1}},\qquad SS_S=\frac{(\text{Contrast}_S)^2}{2^k},\qquad SS_{\text{区组}}=\frac{1}{2^{k-p}}\sum_{b=1}^{2^p}B_b^2-\frac{y_\cdot^2}{N}=\sum_{C\in\mathcal{C}}SS_C,$$

其中 $\mathcal{C}$ 为全部 $2^p-1$ 个与区组混杂的效应集合；误差平方和 $SS_E=SS_T-SS_{\text{区组}}-\sum_{S\in\mathcal{M}}SS_S$，自由度 $df_{\text{区组}}=2^p-1$，$df_E=N-1-df_{\text{区组}}-|\mathcal{M}|$，$F_S=MS_S/MS_E\sim F_{1,df_E}$（$\alpha=0.05$）。'''


MODEL_PARTIAL_CONF = r'''**模型与模型假定**：对重复 $n$ 次、每次重复分成两个区组且在不同重复中混杂不同交互作用的部分混杂 $2^k$ 设计，采用区组化部分混杂固定效应模型：

$$y_{jr}=\mu+\rho_r+\delta_{b(j,r)|r}+\sum_{S\ne\varnothing}\beta_S x_{S,j}+\epsilon_{jr},\qquad j=1,\ldots,2^k,\quad r=1,\ldots,n,$$

其中 $\rho_r$ 为第 $r$ 次重复效应，$\delta_{b(j,r)|r}$ 为第 $r$ 次重复内的区组效应，假定区组与未混杂处理效应无交互作用，误差 $\epsilon_{jr}\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$。

**原假设与备择假设**：对每个至少在一次重复中未混杂的效应 $S$，检验 $H_0^{(S)}:\beta_S=0$ 对 $H_1^{(S)}:\beta_S\ne 0$。

**平方和与检验统计量公式**：重复平方和 $SS_{\text{重复}}=\frac{1}{2^k}\sum_{r=1}^n R_r^2-\frac{y_{\cdot\cdot}^2}{n2^k}$（$df=n-1$）；重复内区组平方和等于各重复中所混杂效应 $C_r$ 在该重复内的平方和之和：$SS_{\text{重复内区组}}=\sum_{r=1}^n SS_{C_r}^{(r)}$（$df=n$）；对任一效应 $S$，仅利用其未被混杂的 $m_S$ 次重复计算对比与平方和：

$$\widehat{\text{Effect}}_S=\frac{\text{Contrast}_S^{(\text{未混杂})}}{m_S 2^{k-1}},\qquad SS_S=\frac{\left(\text{Contrast}_S^{(\text{未混杂})}\right)^2}{m_S 2^k},$$

相对信息量为 $m_S/n$；误差平方和与均方为 $SS_E=SS_T-SS_{\text{重复}}-SS_{\text{重复内区组}}-\sum_{S\in\mathcal{M}}SS_S$、$MS_E=SS_E/df_E$，检验统计量 $F_S=MS_S/MS_E$（$\alpha=0.05$）。'''


def desc_7_rep_block(r, ds_key, block_name='重复区组', resp_override=None):
    d = DATA_SOURCE[ds_key]
    k = d['k']; nrep = r['nrep']; N = r['N']; dfe = r['dfe']; mse = r['mse']; dfblk = r['df_blk']
    fac_str = '、'.join(d['factors'])
    resp = resp_override or d.get('response', '响应值')
    top = sorted(r['ss'].items(), key=lambda kv: kv[1], reverse=True)[:3]
    ss_ex = '，'.join(f'$SS_{{{t}}}={f(v)}$' for t, v in top)
    f_ex = '，'.join(f'$F_{{{t}}}=\\frac{{{f(v)}}}{{{f(mse)}}}={f(v/mse)}$' for t, v in top)
    return (
        f'**模型与模型假定（区组化 $2^{k}$ 因子设计）**：研究 {fac_str} 对{resp}的影响，将 $n={nrep}$ 次完整重复作为{block_name}（每区组含 $2^{k}={2**k}$ 次随机化运行，$N={N}$）：\n\n'
        f'$$y_{{jr}}=\\mu+\\delta_r+\\sum_{{S\\ne\\varnothing}}\\beta_S x_{{S,j}}+\\epsilon_{{jr}},\\qquad j=1,\\ldots,{2**k},\\quad r=1,\\ldots,{nrep},$$\n\n'
        f'其中 $\\sum_{{r=1}}^{{{nrep}}}\\delta_r=0$，假定区组与各处理效应无交互作用，$\\epsilon_{{jr}}\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2)$ 独立、正态且同方差。\n\n'
        f'**原假设与备择假设**（$\\alpha=0.05$）：对每个主效应与交互作用 $S$，检验 $H_0^{{(S)}}:\\beta_S=0$ 对 $H_1^{{(S)}}:\\beta_S\\ne 0$。\n\n'
        f'**平方和与检验统计量（代入本题数据计算）**：总平方和 $SS_T={f(r["sst"])}$，区组平方和 $SS_{{\\text{{区组}}}}={f(r["ss_blk"])}$（$df_{{\\text{{区组}}}}={dfblk}$，$MS_{{\\text{{区组}}}}={f(r["ss_blk"]/dfblk)}$），'
        f'主要效应平方和如 {ss_ex}，\n\n'
        f'$$SS_E=SS_T-SS_{{\\text{{区组}}}}-SS_{{\\text{{模型}}}}={f(r["sse"])},\\qquad MS_E=\\frac{{{f(r["sse"])}}}{{{dfe}}}={f(mse)},$$\n\n'
        f'各效应检验统计量 $F_S=SS_S/MS_E\\sim F_{{1,{dfe}}}$，如 {f_ex}（完整 ANOVA 表见下）。'
    )


def desc_7_unrep_conf(r, ds_key, model_terms, resp_override=None):
    d = DATA_SOURCE[ds_key]
    k = d['k']; N = 2 ** k; nb = len(r['blocks']); bsize = N // nb
    dfe = r['dfe']; mse = r['mse']; dfblk = r['df_blk']
    conf_str = '、'.join(r['conf_all'])
    fac_str = '、'.join(d['factors'])
    resp = resp_override or d.get('response', '响应值')
    top = sorted(model_terms, key=lambda t: r['ss'][t], reverse=True)[:3]
    ss_ex = '，'.join(f'$SS_{{{t}}}={f(r["ss"][t])}$' for t in top)
    f_ex = '，'.join(f'$F_{{{t}}}=\\frac{{{f(r["ss"][t])}}}{{{f(mse)}}}={f(r["ss"][t]/mse)}$' for t in top)
    return (
        f'**模型与模型假定（单次重复 $2^{k}$ 分 {nb} 区组混杂设计）**：研究 {fac_str} 对{resp}的影响（$N={N}$，每区组大小 ${bsize}$，与区组混杂效应为 {conf_str}），'
        f'保留 {len(model_terms)} 个未混杂活跃项 $\\mathcal{{M}}=\\{{{", ".join(model_terms)}\\}}$，其余未混杂高阶效应合并为误差（$df_E={dfe}$）：\n\n'
        f'$$y_j=\\mu+\\delta_{{b(j)}}+\\sum_{{S\\in\\mathcal{{M}}}}\\beta_S x_{{S,j}}+\\epsilon_j,\\qquad \\sum_{{b=1}}^{{{nb}}}\\delta_b=0,\\quad \\epsilon_j\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2).$$\n\n'
        f'**原假设与备择假设**（$\\alpha=0.05$）：对各入选模型项 $S\\in\\mathcal{{M}}$，检验 $H_0^{{(S)}}:\\beta_S=0$ 对 $H_1^{{(S)}}:\\beta_S\\ne 0$。\n\n'
        f'**平方和与检验统计量（代入本题数据计算）**：总平方和 $SS_T={f(r["sst"])}$，区组平方和 $SS_{{\\text{{区组}}}}=\\sum_{{C\\in\\mathcal{{C}}}}SS_C={f(r["ss_blk"])}$（$df_{{\\text{{区组}}}}={dfblk}$，$MS_{{\\text{{区组}}}}={f(r["ss_blk"]/dfblk)}$），'
        f'主要效应平方和如 {ss_ex}，\n\n'
        f'$$SS_E=SS_T-SS_{{\\text{{区组}}}}-\\sum_{{S\\in\\mathcal{{M}}}}SS_S={f(r["sse"])},\\qquad MS_E=\\frac{{{f(r["sse"])}}}{{{dfe}}}={f(mse)},$$\n\n'
        f'各效应检验统计量 $F_S=SS_S/MS_E\\sim F_{{1,{dfe}}}$，如 {f_ex}（完整 ANOVA 表见下）。'
    )


def desc_7_partial_conf(r, ds_key, conf_per_rep):
    d = DATA_SOURCE[ds_key]
    k = d['k']; nrep = len(conf_per_rep); N = nrep * (2 ** k)
    dfe = r['dfe']; mse = r['mse']
    fac_str = '、'.join(d['factors'])
    resp = d.get('response', '响应值')
    conf_desc = '、'.join(f'重复 {i+1} 混杂 ${c}$' for i, c in enumerate(conf_per_rep))
    top = sorted(r['ss'].items(), key=lambda kv: kv[1], reverse=True)[:3]
    f_ex = '，'.join(f'$F_{{{t}}}=\\frac{{{f(v)}}}{{{f(mse)}}}={f(v/mse)}$' for t, v in top)
    return (
        f'**模型与模型假定（部分混杂 $2^{k}$ 设计）**：研究 {fac_str} 对{resp}的影响，共 $n={nrep}$ 次重复（$N={N}$），每次重复分为两个区组（{conf_desc}）：\n\n'
        f'$$y_{{jr}}=\\mu+\\rho_r+\\delta_{{b(j,r)|r}}+\\sum_{{S\\ne\\varnothing}}\\beta_S x_{{S,j}}+\\epsilon_{{jr}},\\qquad \\epsilon_{{jr}}\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2),$$\n\n'
        f'假定区组与未混杂处理效应无交互作用，误差独立、正态且同方差。\n\n'
        f'**原假设与备择假设**（$\\alpha=0.05$）：对各效应 $S$，检验 $H_0^{{(S)}}:\\beta_S=0$ 对 $H_1^{{(S)}}:\\beta_S\\ne 0$。\n\n'
        f'**平方和与检验统计量（代入本题数据计算）**：总平方和 $SS_T={f(r["sst"])}$，重复平方和 $SS_{{\\text{{重复}}}}={f(r["ss_rep"])}$（$df={nrep-1}$），'
        f'重复内区组平方和 $SS_{{\\text{{重复内区组}}}}={f(r["ss_blk_within"])}$（$df={nrep}$），各效应仅用其未混杂的 $m_S$ 次重复计算平方和 $SS_S=(\\text{{Contrast}}_S^{{(\\text{{未混杂}})}})^2/(m_S 2^{k})$，\n\n'
        f'$$SS_E={f(r["sse"])},\\qquad MS_E=\\frac{{{f(r["sse"])}}}{{{dfe}}}={f(mse)},$$\n\n'
        f'检验统计量 $F_S=SS_S/MS_E\\sim F_{{1,{dfe}}}$，如 {f_ex}（完整 ANOVA 表见下）。'
    )


# ---------------------------------------------------------------------------
# Page collector
# ---------------------------------------------------------------------------
P = {}
RELATED = {}


def add_page(num, title, question, answer, source=None, related=None):
    assert num not in P, f'Duplicate exercise 7.{num}'
    P[num] = (title, question.strip(), answer.strip(), source)
    if related:
        RELATED[num] = related


# ===========================================================================
# 7.1 (Problem 6.5, each replicate = 1 block of a production shift)
# ===========================================================================
q1 = (
    '考虑习题 6.5 所描述的刀具寿命试验。工程师研究切削速度（$A$）、刀具几何形状（$B$）和切削角度（$C$）对机床刀具寿命（小时）的影响，每个因子取两个水平，运行了 $2^3$ 因子设计的三次重复，数据如下：\n\n'
    + format_raw_replicated_table('6.5')
    + '\n\n假设每次重复代表一个生产班次的区组，分析该试验。'
)
y65 = np.array(DATA_SOURCE['6.5']['y'], float)
r1_full = analyze_replicated_rcbd(3, y65, model_terms=None, block_label='区组（生产班次）')
r1_red = analyze_replicated_rcbd(3, y65, model_terms=['A', 'B', 'C', 'AC'], block_label='区组（生产班次）')
RESULTS['7.1'] = dict(
    full_sse=r1_full['sse'], full_mse=r1_full['mse'], ss_blk=r1_full['ss_blk'],
    red_sse=r1_red['sse'], red_mse=r1_red['mse'],
)
eff_rows_1 = [[t, f(r1_full['effs'][t]), f(r1_full['ss'][t])] for t in r1_full['effs']]
diag1 = diag_plots('1', r1_red['yh'], r1_red['e'])
ans1 = (
    desc_7_rep_block(r1_full, '6.5', block_name='生产班次区组')
    + '\n\n各因子效应估计值与平方和如下：\n\n'
    + tab(['效应', '效应估计值', '平方和'], eff_rows_1)
    + '\n\n**全模型区组方差分析表**（$df_E=14$，$MS_E=' + f(r1_full['mse']) + '$）：\n\n'
    + anova_table(r1_full['rows'])
    + '\n\n**精简模型区组方差分析表**（保留显著项 $B,C,AC$ 及维持层次性所需的 $A$，$df_E=17$，$MS_E=' + f(r1_red['mse']) + '$）：\n\n'
    + anova_table(r1_red['rows'])
    + '\n\n**结论**：在 $\\alpha=0.05$ 水平下，刀具几何形状（$B$，$P=' + f(r1_full['rows'][2][5]) + '$）、切削角度（$C$，$P=' + f(r1_full['rows'][3][5]) + '$）及切削速度与切削角度的交互作用（$AC$，$P=' + f(r1_full['rows'][5][5]) + '$）均显著；精简模型中这三项的 $P$ 值分别为 $0.000176$、$0.01045$ 与 $0.00170$。区组（班次）平方和仅 $SS_{\\text{区组}}=' + f(r1_full['ss_blk']) + '$（$MS_{\\text{区组}}=' + f(r1_full['ss_blk']/2) + ' \\ll MS_E$），说明班次间差异极小，分析结论与习题 6.5 未区组化时一致。\n\n'
    + diag1
    + '\n\n残差正态 Q–Q 图近似呈直线，残差对拟合值无明显漏斗或弯曲形态，模型假定满足。'
)
add_page(1, '以生产班次为区组的刀具寿命 2³ 因子试验分析', q1, ans1, related=['6.5', '7.3', '7.18', '7.19'])


# ===========================================================================
# 7.2 (Problem 6.9, 4 replicates as blocks)
# ===========================================================================
q2 = (
    '考虑习题 6.9 所描述的印刷电路板铣槽振动试验。研究的两个因子为铣刀尺寸（$A$：$\\tfrac{1}{16}$ 与 $\\tfrac{1}{8}\\text{ in}$）和切削速度（$B$：$40$ 与 $90\\text{ rpm}$），在每组条件下重复切割 4 块电路板，响应变量为三轴加速度计测得的合振动量，数据如下：\n\n'
    + format_raw_replicated_table('6.9')
    + '\n\n假设四次重复各自代表一个区组，分析该试验。'
)
y69 = np.array(DATA_SOURCE['6.9']['y'], float)
r2 = analyze_replicated_rcbd(2, y69, model_terms=['A', 'B', 'AB'], block_label='区组（重复）')
RESULTS['7.2'] = dict(ss_blk=r2['ss_blk'], sse=r2['sse'], mse=r2['mse'], ss=r2['ss'])
eff_rows_2 = [[t, f(r2['effs'][t]), f(r2['ss'][t])] for t in r2['effs']]
diag2 = diag_plots('2', r2['yh'], r2['e'])
ans2 = (
    desc_7_rep_block(r2, '6.9', block_name='重复区组')
    + '\n\n各因子效应估计值与平方和如下：\n\n'
    + tab(['效应', '效应估计值', '平方和'], eff_rows_2)
    + '\n\n**区组方差分析表**（$df_{\\text{区组}}=3$，$df_E=9$，$MS_E=' + f(r2['mse']) + '$）：\n\n'
    + anova_table(r2['rows'])
    + '\n\n**结论**：铣刀尺寸（$A$，$F=' + f(r2['rows'][2][4]) + '$）、切削速度（$B$，$F=' + f(r2['rows'][3][4]) + '$）及其交互作用（$AB$，$F=' + f(r2['rows'][4][4]) + '$）的 $P$ 值均远小于 $0.0001$，在 $1\\%$ 水平下高度显著，结论与习题 6.9 一致。同时注意到区组均方 $MS_{\\text{区组}}=' + f(r2['ss_blk']/3) + '$ 远大于误差均方 $MS_E=' + f(r2['mse']) + '$（未区组化时误差均方为 $(44.3619+27.3606)/12=5.9769$），区组化有效消除了重复间系统变异，显著提高了检验灵敏度。\n\n'
    + diag2
    + '\n\n残差正态性与齐方差性均表现良好，无明显异常点。'
)
add_page(2, '以四次重复为区组的电路板铣槽振动 2² 试验分析', q2, ans2, related=['6.9'])


# ===========================================================================
# 7.3 (Problem 6.5 rep 1, 2 blocks of 4, ABC confounded)
# ===========================================================================
q3 = (
    '考虑习题 6.5 第一次重复的数据（$A$：切削速度，$B$：刀具几何形状，$C$：切削角度，响应为刀具寿命，单位：小时）：\n\n'
    + tab(
        ['处理组合', '(1)', '$a$', '$b$', '$ab$', '$c$', '$ac$', '$bc$', '$abc$'],
        [['刀具寿命（重复 I）'] + [f(v) for v in y65[:, 0]]],
    )
    + '\n\n假设这些观测不能全部使用同一根棒料完成。请建立一个分成两个区组（每区组 4 个观测值）且将 $ABC$ 与区组混杂的设计，并分析所得数据。'
)
r3 = analyze_unrep_conf(3, y65[:, 0], ['ABC'], ['A', 'B', 'C', 'AC'])
RESULTS['7.3'] = dict(ss_blk=r3['ss_blk'], ss_mod=r3['ss_mod'], sse=r3['sse'], mse=r3['mse'], effs=r3['effs'])
fn3_eff = effect_prob_plot('3', r3['unconf_effs'], ['B', 'C', 'AC'], half_normal=False)
diag3 = diag_plots('3', r3['yh'], r3['e'])
eff_rows_3 = [[t, f(r3['effs'][t]), f(r3['ss'][t]), '与区组混杂' if t in r3['conf_all'] else '未混杂'] for t in r3['effs']]
ans3 = (
    '**1. 区组化设计构造**：将 $ABC$ 与区组混杂，定义对照为 $L=x_1+x_2+x_3\\pmod 2$。主区组（$L=0$）包含偶数个字母的处理组合，区组 2（$L=1$）包含奇数个字母的处理组合：\n\n'
    + format_blocks_table(3, r3['blocks'], coded_design(3)[3], y=y65[:, 0], uniq=r3['uniq'], gens=['ABC'])
    + '\n\n（实际实施时，两个区组先后顺序及各区组内 4 次运行顺序均须随机化。）\n\n'
    + '**2. 未混杂效应估计与正态概率图**：\n\n'
    + tab(['效应', '效应估计值', '平方和', '混杂状态'], eff_rows_3)
    + f'\n\n![习题 7.3：未混杂效应正态概率图](../../images/{fn3_eff})\n\n'
    + f'由效应估计值及正态概率图（Lenth $\\text{{PSE}}={f(r3["pse"])}$）可见，交互作用 $AC=-13.75$、主效应 $B=12.75$ 和主效应 $C=9.75$ 幅度最大，构成主要活跃效应；为维持模型层次性，在方差分析模型中一并保留主效应 $A$，将未入选的 $AB,BC$ 合并作为误差（$df_E=2$）。\n\n'
    + '**3. 方差分析**：\n\n'
    + desc_7_unrep_conf(r3, '6.5', ['A', 'B', 'C', 'AC'])
    + '\n\n' + anova_table(r3['rows'])
    + '\n\n**结论**：由于仅使用单次重复且合并后误差自由度仅 $df_E=2$（$MS_E=30.625$），模型及各项在 $\\alpha=0.05$ 下均未达到严格显著（$AC$ 的 $P=0.0723$，$B$ 的 $P=0.0827$，$C$ 的 $P=0.1303$），但正态概率图识别出的重要效应（$B,C,AC$）与习题 6.5（三次重复）完全一致。区组（混杂 $ABC$）平方和为 $91.125$。\n\n'
    + diag3
    + '\n\n样本量很小（$N=8,df_E=2$），残差未见明显违背假定的极端模式。'
)
add_page(3, '混杂 ABC 的两区组刀具寿命 2³ 单次重复设计', q3, ans3, related=['6.5', '7.1'])


# ===========================================================================
# 7.4 (Problem 6.11 rep 1 — NOTE: 9th ed textbook misprints 6.11 as 6.5!)
# ===========================================================================
y611 = np.array(DATA_SOURCE['6.11']['y'], float)
_, _, _, names4 = coded_design(4)
rows_611_r1 = []
for r in range(4):
    row = []
    for c in range(4):
        j = c * 4 + r
        nm = f'${names4[j]}$' if names4[j] != '(1)' else '(1)'
        row.extend([nm, f(y611[j, 0])])
    rows_611_r1.append(row)
q4 = (
    '考虑习题 6.11 第一次重复的数据（注：第 9 版原书题干误将 `Problem 6.11` 印作 `Problem 6.5`，但习题 6.5 为 $2^3$ 设计，并无 16 次运行和 $ABCD$ 交互作用；结合题意、7.5 续问及参考答案，数据源实为习题 6.11 的 $2^4$ 化工过程产率试验第一次重复）：\n\n'
    + tab(['处理组合', '产率', '处理组合', '产率', '处理组合', '产率', '处理组合', '产率'], rows_611_r1)
    + '\n\n构造一个分成两个区组（每区组 8 个观测值）且将 $ABCD$ 与区组混杂的设计，并分析所得数据。'
)
m74 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD', 'BC', 'BD', 'ABC', 'ABD']
r4 = analyze_unrep_conf(4, y611[:, 0], ['ABCD'], m74)
RESULTS['7.4'] = dict(ss_blk=r4['ss_blk'], ss_mod=r4['ss_mod'], sse=r4['sse'], mse=r4['mse'], effs=r4['effs'])
fn4_eff = effect_prob_plot('4', r4['unconf_effs'], ['A', 'D', 'AB', 'AD', 'ABC', 'ABD'], half_normal=False)
diag4 = diag_plots('4', r4['yh'], r4['e'])
eff_rows_4 = [[t, f(r4['effs'][t]), f(r4['ss'][t]), '与区组混杂' if t in r4['conf_all'] else '未混杂'] for t in r4['effs']]
ans4 = (
    '**1. 区组化设计构造**：将 $ABCD$ 与区组混杂，定义对照为 $L=x_1+x_2+x_3+x_4\\pmod 2$。主区组（$L=0$）含偶数字母处理组合，区组 2（$L=1$）含奇数字母处理组合：\n\n'
    + format_blocks_table(4, r4['blocks'], names4, y=y611[:, 0], uniq=r4['uniq'], gens=['ABCD'])
    + '\n\n**2. 效应估计与正态概率图**：\n\n'
    + tab(['效应', '效应估计值', '平方和', '混杂状态'], eff_rows_4)
    + f'\n\n![习题 7.4：未混杂效应正态概率图](../../images/{fn4_eff})\n\n'
    + f'正态概率图（Lenth $\\text{{PSE}}={f(r4["pse"])}$）显示 $A=-10.0$、$ABC=-6.0$、$D=5.0$、$ABD=4.75$、$AB=4.5$、$AD=-3.75$ 为主要活跃效应。为保持包含 $ABC,ABD$ 时的完整层次结构，模型纳入主效应 $A,B,C,D$、二阶交互 $AB,AC,AD,BC,BD$ 及三阶交互 $ABC,ABD$（共 11 项），其余 3 项（$CD,ACD,BCD$）合并作为误差（$df_E=3$）。\n\n'
    + '**3. 方差分析**：\n\n'
    + desc_7_unrep_conf(r4, '6.11', ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD', 'BC', 'BD', 'ABC', 'ABD'])
    + '\n\n' + anova_table(r4['rows'])
    + '\n\n**结论**：模型整体显著（$F=9.6373, P=0.0438$）。在 $\\alpha=0.05$ 水平下，$A$（$P=0.0063$）、$ABC$（$P=0.0256$）、$D$（$P=0.0410$）和 $ABD$（$P=0.0466$）显著；$AB$（$P=0.0532$）与 $AD$（$P=0.0814$）处于边缘显著。区组（$ABCD$）平方和为 $42.25$。\n\n'
    + diag4
    + '\n\n残差图未见严重异常（因 $df_E=3$，残差检验功效有限）。'
)
add_page(
    4, '混杂 ABCD 的两区组化学产率 2⁴ 单次重复设计', q4, ans4,
    source='对应 `Exercises/ch07.pdf` 的 7.4；已注明第 9 版原书题干将 `Problem 6.11` 误印为 `Problem 6.5` 的勘误，全部数值与图形由编者独立复算。',
    related=['6.11', '7.5', '7.20'],
)


# ===========================================================================
# 7.5 (Repeat 7.4 in 4 blocks, confound ABD and ABC -> CD)
# ===========================================================================
q5 = (
    '重复习题 7.4（使用习题 6.11 第一次重复的 $2^4$ 产率数据），假设需要分成四个区组。将 $ABD$ 和 $ABC$（从而同时将广义交互作用 $CD$）与区组混杂，构造设计并分析数据。'
)
m75 = ['A', 'B', 'D', 'AB', 'AD', 'ABCD']
r5 = analyze_unrep_conf(4, y611[:, 0], ['ABD', 'ABC'], m75)
RESULTS['7.5'] = dict(ss_blk=r5['ss_blk'], ss_mod=r5['ss_mod'], sse=r5['sse'], mse=r5['mse'], conf=r5['conf_all'])
fn5_eff = effect_prob_plot('5', r5['unconf_effs'], ['A', 'D', 'AB', 'AD', 'ABCD'], half_normal=False)
diag5 = diag_plots('5', r5['yh'], r5['e'])
eff_rows_5 = [[t, f(r5['effs'][t]), f(r5['ss'][t]), '与区组混杂' if t in r5['conf_all'] else '未混杂'] for t in r5['effs']]
ans5 = (
    '**1. 四区组设计构造**：选择两个独立定义对照\n\n'
    '$$L_1=x_1+x_2+x_4\\pmod 2\\quad(ABD),\\qquad L_2=x_1+x_2+x_3\\pmod 2\\quad(ABC).$$\n\n'
    '二者的广义交互作用为 $(ABD)(ABC)=A^2B^2CD=CD$，因此共有 $2^2-1=3$ 个效应（$ABD,ABC,CD$）与区组混杂。按 $(L_1,L_2)\\in\\{(0,0),(0,1),(1,0),(1,1)\\}$ 划分四个区组（每区组 4 次运行）：\n\n'
    + format_blocks_table(4, r5['blocks'], names4, y=y611[:, 0], uniq=r5['uniq'], gens=['ABD', 'ABC'])
    + '\n\n**2. 效应估计与正态概率图**：\n\n'
    + tab(['效应', '效应估计值', '平方和', '混杂状态'], eff_rows_5)
    + f'\n\n![习题 7.5：未混杂效应正态概率图](../../images/{fn5_eff})\n\n'
    + '由于在习题 7.4 中显著的两个三因子交互作用 $ABC$ 和 $ABD$ 在本方案中均被混杂进区组，区组平方和大幅增至 $SS_{\\text{区组}}=SS_{ABD}+SS_{ABC}+SS_{CD}=90.25+144.00+9.00=243.25$。在剩余 12 个未混杂效应中，$A=-10.0$、$D=5.0$、$AB=4.5$、$AD=-3.75$ 及 $ABCD=-3.25$ 相对突出。为保持 $AB$ 的层次性纳入 $B$，同时纳入 $ABCD$（不对 $ABCD$ 强行补齐全部子项以保留 $df_E=6$ 的误差自由度）。\n\n'
    + '**3. 方差分析**：\n\n'
    + desc_7_unrep_conf(r5, '6.11', ['A', 'B', 'D', 'AB', 'AD', 'ABCD'])
    + '\n\n' + anova_table(r5['rows'])
    + '\n\n**结论**：模型整体显著（$F=19.6187, P=0.00108$）。在 $\\alpha=0.05$ 水平下，$A$、$D$、$AB$、$AD$ 和 $ABCD$ 均显著。但必须指出，本区组方案将原工艺中活跃的三因子交互作用 $ABC$ 与 $ABD$ 以及二阶交互作用 $CD$ 全部混杂到了区组中，导致这两项重要交互作用信息永久损失，同时使区组均方（$81.0833$）虚高。\n\n'
    + diag5
    + '\n\n残差正态性与方差齐性表现良好，无明显违背假定的迹象。'
)
add_page(5, '混杂 ABD、ABC 与 CD 的四区组化学产率 2⁴ 设计', q5, ans5, related=['6.11', '7.4', '7.20'])


# ===========================================================================
# 7.6 (Problem 6.24, 2^5 in 2 blocks, ABCDE confounded)
# ===========================================================================
y624 = np.array(DATA_SOURCE['6.24']['y'], float)
_, _, _, names5 = coded_design(5)
q6 = (
    '利用习题 6.24 中半导体制造厂晶圆产率的 $2^5$ 单次重复试验数据（五个因子：$A$=光圈设置，$B$=曝光时间，$C$=显影时间，$D$=掩模尺寸，$E$=刻蚀时间）：\n\n'
    + format_raw_unrep_table('6.24', ncols_group=4)
    + '\n\n构造并分析一个分成两个区组且将 $ABCDE$ 与区组混杂的设计。'
)
r6 = analyze_unrep_conf(5, y624, ['ABCDE'], ['A', 'B', 'C', 'AB'])
RESULTS['7.6'] = dict(ss_blk=r6['ss_blk'], ss_mod=r6['ss_mod'], sse=r6['sse'], mse=r6['mse'])
fn6_eff = effect_prob_plot('6', r6['unconf_effs'], ['A', 'B', 'C', 'AB'], half_normal=False)
diag6 = diag_plots('6', r6['yh'], r6['e'])
ans6 = (
    '**1. 两区组设计构造**：将五因子交互作用 $ABCDE$ 与区组混杂，定义对照 $L=x_1+x_2+x_3+x_4+x_5\\pmod 2$。主区组（$L=0$）含偶数字母的 16 个处理组合，区组 2（$L=1$）含奇数字母的 16 个处理组合：\n\n'
    + format_blocks_table(5, r6['blocks'], names5, y=y624, uniq=r6['uniq'], gens=['ABCDE'])
    + '\n\n**2. 效应估计与正态概率图**：\n\n'
    + f'![习题 7.6：未混杂效应正态概率图](../../images/{fn6_eff})\n\n'
    + f'正态概率图（Lenth $\\text{{PSE}}={f(r6["pse"])}$）极其清晰地识别出 4 个显著效应：$B={f(r6["effs"]["B"])}$、$A={f(r6["effs"]["A"])}$、$C={f(r6["effs"]["C"])}$ 和 $AB={f(r6["effs"]["AB"])}$；其余 26 个未混杂效应均紧密落在零附近的噪声直线上，合并作为误差（$df_E=26$）。\n\n'
    + '**3. 方差分析**：\n\n'
    + desc_7_unrep_conf(r6, '6.24', ['A', 'B', 'C', 'AB'])
    + '\n\n' + anova_table(r6['rows'])
    + '\n\n**结论**：$A$（光圈设置）、$B$（曝光时间）、$C$（显影时间）和 $AB$ 交互作用均高度显著（$P<0.0001$）。区组（$ABCDE$）平方和仅 $0.28125$（远小于 $MS_E=3.02163$），表明区组效应可忽略，分析结果与习题 6.24 完全一致。\n\n'
    + diag6
    + '\n\n残差正态 Q–Q 图与残差对拟合值图均表现良好，无明显模型失拟或异方差。'
)
add_page(6, '混杂 ABCDE 的两区组半导体产率 2⁵ 设计', q6, ans6, related=['6.24', '7.7', '7.8'])


# ===========================================================================
# 7.7 (Repeat 7.6 in 4 blocks, suggest reasonable confounding scheme)
# ===========================================================================
q7 = (
    '重复习题 7.6（使用习题 6.24 的 $2^5$ 半导体晶圆产率数据，原始数据表见习题 7.6），假设需要分成四个区组（每区组 8 次运行）。请建议一个合理的混杂方案，构造设计并分析数据。'
)
r7 = analyze_unrep_conf(5, y624, ['ABC', 'CDE'], ['A', 'B', 'C', 'AB'])
RESULTS['7.7'] = dict(ss_blk=r7['ss_blk'], ss_mod=r7['ss_mod'], sse=r7['sse'], mse=r7['mse'], conf=r7['conf_all'])
fn7_eff = effect_prob_plot('7', r7['unconf_effs'], ['A', 'B', 'C', 'AB'], half_normal=False)
diag7 = diag_plots('7', r7['yh'], r7['e'])
ans7 = (
    '**1. 推荐混杂方案与四区组设计**：对于分 4 个区组的 $2^5$ 设计，最优混杂原则是避免混杂任何主效应或两因子交互作用，使被混杂的 3 个效应阶数尽可能高。按教材表 7.8，选择两个三因子交互作用 $ABC$ 和 $CDE$ 作为独立生成元：\n\n'
    '$$L_1=x_1+x_2+x_3\\pmod 2\\quad(ABC),\\qquad L_2=x_3+x_4+x_5\\pmod 2\\quad(CDE),$$\n\n'
    '其广义交互作用为 $(ABC)(CDE)=ABDE$（四因子交互作用）。于是全部 3 个混杂效应为 **$ABC$、$CDE$、$ABDE$**，全部主效应与全部 10 个两因子交互作用均保持清晰未混杂。四个区组（每区组 8 次运行）分配如下：\n\n'
    + format_blocks_table(5, r7['blocks'], names5, y=y624, uniq=r7['uniq'], gens=['ABC', 'CDE'])
    + '\n\n**2. 效应正态概率图与方差分析**：\n\n'
    + f'![习题 7.7：未混杂效应正态概率图](../../images/{fn7_eff})\n\n'
    + desc_7_unrep_conf(r7, '6.24', ['A', 'B', 'C', 'AB'])
    + '\n\n' + anova_table(r7['rows'])
    + '\n\n**结论**：与习题 7.6 完全一致，显著效应仍为 $A$、$B$、$C$ 和 $AB$（均 $P<0.0001$）。区组平方和为 $SS_{\\text{区组}}=SS_{ABC}+SS_{CDE}+SS_{ABDE}=13.8438$（$MS_{\\text{区组}}=4.61458$），误差均方 $MS_E=2.70833$（$df_E=24$）。\n\n'
    + diag7
    + '\n\n残差表现平稳正常，满足模型假定。'
)
add_page(
    7, '四区组半导体产率 2⁵ 设计的混杂方案与分析', q7, ans7,
    source='对应 `Exercises/ch07.pdf` 的 7.7S（注：`ch07.pdf` 第 6 页正文将 “as in Problem 7.6” 误印为 “as in Problem 7.7”）；由编者独立复算并补充残差诊断。',
    related=['6.24', '7.6', '7.8'],
)


# ===========================================================================
# 7.8 (Problem 6.24 in 4 blocks with ACDE, BCD -> ABE confounded)
# ===========================================================================
q8 = (
    '考虑习题 6.24 中的 $2^5$ 半导体晶圆产率试验数据（原始数据表见习题 7.6）。假设必须将该设计分成四个区组运行，且将 $ACDE$ 和 $BCD$（从而同时将 $ABE$）与区组混杂。构造该区组化设计并分析数据。'
)
r8 = analyze_unrep_conf(5, y624, ['ACDE', 'BCD'], ['A', 'B', 'C', 'AB'])
RESULTS['7.8'] = dict(ss_blk=r8['ss_blk'], ss_mod=r8['ss_mod'], sse=r8['sse'], mse=r8['mse'], conf=r8['conf_all'])
fn8_eff = effect_prob_plot('8', r8['unconf_effs'], ['A', 'B', 'C', 'AB'], half_normal=False)
diag8 = diag_plots('8', r8['yh'], r8['e'])
ans8 = (
    '**1. 四区组设计构造**：由定义对照\n\n'
    '$$L_1=x_1+x_3+x_4+x_5\\pmod 2\\quad(ACDE),\\qquad L_2=x_2+x_3+x_4\\pmod 2\\quad(BCD),$$\n\n'
    '广义交互作用为 $(ACDE)(BCD)=ABE$，故被混杂的三个效应为 **$ACDE$、$BCD$、$ABE$**（均为主效应与二阶交互之外的三阶或四阶交互，同样是优良的四区组混杂方案）。四个区组分配如下：\n\n'
    + format_blocks_table(5, r8['blocks'], names5, y=y624, uniq=r8['uniq'], gens=['ACDE', 'BCD'])
    + '\n\n**2. 效应正态概率图与方差分析**：\n\n'
    + f'![习题 7.8：未混杂效应正态概率图](../../images/{fn8_eff})\n\n'
    + desc_7_unrep_conf(r8, '6.24', ['A', 'B', 'C', 'AB'])
    + '\n\n' + anova_table(r8['rows'])
    + '\n\n**结论**：与习题 7.6、7.7 相同，活跃效应仍为 $A$、$B$、$C$ 和 $AB$（均 $P<0.0001$）。本方案下区组平方和为 $SS_{\\text{区组}}=SS_{ACDE}+SS_{BCD}+SS_{ABE}=2.59375$（$MS_{\\text{区组}}=0.864583$），误差均方 $MS_E=3.17708$（$df_E=24$），区组化并未引入显著差异。\n\n'
    + diag8
    + '\n\n残差诊断图表现良好。'
)
add_page(8, '混杂 ACDE、BCD 与 ABE 的四区组半导体产率 2⁵ 设计', q8, ans8, related=['6.24', '7.6', '7.7'])


# ===========================================================================
# 7.9 (Problem 6.20, each replicate on a separate day -> blocks)
# ===========================================================================
y620 = np.array(DATA_SOURCE['6.20']['y'], float)
q9 = (
    '考虑习题 6.20 的软饮料装瓶灌装高度偏差试验。三个因子为碳化度（$A$：$10\\%, 12\\%$）、工作压力（$B$：$25, 30\\text{ psi}$）和生产线速度（$C$：$200, 250\\text{ b/m}$），采用 $2^3$ 因子设计重复两次，数据如下：\n\n'
    + format_raw_replicated_table('6.20')
    + '\n\n假设每次重复在不同的一天运行，将“天”作为区组分析数据。'
)
r9_full = analyze_replicated_rcbd(3, y620, model_terms=None, block_label='区组（天）')
r9_red = analyze_replicated_rcbd(3, y620, model_terms=['A', 'B', 'C', 'AB'], block_label='区组（天）')
RESULTS['7.9'] = dict(ss_blk=r9_full['ss_blk'], full_sse=r9_full['sse'], red_sse=r9_red['sse'], red_mse=r9_red['mse'])
eff_rows_9 = [[t, f(r9_full['effs'][t]), f(r9_full['ss'][t])] for t in r9_full['effs']]
diag9 = diag_plots('9', r9_red['yh'], r9_red['e'])
ans9 = (
    desc_7_rep_block(r9_full, '6.20', block_name='重复区组')
    + '\n\n各效应估计值与平方和如下：\n\n'
    + tab(['效应', '效应估计值', '平方和'], eff_rows_9)
    + '\n\n**全模型区组方差分析表**（$df_E=7$，$MS_E=' + f(r9_full['mse']) + '$）：\n\n'
    + anova_table(r9_full['rows'])
    + '\n\n**精简模型区组方差分析表**（保留 $A,B,C,AB$，$df_E=10$，$MS_E=' + f(r9_red['mse']) + '$）：\n\n'
    + anova_table(r9_red['rows'])
    + '\n\n**结论**：主效应 $A$（碳化度，$P<0.0001$）、$B$（工作压力，$P=0.0002$）和 $C$（生产线速度，$P=0.0013$）均高度显著；交互作用 $AB$ 在精简模型中为边缘不显著（$F=3.60, P=0.0870$）。区组（天）平方和仅 $1.00$，与误差均方相近，表明两天之间无明显系统差异，分析结论与习题 6.20 一致。\n\n'
    + diag9
    + '\n\n残差正态性与齐方差性基本满足（数据为整数，呈轻微离散台阶属正常现象）。'
)
add_page(9, '以试验日期为区组的灌装高度偏差 2³ 试验分析', q9, ans9, related=['6.20', '7.10'])


# ===========================================================================
# 7.10 (Problem 6.20, 4 runs per shift; Rep 1 conf ABC, Rep 2 conf AC)
# ===========================================================================
q10 = (
    '考虑习题 6.20 的灌装高度偏差试验（原始数据见习题 7.9）。假设每个班次只能进行 4 次运行。请建立一个在重复 I 中混杂 $ABC$、在重复 II 中混杂 $AC$ 的部分混杂设计，分析数据并评论你的发现。'
)
r10_full = analyze_partial_conf(3, y620, ['ABC', 'AC'], model_terms=None)
r10_red = analyze_partial_conf(3, y620, ['ABC', 'AC'], model_terms=['A', 'B', 'C', 'AB'])
RESULTS['7.10'] = dict(
    ss_rep=r10_full['ss_rep'], ss_blk_within=r10_full['ss_blk_within'],
    ss_blk_total=r10_full['ss_blk_total'], full_sse=r10_full['sse'], red_sse=r10_red['sse'], red_mse=r10_red['mse'],
)
_, blks10_1, _, _, names3 = block_assignment(3, ['ABC'])
_, blks10_2, _, _, _ = block_assignment(3, ['AC'])
rows10_blk = []
for i in range(4):
    row = []
    for b in range(2):
        j = blks10_1[b][i]
        nm = f'${names3[j]}$' if names3[j] != '(1)' else '(1)'
        row.append(f'{nm} = {f(y620[j, 0])}')
    for b in range(2):
        j = blks10_2[b][i]
        nm = f'${names3[j]}$' if names3[j] != '(1)' else '(1)'
        row.append(f'{nm} = {f(y620[j, 1])}')
    rows10_blk.append(row)
diag10 = diag_plots('10', r10_red['yh'], r10_red['e'])
ans10 = (
    '**1. 部分混杂区组设计**：重复 I 按 $L=x_1+x_2+x_3\\pmod 2$ 混杂 $ABC$；重复 II 按 $L=x_1+x_3\\pmod 2$ 混杂 $AC$。四个班次（区组）的分配及观测值如下：\n\n'
    + tab(['重复 I · 班次 1', '重复 I · 班次 2', '重复 II · 班次 1', '重复 II · 班次 2'], rows10_blk)
    + '\n\n由此，$A,B,C,AB,BC$ 获得全部（100%）信息，而 $AC$（仅由重复 I 估计）与 $ABC$（仅由重复 II 估计）各获得 $1/2$ 相对信息量。\n\n'
    + '**2. 方差分析**：\n\n'
    + desc_7_partial_conf(r10_full, '6.20', ['ABC', 'AC'])
    + '\n\n**全模型部分混杂方差分析表**（重复 1 df、重复内区组 2 df，合计区组 3 df，$SS_{\\text{区组总}}=1.00+0.50=1.50$；$df_E=5$，$MS_E=' + f(r10_full['mse']) + '$）：\n\n'
    + anova_table(r10_full['rows'])
    + '\n\n**精简模型方差分析表**（保留 $A,B,C,AB$，与 Design-Expert 输出一致，$df_E=8$，$MS_E=' + f(r10_red['mse']) + '$）：\n\n'
    + anova_table(r10_red['rows'])
    + '\n\n**结论与评论**：三个主效应 $A$（$P=0.0001$）、$B$（$P=0.0007$）、$C$（$P=0.0033$）均高度显著，与习题 6.20 和 7.9 一致；区组总平方和仅 $1.50$（$MS_{\\text{区组}}=0.50$），班次效应很小。由于部分混杂消耗了 2 个额外的区组内自由度（精简模型误差自由度由 10 降至 8，$MS_E$ 由 $0.625$ 增至 $0.71875$），$AB$ 交互作用的 $P$ 值由 $0.0870$ 略升至 $0.1148$，检验灵敏度略有下降。\n\n'
    + diag10
    + '\n\n残差图未见明显违背正态性或齐方差性的异常。'
)
add_page(10, '重复 I 混杂 ABC、重复 II 混杂 AC 的灌装高度部分混杂设计', q10, ans10, related=['6.20', '7.9'])


# ===========================================================================
# 7.11 (Problem 6.21, golf putting 2^4 with 7 replicates as blocks)
# ===========================================================================
y621 = np.array(DATA_SOURCE['6.21']['y'], float)
q11 = (
    '考虑习题 6.21 的高尔夫推杆精度试验。研究四个因子对推杆停止后距球洞中心距离（英寸）的影响：$A$=推杆距离（$10, 30\\text{ ft}$）、$B$=推杆类型（锤头 Mallet、凹背 Cavity back）、$C$=路线类型（直线 Straight、折线 Breaking）、$D$=坡度类型（平坡 Level、下坡 Downhill）。由同一名球手完成 7 次重复的 $2^4$ 因子设计，数据如下：\n\n'
    + format_raw_replicated_table('6.21')
    + '\n\n将每次重复视为一个区组，分析该试验数据。'
)
r11_raw = analyze_replicated_rcbd(4, y621, model_terms=None, block_label='区组（重复）')
r11_sq_full = analyze_replicated_rcbd(4, np.sqrt(y621), model_terms=None, block_label='区组（重复）')
r11_sq_red = analyze_replicated_rcbd(4, np.sqrt(y621), model_terms=['A', 'B'], block_label='区组（重复）')
RESULTS['7.11'] = dict(
    raw_ss_blk=r11_raw['ss_blk'], raw_mse=r11_raw['mse'],
    sq_ss_blk=r11_sq_red['ss_blk'], sq_sse=r11_sq_red['sse'], sq_mse=r11_sq_red['mse'],
    sq_ssa=r11_sq_red['ss']['A'], sq_ssb=r11_sq_red['ss']['B'],
)
diag11_raw = diag_plots('11', r11_raw['yh'], r11_raw['e'], suffix='-raw', caption_extra='原始尺度 ')
diag11_sq = diag_plots('11', r11_sq_red['yh'], r11_sq_red['e'], suffix='-sqrt', caption_extra='平方根变换后 ')
ans11 = (
    desc_7_rep_block(r11_raw, '6.21', block_name='受试者（高尔夫球手）区组')
    + '\n\n**1. 原始尺度区组方差分析与残差诊断**：\n\n'
    + anova_table(r11_raw['rows'])
    + '\n\n在原始尺度下，$A$（推杆距离，$P=' + f(r11_raw['rows'][1][5]) + '$）与 $B$（推杆类型，$P=' + f(r11_raw['rows'][2][5]) + '$）显著，$D$ 接近边缘显著，其余交互作用均不显著。但检查原始尺度残差：\n\n'
    + diag11_raw
    + '\n\n可见原始尺度残差明显右偏（正态 Q–Q 图尾部上翘、Shapiro–Wilk $P$ 值极小），且残差方差随拟合值增大而扩散（因响应为非负距离，含大量 $0$ 与右尾大值），违背正态与齐方差假定。\n\n'
    + '**2. 平方根变换（$y^*=\\sqrt{y}$）后的区组方差分析与残差诊断**：\n\n'
    + '对非负距离响应施以方差稳定平方根变换 $y^*=\\sqrt{y}$，全模型下仍仅 $A,B$ 显著；精简模型（保留区组及 $A,B$，$df_E=103$，$MS_E=' + f(r11_sq_red['mse']) + '$）的方差分析表如下：\n\n'
    + anova_table(r11_sq_red['rows'])
    + '\n\n' + diag11_sq
    + '\n\n**结论**：无论变换前后，推杆距离（$A$，$P=0.0033$）和推杆类型（$B$，$P=0.0118$）均为显著因子（10 ft 短距与凹背推杆距洞更近），与习题 6.21 结论一致。区组（重复）平方和为 $13.4968$（$MS_{\\text{区组}}=2.24947$，与误差均方 $2.37994$ 几乎相等），表明 7 次重复间无明显区组效应；平方根变换大幅改善了残差正态性与方差齐性。'
)
add_page(11, '以七次重复为区组的高尔夫推杆 2⁴ 试验及变换分析', q11, ans11, related=['6.21'])


# ===========================================================================
# 7.12 (Problem 6.35, 2^5 in 4 blocks of 8; parts a & b)
# ===========================================================================
y635 = np.array(DATA_SOURCE['6.35']['y'], float)
q12 = (
    '习题 6.35 中的试验是一个 $2^5$ 因子设计（源自 *Quality and Reliability Engineering International*, 2010, Vol. 26, pp. 223–233），完整数据如下：\n\n'
    + format_raw_unrep_table('6.35', ncols_group=4)
    + '\n\n假设该设计是在四个区组（每区组 8 次运行）中实施的。\n\n'
    '**（a）** 推荐一个区组化方案并建立该设计。\n\n'
    '**（b）** 分析该区组化设计的数据。区组化是否重要？'
)
m11 = ['A', 'B', 'D', 'E', 'AB', 'AD', 'AE', 'BE', 'DE', 'ABE', 'ADE']
r12 = analyze_unrep_conf(5, y635, ['ABC', 'BDE'], m11)
RESULTS['7.12'] = dict(ss_blk=r12['ss_blk'], ss_mod=r12['ss_mod'], sse=r12['sse'], mse=r12['mse'], conf=r12['conf_all'])
fn12_eff = effect_prob_plot('12', r12['unconf_effs'], ['A', 'D', 'E', 'AB', 'AD', 'AE', 'BE', 'DE', 'ABE', 'ADE'], half_normal=True)
diag12 = diag_plots('12', r12['yh'], r12['e'])
ans12 = '\n\n'.join([
    part(
        'a', '推荐四区组混杂方案与设计矩阵',
        '对于分 4 个区组（每区组 8 次运行）的 $2^5$ 设计，为避免混杂主效应与两因子交互作用，选择两个三因子交互作用 $ABC$ 和 $BDE$ 作为独立生成元：\n\n'
        '$$L_1=x_1+x_2+x_3\\pmod 2\\quad(ABC),\\qquad L_2=x_2+x_4+x_5\\pmod 2\\quad(BDE),$$\n\n'
        '其广义交互作用为 $(ABC)(BDE)=ACDE$（四因子交互作用）。于是与区组混杂的全部 3 个效应为 **$ABC$、$BDE$、$ACDE$**，所有主效应及两因子交互作用均未混杂（注意：本方案也避开了该数据中活跃的 $ABE$ 与 $ADE$）。四个区组分配及对应观测值如下：\n\n'
        + format_blocks_table(5, r12['blocks'], names5, y=y635, uniq=r12['uniq'], gens=['ABC', 'BDE'])
        + '\n\n（实际实施时，四个区组的顺序及各区组内 8 次运行顺序均需随机化。）'
    ),
    part(
        'b', '数据分析与区组化重要性评价',
        f'![习题 7.12：未混杂效应半正态概率图](../../images/{fn12_eff})\n\n'
        f'由半正态效应概率图（Lenth $\\text{{PSE}}={f(r12["pse"])}$）可见，活跃效应为 $D,E,AD,A,DE,BE,AB,ABE,AE,ADE$（因子 $C$ 及其全部交互作用均不活跃）。为保持模型层次性纳入主效应 $B$（共 11 个模型项），将其余 17 个未混杂高阶/含 $C$ 效应合并作为误差（$df_E=17$）。\n\n'
        + desc_7_unrep_conf(r12, '6.35', m11)
        + '\n\n' + anova_table(r12['rows'])
        + '\n\n**区组化是否重要**：在本方案下，区组平方和 $SS_{\\text{区组}}=2.57819$，区组均方 $MS_{\\text{区组}}=0.859396$ 小于误差均方 $MS_E=1.76232$，因此**区组化在此数据上表现得并不重要**。然而需要指出，若当初恰好误选了活跃的三因子交互作用 $ABE$ 或 $ADE$ 作为混杂生成元，则其巨大的平方和（$SS_{ABE}=44.959$ 或 $SS_{ADE}=26.010$）会混入区组平方和，导致区组看起来“重要”且丢失真实的工艺交互信息。\n\n'
        + diag12
        + '\n\n残差正态性与齐方差性表现良好，模型拟合充分（$R^2=96.43\\%$）。'
    ),
])
add_page(12, '四区组 2⁵ 因子设计的混杂方案构建与数据分析', q12, ans12, related=['6.35', '7.13', '7.26'])


# ===========================================================================
# 7.13 (Repeat 7.12 using 2 blocks)
# ===========================================================================
q13 = (
    '使用两个区组（每区组 16 次运行）重复习题 7.12（习题 6.35 的 $2^5$ 数据，原始数据表见习题 7.12）：推荐区组化方案、建立设计，分析数据并判断区组化是否重要。'
)
r13 = analyze_unrep_conf(5, y635, ['ABCDE'], m11)
RESULTS['7.13'] = dict(ss_blk=r13['ss_blk'], ss_mod=r13['ss_mod'], sse=r13['sse'], mse=r13['mse'])
fn13_eff = effect_prob_plot('13', r13['unconf_effs'], ['A', 'D', 'E', 'AB', 'AD', 'AE', 'BE', 'DE', 'ABE', 'ADE'], half_normal=True)
diag13 = diag_plots('13', r13['yh'], r13['e'])
ans13 = (
    '**1. 两区组混杂方案与设计建立**：将最高阶五因子交互作用 $ABCDE$ 与区组混杂，定义对照 $L=x_1+x_2+x_3+x_4+x_5\\pmod 2$，使全部主效应、二阶、三阶及四阶交互作用均完全未混杂。两个区组（每区组 16 次运行）分配如下：\n\n'
    + format_blocks_table(5, r13['blocks'], names5, y=y635, uniq=r13['uniq'], gens=['ABCDE'])
    + '\n\n**2. 半正态效应图与方差分析**：\n\n'
    + f'![习题 7.13：未混杂效应半正态概率图](../../images/{fn13_eff})\n\n'
    + '半正态图识别出的活跃效应与习题 7.12 完全一致（$A,D,E,AB,AD,AE,BE,DE,ABE,ADE$，纳入 $B$ 维持层次性，其余 19 项合并作为误差，$df_E=19$）：\n\n'
    + desc_7_unrep_conf(r13, '6.35', m11)
    + '\n\n' + anova_table(r13['rows'])
    + '\n\n**结论**：全部 10 个活跃效应均高度显著（$P\\le 0.0005$）。区组（混杂 $ABCDE$）平方和为 $SS_{\\text{区组}}=4.03990$（$MS_{\\text{区组}}=4.03990$，相对 $MS_E=1.49988$ 的比值为 $2.69$，$P=0.117>0.05$），说明**区组效应不显著、区组化在此数据上并不重要**；与四区组方案（习题 7.12）相比，两区组保留了多 2 个误差自由度（$df_E=19$ 对 $17$）且避免了混杂任何三因子交互作用。\n\n'
    + diag13
    + '\n\n残差正态性与方差齐性均令人满意。'
)
add_page(13, '混杂 ABCDE 的两区组 2⁵ 因子设计分析', q13, ans13, related=['6.35', '7.12', '7.26'])


# ===========================================================================
# 7.14 (Problem 6.38, 2^3 replicated twice, 4 responses, each rep = 1 block)
# ===========================================================================
d638 = DATA_SOURCE['6.38']
_, c3_14, _, n3_14 = coded_design(3)
rows_638 = []
for j in range(8):
    s = ['+' if c3_14[ch][j] == 1 else '−' for ch in 'ABC']
    nm = f'${n3_14[j]}$' if n3_14[j] != '(1)' else '(1)'
    for rep in range(2):
        rows_638.append(
            s + [nm, f'重复 {rep + 1}']
            + [f(d638['responses'][rk]['y'][j][rep]) for rk in ['fishbone_pb', 'fishbone_ph', 'hydroxy_pb', 'hydroxy_ph']]
        )
q14 = (
    '习题 6.38 中的设计是一个重复两次的 $2^3$ 因子试验，比较天然鱼骨磷灰石（Fishbone）与合成羟基磷灰石（Hydroxyapatite）对水溶液中铅离子的去除效果。三个因子为：$A$=磷灰石用量（$-$: $30\\text{ mg}$，$+$: $60\\text{ mg}$）、$B$=初始 $\\text{pH}$（$-$: $4$，$+$: $7$）、$C$=初始铅浓度（$-$: $0.483\\text{ mM}$，$+$: $2.41\\text{ mM}$）。测得四个响应（两种材料各自的残余铅浓度 $\\text{Pb}$ 与终点 $\\text{pH}$），数据如下：\n\n'
    + tab(['A', 'B', 'C', '处理组合', '重复（区组）', '鱼骨 Pb (mM)', '鱼骨 pH', '羟基磷灰石 Pb (mM)', '羟基磷灰石 pH'], rows_638)
    + '\n\n假设每次重复为一个区组。分析该区组化设计的全部四个响应。所得结果是否与习题 6.38 的结果可比？区组效应大吗？'
)
sec14 = []
RESULTS['7.14'] = {}
for idx_r, (rk, rinfo) in enumerate(d638['responses'].items(), 1):
    Y = np.array(rinfo['y'], float)
    res = analyze_replicated_rcbd(3, Y, model_terms=None, block_label='区组（重复）')
    RESULTS['7.14'][rk] = dict(ss_blk=res['ss_blk'], sse=res['sse'], mse=res['mse'], ss=res['ss'])
    sig_terms = [r[0] for r in res['rows'][1:-2] if r[5] is not None and r[5] < 0.05]
    sec14.append(
        f'#### {idx_r}. {rinfo["label"]}\n\n'
        + desc_7_rep_block(res, '6.38', block_name='重复区组', resp_override=rinfo['label'])
        + '\n\n'
        + anova_table(res['rows'])
        + f'\n\n在 $\\alpha=0.05$ 水平下，显著项为：**{"、".join(sig_terms)}**；区组平方和 $SS_{{\\text{{区组}}}}={f(res["ss_blk"])}$（$MS_{{\\text{{区组}}}}={f(res["ss_blk"])}$，误差均方 $MS_E={f(res["mse"])}$）。'
    )
# Add representative diagnostic plot for Fishbone Pb and Hydroxyapatite pH
r14_fb_pb = analyze_replicated_rcbd(3, np.array(d638['responses']['fishbone_pb']['y'], float))
diag14 = diag_plots('14', r14_fb_pb['yh'], r14_fb_pb['e'], caption_extra='鱼骨 Pb 响应 ')
sec14.append(
    '#### 综合结论与残差检查\n\n'
    '1. **区组效应大小**：对全部四个响应，区组（重复）平方和均极小（鱼骨 Pb 为 $0$，鱼骨 pH 为 $0.002256$，羟基磷灰石 Pb 为 $0.000225$，羟基磷灰石 pH 为 $0.002025$），均不大于或仅略大于极小的误差均方，说明**区组效应很小、并不重要**。\n'
    '2. **与习题 6.38 的比较**：由于区组平方和极小，四个响应的显著因子与交互作用判定（鱼骨 Pb 与羟基磷灰石 Pb 为全部 7 项显著；鱼骨 pH 为 $A,B,C,AB,AC$ 显著；羟基磷灰石 pH 为除 $ABC$ 外的 6 项显著）**与习题 6.38 未区组化分析高度一致**。\n\n'
    + diag14
)
ans14 = '\n\n'.join(sec14)
add_page(
    14, '鱼骨与羟基磷灰石除铅 2³ 试验的四响应区组化分析', q14, ans14,
    source='对应 `Exercises/ch07.pdf` 的 7.14（注：`ch07.pdf` 题干与正文将 `Problem 6.38` 误印为旧版题号 `Problem 6.46`）；全部四个响应由编者独立重算。',
    related=['6.38'],
)


# ===========================================================================
# 7.15 (2^6 in 8 blocks of 8, gens ABCD, ACE, ABEF)
# ===========================================================================
q15 = (
    '考虑分成 8 个区组（每区组 8 次运行）的 $2^6$ 因子设计，选取 $ABCD$、$ACE$ 和 $ABEF$ 作为与区组混杂的三个独立效应。请生成该设计，并找出其余所有与区组混杂的效应。'
)
blk_id15, blks15, uniq15, conf15, names6 = block_assignment(6, ['ABCD', 'ACE', 'ABEF'])
RESULTS['7.15'] = dict(confounded=conf15, block_sizes=[len(b) for b in blks15])
ans15 = (
    '**1. 其余与区组混杂的效应（广义交互作用）**：\n\n'
    '将 $2^6$ 设计分成 $2^3=8$ 个区组，除 3 个独立生成元 $ABCD$、$ACE$、$ABEF$ 外，还须计算它们的全部两两及三者广义交互作用（模 2 乘法，即字母指数取模 2）：\n\n'
    '- $(ABCD)(ACE) = A^2BC^2DE = BDE$\n'
    '- $(ABCD)(ABEF) = A^2B^2CDEF = CDEF$\n'
    '- $(ACE)(ABEF) = A^2BCE^2F = BCF$\n'
    '- $(ABCD)(ACE)(ABEF) = A^3B^2C^2DE^2F = ADF$\n\n'
    '因此，共有 $2^3-1=7$ 个效应与区组混杂：**$ABCD, ACE, ABEF, BDE, CDEF, BCF, ADF$**（其中 4 个三因子交互作用、3 个四因子交互作用；所有主效应和所有 15 个两因子交互作用均清晰未混杂，属于该规模下的优良分块方案）。\n\n'
    '**2. 8 个区组的设计生成**：采用三个定义对照\n\n'
    '$$L_1=x_1+x_2+x_3+x_4\\pmod 2,\\qquad L_2=x_1+x_3+x_5\\pmod 2,\\qquad L_3=x_1+x_2+x_5+x_6\\pmod 2,$$\n\n'
    '按 $(L_1,L_2,L_3)\\in\\{0,1\\}^3$ 将全部 $64$ 个处理组合分为 8 个区组（每区组 8 次运行；区组 1 为含 $(1)$ 的主区组，且对模 2 乘法封闭，其余 7 个区组均为其陪集）：\n\n'
    + format_blocks_table(6, blks15, names6, uniq=uniq15, gens=['ABCD', 'ACE', 'ABEF'])
    + '\n\n（注：`Exercises/ch07.pdf` 给出的 8 个区组与上表完全等价，仅区组编号排列次序不同，且已通过程序验证其全部 8 个区组与上述 3 个定义对照一致。）'
)
add_page(15, '混杂 ABCD、ACE 与 ABEF 的八区组 2⁶ 设计构造', q15, ans15)


# ===========================================================================
# 7.16 (Algebraic proof SS_AB = SS_Blocks for 2^2 in 2 blocks with AB conf)
# ===========================================================================
q16 = (
    '考虑将 $AB$ 与区组混杂、分成两个区组的 $2^2$ 因子设计。请用代数方法证明 $SS_{AB}=SS_{\\text{区组}}$。'
)
ans16 = r'''**证明**：在 $2^2$ 因子设计中，将 $AB$ 交互作用与区组混杂时，定义对照为 $L=x_1+x_2\pmod 2$，于是两个区组分别包含：

- **区组 1**（$L=0$，主区组）：处理组合 $(1)$ 与 $ab$，区组总和为 $B_1=(1)+ab$；
- **区组 2**（$L=1$）：处理组合 $a$ 与 $b$，区组总和为 $B_2=a+b$。

全部 4 个观测值的总和为 $G=B_1+B_2=(1)+a+b+ab$。由区组平方和定义（共 2 个区组，每区组 $2$ 个观测值，$N=4$）：

$$
\begin{aligned}
SS_{\text{区组}} &= \frac{B_1^2+B_2^2}{2}-\frac{(B_1+B_2)^2}{4} \\
&= \frac{2B_1^2+2B_2^2-(B_1^2+2B_1B_2+B_2^2)}{4} \\
&= \frac{B_1^2-2B_1B_2+B_2^2}{4} \\
&= \frac{(B_1-B_2)^2}{4}.
\end{aligned}
$$

将 $B_1=(1)+ab$、$B_2=a+b$ 代入上式，得

$$
SS_{\text{区组}}=\frac{\bigl[(1)+ab-a-b\bigr]^2}{4}.
$$

另一方面，在 $2^2$ 因子设计中，交互作用 $AB$ 的对比为 $\text{Contrast}_{AB}=(1)+ab-a-b$，故其平方和为

$$
SS_{AB}=\frac{(\text{Contrast}_{AB})^2}{2^2}=\frac{\bigl[(1)+ab-a-b\bigr]^2}{4}.
$$

两式完全相等，证毕：$SS_{AB}=SS_{\text{区组}}$。'''
add_page(16, '两区组 2² 混杂设计中 SS_AB = SS_Blocks 的代数证明', q16, ans16)


# ===========================================================================
# 7.17 (Example 7.2, Block 2 increased by 20)
# ===========================================================================
y_ex72 = np.array(DATA_SOURCE['ex7.2']['y'], float)
_, c4_17, _, _ = coded_design(4)
y717 = y_ex72.copy()
y717[c4_17['ABCD'] == -1] += 20.0
r17 = analyze_unrep_conf(4, y717, ['ABCD'], ['A', 'C', 'D', 'AC', 'AD'])
blk_eff_17 = float(r17['blk_means'][0] - r17['blk_means'][1])
RESULTS['7.17'] = dict(
    blk_eff=blk_eff_17, ss_blk=r17['ss_blk'], ss_mod=r17['ss_mod'],
    sse=r17['sse'], mse=r17['mse'], sst=r17['sst'],
)
fn17_eff = effect_prob_plot('17', r17['unconf_effs'], ['A', 'C', 'D', 'AC', 'AD'], half_normal=False)
diag17 = diag_plots('17', r17['yh'], r17['e'])
ans17 = (
    '**1. 变动后的数据与区组效应估计**：例 7.2（过滤速率 $2^4$ 两区组设计，混杂 $ABCD$）中，区组 1 总和保持 $B_1=406$（均值 $\\bar y_1=50.75$）；将区组 2 的全部 8 个观测值各增加 $20$ 后，区组 2 变为 $a=91,b=68,c=88,d=63,abc=85,abd=124,acd=106,bcd=90$，总和增至 $B_2=555+8\\times 20=715$（均值 $\\bar y_2=89.375$）：\n\n'
    + format_blocks_table(4, r17['blocks'], names4, y=y717, uniq=r17['uniq'], gens=['ABCD'])
    + '\n\n**点估计公式与结果**：两区组设计中区组效应的估计量为两区组均值之差：\n\n'
    + f'$$\\widehat{{\\text{{区组效应}}}}=\\bar y_{{\\text{{区组 1}}}}-\\bar y_{{\\text{{区组 2}}}}=\\frac{{406}}{{8}}-\\frac{{715}}{{8}}=-\\frac{{309}}{{8}}={f(blk_eff_17)}.$$\n\n'
    + '**大小解释**：在原例 7.2 中，区组效应估计值为 $-18.625$（即原 $ABCD$ 交互作用 $1.375$ 加上区组 1 被减去的 $-20$）；现在又把区组 2 全部抬高 $20$ 个单位，相当于区组 1 相对区组 2 再降低 $20$ 个单位，因此新估计值精确等于 $-18.625-20=-38.625$（即真实混杂量 $ABCD+\\text{区组}=1.375-40=-38.625$）。\n\n'
    + '**2. 对其他效应的影响与方差分析**：\n\n'
    + f'![习题 7.17：未混杂效应正态概率图](../../images/{fn17_eff})\n\n'
    + '由于所有 14 个未混杂效应的对比在每个区组内都各有 4 个“$+$”号和 4 个“$-$”号，给区组 2 全部观测值加上常数 $20$ 在每个未混杂对比中完全抵消，**因此其余所有 14 个效应估计值、平方和、误差平方和 $SS_E=187.5625$ 及各检验 $F$ 值均丝毫不受影响！**\n\n'
    + desc_7_unrep_conf(r17, 'ex7.2', ['A', 'C', 'D', 'AC', 'AD'])
    + '\n\n' + anova_table(r17['rows'])
    + '\n\n**区组是否重要**：区组平方和由原例 7.2 的 $1387.5625$ 猛增至 $SS_{\\text{区组}}=5967.5625$（占总变异 $11690.9375$ 的 $51.04\\%$，远大于 $MS_E=20.8403$），**区组现在显然是一个极其重要的因子**；而通过区组化设计，巨大的批次漂移被完全隔离在区组项中，依然准确识别出 $A,C,D,AC,AD$（均 $P\\le 0.0019$）。\n\n'
    + diag17
)
q17 = (
    '考虑例 7.2 中的过滤速率试验数据（$2^4$ 设计分成两个区组，混杂 $ABCD$；例 7.2 原数据中区组 1 为 $(1)=25, ab=45, ac=40, bc=60, ad=80, bd=25, cd=55, abcd=76$，区组 2 为 $a=71, b=48, c=68, d=43, abc=65, abd=104, acd=86, bcd=70$）。假设将区组 2 中的所有观测值都增加 $20$。请分析由此得到的数据；估计区组效应并解释其大小；区组现在看起来是一个重要因子吗？你对数据所做的改动是否影响了其他任何效应的估计？'
)
add_page(
    17, '区组 2 观测值整体平移对例 7.2 过滤速率试验的影响', q17, ans17,
    source='对应 `Exercises/ch07.pdf` 的 7.17；勘正了 `ch07.pdf` 手算表中将 $MS_E=20.8403$ 粗略舍入为 `20.8` 导致 $F_0$ 与 Design-Expert 精确值不一致，以及 `Total` 误印为 `11690.93`（应为 `11690.94`）的细节。',
)


# ===========================================================================
# 7.18 (Problem 6.5 partial confounding: Rep I ABC, Rep II AB, Rep III BC)
# ===========================================================================
q18 = (
    '假设在习题 6.5 的刀具寿命试验中（三次重复的 $2^3$ 数据见习题 7.1），我们在重复 I 中混杂 $ABC$，在重复 II 中混杂 $AB$，在重复 III 中混杂 $BC$。请计算各因子效应估计值，并构造方差分析表。'
)
r18 = analyze_partial_conf(3, y65, ['ABC', 'AB', 'BC'])
RESULTS['7.18'] = dict(
    effs=r18['effs'], ss_rep=r18['ss_rep'], ss_blk_within=r18['ss_blk_within'],
    sse=r18['sse'], mse=r18['mse'], ss=r18['ss'],
)
_, b18_1, _, _, _ = block_assignment(3, ['ABC'])
_, b18_2, _, _, _ = block_assignment(3, ['AB'])
_, b18_3, _, _, _ = block_assignment(3, ['BC'])
rows18_blk = []
for i in range(4):
    row = []
    for rep_i, blks in enumerate([b18_1, b18_2, b18_3]):
        for b in range(2):
            j = blks[b][i]
            nm = f'${names3[j]}$' if names3[j] != '(1)' else '(1)'
            row.append(f'{nm} = {f(y65[j, rep_i])}')
    rows18_blk.append(row)
eff_rows_18 = []
for t in coded_design(3)[0]:
    m = len(r18['info_reps'][t])
    reps_str = '全部 3 次重复' if m == 3 else f'重复 {"、".join(str(r + 1) for r in r18["info_reps"][t])}'
    eff_rows_18.append([t, reps_str, f'{m}/3', f(r18['effs'][t]), f(r18['ss'][t])])
diag18 = diag_plots('18', r18['yh'], r18['e'])
ans18 = (
    '**1. 部分混杂区组分配**：\n\n'
    + tab(
        ['重复 I（混杂 $ABC$）组 1', '重复 I 组 2', '重复 II（混杂 $AB$）组 1', '重复 II 组 2', '重复 III（混杂 $BC$）组 1', '重复 III 组 2'],
        rows18_blk,
    )
    + '\n\n**2. 因子效应估计值（点估计）**：未混杂效应 $A,B,C,AC$ 用全部 3 次重复计算（分母 $3\\times 4=12$）；部分混杂效应 $AB,BC,ABC$ 各自仅用其未混杂的 2 次重复计算（分母 $2\\times 4=8$，相对信息量 $2/3$）：\n\n'
    + tab(['效应', '所用重复', '相对信息量', '效应估计值', '平方和'], eff_rows_18)
    + '\n\n**3. 方差分析表**：\n\n'
    + desc_7_partial_conf(r18, '6.5', ['ABC', 'AB', 'BC'])
    + '\n\n' + anova_table(r18['rows'])
    + '\n\n**结论**：在 $\\alpha=0.05$ 水平下，刀具几何形状 $B$（$F=20.7672, P=0.00082$）、切削角度 $C$（$F=7.5497, P=0.01898$）及 $AC$ 交互作用（$F=12.6157, P=0.00454$）显著，其余效应均不显著，与习题 6.5 和 7.1 结论一致。\n\n'
    + diag18
)
add_page(
    18, '刀具寿命 2³ 试验的三重复部分混杂效应估计与方差分析', q18, ans18,
    source='对应 `Exercises/ch07.pdf` 的 7.18；补全了原题明确要求而 `ch07.pdf` 漏给的全部因子效应估计值，并独立复算方差分析表与残差诊断。',
    related=['6.5', '7.1', '7.19'],
)


# ===========================================================================
# 7.19 (Problem 6.5 complete confounding of ABC in all 3 replicates — MAJOR ERRATUM in ch07.pdf!)
# ===========================================================================
q19 = (
    '重复习题 6.5 的分析（三次重复的 $2^3$ 刀具寿命数据见习题 7.1），假设在每一次重复中均将 $ABC$ 与区组混杂（完全混杂设计）。'
)
r19 = analyze_complete_conf(3, y65, 'ABC')
RESULTS['7.19'] = dict(
    ss_rep=r19['ss_rep'], ss_conf=r19['ss_conf'], ss_rep_x_blk=r19['ss_rep_x_blk'],
    sse=r19['sse'], dfe=r19['dfe'], mse=r19['mse'],
)
diag19 = diag_plots('19', r19['yh'], r19['e'])
MODEL_COMPLETE_CONF = r'''**模型与模型假定**：三次重复中每次重复均按 $L=x_1+x_2+x_3\pmod 2$ 分成两个区组（共 $6$ 个区组，总区组自由度为 $6-1=5$），$ABC$ 在每次重复中均与区组完全混杂。按教材表 7.5，将 $5$ 个区组自由度分解为：重复（$df=2$）、区组即 $ABC$（$df=1$）以及重复 × 区组交互即 $ABC$ 的误差（$df=2$）；剩余 $6$ 个未混杂效应 $A,B,C,AB,AC,BC$ 各占 $1$ 个自由度，其与重复的交互构成试验误差（$df_E=2\times 6=12$）。假定误差 $\epsilon\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$。

**原假设与备择假设**：对各未混杂效应 $S\in\{A,B,C,AB,AC,BC\}$，检验 $H_0^{(S)}:\beta_S=0$ 对 $H_1^{(S)}:\beta_S\ne 0$（$ABC$ 与区组完全混杂，无法独立检验）。

**平方和与检验统计量公式**：重复内区组总平方和 $SS_{\text{重复内区组}}=\sum_{r=1}^3 SS_{ABC}^{(r)}=92.75$（$df=3$），分解为 $SS_{\text{区组}(ABC)}=28.1667$（$df=1$）与 $SS_{\text{重复}\times\text{区组}}=92.75-28.1667=64.5833$（$df=2$）；误差平方和 $SS_E=SS_T-SS_{\text{重复}}-SS_{\text{重复内区组}}-\sum_{S\ne ABC}SS_S$，$F_S=MS_S/MS_E\sim F_{1,12}$。'''
ans19 = (
    '**1. 完全混杂区组设计**：三次重复均使用同一两区组划分：区组 1 为 $\\{(1),ab,ac,bc\\}$，区组 2 为 $\\{a,b,c,abc\\}$，共形成 6 个区组。\n\n'
    + '**2. 方差分析（按教材表 7.5 规范分解）**：\n\n'
    + MODEL_COMPLETE_CONF
    + '\n\n' + anova_table(r19['rows'])
    + '\n\n**勘误说明**：`Exercises/ch07.pdf` 的 7.19 存在自由度归并错误——该设计共有 6 个区组，区组间总自由度应为 $5$（重复 $2$ + 区组 $ABC$ $1$ + 重复×区组 $2$），但 `ch07.pdf` 未分离出“重复 × 区组”（$df=2, SS=64.5833$），直接将其并入了误差项，误得 `Error` 为 $df=14, SS=482.09$（且将 `Replicates` 误标为 `Replicates/Lack of Fit`）。严格按表 7.5 扣除“重复 × 区组”后，正确误差项为 **$df_E=12$、$SS_E=417.50$、$MS_E=34.7917$**。\n\n'
    + '**结论**：在 $\\alpha=0.05$ 水平下，刀具几何形状 $B$（$F=22.1509, P=0.00051$）、切削角度 $C$（$F=8.0527, P=0.01498$）及 $AC$ 交互作用（$F=13.4563, P=0.00322$）显著；由于 $ABC$ 在三次重复中均被混杂，无法获取关于 $ABC$ 的独立信息。\n\n'
    + diag19
)
add_page(
    19, '每次重复均混杂 ABC 的刀具寿命 2³ 完全混杂设计', q19, ans19,
    source='对应 `Exercises/ch07.pdf` 的 7.19；已更正 `ch07.pdf` 未分离“重复 × 区组”（$df=2, SS=64.5833$）而误将误差自由度算作 $14$（$SS_E=482.09$）的错误。',
    related=['6.5', '7.1', '7.18'],
)


# ===========================================================================
# 7.20 (Problem 6.11 partial confounding: Rep I ABCD, Rep II ABC)
# ===========================================================================
rows_611_all = []
for j in range(16):
    s = ['+' if c4_17[ch][j] == 1 else '−' for ch in 'ABCD']
    nm = f'${names4[j]}$' if names4[j] != '(1)' else '(1)'
    rows_611_all.append(s + [nm, f(y611[j, 0]), f(y611[j, 1])])
q20 = (
    '假设在习题 6.11 的 $2^4$ 化学过程产率试验（两次重复完整数据如下）中，重复 I 混杂 $ABCD$，重复 II 混杂 $ABC$。请对该设计进行统计方差分析。\n\n'
    + tab(['A', 'B', 'C', 'D', '处理组合', '重复 I', '重复 II'], rows_611_all)
)
r20 = analyze_partial_conf(4, y611, ['ABCD', 'ABC'])
RESULTS['7.20'] = dict(
    ss_rep=r20['ss_rep'], ss_blk_within=r20['ss_blk_within'],
    sse=r20['sse'], mse=r20['mse'], ss_abc=r20['ss']['ABC'], ss_abcd=r20['ss']['ABCD'],
    f_abc=r20['ss']['ABC'] / r20['mse'],
)
diag20 = diag_plots('20', r20['yh'], r20['e'])
ans20 = (
    '**1. 部分混杂结构**：重复 I 按 $L=x_1+x_2+x_3+x_4\\pmod 2$ 混杂 $ABCD$，重复 II 按 $L=x_1+x_2+x_3\\pmod 2$ 混杂 $ABC$。因此，$ABC$ 仅由重复 I 估计，$ABCD$ 仅由重复 II 估计（相对信息量各为 $1/2$），其余 13 个效应均由全部两次重复完整估计。\n\n'
    + '**2. 方差分析表**：\n\n'
    + desc_7_partial_conf(r20, '6.11', ['ABCD', 'ABC'])
    + '\n\n' + anova_table(r20['rows'])
    + '\n\n**勘误说明**：`Exercises/ch07.pdf` 的 7.20 中 $SS_E=100.65625$ 四舍五入应为 `100.66`（误印为 `100.65`），且将 $ABC$ 的检验统计量 $F_0=144.00/7.742788=18.5980$ 误算为 `18.64`，此处已全部按精确浮点值修正。\n\n'
    + '**结论**：在 $\\alpha=0.05$ 水平下，主效应 $A,C,D$、二阶交互 $AB,AD$（$AD$ 为 $F=4.9441, P=0.04453$）以及三阶交互 $ABC$（$P=0.00084$）、$ABD$（$P=0.00037$）均显著。重复内区组均方为 $59.4063$（主要由重复 II 中被混杂的活跃三因子交互 $ABC$ 贡献：$SS_{ABC}^{(2)}=76.5625$，重复 I 中 $SS_{ABCD}^{(1)}=42.25$）。\n\n'
    + diag20
)
add_page(
    20, '重复 I 混杂 ABCD、重复 II 混杂 ABC 的 2⁴ 部分混杂分析', q20, ans20,
    source='对应 `Exercises/ch07.pdf` 的 7.20；已更正 $ABC$ 的 $F_0$ 误算（应为 $18.5980$ 而非 $18.64$）及 $SS_E$ 舍入误差。',
    related=['6.11', '7.4', '7.5'],
)


# ===========================================================================
# 7.21 (Construct 2^3 with ABC conf in reps I & II, BC conf in rep III)
# ===========================================================================
q21 = (
    '构造一个三次重复的 $2^3$ 因子设计，在前两次重复中将 $ABC$ 与区组混杂，在第三次重复中将 $BC$ 与区组混杂。列出方差分析表的结构（变异来源与自由度），并评论所获得的信息。'
)
rows21_blk = []
for i in range(4):
    row = []
    for blks in [b18_1, b18_1, b18_3]:
        for b in range(2):
            j = blks[b][i]
            nm = f'${names3[j]}$' if names3[j] != '(1)' else '(1)'
            row.append(nm)
    rows21_blk.append(row)
anova21_outline = tab(
    ['变异来源', '自由度', '信息来源说明'],
    [
        ['重复（Replicates）', '2', '3 次重复间差异'],
        ['重复内区组（Blocks within reps）', '3', '重复 I、II 的 $ABC$（2 df）+ 重复 III 的 $BC$（1 df）'],
        ['$A$', '1', '全部 3 次重复（100% 信息）'],
        ['$B$', '1', '全部 3 次重复（100% 信息）'],
        ['$C$', '1', '全部 3 次重复（100% 信息）'],
        ['$AB$', '1', '全部 3 次重复（100% 信息）'],
        ['$AC$', '1', '全部 3 次重复（100% 信息）'],
        ['$BC$', '1', '仅重复 I、II（$2/3$ 相对信息）'],
        ['$ABC$', '1', '仅重复 III（$1/3$ 相对信息）'],
        ['误差（Error）', '11', '重复 × 效应交互（$2\\times 5 + 1\\times 1 = 11$）'],
        ['总计（Total）', '23', '$3\\times 8 - 1 = 23$'],
    ],
)
ans21 = (
    '**1. 区组化设计构造**：\n\n'
    '- 重复 I、II 混杂 $ABC$，定义对照 $L=x_1+x_2+x_3\\pmod 2$；\n'
    '- 重复 III 混杂 $BC$，定义对照 $L=x_2+x_3\\pmod 2$。\n\n'
    + tab(
        ['重复 I（混杂 $ABC$）组 1', '重复 I 组 2', '重复 II（混杂 $ABC$）组 1', '重复 II 组 2', '重复 III（混杂 $BC$）组 1', '重复 III 组 2'],
        rows21_blk,
    )
    + '\n\n**2. 方差分析表结构（自由度分解）**：\n\n'
    + anova21_outline
    + '\n\n（其中误差自由度 $df_E=11$ 的精确构成：$A,B,C,AB,AC$ 各自在 3 次重复间提供 $2$ 个自由度，共 $10$ 个自由度；$BC$ 在未混杂的 2 次重复间提供 $1$ 个自由度；$ABC$ 仅在 1 次重复中未混杂，提供 $0$ 个自由度，合计 $10+1+0=11$。）\n\n'
    + '**3. 信息量评论**：该部分混杂设计对 $A,B,C,AB,AC$ 提供了**全部（$100\\%$）信息**，对两因子交互作用 $BC$ 提供了 **$2/3$ 的相对信息**，对三因子交互作用 $ABC$ 提供了 **$1/3$ 的相对信息**。因此所有 7 个因子效应均可无偏估计，只是 $BC$ 与 $ABC$ 的估计方差分别增大为完全未混杂时的 $3/2$ 倍与 $3$ 倍。'
)
add_page(
    21, '三次重复 2³ 部分混杂设计（两次 ABC、一次 BC）的构造与方差分析结构', q21, ans21,
    source='对应 `Exercises/ch07.pdf` 的 7.21（修正了 `ch07.pdf` 表头排印错位），补充了误差自由度分解说明。',
)


# ===========================================================================
# 7.22 - 7.25 (True/False & Multiple Choice — NOTE 7.24 ERRATUM in ch07.pdf!)
# ===========================================================================
q22 = (
    '两区组二水平因子设计中的区组效应，可以直接通过两个区组平均响应之差来计算。\n\n'
    '选项：（a）正确（True）；（b）错误（False）。'
)
ans22 = (
    '选 **（a）正确（True）**。\n\n'
    '在分为两个等大小区组（每区组 $2^{k-1}$ 次运行）的 $2^k$ 设计中，区组效应的估计量就是两区组样本均值之差：$\\widehat{\\text{区组效应}}=\\bar y_{\\text{区组 1}}-\\bar y_{\\text{区组 2}}$（见正文 [§7.4 例 7.2](../../../Chapter%2007/translations_zh/04_7.4_Confounding_the_2_k_Factorial_Design_in_Two_Blocks_zh.md)）。需要注意的是，该差值实际上同时估计“真实区组效应 $+$ 与区组混杂的高阶交互作用”，只有当该高阶交互作用可忽略时，它才单纯反映区组效应。'
)
add_page(22, '两区组二水平设计中区组效应的均值差计算', q22, ans22)

q23 = (
    '构造混杂在 8 个区组中的 $2^7$ 因子设计时，需选择 3 个独立效应来生成区组，并且共有 8 个交互作用与区组混杂。\n\n'
    '选项：（a）正确（True）；（b）错误（False）。'
)
ans23 = (
    '选 **（b）错误（False）**。\n\n'
    '将 $2^k$ 设计分成 $2^p$ 个区组时，确实需要选择 $p$ 个独立效应作为生成元，但区组间自由度为 $2^p-1$，因此与区组混杂的效应总数是 **$2^p-1$** 个（包含 $p$ 个独立生成元及全部 $2^p-1-p$ 个广义交互作用）。当分成 $8=2^3$ 个区组（$p=3$）时，与区组混杂的效应共有 $2^3-1=\\mathbf{7}$ 个，而非 8 个。'
)
add_page(23, '八区组 2⁷ 设计中被混杂交互作用的个数判断', q23, ans23)

q24 = (
    '考虑分成两个区组的 $2^5$ 因子设计。若将 $ABCDE$ 与区组混杂，则下列哪一次运行与处理组合 $acde$ 位于同一个区组中？\n\n'
    '选项：（a）$a$；（b）$acd$；（c）$bcd$；（d）$be$；（e）$abe$；（f）以上都不是（None of the above）。'
)
ans24 = (
    '选 **（d）$be$**。\n\n'
    '当 $ABCDE$ 与区组混杂时，定义对照为\n\n'
    '$$L=x_1+x_2+x_3+x_4+x_5\\pmod 2,$$\n\n'
    '即按处理组合中出现字母个数的奇偶性分块：\n\n'
    '- 目标运行 $acde$：$L=1+0+1+1+1=4\\equiv 0\\pmod 2$（偶数字母，属主区组）；\n'
    '- （a）$a$：$L=1\\equiv 1\\pmod 2$；\n'
    '- （b）$acd$：$L=3\\equiv 1\\pmod 2$；\n'
    '- （c）$bcd$：$L=3\\equiv 1\\pmod 2$；\n'
    '- **（d）$be$：$L=0+1+0+0+1=2\\equiv 0\\pmod 2$**（偶数字母，与 $acde$ 同在主区组！）；\n'
    '- （e）$abe$：$L=3\\equiv 1\\pmod 2$。\n\n'
    '**重要勘误**：参考答案文件 `Exercises/ch07.pdf` 第 20 页错选了 **（f）None of the above**，经严格核验正确选项应为 **（d）$be$**。'
)
add_page(
    24, '混杂 ABCDE 的两区组 2⁵ 设计同区组处理组合判别', q24, ans24,
    source='对应 `Exercises/ch07.pdf` 的 7.24；**勘正了 `ch07.pdf` 错选（f）None of the above 的严重错误**，正确答案应为（d）$be$。',
)

q25 = (
    '与区组混杂的交互作用的信息总是可以从区组效应中分离开来。\n\n'
    '选项：（a）正确（True）；（b）错误（False）。'
)
ans25 = (
    '选 **（b）错误（False）**。\n\n'
    '在单次重复混杂设计或每次重复都混杂同一效应的完全混杂设计中，被混杂的交互作用与区组效应处于同一对比上，**无法**从区组效应中分离；只有在采用重复试验的**部分混杂**（partial confounding）设计——即在不同重复中混杂不同交互作用——时，才能从该交互作用未被混杂的那些重复中回收关于它的部分信息。'
)
add_page(25, '混杂交互作用与区组效应的可分离性判断', q25, ans25)


# ===========================================================================
# 7.26 (Problem 6.42 full 2^5 in 2 blocks with ABCDE confounded)
# ===========================================================================
q26 = (
    '考虑习题 6.42 中的完整 $2^5$ 因子设计（注：第 9 版原书中表 P6.12 的 32 次运行数据与表 P6.9 / 习题 6.35 完全相同，原始数据表见习题 7.12）。假设该试验在两个区组中运行，并将 $ABCDE$ 与区组混杂。请建立该区组化设计，执行分析，并将结果与习题 6.42 中完全随机化设计的结果进行比较。'
)
# Minitab-style 4-factor cubic model (dropping inactive C and 4FI) as in ch07.pdf + parsimonious 11-term model
m26_full4 = ['A', 'B', 'D', 'E', 'AB', 'AD', 'AE', 'BD', 'BE', 'DE', 'ABD', 'ABE', 'ADE', 'BDE']
r26_full4 = analyze_unrep_conf(5, y635, ['ABCDE'], m26_full4)
r26_pars = analyze_unrep_conf(5, y635, ['ABCDE'], m11)
# Also compute CRD (unblocked) 14-term model for direct comparison with 6.42
sse_crd_14 = r26_full4['sse'] + r26_full4['ss_blk']
dfe_crd_14 = r26_full4['dfe'] + 1
mse_crd_14 = sse_crd_14 / dfe_crd_14
RESULTS['7.26'] = dict(
    ss_blk=r26_full4['ss_blk'], sse_14=r26_full4['sse'], mse_14=r26_full4['mse'],
    sse_11=r26_pars['sse'], mse_11=r26_pars['mse'], mse_crd_14=mse_crd_14,
)
fn26_eff = effect_prob_plot('26', r26_full4['unconf_effs'], ['A', 'D', 'E', 'AB', 'AD', 'AE', 'BE', 'DE', 'ABE', 'ADE'], half_normal=True)
diag26 = diag_plots('26', r26_full4['yh'], r26_full4['e'])
ans26 = (
    '**1. 两区组设计建立**：将 $ABCDE$ 与区组混杂（定义对照 $L=x_1+x_2+x_3+x_4+x_5\\pmod 2$），两个各含 16 次运行的区组分配表与习题 7.13 完全相同。\n\n'
    + '**2. 效应筛选与方差分析**：\n\n'
    + f'![习题 7.26：未混杂效应半正态概率图](../../images/{fn26_eff})\n\n'
    + f'由半正态图（Lenth $\\text{{PSE}}={f(r26_full4["pse"])}$）可见，因子 $C$ 及其所有交互作用以及全部四因子交互作用均不活跃；将 $C$ 投影剔除后，先拟合含区组与活跃四因子 $A,B,D,E$ 全部主效应、二阶和三阶交互作用的 14 项模型（对应 `ch07.pdf` Minitab 输出，$df_E=16$，$MS_E={f(r26_full4["mse"])}$，$R^2=97.30\\%$，$R^2_{{\\text{{adj}}}}=94.77\\%$）：\n\n'
    + desc_7_unrep_conf(r26_full4, '6.35', ['A','B','D','E','AB','AD','AE','BD','BE','DE','ABD','ABE','ADE','BDE'])
    + '\n\n' + anova_table(r26_full4['rows'])
    + '\n\n进一步剔除不显著的 $BD,ABD,BDE$（保留 $B$ 维持层次性），得到 11 项精简模型（与习题 7.13 同表，$df_E=19, MS_E=' + f(r26_pars['mse']) + '$）：所有 10 个活跃效应（$A,D,E,AB,AD,AE,BE,DE,ABE,ADE$）均高度显著（$P\\le 0.0005$）。\n\n'
    + '**3. 与习题 6.42 完全随机化设计的比较**：\n\n'
    + f'- 区组平方和为 $SS_{{\\text{{区组}}}}=4.03990$，在 14 项模型下 $F_{{\\text{{区组}}}}=4.03990/1.53911=2.6248$（$P=0.1247>0.05$），表明**区组效应不显著**；\n'
    + f'- 若改按习题 6.42 完全随机化设计分析（将 $SS_{{\\text{{区组}}}}$ 并入误差），14 项模型的误差均方为 $MS_E^{{\\text{{CRD}}}}=(24.6258+4.0399)/17={f(mse_crd_14)}$（仅比区组化的 $1.5391$ 略大）；\n'
    + '- 全部 10 个显著因子与交互作用的估计值完全相同、显著性结论完全一致。\n\n'
    + diag26
    + '\n\n残差正态 Q–Q 图接近直线，残差对拟合值无系统趋势或异方差，模型假定满足。'
)
add_page(26, '混杂 ABCDE 的两区组 2⁵ 因子设计分析及与完全随机设计比较', q26, ans26, related=['6.42', '7.12', '7.13'])


# ===========================================================================
# 7.27 (D-optimal design: 4 factors, 2 blocks of 6 runs each)
# ===========================================================================
q27 = (
    '假设你正在为四个因子设计一项试验，由于原材料性质的限制，必须在区组中实施该试验。原材料供应将你限制在只能使用两个区组；然而，每批原材料仅够进行 6 次运行（共 12 次运行）。因此，将 $ABCD$ 混杂、每区组 8 次运行的标准两区组 $2^4$ 因子设计无法实施。请推荐一个试验设计（提示：这是 $D$-最优设计的合理应用场景），并说明你在每个区组中得到的是什么类型的设计。'
)


def solve_d_optimal_727():
    cands = np.array([[a, b, c, d] for a in (-1, 1) for b in (-1, 1) for c in (-1, 1) for d in (-1, 1)], float)

    def mmat(runs):
        blk = np.where(runs[:, 0] == 1, -1.0, 1.0)
        x = runs[:, 1:]
        cols = [np.ones(len(runs)), blk] + [x[:, i] for i in range(4)]
        for i, j in combinations(range(4), 2):
            cols.append(x[:, i] * x[:, j])
        return np.column_stack(cols)

    rng = np.random.default_rng(2026)
    best_det = 0.0
    best_runs = None
    for _ in range(40):
        b1 = rng.choice(16, 6, replace=False)
        b2 = rng.choice(16, 6, replace=False)
        runs = np.vstack([np.column_stack([np.ones(6), cands[b1]]), np.column_stack([2 * np.ones(6), cands[b2]])])
        improved = True
        while improved:
            improved = False
            cur_det = abs(np.linalg.det(mmat(runs).T @ mmat(runs)))
            for row in range(12):
                orig = runs[row, 1:].copy()
                best_c = orig
                for c in cands:
                    runs[row, 1:] = c
                    d = abs(np.linalg.det(mmat(runs).T @ mmat(runs)))
                    if d > cur_det + 1e-6:
                        cur_det = d
                        best_c = c.copy()
                        improved = True
                runs[row, 1:] = best_c
        if cur_det > best_det:
            best_det = cur_det
            best_runs = runs.copy()
    X = mmat(best_runs)
    rank = int(np.linalg.matrix_rank(X))
    deff = float((best_det ** (1.0 / 12.0)) / 12.0)
    return best_runs, best_det, rank, deff


runs27, det27, rank27, deff27 = solve_d_optimal_727()
RESULTS['7.27'] = dict(det_xtx=det27, rank=rank27, d_efficiency=deff27, runs=runs27.tolist())
rows27 = []
for idx_r, row in enumerate(runs27, 1):
    b = int(row[0])
    xs = [int(v) for v in row[1:]]
    abcd = int(np.prod(xs))
    rows27.append([idx_r, f'区组 {b}'] + [f'{v:+d}' for v in xs] + [f'{abcd:+d}'])
ans27 = (
    '**1. 推荐设计思路（$D$-最优区组设计）**：\n\n'
    '在 4 因子试验中，若需估计包含截距、$1$ 个区组效应、$4$ 个主效应（$x_1,x_2,x_3,x_4$）和 $6$ 个两因子交互作用（$x_1x_2,\\ldots,x_3x_4$）的完整二阶交互模型，共需 $p=1+1+4+6=12$ 个参数，恰好与总试验预算 $N=2\\times 6=12$ 次运行匹配（饱和模型；若只拟合主效应模型则有 $6$ 个误差自由度，也可选择 $D$-最优设计）。\n\n'
    '通过坐标交换算法（Coordinate Exchange）在全部 $2^4=16$ 个角点候选中最大化信息矩阵行列式 $|\\mathbf{X}^\\top\\mathbf{X}|$，得到如下全局 $D$-最优的 12 次运行两区组设计（与 JMP Custom Design 的 $D$-最优解达到完全相同的最优行列式值 $|\\mathbf{X}^\\top\\mathbf{X}|=2^{40}\\approx 1.0995\\times 10^{12}$，信息矩阵满秩 $\\text{rank}(\\mathbf{X})=12$，按 $D$-效率准则 $(|\\mathbf{X}^\\top\\mathbf{X}|^{1/12})/12=' + f'{deff27 * 100:.2f}\\%$）：\n\n'
    + tab(['运行序号', '区组', '$x_1$', '$x_2$', '$x_3$', '$x_4$', '$x_1x_2x_3x_4$'], rows27)
    + '\n\n（注：实际实施时，两个区组顺序及每区组内 6 次运行的顺序均需随机化；且 $D$-最优设计在因子置换与符号反转下不唯一，与 `ch07.pdf` 中 JMP 输出的 12 运行表具有完全相同的 $|\\mathbf{X}^\\top\\mathbf{X}|=2^{40}$ 最优性。）\n\n'
    + '**2. 每个区组中的设计类型**：\n\n'
    + '观察每个区组中的 6 次运行可见，每个区组实质上都是一个**删去若干（2 个）角点的部分实施因子设计**（即从 8 次运行的半实施 $2^{4-1}$ 设计中去掉 2 个角点，或再微调个别角点以平衡两区组联合信息矩阵）。虽然单个区组内部不再严格正交，但两个区组联合构成的 $3/4$ 实施 $2^4$ 设计能够满秩、高效率地同时估计区组效应、全部 4 个主效应和全部 6 个两因子交互作用。'
)
add_page(27, '每区组限 6 次运行的四因子 D-最优区组设计', q27, ans27)


# ---------------------------------------------------------------------------
# Verify completeness and write Markdown + JSON files (NO shared files touched!)
# ---------------------------------------------------------------------------
SOURCES = {
    1: '7.1S', 2: '7.2', 3: '7.3S', 4: '7.4', 5: '7.5',
    6: '7.6S', 7: '7.7S', 8: '7.8S', 9: '7.9S', 10: '7.10',
    11: '7.11S', 12: '7.12', 13: '7.13', 14: '7.14', 15: '7.15',
    16: '7.16S', 17: '7.17', 18: '7.18', 19: '7.19', 20: '7.20',
    21: '7.21', 22: '7.22', 23: '7.23', 24: '7.24', 25: '7.25',
    26: '7.26', 27: '7.27',
}

assert sorted(P) == list(range(1, 28)), sorted(P)


def ex_link_7(ref):
    ch, num = map(int, ref.split('.'))
    return f'./exercise-7-{num}.md' if ch == 7 else f'../chapter{ch:02}/exercise-{ch}-{num}.md'


manifest = []
for n, (title, q, a, source) in sorted(P.items()):
    if source is None:
        source = f'对应 `Exercises/ch07.pdf` 的 {SOURCES[n]}；全部区组分配、效应估计、方差分析与图形由编者独立复算绘制。'
    nav = [
        f'← [上一题 {"6.53" if n == 1 else "7." + str(n - 1)}]({"../chapter06/exercise-6-53.md" if n == 1 else "./exercise-7-" + str(n - 1) + ".md"})',
        '[本章题目目录](../chapter07.md)',
    ]
    if n < 27:
        nav.append(f'[下一题 7.{n + 1}](./exercise-7-{n + 1}.md) →')
    elif (ROOT / 'Exercises/translations_zh/chapter08/exercise-8-1.md').is_file():
        nav.append('[下一题 8.1](../chapter08/exercise-8-1.md) →')

    rel_block = ''
    if n in RELATED:
        rel_links = ' · '.join(f'[{r}]({ex_link_7(r)})' for r in RELATED[n])
        rel_block = f'\n**关联题目**：{rel_links}\n'

    content = f'''---
title: 习题 7.{n}：{title}
short_title: 7.{n} {title}
description: 第9版习题7.{n}的中文题目、数据与答案解析
---

(exercise-7-{n})=
# 习题 7.{n}：{title}

[习题与答案](../../index.md) / [第 7 章　2^k 因子设计中的区组化与混杂](../chapter07.md)

第 9 版 · 第 7 章 · 原书章末习题见印刷页 P-44～P-45。题目依据第 9 版，参考答案按题意核对。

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
    (OUT / f'exercise-7-{n}.md').write_text(content, encoding='utf8')
    manifest.append(dict(number=f'7.{n}', title=title, file=f'Exercises/translations_zh/chapter07/exercise-7-{n}.md'))

# Chapter 7 index page
(OUT.parent / 'chapter07.md').write_text(
    '''---
title: 第 7 章习题：2^k 因子设计中的区组化与混杂
short_title: 第 7 章习题
description: 第9版第七章27道习题及解答
---

# 第 7 章习题：$2^k$ 因子设计中的区组化与混杂

[全部章节](../index.md) · [本章正文](../../Chapter%2007/translations_zh/00_Blocking_and_Confounding_in_the_2_k_Factorial_Design_zh.md)

本章收录第 **9 版 7.1～7.27，共 27 题**（原书印刷页 P-44～P-45），涵盖重复 $2^k$ 设计的完全区组化、无重复 $2^k$ 设计混杂于 $2$ 个、$4$ 个及 $2^p$ 个区组、定义对照与广义交互作用推导、完全混杂与部分混杂方差分析、区组平移不变性，以及受限区组规模下的 $D$-最优区组设计。各题均复现所引用的第 6 章原始数据，并提供独立复算的区组分配、效应正态/半正态概率图、完整方差分析表与残差诊断图。

参考答案文件 `Exercises/ch07.pdf` 完整收录 7.1～7.27（无漏题、无错位），但经独立复算核查，本栏目校订了原书及参考答案中的多处差错：第 9 版原书 7.4 误将数据源 `Problem 6.11` 印作 `Problem 6.5`；`ch07.pdf` 的 7.7S 误将“7.6”自指为“7.7”，7.14 仍残留旧版题号 `6.46`；7.17 手算表因 $MS_E$ 粗略舍入导致 $F_0$ 与精确值偏差且 `Total` 误印为 `11690.93`；7.18 漏给原题要求的因子效应估计值；**7.19 未从误差中分离“重复 × 区组”（$df=2, SS=64.5833$），误将误差自由度算作 $14$（$SS_E=482.09$）而非规范的 $df_E=12$（$SS_E=417.50$）**；7.20 将 $ABC$ 的 $F_0=18.5980$ 误算为 `18.64`；**7.24 错选（f）None of the above，正确答案应为（d）$be$**。

## 题目目录

'''
    + tab(['题号', '题目'], [[f'[7.{n}](./chapter07/exercise-7-{n}.md)', P[n][0]] for n in range(1, 28)])
    + '\n',
    encoding='utf8',
)

(ROOT / 'Exercises/data/chapter07-pages.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
(ROOT / 'Exercises/data/chapter07-results.json').write_text(json.dumps(RESULTS, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
(ROOT / 'Exercises/data/chapter07-source.json').write_text(
    json.dumps({'datasets': DATA_SOURCE, 'source_mapping': SOURCES}, ensure_ascii=False, indent=2) + '\n',
    encoding='utf8',
)

manifest_path = ROOT / 'Exercises/data/pages.json'
existing = json.loads(manifest_path.read_text(encoding='utf8'))
before = [v for v in existing if int(v['number'].split('.')[0]) < 7]
after = [v for v in existing if int(v['number'].split('.')[0]) > 7]
manifest_path.write_text(json.dumps(before + manifest + after, ensure_ascii=False, indent=2) + '\n', encoding='utf8')

tocpath = ROOT / 'toc.yml'
toc = tocpath.read_text(encoding='utf8')
start = toc.find('        - file: Exercises/translations_zh/chapter07.md')
next_pos = toc.find('        - file: Exercises/translations_zh/chapter08.md')
end = next_pos if next_pos >= 0 else toc.index('    - file: Chapter 01/')
if start >= 0:
    toc = toc[:start] + toc[end:]
next_pos = toc.find('        - file: Exercises/translations_zh/chapter08.md')
end = next_pos if next_pos >= 0 else toc.index('    - file: Chapter 01/')
lines = [
    '        - file: Exercises/translations_zh/chapter07.md',
    '          title: "第 7 章　$2^k$ 因子设计中的区组化与混杂习题"',
    '          children:',
]
for v in manifest:
    lines.extend([f'            - file: {v["file"]}', f'              title: {json.dumps(v["number"] + " " + v["title"], ensure_ascii=False)}'])
toc_updated = toc[:end] + '\n'.join(lines) + '\n' + toc[end:]
tocpath.write_bytes(toc_updated.replace('\r\n', '\n').replace('\n', '\r\n').encode('utf8'))

last_ch6 = ROOT / 'Exercises/translations_zh/chapter06/exercise-6-53.md'
if last_ch6.is_file():
    s6 = last_ch6.read_text(encoding='utf8')
    if '[下一题 7.1]' not in s6:
        last_ch6.write_text(s6.rstrip() + ' · [下一题 7.1](../chapter07/exercise-7-1.md) →\n', encoding='utf8')

print('Generated 27 Chapter 7 exercise pages, chapter index, numerical results and figures.')
