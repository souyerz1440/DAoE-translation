"""Recompute and publish ninth-edition Chapter 6 exercises. Run with .venv-book Python."""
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

OUT = ROOT / 'Exercises/translations_zh/chapter06'
OUT.mkdir(parents=True, exist_ok=True)
IMG = ROOT / 'Exercises/images'
IMG.mkdir(parents=True, exist_ok=True)

font_manager.fontManager.addfont(str(ROOT / 'LXGWWenKai-Regular.ttf'))
FONT = FontProperties(fname=str(ROOT / 'LXGWWenKai-Regular.ttf'))
plt.rcParams.update({
    'font.family': FONT.get_name(),
    'axes.unicode_minus': False,
    'font.size': 10,
})

COLORS = ['#1f5a96', '#d64933', '#2a8f5e', '#8e44ad', '#e67e22', '#16a085']
RESULTS = {}
SOURCE_DATA = {}
P = {}
RELATED = {}


def f(x, sig=6):
    val = float(x)
    if abs(val) < 1e-12:
        val = 0.0
    return f'{val:.{sig}g}'


def fp(p):
    val = float(p)
    if val < 1e-4:
        return '< 0.0001'
    return f'{val:.4f}'


def tab(head, rows):
    return '\n'.join(
        ['| ' + ' | '.join(head) + ' |', '| ' + ' | '.join(['---'] * len(head)) + ' |']
        + ['| ' + ' | '.join(map(str, r)) + ' |' for r in rows]
    )


def part(letter, title, text):
    return f'### （{letter}）{title}\n\n{text}'


def add_page(n, title, q, a, source=None, related=None):
    P[n] = (title, q, a, source)
    if related:
        RELATED[n] = related


# ---------------------------------------------------------------------------
# Core 2^k factorial design analysis engine
# ---------------------------------------------------------------------------
def design_2k(k):
    """Standard Yates-order coded matrix (2^k, k) and term names/columns."""
    n_runs = 1 << k
    letters = [chr(ord('A') + i) for i in range(k)]
    X_main = np.zeros((n_runs, k), dtype=float)
    for r in range(n_runs):
        for j in range(k):
            X_main[r, j] = 1.0 if ((r >> j) & 1) else -1.0
    run_labels = []
    for r in range(n_runs):
        lbl = ''.join(letters[j].lower() for j in range(k) if ((r >> j) & 1))
        run_labels.append(lbl if lbl else '(1)')
    terms = []
    cols = []
    for order in range(1, k + 1):
        for comb in combinations(range(k), order):
            terms.append(''.join(letters[j] for j in comb))
            col = np.ones(n_runs, dtype=float)
            for j in comb:
                col = col * X_main[:, j]
            cols.append(col)
    return X_main, run_labels, terms, np.column_stack(cols)


def lenth_stats(effects):
    """Lenth (1989) PSE, ME, SME for unreplicated 2^k effects."""
    abse = np.abs(np.asarray(effects, dtype=float))
    s0 = 1.5 * np.median(abse)
    trimmed = abse[abse < 2.5 * s0]
    pse = 1.5 * np.median(trimmed) if len(trimmed) > 0 else s0
    m = len(abse)
    df = m / 3.0
    me = float(stats.t.ppf(0.975, df) * pse)
    gamma = (1.0 + 0.95 ** (1.0 / m)) / 2.0
    sme = float(stats.t.ppf(gamma, df) * pse)
    return dict(s0=float(s0), pse=float(pse), me=me, sme=sme)


def analyze_2k(y_fact, k, active_terms=None, center=None, key=None):
    """
    Analyze replicated or unreplicated 2^k design, optionally with center points.
    y_fact: shape (2^k,) or (2^k, n_rep) in standard Yates order.
    center: optional 1D array of center point responses.
    active_terms: list of term names in the fitted model (None = all 2^k-1 terms).
    """
    y_arr = np.asarray(y_fact, dtype=float)
    if y_arr.ndim == 1:
        y_mat = y_arr[:, None]
    else:
        y_mat = y_arr
    n_runs, n_rep = y_mat.shape
    assert n_runs == (1 << k)
    nF = n_runs * n_rep

    X_main, run_labels, all_terms, C_mat = design_2k(k)
    y_cell_mean = y_mat.mean(axis=1)
    yF_mean = float(y_mat.mean())

    # Contrasts, effects, SS for all 2^k - 1 terms
    effects = {}
    ss_map = {}
    for idx, t in enumerate(all_terms):
        col = C_mat[:, idx]
        eff = float(np.dot(col, y_cell_mean) / (n_runs / 2.0))
        ss = float((nF / 4.0) * (eff ** 2))
        effects[t] = eff
        ss_map[t] = ss

    ss_fact_total = float(np.sum((y_mat - yF_mean) ** 2))
    ss_pe_fact = float(np.sum((y_mat - y_cell_mean[:, None]) ** 2))
    df_pe_fact = n_runs * (n_rep - 1)

    has_center = center is not None and len(center) > 0
    if has_center:
        yC = np.asarray(center, dtype=float)
        nC = len(yC)
        yC_mean = float(yC.mean())
        ss_curv = float(nF * nC * (yF_mean - yC_mean) ** 2 / (nF + nC))
        ss_pe_center = float(np.sum((yC - yC_mean) ** 2))
        df_pe_center = nC - 1
        y_all = np.concatenate([y_mat.ravel(), yC])
    else:
        yC = np.array([], dtype=float)
        nC = 0
        yC_mean = None
        ss_curv = 0.0
        ss_pe_center = 0.0
        df_pe_center = 0
        y_all = y_mat.ravel()

    N_tot = len(y_all)
    y_grand = float(y_all.mean())
    ss_total = float(np.sum((y_all - y_grand) ** 2))

    if active_terms is None:
        sel = list(all_terms)
    else:
        sel = list(active_terms)

    ss_model = sum(ss_map[t] for t in sel)
    df_model = len(sel)

    dropped = [t for t in all_terms if t not in sel]
    ss_lof = sum(ss_map[t] for t in dropped)
    df_lof = len(dropped)

    ss_pe = ss_pe_fact + ss_pe_center
    df_pe = df_pe_fact + df_pe_center

    # Residual (pooled LOF + PE; curvature tested separately if has_center)
    ss_resid = ss_lof + ss_pe
    df_resid = df_lof + df_pe
    mse = ss_resid / df_resid if df_resid > 0 else np.nan

    # Fitted values and residuals (factorial points use yF_mean + sum(beta*x);
    # when center points exist, factorial model intercept is yF_mean if curvature is separated,
    # or y_grand if curvature is pooled. Standard Design-Expert/Montgomery separates curvature
    # so factorial predictions use yF_mean and center predictions use yC_mean when testing curvature;
    # for regression prediction model without curvature term, intercept is y_grand.)
    y_hat_cell = np.full(n_runs, yF_mean if has_center else y_grand, dtype=float)
    for t in sel:
        idx = all_terms.index(t)
        y_hat_cell = y_hat_cell + (effects[t] / 2.0) * C_mat[:, idx]
    yh_fact = np.repeat(y_hat_cell[:, None], n_rep, axis=1)
    if has_center:
        # Residuals under model with curvature separated vs pooled:
        # Under linear model (no curvature term), intercept = y_grand
        yh_lin_fact = np.repeat((y_hat_cell - yF_mean + y_grand)[:, None], n_rep, axis=1)
        yh_lin_center = np.full(nC, y_grand, dtype=float)
        yh_all_lin = np.concatenate([yh_lin_fact.ravel(), yh_lin_center])
        resid_all_lin = y_all - yh_all_lin
        # Under model with curvature separated (Design-Expert style)
        yh_curv_sep = np.concatenate([yh_fact.ravel(), np.full(nC, yC_mean)])
        resid_curv_sep = y_all - yh_curv_sep
    else:
        yh_all_lin = yh_fact.ravel()
        resid_all_lin = y_all - yh_all_lin
        yh_curv_sep = yh_all_lin
        resid_curv_sep = resid_all_lin

    # Build ANOVA rows
    anova_rows = []
    if df_model > 0:
        ms_mod = ss_model / df_model
        F_mod = ms_mod / mse if df_resid > 0 else None
        p_mod = float(stats.f.sf(F_mod, df_model, df_resid)) if F_mod is not None else None
        anova_rows.append(['模型（Model）', df_model, ss_model, ms_mod, F_mod, p_mod])
    for t in sel:
        ms_t = ss_map[t]
        F_t = ms_t / mse if df_resid > 0 else None
        p_t = float(stats.f.sf(F_t, 1, df_resid)) if F_t is not None else None
        anova_rows.append([t, 1, ss_map[t], ms_t, F_t, p_t])
    if has_center:
        F_curv = ss_curv / mse if df_resid > 0 else None
        p_curv = float(stats.f.sf(F_curv, 1, df_resid)) if F_curv is not None else None
        anova_rows.append(['纯二次弯曲（Curvature）', 1, ss_curv, ss_curv, F_curv, p_curv])
    if df_resid > 0:
        anova_rows.append(['残差（Residual）', df_resid, ss_resid, mse, None, None])
        if df_lof > 0 and df_pe > 0:
            ms_lof = ss_lof / df_lof
            ms_pe = ss_pe / df_pe
            F_lof = ms_lof / ms_pe
            p_lof = float(stats.f.sf(F_lof, df_lof, df_pe))
            anova_rows.append(['　失拟（Lack of Fit）', df_lof, ss_lof, ms_lof, F_lof, p_lof])
            anova_rows.append(['　纯误差（Pure Error）', df_pe, ss_pe, ms_pe, None, None])
        elif df_pe > 0 and df_lof == 0:
            anova_rows.append(['　纯误差（Pure Error）', df_pe, ss_pe, ss_pe / df_pe, None, None])
    anova_rows.append(['总计（Total）', N_tot - 1, ss_total, None, None, None])

    se_eff = float(np.sqrt(4.0 * mse / nF)) if (df_resid > 0 and np.isfinite(mse)) else np.nan
    se_coef = se_eff / 2.0 if np.isfinite(se_eff) else np.nan
    r2 = ss_model / (ss_total - ss_curv) if (ss_total - ss_curv) > 0 else np.nan
    r2_adj = 1.0 - (mse / ((ss_total - ss_curv) / (N_tot - 1 - (1 if has_center else 0)))) if (df_resid > 0 and np.isfinite(mse)) else np.nan

    pct_contrib = {t: (100.0 * ss_map[t] / ss_fact_total if ss_fact_total > 0 else 0.0) for t in all_terms}

    out = dict(
        k=k, n_runs=n_runs, n_rep=n_rep, nF=nF, nC=nC, N_tot=N_tot,
        X_main=X_main, run_labels=run_labels, all_terms=all_terms, C_mat=C_mat,
        y_mat=y_mat, y_cell_mean=y_cell_mean, yF_mean=yF_mean, yC_mean=yC_mean, y_grand=y_grand,
        effects=effects, ss_map=ss_map, pct_contrib=pct_contrib,
        active_terms=sel, ss_model=ss_model, df_model=df_model,
        ss_curv=ss_curv, ss_lof=ss_lof, df_lof=df_lof, ss_pe=ss_pe, df_pe=df_pe,
        ss_resid=ss_resid, df_resid=df_resid, mse=mse, ss_total=ss_total, ss_fact_total=ss_fact_total,
        se_eff=se_eff, se_coef=se_coef, r2=r2, r2_adj=r2_adj,
        anova_rows=anova_rows,
        yh_fact=yh_fact, yh_all_lin=yh_all_lin, resid_all_lin=resid_all_lin,
        yh_curv_sep=yh_curv_sep, resid_curv_sep=resid_curv_sep,
        lenth=lenth_stats([effects[t] for t in all_terms]),
    )
    if key:
        RESULTS[key] = dict(
            effects=effects,
            ss_map=ss_map,
            ss_model=ss_model, df_model=df_model,
            ss_curv=ss_curv, ss_resid=ss_resid, df_resid=df_resid,
            mse=None if np.isnan(mse) else float(mse),
            ss_total=ss_total, yF_mean=yF_mean, yC_mean=yC_mean, y_grand=y_grand,
        )
    return out


def anova_table(rows):
    formatted = []
    for src, df, ss, ms, F, p in rows:
        formatted.append([
            src,
            str(df),
            f(ss),
            '—' if ms is None else f(ms),
            '—' if F is None else f(F),
            '—' if p is None else fp(p),
        ])
    return tab(['变异来源', '自由度', '平方和', '均方', '$F_0$', '$P$ 值'], formatted)


def effects_table(res, include_ci=False):
    rows = []
    t_crit = float(stats.t.ppf(0.975, res['df_resid'])) if (include_ci and res['df_resid'] > 0) else None
    for t in res['all_terms']:
        eff = res['effects'][t]
        row = [t, f(eff), f(eff / 2.0), f(res['ss_map'][t]), f"{res['pct_contrib'][t]:.2f}%"]
        if include_ci and t_crit is not None:
            half = t_crit * res['se_eff']
            row.append(f"[{f(eff - half)}, {f(eff + half)}]")
        rows.append(row)
    head = ['模型项', '效应估计', '回归系数 $\\hat\\beta$', '平方和', '贡献率']
    if include_ci and t_crit is not None:
        head.append('95% 置信区间')
    return tab(head, rows)


def reg_eq_coded(res, response_sym=r'\hat y', use_grand=False):
    b0 = res['y_grand'] if use_grand else res['yF_mean']
    parts = [f'{b0:.4f}']
    letter_to_x = {chr(ord('A') + i): f'x_{i + 1}' for i in range(res['k'])}
    for t in res['active_terms']:
        coef = res['effects'][t] / 2.0
        sign = ' + ' if coef >= 0 else ' - '
        var_str = ''.join(letter_to_x[ch] for ch in t)
        parts.append(f'{sign}{abs(coef):.4f}{var_str}')
    return f'{response_sym} = ' + ''.join(parts)


# ---------------------------------------------------------------------------
# Reusable Model & Residual Statements
# ---------------------------------------------------------------------------
MODEL_2K_REP = r'''**模型与模型假设**：设 $2^k$ 因子设计每个处理组合重复 $n$ 次，总试验次数 $N=n2^k$，采用固定效应回归/方差分析模型（编码变量 $x_j\in\{-1,+1\}$）：

$$y = \beta_0 + \sum_{j=1}^k \beta_j x_j + \sum_{i<j}\beta_{ij}x_i x_j + \cdots + \beta_{12\cdots k}x_1 x_2\cdots x_k + \epsilon,$$

其中 $\beta_0$ 为总均值，各主效应与交互作用回归系数等于对应因子效应的一半（$\beta = \text{效应}/2$）。假定全部 $N$ 次试验按完全随机化顺序实施，随机误差 $\epsilon \overset{\mathrm{iid}}{\sim} N(0,\sigma^2)$ 相互独立、服从正态分布且方差齐同。

**原假设与备择假设**：对模型中的每个因子效应项 $Q$，检验 $H_0^{(Q)}:\beta_Q=0$（即效应 $Q$ 为零）对 $H_1^{(Q)}:\beta_Q\ne 0$（效应 $Q$ 非零）。

**平方和与检验统计量公式**：各效应对照 $\text{Contrast}_Q = \sum c_{Qi} y_{i\cdot}$，效应估计 $\widehat{Q}=\frac{\text{Contrast}_Q}{n2^{k-1}}$，单自由度平方和与纯误差平方和分别为

$$SS_Q = \frac{(\text{Contrast}_Q)^2}{n2^k} = \frac{n2^k}{4}\widehat{Q}^2,\qquad SS_E = \sum_{i=1}^{2^k}\sum_{r=1}^n (y_{ir}-\bar y_{i\cdot})^2,\qquad MS_E = \frac{SS_E}{2^k(n-1)}.$$

若将不显著项合并入残差，则 $SS_{\text{残差}}=SS_{\text{失拟}}+SS_{\text{纯误差}}$，$MS_E=SS_{\text{残差}}/df_{\text{残差}}$。各效应检验统计量 $F_Q = MS_Q/MS_E \overset{H_0}{\sim} F_{1,df_E}$（显著性水平 $\alpha=0.05$）。'''

MODEL_2K_UNREP = r'''**模型与模型假设**：在单次重复的 $2^k$ 因子设计（$N=2^k$）中，不存在组内重复纯误差估计，需依据**效应稀疏原理**（sparsity of effects principle）先通过效应的正态/半正态概率图（辅以 Lenth 方法）识别显著效应，再将其余可忽略的高阶交互作用与非活跃效应合并作为误差估计。编码变量模型为

$$y = \beta_0 + \sum_{Q\in\mathcal{M}} \beta_Q x_Q + \epsilon,\qquad \epsilon\overset{\mathrm{iid}}{\sim}N(0,\sigma^2),$$

其中 $\mathcal{M}$ 为筛选出的活跃效应集合，$x_Q$ 为相应编码变量或其乘积，假定试验完全随机化实施。

**原假设与备择假设**：对每个保留项 $Q\in\mathcal{M}$，检验 $H_0^{(Q)}:\beta_Q=0$ 对 $H_1^{(Q)}:\beta_Q\ne 0$。

**平方和与检验统计量公式**：每个效应的估计 $\widehat{Q}=\frac{\text{Contrast}_Q}{2^{k-1}}$，平方和 $SS_Q=\frac{(\text{Contrast}_Q)^2}{2^k}$，残差平方和 $SS_E=\sum_{Q\notin\mathcal{M}} SS_Q$（自由度 $df_E = 2^k - 1 - |\mathcal{M}|$），$MS_E=SS_E/df_E$，检验统计量 $F_Q = SS_Q / MS_E \overset{H_0}{\sim} F_{1,df_E}$（$\alpha=0.05$）。'''

MODEL_2K_CENTER = r'''**模型与模型假设**：在 $2^k$ 因子设计（$n_F$ 次因子点试验，均值 $\bar y_F$）的基础上，在中心点 $(0,\ldots,0)$ 处增加 $n_C$ 次重复试验（均值 $\bar y_C$），模型允许存在纯二次项 $\sum_{j=1}^k \beta_{jj}x_j^2$：

$$y = \beta_0 + \sum_{Q\in\mathcal{M}} \beta_Q x_Q + \sum_{j=1}^k \beta_{jj}x_j^2 + \epsilon,\qquad \epsilon\overset{\mathrm{iid}}{\sim}N(0,\sigma^2).$$

**原假设与备择假设**：除各活跃因子项 $H_0^{(Q)}:\beta_Q=0$ 外，纯二次弯曲检验的原假设与备择假设为

$$H_0^{(\text{弯曲})}:\sum_{j=1}^k \beta_{jj}=0 \quad\text{对}\quad H_1^{(\text{弯曲})}:\sum_{j=1}^k \beta_{jj}\ne 0.$$

**平方和与检验统计量公式**：中心点不影响各因子效应估计，纯二次弯曲单自由度平方和与中心点纯误差均方为

$$SS_{\text{纯二次}} = \frac{n_F n_C (\bar y_F - \bar y_C)^2}{n_F + n_C},\qquad MS_{PE} = \frac{1}{n_C - 1}\sum_{r=1}^{n_C}(y_{Cr}-\bar y_C)^2,$$

（若因子点亦有重复则合并纯误差）；约简模型残差 $SS_E=SS_{\text{失拟}}+SS_{PE}$，$F_{\text{弯曲}}=SS_{\text{纯二次}}/MS_E$。'''


def desc_2k(res, factors, resp, mode=None):
    k = res['k']; n_rep = res['n_rep']; nF = res['nF']; nC = res['nC']; N_tot = res['N_tot']
    sel = res['active_terms']; mse = res['mse']; dfe = res['df_resid']
    if mode is None:
        mode = 'center' if nC > 0 else ('rep' if n_rep > 1 else 'unrep')
    # Build concrete model equation
    if len(sel) <= 8:
        terms_eq = ' + '.join(f'\\beta_{{{t}}}' + ''.join(f'x_{{{ord(ch)-64}}}' for ch in t) for t in sel)
    else:
        terms_eq = ' + '.join(f'\\beta_{{{t}}}' + ''.join(f'x_{{{ord(ch)-64}}}' for ch in t) for t in sel[:4]) + ' + \\cdots + ' + f'\\beta_{{{sel[-1]}}}' + ''.join(f'x_{{{ord(ch)-64}}}' for ch in sel[-1])
    curv_eq = f' + \\sum_{{j=1}}^{k} \\beta_{{jj}}x_j^2' if nC > 0 else ''
    if mode == 'center':
        hdr = (f'**模型与模型假设（$2^{k}$ 因子设计 + {nC} 个中心点）**：研究 {factors} 对{resp}的影响'
               f'（因子点 $n_F={nF}$，中心点 $n_C={nC}$，总试验次数 $N={N_tot}$），采用含纯二次项的编码模型（$x_j\\in\\{{-1,0,+1\\}}$）：\n\n'
               f'$$y = \\beta_0 + {terms_eq}{curv_eq} + \\epsilon,\\qquad \\epsilon\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2).$$\n\n'
               f'假定试验完全随机化实施，误差独立、正态且方差齐同。')
        hyp = (f'**原假设与备择假设**（$\\alpha=0.05$）：对模型中各项 $Q\\in\\{{{", ".join(sel)}\\}}$ 检验 $H_0^{{(Q)}}:\\beta_Q=0$ 对 $H_1^{{(Q)}}:\\beta_Q\\ne 0$；'
               f'对纯二次弯曲检验 $H_0^{{(\\text{{弯曲}})}}:\\sum_{{j=1}}^{k}\\beta_{{jj}}=0$ 对 $H_1^{{(\\text{{弯曲}})}}:\\sum_{{j=1}}^{k}\\beta_{{jj}}\\ne 0$。')
    elif mode == 'unrep':
        n_pool = len(res['all_terms']) - len(sel)
        hdr = (f'**模型与模型假设（单次重复 $2^{k}$ 因子设计）**：研究 {factors} 对{resp}的影响（$N=2^{k}={nF}$），'
               f'依据效应稀疏原理保留 {len(sel)} 个活跃项，将其余 {n_pool} 个非活跃效应合并估计误差（$df_E={dfe}$）：\n\n'
               f'$$y = \\beta_0 + {terms_eq} + \\epsilon,\\qquad \\epsilon\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2).$$\n\n'
               f'假定试验完全随机化实施，随机误差独立、正态且方差齐同。')
        hyp = f'**原假设与备择假设**（$\\alpha=0.05$）：对保留项 $Q\\in\\{{{", ".join(sel)}\\}}$ 分别检验 $H_0^{{(Q)}}:\\beta_Q=0$ 对 $H_1^{{(Q)}}:\\beta_Q\\ne 0$。'
    else:
        hdr = (f'**模型与模型假设（{n_rep} 次重复 $2^{k}$ 因子设计）**：研究 {factors} 对{resp}的影响（每组合重复 $n={n_rep}$ 次，$N={n_rep}\\times 2^{k}={N_tot}$），采用编码模型（$x_j\\in\\{{-1,+1\\}}$）：\n\n'
               f'$$y = \\beta_0 + {terms_eq} + \\epsilon,\\qquad \\epsilon\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2).$$\n\n'
               f'其中各回归系数 $\\beta_Q=\\text{{效应}}_Q/2$，假定全部 ${N_tot}$ 次试验完全随机化，随机误差独立、正态且方差齐同。')
        hyp = f'**原假设与备择假设**（$\\alpha=0.05$）：对模型中各项 $Q\\in\\{{{", ".join(sel)}\\}}$ 检验 $H_0^{{(Q)}}:\\beta_Q=0$ 对 $H_1^{{(Q)}}:\\beta_Q\\ne 0$。'

    # Concrete substituted calculation
    top_terms = sorted(sel, key=lambda t: res['ss_map'][t], reverse=True)[:3]
    ss_examples = '，'.join(
        f'$SS_{{{t}}}=\\frac{{{nF}}}{{4}}({f(res["effects"][t])})^2={f(res["ss_map"][t])}$'
        for t in top_terms
    )
    calc_lines = [f'**平方和与检验统计量（代入本题数据计算）**：总平方和 $SS_T={f(res["ss_total"])}$，主要效应平方和如 {ss_examples}，模型平方和 $SS_{{\\text{{模型}}}}={f(res["ss_model"])}$。']
    if nC > 0:
        curv_f = res['ss_curv'] / mse if (dfe > 0 and np.isfinite(mse)) else np.nan
        calc_lines.append(
            f'$$\\bar y_F={f(res["yF_mean"])},\\quad \\bar y_C={f(res["yC_mean"])},\\quad '
            f'SS_{{\\text{{纯二次}}}}=\\frac{{{nF}\\times {nC}({f(res["yF_mean"])}-{f(res["yC_mean"])})^2}}{{{nF}+{nC}}}={f(res["ss_curv"])},\\quad '
            f'F_{{\\text{{弯曲}}}}=\\frac{{{f(res["ss_curv"])}}}{{{f(mse)}}}={f(curv_f)}\\sim F_{{1,{dfe}}}.$$'
        )
    if res['df_lof'] > 0 and res['df_pe'] > 0:
        err_part = f'SS_E=SS_{{\\text{{失拟}}}}+SS_{{PE}}={f(res["ss_lof"])}+{f(res["ss_pe"])}={f(res["ss_resid"])}'
    else:
        err_part = f'SS_E={f(res["ss_resid"])}'
    f_examples = '，'.join(
        f'$F_{{{t}}}=\\frac{{{f(res["ss_map"][t])}}}{{{f(mse)}}}={f(res["ss_map"][t]/mse)}$'
        for t in top_terms
    )
    calc_lines.append(
        f'$${err_part},\\qquad MS_E=\\frac{{{f(res["ss_resid"])}}}{{{dfe}}}={f(mse)},$$\n\n'
        f'各效应检验统计量 $F_Q=MS_Q/MS_E\\overset{{H_0}}{{\\sim}}F_{{1,{dfe}}}$，例如 {f_examples}（完整 ANOVA 表见下）。'
    )
    return hdr + '\n\n' + hyp + '\n\n' + '\n\n'.join(calc_lines)

RESID_NOTE_NO_ORDER = '注：题干未给出真实随机化运行次序，残差时序图按数据表记录顺序替代绘制。'
RESID_NOTE_WITH_ORDER = '注：题干已给出真实随机化运行次序，残差时序图严格按真实运行顺序绘制。'


# ---------------------------------------------------------------------------
# Plotting helpers
# ---------------------------------------------------------------------------
def plot_effect_prob(effects_dict, active_terms, fname, title, half=False):
    terms = list(effects_dict.keys())
    vals = np.array([effects_dict[t] for t in terms], dtype=float)
    m = len(vals)
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    if half:
        absv = np.abs(vals)
        order = np.argsort(absv)
        s_vals = absv[order]
        s_terms = [terms[i] for i in order]
        p = (np.arange(1, m + 1) - 0.5) / m
        q = stats.norm.ppf(0.5 + 0.5 * p)
        ax.scatter(s_vals, q, color='#1f5a96', s=42, zorder=3)
        # Reference line through origin and median (50th percentile)
        inact = [i for i, t in enumerate(s_terms) if t not in active_terms]
        if len(inact) >= 2:
            slope = np.sum(s_vals[inact] * q[inact]) / np.sum(s_vals[inact] ** 2)
        else:
            slope = q[m // 2] / max(s_vals[m // 2], 1e-9)
        xline = np.linspace(0, s_vals[-1] * 1.05, 100)
        ax.plot(xline, slope * xline, color='#d64933', lw=1.3, ls='--', label='参考直线')
        for x, y, t in zip(s_vals, q, s_terms):
            if t in active_terms:
                ax.scatter([x], [y], color='#d64933', s=58, zorder=4)
                ax.annotate(t, (x, y), xytext=(-6, 6), textcoords='offset points',
                            fontsize=9.5, fontweight='bold', color='#a93226', ha='right')
        ax.set_xlabel('|效应估计值|')
        ax.set_ylabel('半正态分位数')
    else:
        order = np.argsort(vals)
        s_vals = vals[order]
        s_terms = [terms[i] for i in order]
        p = (np.arange(1, m + 1) - 0.5) / m
        q = stats.norm.ppf(p)
        ax.scatter(s_vals, q, color='#1f5a96', s=42, zorder=3)
        inact = [i for i, t in enumerate(s_terms) if t not in active_terms]
        if len(inact) >= 2:
            coef = np.polyfit(s_vals[inact], q[inact], 1)
        else:
            coef = np.polyfit(s_vals, q, 1)
        xline = np.linspace(s_vals[0], s_vals[-1], 100)
        ax.plot(xline, coef[0] * xline + coef[1], color='#d64933', lw=1.3, ls='--', label='参考直线')
        for x, y, t in zip(s_vals, q, s_terms):
            if t in active_terms:
                ax.scatter([x], [y], color='#d64933', s=58, zorder=4)
                dx = -8 if x > 0 else 8
                ha = 'right' if x > 0 else 'left'
                ax.annotate(t, (x, y), xytext=(dx, 4), textcoords='offset points',
                            fontsize=9.5, fontweight='bold', color='#a93226', ha=ha)
        ax.set_xlabel('效应估计值')
        ax.set_ylabel('标准正态分位数')
    ax.set_title(title)
    ax.grid(alpha=0.28)
    fig.tight_layout()
    fig.savefig(IMG / fname, dpi=150, bbox_inches='tight')
    plt.close(fig)


def plot_diag(yh, resid, fname, title, run_order=None, factor_panels=None):
    """3-panel diagnostic plot (QQ, Run Order, Fitted) + optional extra row for factors."""
    yh = np.asarray(yh, dtype=float).ravel()
    e = np.asarray(resid, dtype=float).ravel()
    n = len(e)
    if factor_panels:
        nf = len(factor_panels)
        ncols = max(3, nf)
        fig, axes = plt.subplots(2, ncols, figsize=(4.2 * ncols, 7.2))
        ax_qq, ax_ord, ax_fit = axes[0, 0], axes[0, 1], axes[0, 2]
        for j in range(3, ncols):
            axes[0, j].axis('off')
        for j, (flbl, fvals) in enumerate(factor_panels):
            ax = axes[1, j]
            ax.scatter(fvals, e, color='#1f5a96', s=32, alpha=0.85)
            ax.axhline(0, color='#d64933', ls='--', lw=1.1)
            ax.set_xlabel(flbl)
            ax.set_ylabel('残差')
            ax.set_title(f'残差 vs {flbl}')
            ax.grid(alpha=0.25)
        for j in range(nf, ncols):
            axes[1, j].axis('off')
    else:
        fig, (ax_qq, ax_ord, ax_fit) = plt.subplots(1, 3, figsize=(12.2, 3.8))

    # 1. Normal Q-Q plot
    es = np.sort(e)
    q = stats.norm.ppf((np.arange(1, n + 1) - 0.5) / n)
    ax_qq.scatter(q, es, color='#1f5a96', s=34, zorder=3)
    if np.std(es) > 1e-12:
        slope, intercept = np.polyfit(q, es, 1)
        ax_qq.plot(q, slope * q + intercept, color='#d64933', lw=1.2, ls='--')
    ax_qq.set_xlabel('理论正态分位数')
    ax_qq.set_ylabel('残差')
    ax_qq.set_title('残差正态 Q–Q 图')
    ax_qq.grid(alpha=0.25)

    # 2. Residuals vs Run Order
    if run_order is not None:
        ro = np.asarray(run_order, dtype=float).ravel()
        idx_ord = np.argsort(ro)
        ax_ord.plot(ro[idx_ord], e[idx_ord], marker='o', ms=4.5, color='#1f5a96', lw=1.0)
        ax_ord.set_xlabel('真实随机化运行顺序')
    else:
        ax_ord.plot(np.arange(1, n + 1), e, marker='o', ms=4.5, color='#1f5a96', lw=1.0)
        ax_ord.set_xlabel('数据表记录顺序（替代）')
    ax_ord.axhline(0, color='#d64933', ls='--', lw=1.1)
    ax_ord.set_ylabel('残差')
    ax_ord.set_title('残差时序图')
    ax_ord.grid(alpha=0.25)

    # 3. Residuals vs Fitted
    ax_fit.scatter(yh, e, color='#1f5a96', s=34, alpha=0.85)
    ax_fit.axhline(0, color='#d64933', ls='--', lw=1.1)
    ax_fit.set_xlabel('拟合值')
    ax_fit.set_ylabel('残差')
    ax_fit.set_title('残差 vs 拟合值')
    ax_fit.grid(alpha=0.25)

    fig.suptitle(title, y=1.02, fontsize=11.5)
    fig.tight_layout()
    fig.savefig(IMG / fname, dpi=150, bbox_inches='tight')
    plt.close(fig)


def plot_interaction(x_levels, series_dict, x_label, y_label, legend_title, fname, title):
    fig, ax = plt.subplots(figsize=(5.8, 4.0))
    xs = np.arange(len(x_levels))
    for i, (lbl, ys) in enumerate(series_dict.items()):
        ax.plot(xs, ys, marker='o', lw=2.0, ms=6.5, color=COLORS[i % len(COLORS)], label=lbl)
    ax.set_xticks(xs)
    ax.set_xticklabels(x_levels)
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    ax.set_title(title)
    ax.legend(title=legend_title, frameon=True)
    ax.grid(alpha=0.28)
    fig.tight_layout()
    fig.savefig(IMG / fname, dpi=150, bbox_inches='tight')
    plt.close(fig)


def plot_contour(fn, x_range, y_range, x_label, y_label, z_label, fname, title,
                 show_3d=False, levels=10, highlight=None):
    xs = np.linspace(x_range[0], x_range[1], 80)
    ys = np.linspace(y_range[0], y_range[1], 80)
    X, Y = np.meshgrid(xs, ys)
    Z = fn(X, Y)
    if show_3d:
        fig = plt.figure(figsize=(11.2, 4.4))
        ax1 = fig.add_subplot(1, 2, 1, projection='3d')
        surf = ax1.plot_surface(X, Y, Z, cmap='viridis', alpha=0.88, edgecolor='none')
        ax1.set_xlabel(x_label)
        ax1.set_ylabel(y_label)
        ax1.set_zlabel(z_label)
        ax1.set_title('响应曲面图')
        ax2 = fig.add_subplot(1, 2, 2)
        cs = ax2.contour(X, Y, Z, levels=levels, cmap='viridis', linewidths=1.5)
        ax2.clabel(cs, inline=True, fontsize=8.5, fmt='%.2f')
        ax2.set_xlabel(x_label)
        ax2.set_ylabel(y_label)
        ax2.set_title('等高线图')
        ax2.grid(alpha=0.25)
        fig.suptitle(title, y=1.01, fontsize=11.5)
    else:
        fig, ax2 = plt.subplots(figsize=(6.0, 4.5))
        cf = ax2.contourf(X, Y, Z, levels=levels, cmap='YlGnBu', alpha=0.35)
        cs = ax2.contour(X, Y, Z, levels=levels, colors='#1f5a96', linewidths=1.4)
        ax2.clabel(cs, inline=True, fontsize=8.5, fmt='%.2f')
        if highlight is not None:
            cs_h = ax2.contour(X, Y, Z, levels=[highlight], colors='#d64933', linewidths=2.4)
            ax2.clabel(cs_h, inline=True, fontsize=9.5, fmt='%.2f')
        ax2.set_xlabel(x_label)
        ax2.set_ylabel(y_label)
        ax2.set_title(title)
        ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(IMG / fname, dpi=150, bbox_inches='tight')
    plt.close(fig)


def plot_cube(corners, axis_labels, fname, title, ranges=None):
    """
    Draw a clean 2D isometric projection of a 2^3 cube.
    corners: dict mapping (a, b, c) in {-1, +1}^3 to float mean value.
    ranges: optional dict mapping (a, b, c) to float range value.
    """
    fig, ax = plt.subplots(figsize=(6.0, 4.8))
    # Isometric-like coordinates: a->right, b->up, c->back-right-up
    dx, dy = 0.42, 0.34
    coords = {}
    for a in (-1, 1):
        for b in (-1, 1):
            for c in (-1, 1):
                x = (0.0 if a == -1 else 1.0) + (dx if c == 1 else 0.0)
                y = (0.0 if b == -1 else 1.0) + (dy if c == 1 else 0.0)
                coords[(a, b, c)] = (x, y)
    # Edges
    for a in (-1, 1):
        for b in (-1, 1):
            for c in (-1, 1):
                p1 = coords[(a, b, c)]
                for da, db, dc in [(2, 0, 0), (0, 2, 0), (0, 0, 2)]:
                    na, nb, nc = a + da, b + db, c + dc
                    if (na, nb, nc) in coords:
                        p2 = coords[(na, nb, nc)]
                        ls = '--' if (c == 1 and b == -1 and a == -1) or (nc == 1 and nb == -1 and na == -1) else '-'
                        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color='#34495e', lw=1.4, ls=ls, zorder=1)
    # Nodes & text
    for (a, b, c), (x, y) in coords.items():
        ax.scatter([x], [y], color='#1f5a96', s=55, zorder=3)
        val = corners[(a, b, c)]
        txt = f'{val:.2f}'
        if ranges is not None:
            txt += f'\n(R={ranges[(a, b, c)]:.2f})'
        ox = -0.05 if a == -1 else 0.05
        oy = -0.09 if b == -1 else 0.07
        ha = 'right' if a == -1 else 'left'
        va = 'top' if b == -1 else 'bottom'
        ax.text(x + ox, y + oy, txt, fontsize=9, fontweight='bold', color='#1b2631',
                ha=ha, va=va, bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='#bdc3c7', alpha=0.9))
    # Axis annotations
    ax.annotate('', xy=(1.05, -0.22), xytext=(0.0, -0.22), arrowprops=dict(arrowstyle='->', color='#d64933', lw=1.5))
    ax.text(0.52, -0.30, f'{axis_labels[0]} (- → +)', ha='center', color='#d64933', fontsize=9.5)
    ax.annotate('', xy=(-0.22, 1.02), xytext=(-0.22, 0.0), arrowprops=dict(arrowstyle='->', color='#2a8f5e', lw=1.5))
    ax.text(-0.28, 0.50, f'{axis_labels[1]} (- → +)', va='center', ha='right', rotation=90, color='#2a8f5e', fontsize=9.5)
    ax.annotate('', xy=(1.10 + dx, -0.18 + dy), xytext=(1.10, -0.18), arrowprops=dict(arrowstyle='->', color='#8e44ad', lw=1.5))
    ax.text(1.16 + dx * 0.65, -0.24 + dy * 0.25, f'{axis_labels[2]}\n(- → +)', va='top', ha='left', color='#8e44ad', fontsize=9.5)
    ax.set_xlim(-0.48, 1.95)
    ax.set_ylim(-0.44, 1.65)
    ax.axis('off')
    ax.set_title(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(IMG / fname, dpi=150, bbox_inches='tight')
    plt.close(fig)


def plot_scaled_t(effects_dict, se_eff, df, fname, title):
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    vals = np.array(list(effects_dict.values()), dtype=float)
    terms = list(effects_dict.keys())
    lim = max(np.max(np.abs(vals)) * 1.25, 4.0 * se_eff)
    xs = np.linspace(-lim, lim, 400)
    ys = stats.t.pdf(xs / se_eff, df) / se_eff
    ax.plot(xs, ys, color='#1f5a96', lw=2.0, label=f'缩放 $t_{{({df})}}$ 分布（尺度 $s_E={se_eff:.3f}$）')
    ax.fill_between(xs, ys, alpha=0.14, color='#1f5a96')
    tcrit = stats.t.ppf(0.975, df) * se_eff
    ax.axvline(-tcrit, color='#d64933', ls='--', lw=1.2, label=f'95% 临界界限 $\\pm {tcrit:.2f}$')
    ax.axvline(tcrit, color='#d64933', ls='--', lw=1.2)
    # Plot effects along x-axis (sorted with staggered heights to prevent overlap)
    y_dot = np.zeros_like(vals)
    sig = np.abs(vals) > tcrit
    ax.scatter(vals[~sig], y_dot[~sig], color='#2a8f5e', s=52, zorder=4, label='不显著效应')
    ax.scatter(vals[sig], y_dot[sig], color='#d64933', s=65, zorder=5, label='显著效应')
    order_t = np.argsort(vals)
    levels_dy = [16, 40, 66, 24]
    prev_x = None
    lvl_idx = 0
    for idx in order_t:
        t, v = terms[idx], vals[idx]
        if prev_x is not None and abs(v - prev_x) < 3.0:
            lvl_idx = (lvl_idx + 1) % len(levels_dy)
        else:
            lvl_idx = 0
        dy = levels_dy[lvl_idx]
        prev_x = v
        ax.annotate(f'{t} ({v:.2f})', (v, 0), xytext=(0, dy), textcoords='offset points',
                    ha='center', fontsize=8.8,
                    color='#a93226' if abs(v) > tcrit else '#1b2631',
                    arrowprops=dict(arrowstyle='-', color='#95a5a6', lw=0.7))
    ax.set_xlabel('效应估计值')
    ax.set_ylabel('概率密度')
    ax.set_title(title)
    ax.set_ylim(-0.015, max(ys) * 1.25)
    ax.legend(loc='upper right', fontsize=8.8)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(IMG / fname, dpi=150, bbox_inches='tight')
    plt.close(fig)


# ===========================================================================
# Exercises 6.1 – 6.19
# ===========================================================================

# ---- 6.1 ----
add_page(
    1,
    '完整 $2^4$ 因子设计模型的自由度',
    '在一个 $2^4$ 因子设计中，假定采用完整的因子模型，模型自由度为：\n\n'
    '(a) $7$\u3000\u3000(b) $5$\u3000\u3000(c) $6$\u3000\u3000(d) $11$\u3000\u3000(e) $12$\u3000\u3000(f) 以上皆非',
    '正确选项为 **（f）以上皆非**。\n\n'
    '在一般 $2^k$ 因子设计中，共有 $2^k$ 个处理组合，完整因子模型包含 $k$ 个主效应及所有二阶至 $k$ 阶交互作用，共 $2^k - 1$ 个单自由度模型项。对于 $k=4$：\n\n'
    '$$df_{\\text{模型}} = 2^4 - 1 = 15$$\n\n'
    '（即 $4$ 个主效应 + $6$ 个两因子交互 + $4$ 个三因子交互 + $1$ 个四因子交互 $= 15$）。选项（a）–（e）均不为 $15$，故应选 **（f）**。',
    '对应 `Exercises/ch06.pdf` 的 6.1。',
)

# ---- 6.2 ----
add_page(
    2,
    '两次重复 $2^3$ 因子设计的纯误差自由度',
    '一个 $2^3$ 因子设计重复两次，其纯误差（或残差）自由度为：\n\n'
    '(a) $4$\u3000\u3000(b) $12$\u3000\u3000(c) $15$\u3000\u3000(d) $2$\u3000\u3000(e) $8$\u3000\u3000(f) 以上皆非',
    '正确选项为 **（e）$8$**。\n\n'
    '在重复 $n$ 次的 $2^k$ 因子设计中，共有 $2^k$ 个处理组合，每个处理组合内部提供 $n-1$ 个纯误差自由度，故\n\n'
    '$$df_{\\text{纯误差}} = 2^k(n-1) = 2^3 \\times (2-1) = 8.$$',
    '对应 `Exercises/ch06.pdf` 的 6.2。',
)

# ---- 6.3 ----
add_page(
    3,
    '两次重复 $2^3$ 约简主效应模型的残差自由度',
    '一个 $2^3$ 因子设计重复两次。方差分析表明所有主效应均显著，但交互作用均不显著。现将所有交互作用项从模型中删去，则约简模型的残差自由度为：\n\n'
    '(a) $12$\u3000\u3000(b) $8$\u3000\u3000(c) $16$\u3000\u3000(d) $14$\u3000\u3000(e) $10$\u3000\u3000(f) 以上皆非',
    '正确选项为 **（a）$12$**。\n\n'
    '总观测数 $N = 2 \\times 2^3 = 16$，总校正自由度 $df_T = N - 1 = 15$。约简模型仅保留 $3$ 个主效应（$A,B,C$），模型自由度 $df_{\\text{模型}}=3$，被删去的 $4$ 个交互作用项（$AB,AC,BC,ABC$）并入残差（构成失拟部分），因此残差自由度为\n\n'
    '$$df_{\\text{残差}} = df_T - df_{\\text{模型}} = 15 - 3 = 12$$\n\n'
    '（等价于 $df_{\\text{纯误差}} + df_{\\text{失拟}} = 8 + 4 = 12$）。',
    '对应 `Exercises/ch06.pdf` 的 6.3。',
)

# ---- 6.4 ----
add_page(
    4,
    '三次重复 $2^3$ 约简模型的残差自由度',
    '一个 $2^3$ 因子设计重复三次。方差分析表明所有主效应均显著，但有两个交互作用不显著。现将不显著的交互作用项从模型中删去，则约简模型的残差自由度为：\n\n'
    '(a) $12$\u3000\u3000(b) $14$\u3000\u3000(c) $6$\u3000\u3000(d) $10$\u3000\u3000(e) $8$\u3000\u3000(f) 以上皆非',
    '正确选项为 **（f）以上皆非**。\n\n'
    '总观测数 $N = 3 \\times 2^3 = 24$，总校正自由度 $df_T = 23$，纯误差自由度 $df_{\\text{纯误差}} = 2^3(3-1) = 16$。\n'
    '- 按题意仅删去不显著的 $2$ 个交互作用项（保留 $3$ 个主效应和 $2$ 个显著交互作用，$df_{\\text{模型}}=5$），则残差自由度为 $df_{\\text{残差}} = 23 - 5 = 18$（$= 16 + 2$）；\n'
    '- 即使将全部 $4$ 个交互作用项一并删去，残差自由度也是 $23 - 3 = 20$。\n\n'
    '两者均不在选项（a）–（e）中，故正确选项为 **（f）以上皆非**。',
    '对应 `Exercises/ch06.pdf` 的 6.4。',
)

# ---- 6.5 ----
Y5 = np.array([
    [22, 31, 25],
    [32, 43, 29],
    [35, 34, 50],
    [55, 47, 46],
    [44, 45, 38],
    [40, 37, 36],
    [60, 50, 54],
    [39, 41, 47],
], dtype=float)
SOURCE_DATA['6.5'] = Y5.tolist()
res5_full = analyze_2k(Y5, 3, active_terms=None, key='6.5_full')
res5_red = analyze_2k(Y5, 3, active_terms=['A', 'B', 'C', 'AC'], key='6.5_red')

plot_effect_prob(res5_full['effects'], ['B', 'C', 'AC'], 'ch6-5-eff.png', '习题 6.5 刀具寿命因子效应正态概率图')
plot_diag(res5_red['yh_all_lin'], res5_red['resid_all_lin'], 'ch6-5-diag.png', '习题 6.5 约简模型（A, B, C, AC）残差诊断图')

# Main & interaction plot for 6.5
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.0))
means5 = Y5.mean(axis=1)
X5, _, _, _ = design_2k(3)
b_lo = means5[X5[:, 1] == -1].mean()
b_hi = means5[X5[:, 1] == 1].mean()
ax1.plot([0, 1], [b_lo, b_hi], marker='o', lw=2.2, ms=7, color=COLORS[0])
ax1.set_xticks([0, 1])
ax1.set_xticklabels(['B = -1（低）', 'B = +1（高）'])
ax1.set_ylabel('平均刀具寿命（小时）')
ax1.set_title('刀具几何形状（B）主效应图')
ax1.grid(alpha=0.28)
ac_c_lo = [means5[(X5[:, 0] == a) & (X5[:, 2] == -1)].mean() for a in (-1, 1)]
ac_c_hi = [means5[(X5[:, 0] == a) & (X5[:, 2] == 1)].mean() for a in (-1, 1)]
ax2.plot([0, 1], ac_c_lo, marker='o', lw=2.2, ms=7, color=COLORS[0], label='C = -1（低切削角）')
ax2.plot([0, 1], ac_c_hi, marker='s', lw=2.2, ms=7, color=COLORS[1], label='C = +1（高切削角）')
ax2.set_xticks([0, 1])
ax2.set_xticklabels(['A = -1（低切削速度）', 'A = +1（高切削速度）'])
ax2.set_ylabel('平均刀具寿命（小时）')
ax2.set_title('切削速度（A）× 切削角（C）交互作用图')
ax2.legend()
ax2.grid(alpha=0.28)
fig.tight_layout()
fig.savefig(IMG / 'ch6-5-inter.png', dpi=150, bbox_inches='tight')
plt.close(fig)

raw5_tbl = tab(
    ['$A$', '$B$', '$C$', '处理组合', '重复 I', '重复 II', '重复 III', '行均值'],
    [
        ['$-$', '$-$', '$-$', '$(1)$', '22', '31', '25', f(means5[0])],
        ['$+$', '$-$', '$-$', '$a$', '32', '43', '29', f(means5[1])],
        ['$-$', '$+$', '$-$', '$b$', '35', '34', '50', f(means5[2])],
        ['$+$', '$+$', '$-$', '$ab$', '55', '47', '46', f(means5[3])],
        ['$-$', '$-$', '$+$', '$c$', '44', '45', '38', f(means5[4])],
        ['$+$', '$-$', '$+$', '$ac$', '40', '37', '36', f(means5[5])],
        ['$-$', '$+$', '$+$', '$bc$', '60', '50', '54', f(means5[6])],
        ['$+$', '$+$', '$+$', '$abc$', '39', '41', '47', f(means5[7])],
    ],
)
q5 = (
    '一名工程师研究切削速度（$A$）、刀具几何形状（$B$）和切削角（$C$）对机床刀具寿命（单位：小时）的影响。每个因子取两个水平，对 $2^3$ 因子设计进行了三次重复，所得结果如下表所示：\n\n'
    + raw5_tbl
    + '\n\n**（a）** 估计各因子效应。哪些效应看起来较大？\n\n'
    '**（b）** 用方差分析验证（a）中的结论。\n\n'
    '**（c）** 根据本试验结果写出预测刀具寿命（小时）的回归模型。\n\n'
    '**（d）** 分析残差，是否存在明显问题？\n\n'
    '**（e）** 基于主效应图和交互作用图分析，你会建议使用哪组编码因子水平（$A,B,C$）？'
)
ans5 = '\n\n'.join([
    part('a', '因子效应估计与初步判别',
         '利用对照公式 $\\widehat{Q} = \\frac{\\text{Contrast}_Q}{n2^{k-1}} = \\frac{\\text{Contrast}_Q}{12}$，算得全部 7 个因子效应、回归系数及平方和如下：\n\n'
         + effects_table(res5_full)
         + '\n\n![习题 6.5 效应正态概率图](../../images/ch6-5-eff.png)\n\n'
         '从数值和效应正态概率图均可明显看出，**主效应 $B$（$+11.3333$）、主效应 $C$（$+6.8333$）以及 $AC$ 交互作用（$-8.8333$）**最为突出，三者合计贡献了模型平方和的绝大部分；而 $A,AB,BC,ABC$ 的效应均较小。'),
    part('b', '方差分析验证',
         desc_2k(res5_full, '切削速度（$A$）、刀具几何形状（$B$）与切削角（$C$）', '机床刀具寿命（小时）') + '\n\n完整 $2^3$ 模型的方差分析表如下：\n\n'
         + anova_table(res5_full['anova_rows'])
         + f'\n\n在 $\\alpha=0.05$ 下，$B$（$F_0={f(res5_full["ss_map"]["B"]/res5_full["mse"])}, P={fp(stats.f.sf(res5_full["ss_map"]["B"]/res5_full["mse"],1,16))}$）、'
         f'$C$（$F_0={f(res5_full["ss_map"]["C"]/res5_full["mse"])}, P={fp(stats.f.sf(res5_full["ss_map"]["C"]/res5_full["mse"],1,16))}$）和 '
         f'$AC$（$F_0={f(res5_full["ss_map"]["AC"]/res5_full["mse"])}, P={fp(stats.f.sf(res5_full["ss_map"]["AC"]/res5_full["mse"],1,16))}$）均高度显著，其余项（$A,AB,BC,ABC$）均不显著，完全证实了（a）中的判断。'),
    part('c', '刀具寿命回归预测模型',
         '遵循分层原则（由于 $AC$ 显著，保留主效应 $A$），采用包含 $A,B,C,AC$ 的约简模型，其编码变量回归方程为：\n\n'
         f'$${reg_eq_coded(res5_red)}$$\n\n'
         f'（其中 $x_1,x_2,x_3\\in[-1,+1]$ 分别对应 $A,B,C$；约简模型 $MS_E={f(res5_red["mse"])}$，$df_E=19$，$R^2={res5_red["r2"]*100:.2f}\\%$，$R^2_{{\\text{{adj}}}}={res5_red["r2_adj"]*100:.2f}\\%$，失拟检验 $P={fp(stats.f.sf((res5_red["ss_lof"]/3)/(res5_red["ss_pe"]/16),3,16))}$ 不显著。）'),
    part('d', '残差诊断分析',
         '![习题 6.5 残差诊断图](../../images/ch6-5-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 由残差正态 Q–Q 图可见残差大致沿直线分布，无严重偏离正态性；残差时序图与残差 vs 拟合值图均呈无规律随机散布，未见明显漏斗形异方差或异常点，模型充分性良好。'),
    part('e', '主效应图、交互作用图与推荐水平',
         '![习题 6.5 主效应与交互作用图](../../images/ch6-5-inter.png)\n\n'
         '- 因子 $B$（刀具几何形状）未与其他因子产生显著交互且主效应为正（$+11.333$），故应取高水平 **$B=+1$**。\n'
         '- 由 $AC$ 交互作用图可见，当切削速度取低水平（$A=-1$）且切削角取高水平（$C=+1$）时寿命最高（此时在 $B=+1$ 处即处理组合 $bc$，实测平均寿命达 $54.67$ 小时，模型预测值为 $54.17$ 小时）；次优组合为 $A=+1, B=+1, C=-1$（实测均值 $49.33$ 小时，预测值 $47.67$ 小时）。\n\n'
         '因此推荐编码水平为 **$A=-1, B=+1, C=+1$**。'),
])
add_page(5, '机床刀具寿命的 $2^3$ 因子试验', q5, ans5, '对应 `Exercises/ch06.pdf` 的 6.5S；所有效应、方差分析、回归模型与图表均由编者独立复算绘制。')

# ---- 6.6 ----
plot_contour(
    lambda x1, x3: res5_red['y_grand'] + (res5_red['effects']['A'] / 2) * x1 + (res5_red['effects']['B'] / 2) * 1.0
                   + (res5_red['effects']['C'] / 2) * x3 + (res5_red['effects']['AC'] / 2) * x1 * x3,
    (-1, 1), (-1, 1), '切削速度 $x_1$（A）', '切削角 $x_3$（C）', '预测寿命（小时）',
    'ch6-6-surf.png', '习题 6.6 刀具寿命响应曲面与等高线图（固定 $B=+1$）', show_3d=True,
)
q6 = (
    '重新考虑习题 6.5（c）。利用该回归模型生成刀具寿命响应的响应曲面图和等高线图。解释这些图形，它们是否有助于确定该工艺的理想操作条件？\n\n'
    '（习题 6.5（c）的回归模型为 $\\hat y = 40.8333 + 0.1667x_1 + 5.6667x_2 + 3.4167x_3 - 4.4167x_1 x_3$，固定 $x_2=+1$ 以最大化刀具寿命。）'
)
ans6 = (
    '由于刀具几何形状 $B$（$x_2$）具有显著的正主效应且不与 $A,C$ 交互，将其固定在最优高水平 $x_2=+1$，约简预测方程化为：\n\n'
    '$$\\hat y(x_1, x_2=+1, x_3) = 46.5000 + 0.1667x_1 + 3.4167x_3 - 4.4167x_1 x_3.$$\n\n'
    '![习题 6.6 响应曲面与等高线图](../../images/ch6-6-surf.png)\n\n'
    '**图形解读与工艺指导**：\n'
    '1. 由于存在显著的 $AC$ 交互项（$-4.4167x_1x_3$），响应曲面呈明显的**马鞍形扭曲平面**，等高线为弯曲的双曲线族。\n'
    '2. 刀具寿命的最高区域位于**左上角**，即低切削速度（$x_1=-1$）与高切削角（$x_3=+1$）的组合处，预测寿命超过 $54$ 小时（达 $54.17$ 小时）。\n'
    '3. 若生产上需要提高切削速度（$x_1=+1$）以提升加工效率，图形直观显示必须同步将切削角调至低水平（$x_3=-1$），此时仍可维持约 $47.67$ 小时的较长寿命；反之，高切削速度配高切削角会使寿命骤降至约 $45.67$ 小时。因此响应曲面与等高线图非常有助于权衡效率与刀具寿命并选定操作窗口。'
)
add_page(6, '刀具寿命的响应曲面图与等高线图', q6, ans6, '对应 `Exercises/ch06.pdf` 的 6.6S。', related=['6.5'])

# ---- 6.7 ----
se5 = res5_full['se_eff']
t5 = float(stats.t.ppf(0.975, 16))
half5 = t5 * se5
RESULTS['6.7'] = dict(mse=res5_full['mse'], se_eff=se5, t_crit=t5, half_width=half5)
q7 = (
    '求习题 6.5 中各因子效应的标准误及近似 95% 置信限。该分析结果是否与方差分析的结论一致？\n\n'
    '（习题 6.5 为 $2^3$ 因子设计，$n=3$ 次重复，完整模型纯误差均方 $MS_E = 30.1667$，自由度 $df_E = 16$。）'
)
ans7 = (
    '**估计量与置信区间公式**：在 $n$ 次重复的 $2^k$ 因子设计中，任意因子效应估计 $\\widehat{Q}$ 的方差与标准误为\n\n'
    '$$V(\\widehat{Q}) = \\frac{4\\sigma^2}{n2^k} = \\frac{\\sigma^2}{n2^{k-2}},\\qquad \\mathrm{se}(\\widehat{Q}) = \\sqrt{\\frac{4MS_E}{n2^k}}.$$\n\n'
    '代入 $k=3, n=3, N=24, MS_E = 30.1667$（$df_E = 16$），得：\n\n'
    f'$$\\mathrm{{se}}(\\widehat{{Q}}) = \\sqrt{{\\frac{{4 \\times {f(res5_full["mse"])}}}{{24}}}} = \\sqrt{{\\frac{{{f(res5_full["mse"])}}}{{6}}}} = {f(se5)},$$\n\n'
    f'临界值 $t_{{0.025, 16}} = {f(t5)}$，95% 置信区间半宽为 $t_{{0.025,16}}\\cdot \\mathrm{{se}}(\\widehat{{Q}}) = {f(half5)}$。各效应的 95% 置信区间 $\\widehat{{Q}} \\pm {f(half5)}$ 汇总如下：\n\n'
    + effects_table(res5_full, include_ci=True)
    + '\n\n**结论对比**：仅有 **$B$、$C$ 和 $AC$** 三个效应的 95% 置信区间不包含 $0$，其余四个效应（$A,AB,BC,ABC$）的 95% 置信区间均跨过 $0$。这与习题 6.5（b）方差分析（$\\alpha=0.05$）的结论**完全一致**（因为单自由度 $F$ 检验在双侧 $\\alpha$ 水平下等价于 $t^2$ 检验）。'
)
add_page(7, '刀具寿命因子效应的标准误与 95% 置信区间', q7, ans7, '对应 `Exercises/ch06.pdf` 的 6.7。', related=['6.5'])

# ---- 6.8 ----
plot_scaled_t(res5_full['effects'], se5, 16, 'ch6-8-scaled-t.png', '习题 6.8 刀具寿命因子效应与缩放 $t_{(16)}$ 参考分布')
q8 = (
    '将习题 6.5 的各因子效应相对于适当缩放的 $t$ 分布绘制在同一张图上。这种图形展示能否充分识别重要因子？将该图的结论与方差分析结果进行比较。'
)
ans8 = (
    '**参考分布构造**：在原假设 $H_0: Q=0$ 下，因子效应估计 $\\widehat{Q}$ 满足 $\\widehat{Q}/\\mathrm{se}(\\widehat{Q}) \\sim t_{16}$。'
    f'因此用于比较各效应的参考分布是以 $\\mathrm{{se}}(\\widehat{{Q}}) = \\sqrt{{4MS_E/(n2^k)}} = {f(se5)}$ 为尺度因子、自由度为 $16$ 的缩放 $t$ 分布（95% 临界界限为 $\\pm t_{{0.025,16}}\\cdot\\mathrm{{se}}(\\widehat{{Q}}) = \\pm {f(half5)}$）。\n\n'
    '![习题 6.8 缩放 t 分布效应图](../../images/ch6-8-scaled-t.png)\n\n'
    '**图形解读与结论**：\n'
    '- 效应 $A$（$0.33$）、$AB$（$-1.67$）、$ABC$（$-2.17$）和 $BC$（$-2.83$）均落在参考分布中心及 95% 临界区间 $[-4.75, +4.75]$ 之内，与纯随机噪声一致；\n'
    '- 效应 **$B$（$+11.33$）、$AC$（$-8.83$）和 $C$（$+6.83$）** 明显落在缩放 $t$ 分布的尾部之外，一眼即可识别为显著效应。\n'
    '- 该图形展示能够直观、充分地识别重要因子，其结论与习题 6.5（b）的方差分析及习题 6.7 的置信区间**完全一致**。\n\n'
    '注：`Exercises/ch06.pdf` 的 6.8 误将缩放因子算作 $\\sqrt{MS_E/n}=\\sqrt{30.17/3}\\approx 3.173$（系误用单元均值标准误替代因子效应标准误），正确的效应尺度因子应为 $\\mathrm{se}(\\text{Effect})=\\sqrt{4MS_E/24}\\approx 2.2423$，此处已更正。'
)
add_page(8, '刀具寿命因子效应的缩放 $t$ 分布参考图', q8, ans8, '对应 `Exercises/ch06.pdf` 的 6.8；更正参考答案误用单元均值标准误 $3.173$ 作为效应缩放因子的错误（应为 $2.2423$）。', related=['6.5', '6.7'])

# ---- 6.9 ----
Y9 = np.array([
    [18.2, 18.9, 12.9, 14.4],
    [27.2, 24.0, 22.4, 22.5],
    [15.9, 14.5, 15.1, 14.2],
    [41.0, 43.9, 36.3, 39.9],
], dtype=float)
SOURCE_DATA['6.9'] = Y9.tolist()
res9 = analyze_2k(Y9, 2, active_terms=None, key='6.9')
plot_diag(res9['yh_all_lin'], res9['resid_all_lin'], 'ch6-9-diag.png', '习题 6.9 印制电路板振动水平残差诊断图')
m9 = Y9.mean(axis=1)
plot_interaction(
    ['1/16 in（A=-1）', '1/8 in（A=+1）'],
    {'40 rpm（B=-1）': [m9[0], m9[1]], '90 rpm（B=+1）': [m9[2], m9[3]]},
    '钻头尺寸（A）', '平均振动水平', '切削速度（B）',
    'ch6-9-inter.png', '习题 6.9 钻头尺寸（A）× 切削速度（B）交互作用图',
)
raw9_tbl = tab(
    ['$A$', '$B$', '处理组合', '重复 I', '重复 II', '重复 III', '重复 IV', '均值'],
    [
        ['$-$', '$-$', '$(1)$', '18.2', '18.9', '12.9', '14.4', f(m9[0])],
        ['$+$', '$-$', '$a$', '27.2', '24.0', '22.4', '22.5', f(m9[1])],
        ['$-$', '$+$', '$b$', '15.9', '14.5', '15.1', '14.2', f(m9[2])],
        ['$+$', '$+$', '$ab$', '41.0', '43.9', '36.3', '39.9', f(m9[3])],
    ],
)
q9 = (
    '使用铣床在印制电路板上切割定位槽，切割时电路板表面的振动水平被认为是槽口尺寸变异的主要来源。研究者考察了两个影响振动的因子：钻头尺寸（$A$，取 $1/16$ 与 $1/8\\text{ in}$）和切削速度（$B$，取 $40$ 与 $90\\text{ rpm}$），在每个条件下切割 4 块电路板，响应变量为三轴加速度计测得的合振动向量，数据如下：\n\n'
    + raw9_tbl
    + '\n\n**（a）** 分析该试验数据。\n\n'
    '**（b）** 绘制残差正态概率图以及残差对预测振动水平的散点图，并解释这些图形。\n\n'
    '**（c）** 绘制 $AB$ 交互作用图并解释，日常生产中建议采用哪组钻头尺寸与切削速度水平？'
)
ans9 = '\n\n'.join([
    part('a', '效应估计与方差分析',
         desc_2k(res9, '钻头尺寸（$A$）与切削速度（$B$）', '电路板铣削振动量') + '\n\n效应估计与完整方差分析表如下：\n\n'
         + effects_table(res9, include_ci=True) + '\n\n'
         + anova_table(res9['anova_rows'])
         + f'\n\n在 $\\alpha=0.05$ 水平下，钻头尺寸 $A$（效应 $+16.625, P<0.0001$）、切削速度 $B$（效应 $+7.55, P=0.0002$）以及交互作用 $AB$（效应 $+8.725, P<0.0001$）均高度显著。拟合回归模型为 ${reg_eq_coded(res9)}$。'),
    part('b', '残差诊断图与解读',
         '![习题 6.9 残差诊断图](../../images/ch6-9-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图中的点接近直线，满足正态性假定；残差 vs 拟合值图中各水平下残差离散度略呈差异（低振动组合 $b$ 处方差较小），但总体未见严重异方差或异常点，模型基本充分。'),
    part('c', '$AB$ 交互作用图与推荐操作水平',
         '![习题 6.9 AB 交互作用图](../../images/ch6-9-inter.png)\n\n'
         '由交互作用图可见：当采用小钻头（$A=-1, 1/16\\text{ in}$）时，切削速度从 $40\\text{ rpm}$ 增至 $90\\text{ rpm}$ 几乎不改变振动水平（均值分别为 $16.10$ 与 $14.925$），甚至略低；而当采用大钻头（$A=+1, 1/8\\text{ in}$）时，提高切削速度会使振动剧烈上升（从 $24.025$ 跃升至 $40.275$）。\n\n'
         '**操作建议**：由于目标是最小化振动，日常生产应选用**小钻头（$A=1/16\\text{ in}$）**；在此前提下，切削速度对振动影响极小，故可选用**较高切削速度（$B=90\\text{ rpm}$）**以兼顾低振动（均值 $14.925$）与更高加工效率。'),
])
add_page(9, '印制电路板铣削振动的 $2^2$ 因子试验', q9, ans9, '对应 `Exercises/ch06.pdf` 的 6.9S。')

# ---- 6.10 ----
Y10 = Y5[:, 0]
C10 = np.array([36.0, 40.0, 43.0, 45.0])
SOURCE_DATA['6.10'] = dict(factorial=Y10.tolist(), center=C10.tolist())
res10_full = analyze_2k(Y10, 3, active_terms=None, center=C10, key='6.10_full')
res10_red = analyze_2k(Y10, 3, active_terms=['A', 'B', 'C', 'AC'], center=C10, key='6.10_red')
plot_effect_prob(res10_full['effects'], ['B', 'C', 'AC'], 'ch6-10-eff.png', '习题 6.10 单次重复因子效应正态概率图')
plot_diag(res10_red['yh_curv_sep'], res10_red['resid_curv_sep'], 'ch6-10-diag.png', '习题 6.10 带中心点约简模型残差诊断图')

q10 = (
    '重新考虑习题 6.5 中的试验。假设试验者仅执行了重复 I 的 8 次试验（处理组合 $(1),a,b,ab,c,ac,bc,abc$ 依次为 $22,32,35,55,44,40,60,39$），并在中心点 $(0,0,0)$ 处额外增加了 4 次试验，测得响应值为 $36,40,43,45$。\n\n'
    '**（a）** 估计各因子效应。哪些效应较大？\n\n'
    '**（b）** 进行方差分析，包括纯二次弯曲检验，能得出什么结论？\n\n'
    '**（c）** 根据本试验结果写出预测刀具寿命的合适回归模型。该模型与习题 6.5（c）中的模型有无实质性差异？\n\n'
    '**（d）** 分析残差。\n\n'
    '**（e）** 关于该工艺的适宜操作条件，你能得出什么结论？'
)
ans10 = '\n\n'.join([
    part('a', '因子效应估计与初步判别',
         '中心点不影响 $2^3$ 因子点的效应估计。由重复 I 的 8 个观测算得各效应及平方和如下：\n\n'
         + effects_table(res10_full)
         + '\n\n![习题 6.10 效应正态概率图](../../images/ch6-10-eff.png)\n\n'
         '效应 **$B$（$+12.75$）、$C$（$+9.75$）与 $AC$（$-13.75$）** 明显偏大（$ABC=-6.75$ 次之）。'),
    part('b', '含纯二次弯曲检验的方差分析',
         desc_2k(res10_full, '切削速度（$A$）、刀具几何形状（$B$）与切削角（$C$）', '刀具寿命（小时）') + f'\n\n中心点纯误差 $SS_{{PE}}={f(res10_full["ss_pe"])}$，$df_{{PE}}=3$，$MS_{{PE}}={f(res10_full["ss_pe"]/3)}$。'
         '完整模型（以中心点纯误差 $MS_{PE}$ 为分母）的方差分析表如下：\n\n'
         + anova_table(res10_full['anova_rows'])
         + '\n\n约简模型（保留 $A,B,C,AC$，合并其余交互作用与纯误差）的方差分析表如下：\n\n'
         + anova_table(res10_red['anova_rows'])
         + f'\n\n**结论**：纯二次弯曲检验 $F_0={f(res10_full["ss_curv"]/(res10_full["ss_pe"]/3))}$，$P={fp(stats.f.sf(res10_full["ss_curv"]/(res10_full["ss_pe"]/3),1,3))}$（约简模型下 $P={fp(stats.f.sf(res10_red["ss_curv"]/res10_red["mse"],1,6))}$），**无任何纯二次弯曲证据**。显著效应仍为 **$B$、$C$ 和 $AC$**（完整模型下 $P$ 值依次为 $0.0193, 0.0389, 0.0157$）。'),
    part('c', '回归模型及与习题 6.5（c）的对比',
         '因纯二次弯曲不显著，使用全部 12 次试验的总均值 $\\bar y = 40.9167$ 作为截距，得约简编码回归模型：\n\n'
         f'$${reg_eq_coded(res10_red, use_grand=True)}$$\n\n'
         '与习题 6.5（c）三次重复的模型 $\\hat y = 40.8333 + 0.1667x_1 + 5.6667x_2 + 3.4167x_3 - 4.4167x_1x_3$ 相比：'
         '两个模型保留的活跃项完全一致，截距及各系数的符号与量级高度吻合（仅用一半试验次数 $12$ 次替代 $24$ 次即获得了一致的模型结构与无弯曲的额外检验信息），因此**无实质性差异**。'),
    part('d', '残差诊断分析',
         '![习题 6.10 残差诊断图](../../images/ch6-10-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图大致呈直线，残差时序图与残差 vs 拟合值图未显示明显异常趋势或离群值，说明线性加交互作用模型充分。'),
    part('e', '工艺操作条件结论',
         '与习题 6.5 结论一致，且确认了试验区域内不存在二次弯曲：应将刀具几何形状设为高水平 **$B=+1$**，切削速度设为低水平 **$A=-1$**，切削角设为高水平 **$C=+1$**（此时单次观测达 $60$ 小时，模型预测值为 $58.42$ 小时），以获得最大刀具寿命。'),
])
add_page(10, '带中心点的单次重复刀具寿命 $2^3$ 试验', q10, ans10, '对应 `Exercises/ch06.pdf` 的 6.10S。', related=['6.5'])

# ---- 6.11 ----
Y11 = np.array([
    [90, 93], [74, 78], [81, 85], [83, 80],
    [77, 78], [81, 80], [88, 82], [73, 70],
    [98, 95], [72, 76], [87, 83], [85, 86],
    [99, 90], [79, 75], [87, 84], [80, 80],
], dtype=float)
SOURCE_DATA['6.11'] = Y11.tolist()
res11_full = analyze_2k(Y11, 4, active_terms=None, key='6.11_full')
act11 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD', 'BC', 'BD', 'ABC', 'ABD']
# Strict significant terms at alpha=0.05: let's check which terms have p<0.05
sig11 = [t for t in res11_full['all_terms'] if stats.f.sf(res11_full['ss_map'][t] / res11_full['mse'], 1, 16) < 0.05]
# Hierarchical reduced model keeping all significant terms + their lower-order relatives
red11_terms = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD', 'BC', 'BD', 'ABC', 'ABD']
res11_red = analyze_2k(Y11, 4, active_terms=red11_terms, key='6.11_red')
plot_diag(res11_red['yh_all_lin'], res11_red['resid_all_lin'], 'ch6-11-diag.png', '习题 6.11 化学产率分层约简模型残差诊断图')

# Cube plots for ABC and ABD
X11, _, _, _ = design_2k(4)
m11 = Y11.mean(axis=1)
corners_abc = {(a, b, c): float(m11[(X11[:, 0] == a) & (X11[:, 1] == b) & (X11[:, 2] == c)].mean())
               for a in (-1, 1) for b in (-1, 1) for c in (-1, 1)}
corners_abd = {(a, b, d): float(m11[(X11[:, 0] == a) & (X11[:, 1] == b) & (X11[:, 3] == d)].mean())
               for a in (-1, 1) for b in (-1, 1) for d in (-1, 1)}
plot_cube(corners_abc, ('A', 'B', 'C'), 'ch6-11-cube-abc.png', '习题 6.11 因子 A、B、C 平均产率立方图')
plot_cube(corners_abd, ('A', 'B', 'D'), 'ch6-11-cube-abd.png', '习题 6.11 因子 A、B、D 平均产率立方图')

raw11_rows = []
_, lbl11, _, _ = design_2k(4)
for i in range(8):
    raw11_rows.append([
        f'${lbl11[i]}$', f(Y11[i, 0]), f(Y11[i, 1]),
        f'${lbl11[i + 8]}$', f(Y11[i + 8, 0]), f(Y11[i + 8, 1]),
    ])
q11 = (
    '为提高某化学过程的产率进行了一项试验。选取四个因子，实施了两次重复的完全随机化 $2^4$ 因子试验，结果如下表所示：\n\n'
    + tab(['处理组合', '重复 I', '重复 II', '处理组合', '重复 I', '重复 II'], raw11_rows)
    + '\n\n**（a）** 估计各因子效应。\n\n'
    '**（b）** 列出方差分析表，确定哪些因子对解释产率是重要的。\n\n'
    '**（c）** 假定四个因子均在编码区间 $[-1,+1]$ 内变化，写出预测产率的回归模型。\n\n'
    '**（d）** 绘制残差对预测产率的散点图及残差正态概率图，残差分析是否令人满意？\n\n'
    '**（e）** 两个三因子交互作用 $ABC$ 和 $ABD$ 似乎具有较大效应。分别绘制关于因子 $A,B,C$ 和因子 $A,B,D$ 的立方图（各顶点标注平均产率）。这两张图是否有助于解释数据？你会建议在四个变量的什么水平下运行该过程？'
)
ans11 = '\n\n'.join([
    part('a', '因子效应估计', effects_table(res11_full)),
    part('b', '方差分析表与显著因子判别',
         desc_2k(res11_full, '四因子 $A,B,C,D$', '化学过程产率') + '\n\n完整 $2^4$ 因子方差分析表如下：\n\n'
         + anova_table(res11_full['anova_rows'])
         + f'\n\n在 $\\alpha=0.05$ 水平下（$MS_E={f(res11_full["mse"])}, df_E=16$），显著项共有 8 个：**$A$、$C$、$D$、$AB$、$AD$、$ABC$、$ABD$ 和 $ABCD$**（其中 $A, D, AB, ABC, ABD$ 的 $P<0.001$ 最为突出；$C$ 的 $P=0.0044$，$AD$ 的 $P=0.0155$，$ABCD$ 的 $P=0.0082$）。若不计四阶交互作用，主要贡献来自 $A, C, D, AB, ABC, ABD$。'),
    part('c', '产率编码回归预测模型',
         '按分层原则保留显著的三阶交互作用 $ABC, ABD$ 及其全部低阶子项（$A,B,C,D,AB,AC,AD,BC,BD$），编码回归模型为：\n\n'
         f'$${reg_eq_coded(res11_red)}$$\n\n'
         '（若仅保留单自由度显著的 8 个项 $A,C,D,AB,AD,ABC,ABD,ABCD$，则系数分别为对应效应的一半，截距同为 $82.7812$。）'),
    part('d', '残差诊断分析',
         '![习题 6.11 残差诊断图](../../images/ch6-11-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图整体呈直线，残差时序图与残差 vs 拟合值图无明显漏斗形或弯曲结构（仅 $cd$ 组合的两个观测 $99, 90$ 差值稍大，对应残差略大但仍在正常范围内），残差分析总体令人满意。'),
    part('e', '$ABC$ 与 $ABD$ 立方图及工艺推荐',
         '![习题 6.11 ABC 立方图](../../images/ch6-11-cube-abc.png)\n\n'
         '![习题 6.11 ABD 立方图](../../images/ch6-11-cube-abd.png)\n\n'
         '两张立方图清晰揭示了高阶交互作用的影响：\n'
         '- 在 $A,B,C$ 立方图中，当 $A=-1, B=-1$ 时，平均产率最高（在 $C=-1$ 处为 $94.00$，在 $C=+1$ 处为 $86.00$）；\n'
         '- 在 $A,B,D$ 立方图中，当 $A=-1, B=-1, D=+1$ 时平均产率达到最高点 **$95.50$**（对应原始数据中处理组合 $d$ 均值 $96.5$ 与 $cd$ 均值 $94.5$）。\n\n'
         '综合原始数据与两张立方图，推荐将过程运行在 **$A=-1, B=-1, C=-1, D=+1$**（处理组合 $d$，平均产率 $96.5$；若 $C=+1$ 即组合 $cd$ 均值 $94.5$ 也接近，但 $d$ 更稳定且均值最高）。'),
])
add_page(11, '化学过程产率的 $2^4$ 因子试验与立方图分析', q11, ans11, '对应 `Exercises/ch06.pdf` 的 6.11。')

# ---- 6.12 ----
Y12 = np.array([
    [21, 22, 23, 28, 20, 26],
    [25, 26, 24, 25, 29, 27],
    [37, 39, 38, 38, 35, 36],
    [31, 34, 29, 33, 30, 35],
], dtype=float)
SOURCE_DATA['6.12'] = Y12.tolist()
res12 = analyze_2k(Y12, 2, active_terms=None, key='6.12')
plot_diag(res12['yh_all_lin'], res12['resid_all_lin'], 'ch6-12-diag.png', '习题 6.12 病毒生长试验残差诊断图')
m12 = Y12.mean(axis=1)
plot_interaction(
    ['培养基 1（A=-1）', '培养基 2（A=+1）'],
    {'12 小时（B=-1）': [m12[0], m12[1]], '18 小时（B=+1）': [m12[2], m12[3]]},
    '培养基（A）', '平均生长量', '培养时间（B）',
    'ch6-12-inter.png', '习题 6.12 培养基 × 时间交互作用图',
)
q12 = (
    '一名细菌学家研究两种不同培养基（$A$：培养基 1 和培养基 2）与两种不同培养时间（$B$：$12\\text{ h}$ 和 $18\\text{ h}$）对某病毒生长的影响，进行了 6 次重复的随机化 $2^2$ 因子设计，数据如下。请分析数据、得出适当结论，并分析残差评价模型充分性。\n\n'
    + tab(
        ['时间（h）', '培养基 1（$A=-1$）', '培养基 2（$A=+1$）'],
        [
            ['12（$B=-1$）', '21, 22, 23, 28, 20, 26', '25, 26, 24, 25, 29, 27'],
            ['18（$B=+1$）', '37, 39, 38, 38, 35, 36', '31, 34, 29, 33, 30, 35'],
        ],
    )
)
ans12 = (
    desc_2k(res12, '培养基（$A$）与培养时间（$B$）', '病毒生长量') + '\n\n**效应估计与方差分析表**：\n\n'
    + effects_table(res12, include_ci=True) + '\n\n'
    + anova_table(res12['anova_rows'])
    + f'\n\n**结论**：在 $\\alpha=0.05$ 下，培养时间 $B$（$F_0=115.51, P<0.0001$）以及培养基与时间的交互作用 $AB$（$F_0=18.02, P=0.0004$）高度显著，而培养基主效应 $A$ 单独不显著（$P=0.1906$）。\n\n'
    '![习题 6.12 交互作用图](../../images/ch6-12-inter.png)\n\n'
    '交互作用图表明：在 $12\\text{ h}$ 时培养基 2 的生长量略高于培养基 1（$26.00$ vs $23.33$）；而在 $18\\text{ h}$ 时培养基 1 的生长量显著反超培养基 2（$37.17$ vs $32.00$）。正负方向抵消导致培养基主效应平均后不显著，但培养基确实通过交互作用显著影响生长曲线。\n\n'
    '**残差分析**：\n\n![习题 6.12 残差诊断图](../../images/ch6-12-diag.png)\n\n'
    + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图接近直线，残差时序图与残差 vs 拟合值图散布均匀，无明显异常值或方差齐性违背，模型拟合充分。'
)
add_page(12, '培养基与时间对病毒生长影响的 $2^2$ 因子试验', q12, ans12, '对应 `Exercises/ch06.pdf` 的 6.12。')

# ---- 6.13 ----
Y13 = np.array([
    [5.12, 4.89, 4.98, 5.00],
    [4.95, 4.43, 4.27, 4.25],
    [6.65, 6.24, 5.49, 5.55],
    [5.28, 4.91, 4.75, 4.71],
], dtype=float)
SOURCE_DATA['6.13'] = Y13.tolist()
res13 = analyze_2k(Y13, 2, active_terms=None, key='6.13')
plot_diag(res13['yh_all_lin'], res13['resid_all_lin'], 'ch6-13-diag.png', '习题 6.13 饮料瓶配送时间残差诊断图')
m13 = Y13.mean(axis=1)
plot_interaction(
    ['玻璃瓶（A=-1）', '塑料瓶（A=+1）'],
    {'工人 1（B=-1）': [m13[0], m13[1]], '工人 2（B=+1）': [m13[2], m13[3]]},
    '瓶子类型（A）', '平均配送时间', '工人（B）',
    'ch6-13-inter.png', '习题 6.13 瓶子类型 × 工人交互作用图',
)
q13 = (
    '某饮料装瓶厂的工业工程师研究两种 32 盎司瓶子类型（$A$：玻璃瓶与塑料瓶）和两名工人（$B$：工人 1 与工人 2）对搬运并码放 40 箱（每箱 12 瓶）产品所需配送时间的影响。对 $2^2$ 因子设计进行了 4 次重复，数据如下。请分析数据、得出适当结论，并分析残差评价模型充分性。\n\n'
    + tab(
        ['瓶子类型', '工人 1（$B=-1$）', '工人 2（$B=+1$）'],
        [
            ['玻璃瓶（$A=-1$）', '5.12, 4.89, 4.98, 5.00', '6.65, 6.24, 5.49, 5.55'],
            ['塑料瓶（$A=+1$）', '4.95, 4.43, 4.27, 4.25', '5.28, 4.91, 4.75, 4.71'],
        ],
    )
)
ans13 = (
    desc_2k(res13, '饮料瓶类型（$A$）与工人（$B$）', '配送时间') + '\n\n**效应估计与方差分析表**：\n\n'
    + effects_table(res13, include_ci=True) + '\n\n'
    + anova_table(res13['anova_rows'])
    + f'\n\n**结论**：在 $\\alpha=0.05$ 水平下，瓶子类型 $A$（效应 ${f(res13["effects"]["A"])}, P={fp(stats.f.sf(res13["ss_map"]["A"]/res13["mse"],1,12))}$）与工人 $B$（效应 ${f(res13["effects"]["B"])}, P={fp(stats.f.sf(res13["ss_map"]["B"]/res13["mse"],1,12))}$）两个主效应均显著，而交互作用 $AB$ 不显著（$P={fp(stats.f.sf(res13["ss_map"]["AB"]/res13["mse"],1,12))}$）。采用塑料瓶显著缩短配送时间（平均减少约 $0.80$ 单位），且工人 1 平均耗时少于工人 2。\n\n'
    '![习题 6.13 交互作用图](../../images/ch6-13-inter.png)\n\n'
    '**残差分析**：\n\n![习题 6.13 残差诊断图](../../images/ch6-13-diag.png)\n\n'
    + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图基本呈直线，但残差 vs 拟合值图显示在最大拟合值处（玻璃瓶、工人 2，均值 $5.98$）残差波动略宽（前两次观测 $6.65, 6.24$ 明显高于后两次 $5.49, 5.55$，可能提示存在学习效应或轻微方差不齐）；总体模型仍可接受。'
)
add_page(13, '饮料瓶类型与工人对配送时间影响的 $2^2$ 试验', q13, ans13, '对应 `Exercises/ch06.pdf` 的 6.13。')

# ---- 6.14 ----
Y14 = np.array([
    [14.037, 16.165, 13.972, 13.907],
    [13.880, 13.860, 14.032, 13.914],
    [14.821, 14.757, 14.843, 14.878],
    [14.888, 14.921, 14.415, 14.932],
], dtype=float)
SOURCE_DATA['6.14'] = Y14.tolist()
res14 = analyze_2k(Y14, 2, active_terms=None, key='6.14')
# Also compute OLS without the outlier 16.165 (row 0, rep 1)
X14_rep = np.repeat(res14['X_main'], 4, axis=0)
y14_flat = Y14.ravel()
mask14 = np.ones(16, dtype=bool)
mask14[1] = False
Xd14 = np.column_stack([np.ones(15), X14_rep[mask14, 0], X14_rep[mask14, 1], X14_rep[mask14, 0] * X14_rep[mask14, 1]])
b14_clean = np.linalg.lstsq(Xd14, y14_flat[mask14], rcond=None)[0]
res14_clean_e = y14_flat[mask14] - Xd14 @ b14_clean
mse14_clean = float(np.sum(res14_clean_e ** 2) / 11)
# Type III SS for B without outlier
cov14_clean = np.linalg.inv(Xd14.T @ Xd14)
t14_clean = b14_clean / np.sqrt(np.diag(cov14_clean) * mse14_clean)
p14_clean = 2 * stats.t.sf(np.abs(t14_clean), 11)
RESULTS['6.14_clean'] = dict(coef=b14_clean.tolist(), mse=mse14_clean, pvals=p14_clean.tolist())

plot_diag(res14['yh_all_lin'], res14['resid_all_lin'], 'ch6-14-diag.png', '习题 6.14 外延层厚度残差诊断图（含异常值 16.165）')
raw14_tbl = tab(
    ['$A$（砷流速）', '$B$（沉积时间）', '重复 I', '重复 II', '重复 III', '重复 IV'],
    [
        ['$-$（55%）', '$-$（10 min）', '14.037', '16.165', '13.972', '13.907'],
        ['$+$（59%）', '$-$（10 min）', '13.880', '13.860', '14.032', '13.914'],
        ['$-$（55%）', '$+$（15 min）', '14.821', '14.757', '14.843', '14.878'],
        ['$+$（59%）', '$+$（15 min）', '14.888', '14.921', '14.415', '14.932'],
    ],
)
# Natural units model for 6.14: x1=(A-57)/2, x2=(B-12.5)/2.5
b0_14 = res14['y_grand']
b1_14 = res14['effects']['A'] / 2.0
b2_14 = res14['effects']['B'] / 2.0
b12_14 = res14['effects']['AB'] / 2.0
q14 = (
    '《AT&T Technical Journal》（1986 年 3/4 月，第 65 卷，第 39–50 页）报道了两水平因子设计在集成电路制造中的应用。一项关键工艺是在抛光硅片上生长外延层，考察两个因子：砷流速（$A$：55% 与 59%）和沉积时间（$B$：短 10 min 与长 15 min），重复 4 次，测得外延层厚度（单位：$\\mu\\text{m}$）如表 P6.1 所示：\n\n'
    + raw14_tbl
    + '\n\n**（a）** 估计各因子效应。\n\n'
    '**（b）** 进行方差分析。哪些因子是重要的？\n\n'
    '**（c）** 写出在试验区域内预测外延层厚度的回归方程。\n\n'
    '**（d）** 分析残差，是否有需要引起注意的残差？\n\n'
    '**（e）** 讨论应如何处理（d）中发现的潜在异常值。'
)
ans14 = '\n\n'.join([
    part('a', '因子效应估计', effects_table(res14, include_ci=True)),
    part('b', '方差分析',
         desc_2k(res14, '砷流量（$A$）与沉积时间（$B$）', '外延层厚度（μm）') + '\n\n完整 $2^2$ 方差分析表如下：\n\n'
         + anova_table(res14['anova_rows'])
         + f'\n\n在 $\\alpha=0.05$ 水平下，模型整体（$P={fp(stats.f.sf((res14["ss_model"]/3)/res14["mse"],3,12))}$）及所有单因子项均不显著，仅有沉积时间 $B$ 呈边缘显著（$F_0=4.31, P=0.0602$）。但如下文残差分析所示，这一结果实际上被一个严重异常值所掩盖！'),
    part('c', '外延层厚度回归方程',
         '以全部 16 个观测拟合的编码回归方程为：\n\n'
         f'$${reg_eq_coded(res14)}$$\n\n'
         '（其中 $x_1=(A-57)/2$，$x_2=(B-12.5)/2.5$；若仅保留边缘显著的沉积时间 $B$，则 $\\hat y = 14.5138 + 0.2930 x_2 = 13.0488 + 0.1172 B$。）'),
    part('d', '残差诊断与异常值识别',
         '![习题 6.14 残差诊断图](../../images/ch6-14-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图与时序图极其醒目地暴露出一个巨大正残差：处理组合 $(-,-)$ 的第 II 次重复观测值 **$16.165\\,\\mu\\text{m}$**（同组其余三个观测分别为 $14.037, 13.972, 13.907$，该点残差高达 $+1.6448$，约为其余残差标准差的数倍），显然是一个极端异常值。'),
    part('e', '潜在异常值的处理讨论',
         '1. **首先核查原始试验记录与测量过程**：检查 $16.165$ 是否为抄录/小数点错误（例如把 `14.165` 误记为 `16.165`）或工艺失控所致。若确认为记录/测量差错，应按真实值修正或剔除；若找不到明确原因，应同时报告剔除前后的敏感性分析。\n'
         f'2. **剔除该异常值后的重算结果**：剔除 $16.165$ 后，误差均方 $MS_E$ 从 ${f(res14["mse"])}$ 骤降至 **${f(mse14_clean)}$**（下降超过 94%！），此时沉积时间 $B$ 的回归系数 $\\hat\\beta_2={f(b14_clean[2])}$ 变得**高度显著**（$t={f(t14_clean[2])}, P={fp(p14_clean[2])}$），而砷流速 $A$（$P={fp(p14_clean[1])}$）与交互作用 $AB$（$P={fp(p14_clean[3])}$）仍不显著，说明沉积时间是决定外延层厚度的核心显著因子。'),
])
add_page(14, '集成电路外延层厚度的 $2^2$ 因子试验与异常值诊断', q14, ans14, '对应 `Exercises/ch06.pdf` 的 6.14。')

# ---- 6.15 ----
plot_contour(
    lambda A, B: b0_14 + b1_14 * ((A - 57.0) / 2.0) + b2_14 * ((B - 12.5) / 2.5)
                 + b12_14 * ((A - 57.0) / 2.0) * ((B - 12.5) / 2.5),
    (55.0, 59.0), (10.0, 15.0), '砷流速 A（%）', '沉积时间 B（min）', '外延层厚度（μm）',
    'ch6-15-contour.png', '习题 6.15 外延层厚度等高线图（红线为目标厚度 14.5 μm）',
    levels=10, highlight=14.5,
)
# Solve for B when A=57 (x1=0) and y=14.5
B_target_mid = 12.5 + 2.5 * (14.5 - b0_14) / b2_14
q15 = (
    '续习题 6.14。利用习题 6.14（c）的回归模型生成外延层厚度的响应曲面等高线图。假设获得 $14.5\\,\\mu\\text{m}$ 的外延层厚度至关重要，你会推荐怎样的砷流速和沉积时间设定？'
)
ans15 = (
    '![习题 6.15 外延层厚度等高线图](../../images/ch6-15-contour.png)\n\n'
    '图中红色粗线即为目标厚度 $\\hat y = 14.5\\,\\mu\\text{m}$ 的等高线：\n'
    '- 若采用仅含显著因子沉积时间 $B$ 的约简模型 $\\hat y = 14.5138 + 0.2930 x_2$，令 $\\hat y = 14.5$ 解得 $x_2 = -0.0471$，即 **沉积时间 $B \\approx 12.38\\text{ min}$（约 $12.4\\text{ min}$）**，而砷流速 $A$ 可在 $55\\%\\sim 59\\%$ 试验范围内任选；\n'
    '- 若采用包含全部三项的完整方程，当 $A=55\\%$ 时需 $B\\approx 11.7\\text{ min}$，当 $A=57\\%$ 时需 $B\\approx 12.4\\text{ min}$，当 $A=59\\%$ 时需 $B\\approx 13.0\\text{ min}$。\n\n'
    '（注：若按习题 6.14（e）剔除异常值 $16.165$ 后的纯沉积时间模型 $\\hat y = 14.3774 + 0.4316 x_2$，达到 $14.5\\,\\mu\\text{m}$ 需 $x_2 = +0.284$，即 **$B \\approx 13.2\\text{ min}$**。）'
)
add_page(15, '外延层厚度等高线图与 $14.5\\,\\mu\\text{m}$ 工艺设定', q15, ans15, '对应 `Exercises/ch06.pdf` 的 6.15。', related=['6.14'])

# ---- 6.16 ----
q16 = (
    '续习题 6.15。如果在生产过程中砷流速（$A$）比沉积时间（$B$）更难以精确控制，你对习题 6.15 的回答会如何改变？'
)
ans16 = (
    '观察习题 6.15 的等高线图（或直接求偏导 $\\frac{\\partial\\hat y}{\\partial x_1} = -0.1586 + 0.14075 x_2$）：\n'
    '- 当沉积时间处于较高水平（$x_2 \\to +1$，即 $B \\to 15\\text{ min}$）时，偏导数 $\\frac{\\partial\\hat y}{\\partial x_1} \\approx -0.018 \\approx 0$，等高线几乎与砷流速轴**水平平行**，意味着外延层厚度对砷流速的波动极其**稳健**（不敏感）；\n'
    '- 相反，当沉积时间较短（$x_2 = -1$）时，等高线倾斜较陡，砷流速波动会引起较大的厚度变异。\n\n'
    '因此，如果砷流速较难控制，在满足目标厚度 $14.5\\,\\mu\\text{m}$ 的可行组合中，应优先沿 $14.5\\,\\mu\\text{m}$ 等高线选择**较高的沉积时间**（偏向 $B \\approx 13.0\\text{ min}$、$A \\approx 59\\%$，或更一般地尽量靠近高沉积时间区域），以最大限度削弱砷流速波动向产品厚度的传递（即稳健参数设计思想）。同时结合习题 6.14（e），剔除异常值后 $AB$ 交互项本身不显著，说明全区域内厚度对砷流速的敏感度本身都很低。'
)
add_page(16, '难控因子下的外延层厚度稳健操作设定', q16, ans16, '对应 `Exercises/ch06.pdf` 的 6.16。', related=['6.14', '6.15'])

# ---- 6.17 ----
E17 = {
    'A': 76.95, 'B': -67.52, 'C': -7.84, 'D': -18.73,
    'AB': -51.32, 'AC': 11.69, 'AD': 9.78, 'BC': 20.78, 'BD': 14.74, 'CD': 1.27,
    'ABC': -2.82, 'ABD': -6.50, 'ACD': 10.20, 'BCD': -7.98, 'ABCD': -6.25,
}
L17 = lenth_stats(list(E17.values()))
RESULTS['6.17'] = dict(effects=E17, lenth=L17)
plot_effect_prob(E17, ['A', 'B', 'AB'], 'ch6-17-eff.png', '习题 6.17 效应估计正态概率图')
q17 = (
    '某试验者实施了一个 $2^4$ 设计的单次重复，算得如下效应估计：\n\n'
    + tab(
        ['主效应', '二阶交互作用', '高阶交互作用'],
        [
            ['$A = 76.95$', '$AB = -51.32$', '$ABC = -2.82$'],
            ['$B = -67.52$', '$AC = 11.69$', '$ABD = -6.50$'],
            ['$C = -7.84$', '$AD = 9.78$', '$ACD = 10.20$'],
            ['$D = -18.73$', '$BC = 20.78$', '$BCD = -7.98$'],
            ['', '$BD = 14.74$', '$ABCD = -6.25$'],
            ['', '$CD = 1.27$', ''],
        ],
    )
    + '\n\n**（a）** 构造这些效应的正态概率图。\n\n'
    '**（b）** 根据（a）中的效应概率图确定一个初步模型。'
)
ans17 = '\n\n'.join([
    part('a', '效应估计正态概率图',
         '![习题 6.17 效应正态概率图](../../images/ch6-17-eff.png)\n\n'
         f'图中绝大多数效应集中在过零点的参考直线附近，而 **$A=76.95$、$B=-67.52$ 和 $AB=-51.32$** 三个点显著偏离直线。'
         f'作为定量佐证，Lenth 方法给出 $PSE={f(L17["pse"])}$，边际误差 $ME={f(L17["me"])}$，同时边际误差 $SME={f(L17["sme"])}$，恰好仅有 $|A|,|B|,|AB|>SME$。'),
    part('b', '初步回归模型',
         '保留活跃效应 $A, B, AB$（各回归系数为效应估计的一半），得初步编码变量模型为：\n\n'
         '$$\\hat y = \\hat\\beta_0 + 38.475 x_1 - 33.760 x_2 - 25.660 x_1 x_2$$\n\n'
         '（由于题干仅给出效应估计而未提供原始观测值，总均值截距 $\\hat\\beta_0$ 保留符号表示）。'),
])
add_page(17, '由 $2^4$ 效应估计正态概率图确定初步模型', q17, ans17, '对应 `Exercises/ch06.pdf` 的 6.17。')

# ---- 6.18 ----
E18 = {
    'ABCD': -1.5138, 'ABC': -1.2661, 'ABD': -0.9852, 'ACD': -0.7566, 'BCD': -0.4842,
    'CD': -0.0795, 'BD': -0.0793, 'AD': 0.5988, 'BC': 0.9216, 'AC': 1.1616,
    'AB': 1.3266, 'D': 4.6744, 'C': 5.1458, 'B': 8.2469, 'A': 12.7151,
}
L18 = lenth_stats(list(E18.values()))
RESULTS['6.18'] = dict(effects=E18, lenth=L18)
plot_effect_prob(E18, ['A', 'B', 'C', 'D'], 'ch6-18-eff.png', '习题 6.18 效应估计正态概率图')
q18 = (
    '某 $2^4$ 因子设计的效应估计如下：$ABCD=-1.5138, ABC=-1.2661, ABD=-0.9852, ACD=-0.7566, BCD=-0.4842, CD=-0.0795, BD=-0.0793, AD=0.5988, BC=0.9216, AC=1.1616, AB=1.3266, D=4.6744, C=5.1458, B=8.2469, A=12.7151$。'
    '你是否认同“所有主效应都是活跃的”这一结论？'
)
ans18 = (
    '**认同**。绘制全部 15 个效应估计的正态概率图如下：\n\n'
    '![习题 6.18 效应正态概率图](../../images/ch6-18-eff.png)\n\n'
    f'- 全部 11 个交互作用效应（范围 $-1.5138$ 至 $+1.3266$）紧密落在过零点的参考直线上，表现出典型的零均值随机噪声特征；\n'
    f'- 四个主效应 **$A=12.7151, B=8.2469, C=5.1458, D=4.6744$** 全部明显偏离参考直线并位于右上方。\n'
    f'- Lenth 检验给出 $PSE={f(L18["pse"])}$，$ME={f(L18["me"])}$，$SME={f(L18["sme"])}$。虽然 $C,D$ 略低于保守的同时阈值 $SME$，但四个主效应均远大于 $ME$（且以 11 个交互作用合并估计误差方差 $s_E=\\sqrt{{\\sum_{{Q\\text{{交互}}}} Q^2/11}}={f(np.sqrt(np.mean([v**2 for k,v in E18.items() if len(k)>1])))}$ 时，四个主效应的 $|t|$ 统计量均超过 $4.8$，$P<0.001$），因此可以很有把握地得出**全部四个主效应 $A,B,C,D$ 均为活跃效应**的结论。'
)
add_page(18, '判别 $2^4$ 试验中所有主效应是否活跃', q18, ans18, '对应 `Exercises/ch06.pdf` 的 6.18。')

# ---- 6.19 ----
E19 = {
    'ABCD': -2.5251, 'BCD': 4.4054, 'ACD': -0.4932, 'ABD': -5.0842, 'ABC': -5.7696,
    'CD': 4.6707, 'BD': -4.6620, 'BC': -0.7982, 'AD': -1.6564, 'AC': 1.1109,
    'AB': -10.5229, 'D': -6.0275, 'C': -8.2045, 'B': -6.5304, 'A': -0.7914,
}
L19 = lenth_stats(list(E19.values()))
RESULTS['6.19'] = dict(effects=E19, lenth=L19)
plot_effect_prob(E19, [], 'ch6-19-eff.png', '习题 6.19 效应估计正态概率图')
q19 = (
    '某 $2^4$ 因子试验的效应估计列示如下，其中是否存在任何显著效应？\n\n'
    '$ABCD=-2.5251, BCD=4.4054, ACD=-0.4932, ABD=-5.0842, ABC=-5.7696, CD=4.6707, BD=-4.6620, BC=-0.7982, AD=-1.6564, AC=1.1109, AB=-10.5229, D=-6.0275, C=-8.2045, B=-6.5304, A=-0.7914$。'
)
ans19 = (
    '**不存在显著效应**。绘制全部 15 个效应估计的正态概率图如下：\n\n'
    '![习题 6.19 效应正态概率图](../../images/ch6-19-eff.png)\n\n'
    f'- 全部 15 个效应点紧密沿着一条直线分布（Shapiro–Wilk 正态性检验 $W={f(stats.shapiro(list(E19.values())).statistic)}, P={fp(stats.shapiro(list(E19.values())).pvalue)}$），无任何点明显偏离直线；\n'
    f'- Lenth 方法算得 $PSE={f(L19["pse"])}$，$ME={f(L19["me"])}$，$SME={f(L19["sme"])}$，最大绝对效应 $|AB|=10.5229 < ME$。\n\n'
    '因此，没有证据表明任何主效应或交互作用显著，所有效应估计均可视为随机误差波动。'
)
add_page(19, '判别 $2^4$ 试验是否存在显著效应', q19, ans19, '对应 `Exercises/ch06.pdf` 的 6.19。')


# ===========================================================================
# Exercises 6.20 – 6.34
# ===========================================================================

# ---- 6.20 ----
Y20 = np.array([
    [-3, -1], [0, 1], [-1, 0], [2, 3],
    [-1, 0], [2, 1], [1, 1], [6, 5],
], dtype=float)
SOURCE_DATA['6.20'] = Y20.tolist()
res20_full = analyze_2k(Y20, 3, active_terms=None, key='6.20_full')
res20_main = analyze_2k(Y20, 3, active_terms=['A', 'B', 'C'], key='6.20_main')
res20_ab = analyze_2k(Y20, 3, active_terms=['A', 'B', 'C', 'AB'], key='6.20_ab')

plot_diag(res20_main['yh_all_lin'], res20_main['resid_all_lin'], 'ch6-20-diag.png', '习题 6.20 灌装高度偏差主效应模型残差诊断图')
plot_contour(
    lambda A, B: res20_main['y_grand'] + (res20_main['effects']['A'] / 2) * ((A - 11.0) / 1.0)
                 + (res20_main['effects']['B'] / 2) * ((B - 27.5) / 2.5) + (res20_main['effects']['C'] / 2) * (-1.0),
    (10.0, 12.0), (25.0, 30.0), '碳酸化水平 A（%）', '操作压力 B（psi）', '灌装高度偏差',
    'ch6-20-contour.png', '习题 6.20 灌装高度偏差等高线图（固定线速 C = 200 b/m，红线为目标 0）',
    levels=9, highlight=0.0,
)
raw20_tbl = tab(
    ['序号', '$A$（%）', '$B$（psi）', '$C$（b/m）', '重复 1', '重复 2'],
    [
        ['1', '$-$（10）', '$-$（25）', '$-$（200）', '-3', '-1'],
        ['2', '$+$（12）', '$-$（25）', '$-$（200）', '0', '1'],
        ['3', '$-$（10）', '$+$（30）', '$-$（200）', '-1', '0'],
        ['4', '$+$（12）', '$+$（30）', '$-$（200）', '2', '3'],
        ['5', '$-$（10）', '$-$（25）', '$+$（250）', '-1', '0'],
        ['6', '$+$（12）', '$-$（25）', '$+$（250）', '2', '1'],
        ['7', '$-$（10）', '$+$（30）', '$+$（250）', '1', '1'],
        ['8', '$+$（12）', '$+$（30）', '$+$（250）', '6', '5'],
    ],
)
q20 = (
    '考虑例 5.3 灌装瓶试验的一个变体：假设碳酸化水平仅取两个水平，使试验成为两次重复的 $2^3$ 因子设计，数据如表 P6.2 所示（响应变量为灌装高度偏差）：\n\n'
    + raw20_tbl
    + '\n\n**（a）** 分析该试验数据，哪些因子显著影响灌装高度偏差？\n\n'
    '**（b）** 分析残差，是否存在模型不充分的迹象？\n\n'
    '**（c）** 建立以重要过程变量预测灌装高度偏差的模型，并用该模型绘制等高线图以帮助解释试验结果。\n\n'
    '**（d）** 在（a）中你可能注意到一个边缘显著的交互作用项。如果在（a）中未将其纳入模型，现在加入并重复分析；如果已纳入，则剔除并重复分析。该交互作用项带来了什么差异？'
)
ans20 = '\n\n'.join([
    part('a', '效应估计与方差分析',
         desc_2k(res20_full, '碳化度（$A$）、工作压力（$B$）与生产线速度（$C$）', '饮料灌装高度偏差') + '\n\n全部 7 个效应及完整方差分析表如下：\n\n'
         + effects_table(res20_full) + '\n\n'
         + anova_table(res20_full['anova_rows'])
         + f'\n\n在 $\\alpha=0.05$ 水平下，三个主效应 **$A$（碳酸化，效应 $+3.00, P<0.0001$）、$B$（压力，效应 $+2.25, P=0.0004$）、$C$（线速，效应 $+1.75, P=0.0020$）** 高度显著，而交互作用 **$AB$**（效应 $+0.75, F_0=3.60, P=0.0943$）呈边缘显著；其余交互项 $AC,BC,ABC$ 均不显著。'),
    part('b', '残差诊断分析',
         '![习题 6.20 残差诊断图](../../images/ch6-20-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图大致沿直线分布，残差时序图与残差 vs 拟合值图均呈随机散布，无明显异常值或方差不齐，模型充分性良好。'),
    part('c', '预测模型与等高线图',
         '仅含显著主效应的编码变量回归模型为：\n\n'
         f'$${reg_eq_coded(res20_main)}$$\n\n'
         '换算为自然变量（$x_1=A-11$，$x_2=(B-27.5)/2.5$，$x_3=(C-225)/25$）：\n\n'
         '$$\\hat y = -35.75 + 1.50 A + 0.45 B + 0.035 C.$$\n\n'
         '![习题 6.20 等高线图](../../images/ch6-20-contour.png)\n\n'
         '等高线为平行直线（因未含交互项），灌装高度偏差随碳酸化水平、压力和线速的增大而单调上升。若目标是将偏差控制在 $0$ 附近（图中红色粗线），在低线速 $C=200\\text{ b/m}$ 时，可在 $(A=10.5\\%, B\\approx 28.9\\text{ psi})$ 或 $(A=11.0\\%, B\\approx 27.2\\text{ psi})$ 等组合处运行。'),
    part('d', '纳入与剔除边缘显著交互作用 $AB$ 的对比',
         '纳入 $AB$ 交互项后的约简方差分析表如下：\n\n'
         + anova_table(res20_ab['anova_rows'])
         + f'\n\n**差异对比**：\n'
         f'- 仅含 $A,B,C$ 时，$SS_{{\\text{{残差}}}}=9.50, df_E=12, MS_E={f(res20_main["mse"])}$，$R^2={res20_main["r2"]*100:.2f}\\%$，$R^2_{{\\text{{adj}}}}={res20_main["r2_adj"]*100:.2f}\\%$，失拟检验 $P={fp(stats.f.sf((res20_main["ss_lof"]/4)/(res20_main["ss_pe"]/8),4,8))}$ 不显著；\n'
         f'- 纳入 $AB$（$\\hat\\beta_{{12}}=+0.375, P=0.0917$）后，$MS_E$ 从 ${f(res20_main["mse"])}$ 略降至 ${f(res20_ab["mse"])}$，$R^2_{{\\text{{adj}}}}$ 从 ${res20_main["r2_adj"]*100:.2f}\\%$ 增至 ${res20_ab["r2_adj"]*100:.2f}\\%$，但 $AB$ 在 $\\alpha=0.05$ 下仍不显著，且主效应系数完全不变（正交设计性质）。因此 $AB$ 对实际预测与工艺选点影响甚微，可优先采用更简洁的主效应模型。'),
])
add_page(20, '饮料灌装高度偏差的 $2^3$ 因子试验', q20, ans20, '对应 `Exercises/ch06.pdf` 的 6.20S。')

# ---- 6.21 ----
Y21 = np.array([
    [10.0, 18.0, 14.0, 12.5, 19.0, 16.0, 18.5],
    [0.0, 16.5, 4.5, 17.5, 20.5, 17.5, 33.0],
    [4.0, 6.0, 1.0, 14.5, 12.0, 14.0, 5.0],
    [0.0, 10.0, 34.0, 11.0, 25.5, 21.5, 0.0],
    [0.0, 0.0, 18.5, 19.5, 16.0, 15.0, 11.0],
    [5.0, 20.5, 18.0, 20.0, 29.5, 19.0, 10.0],
    [6.5, 18.5, 7.5, 6.0, 0.0, 10.0, 0.0],
    [16.5, 4.5, 0.0, 23.5, 8.0, 8.0, 8.0],
    [4.5, 18.0, 14.5, 10.0, 0.0, 17.5, 6.0],
    [19.5, 18.0, 16.0, 5.5, 10.0, 7.0, 36.0],
    [15.0, 16.0, 8.5, 0.0, 0.5, 9.0, 3.0],
    [41.5, 39.0, 6.5, 3.5, 7.0, 8.5, 36.0],
    [8.0, 4.5, 6.5, 10.0, 13.0, 41.0, 14.0],
    [21.5, 10.5, 6.5, 0.0, 15.5, 24.0, 16.0],
    [0.0, 0.0, 0.0, 4.5, 1.0, 4.0, 6.5],
    [18.0, 5.0, 7.0, 10.0, 32.5, 18.5, 8.0],
], dtype=float)
SOURCE_DATA['6.21'] = Y21.tolist()
res21_full = analyze_2k(Y21, 4, active_terms=None, key='6.21_full')
res21_red = analyze_2k(Y21, 4, active_terms=['A', 'B', 'C', 'D', 'BD', 'CD'], key='6.21_red')
# Check sqrt(y + 0.5) transformation for variance stabilization
res21_sqrt = analyze_2k(np.sqrt(Y21 + 0.5), 4, active_terms=None, key='6.21_sqrt')
plot_diag(res21_full['yh_all_lin'], res21_full['resid_all_lin'], 'ch6-21-diag.png', '习题 6.21 高尔夫推杆距离残差诊断图（原始尺度）')

X21, _, _, _ = design_2k(4)
raw21_rows = []
for i in range(16):
    raw21_rows.append([
        '10' if X21[i, 0] == -1 else '30',
        '锤头型（Mallet）' if X21[i, 1] == -1 else '凹背型（Cavity back）',
        '直推（Straight）' if X21[i, 2] == -1 else '折线推（Breaking）',
        '平坡（Level）' if X21[i, 3] == -1 else '下坡（Downhill）',
    ] + [f(v) for v in Y21[i]])
q21 = (
    '作者一直希望提高自己的高尔夫成绩。由于普通高尔夫球手约 35%–45% 的杆数花在推杆上，研究者实施了一项 7 次重复的完全随机化 $2^4$ 因子试验，研究 4 个因子对推杆精度（响应为球停稳后距离球洞中心的距离）的影响：'
    '推杆长度（$A$：10 ft 与 30 ft）、推杆类型（$B$：锤头型 Mallet 与凹背型 Cavity back）、推杆线路（$C$：直推 Straight 与折线推 Breaking）和果岭坡度（$D$：平坡 Level 与下坡 Downhill）。全部 112 次推杆数据见表 P6.3：\n\n'
    + tab(['长度 $A$ (ft)', '推杆类型 $B$', '线路 $C$', '坡度 $D$', '1', '2', '3', '4', '5', '6', '7'], raw21_rows)
    + '\n\n**（a）** 分析该试验数据，哪些因子显著影响推杆表现？\n\n'
    '**（b）** 分析该试验的残差，是否存在模型不充分的迹象？'
)
ans21 = '\n\n'.join([
    part('a', '效应估计与方差分析',
         desc_2k(res21_full, '推杆长度（$A$）、推杆类型（$B$）、路线类型（$C$）与坡度（$D$）', '距球洞中心距离（in）') + '\n\n全部 15 个因子效应与完整 $2^4$ 方差分析表如下：\n\n'
         + effects_table(res21_full) + '\n\n'
         + anova_table(res21_full['anova_rows'])
         + f'\n\n在 $\\alpha=0.05$ 水平下（$MS_E={f(res21_full["mse"])}, df_E=96$），**推杆长度 $A$**（效应 $+6.607, F_0=15.05, P=0.0002$）和**推杆类型 $B$**（效应 $-4.268, F_0=6.28, P=0.0139$）两个主效应显著；$CD$ 交互作用（$P=0.0725$）与 $BD$ 交互作用（$P=0.0882$）略呈边缘显著，其余项均不显著。\n'
         '- 实际含义：30 ft 长推杆的平均偏差比 10 ft 短推杆大约 $6.61$ 单位；凹背型（Cavity back）推杆的平均剩余距离比锤头型（Mallet）推杆小约 $4.27$ 单位，表现更佳。'),
    part('b', '残差诊断与模型充分性评估',
         '![习题 6.21 残差诊断图](../../images/ch6-21-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差诊断图显示出两方面值得注意的模型不充分迹象：\n'
         '1. **轻微右偏与上尾偏离正态**：因为距离非负且存在较多进洞零值（$y=0$），正态 Q–Q 图呈现轻度右偏（若干大残差如 41.5、41.0 落在右上方）；\n'
         '2. **方差随均值增大（轻微漏斗形）**：残差 vs 拟合值图可见均值较小时（如短推杆凹背型折线下坡均值仅 $2.29$）残差集中，均值较大时残差离散度明显扩大。\n'
         f'对响应施加平方根变换 $y^*=\\sqrt{{y+0.5}}$ 可明显改善方差齐性与正态性（变换后仍是 $A$（$P={fp(stats.f.sf(res21_sqrt["ss_map"]["A"]/res21_sqrt["mse"],1,96))}$）和 $B$（$P={fp(stats.f.sf(res21_sqrt["ss_map"]["B"]/res21_sqrt["mse"],1,96))}$）显著，结论稳健）。'),
])
add_page(21, '高尔夫推杆精度的 $2^4$ 因子试验', q21, ans21, '对应 `Exercises/ch06.pdf` 的 6.21S。')

# ---- 6.22 ----
Y22 = np.array([
    [50, 54], [44, 42], [46, 48], [42, 43],
    [49, 46], [48, 45], [47, 48], [56, 54],
], dtype=float)
SOURCE_DATA['6.22'] = Y22.tolist()
res22_full = analyze_2k(Y22, 3, active_terms=None, key='6.22_full')
plot_diag(res22_full['yh_all_lin'], res22_full['resid_all_lin'], 'ch6-22-diag.png', '习题 6.22 直邮营销订单数残差诊断图')
m22 = Y22.mean(axis=1)
X22, _, _, _ = design_2k(3)
plot_interaction(
    ['三等邮件（A=-1）', '一等邮件（A=+1）'],
    {'黑白手册（B=-1）': [m22[(X22[:, 0] == a) & (X22[:, 1] == -1)].mean() for a in (-1, 1)],
     '彩色手册（B=+1）': [m22[(X22[:, 0] == a) & (X22[:, 1] == 1)].mean() for a in (-1, 1)]},
    '邮件类型（A）', '平均订单数', '宣传册类型（B）',
    'ch6-22-inter.png', '习题 6.22 邮件类型（A）× 宣传册（B）交互作用图',
)
raw22_tbl = tab(
    ['序号', '$A$（邮件等级）', '$B$（宣传册）', '$C$（价格）', '重复 1', '重复 2'],
    [
        ['1', '$-$（三等）', '$-$（黑白）', '$-$（\\$19.95）', '50', '54'],
        ['2', '$+$（一等）', '$-$（黑白）', '$-$（\\$19.95）', '44', '42'],
        ['3', '$-$（三等）', '$+$（彩色）', '$-$（\\$19.95）', '46', '48'],
        ['4', '$+$（一等）', '$+$（彩色）', '$-$（\\$19.95）', '42', '43'],
        ['5', '$-$（三等）', '$-$（黑白）', '$+$（\\$24.95）', '49', '46'],
        ['6', '$+$（一等）', '$-$（黑白）', '$+$（\\$24.95）', '48', '45'],
        ['7', '$-$（三等）', '$+$（彩色）', '$+$（\\$24.95）', '47', '48'],
        ['8', '$+$（一等）', '$+$（彩色）', '$+$（\\$24.95）', '56', '54'],
    ],
)
q22 = (
    '某公司通过直邮营销推广产品，研究了三个因子对客户响应率的影响：$A=$ 邮件等级（三等邮件与一等邮件）、$B=$ 宣传册类型（黑白与彩色）和 $C=$ 报价（\\$19.95 与 \\$24.95）。随机抽取两组各 8000 名客户（每组内每个处理组合寄给 1000 名客户，两组作为两次重复），响应变量为收到的订单数，数据见表 P6.4：\n\n'
    + raw22_tbl
    + '\n\n**（a）** 分析该试验数据，哪些因子显著影响客户响应率？\n\n'
    '**（b）** 分析残差，是否存在模型不充分的迹象？\n\n'
    '**（c）** 你会向该公司提出什么建议？'
)
ans22 = '\n\n'.join([
    part('a', '效应估计与方差分析',
         desc_2k(res22_full, '信封类型（$A$）、邮票类型（$B$）与报价类型（$C$）', '客户响应率') + '\n\n全部 7 个效应与完整 $2^3$ 方差分析表如下：\n\n'
         + effects_table(res22_full) + '\n\n'
         + anova_table(res22_full['anova_rows'])
         + '\n\n在 $\\alpha=0.05$ 水平下，除主效应 $A$（$P=0.0977$）与 $B$（$P=0.2248$）单独不显著外，**主效应 $C$（报价）以及全部四个交互作用 $AB, AC, BC, ABC$ 均显著**（其中 $AC$ 和 $BC$ 的 $P<0.001$ 尤为强烈）。'),
    part('b', '残差诊断分析',
         '![习题 6.22 残差诊断图](../../images/ch6-22-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图、时序图及残差 vs 拟合值图均未见明显异常，误差方差齐同且近似正态，完整模型充分。（注：若以百分比响应率 $p=y/1000$ 计，二项方差 $p(1-p)/1000$ 在 $p\\in[0.042,0.056]$ 内几乎恒定，线性方差分析有效。）'),
    part('c', '商业营销建议',
         '![习题 6.22 AB 交互作用图](../../images/ch6-22-inter.png)\n\n'
         '考察全部 8 个处理组合的平均订单数与营收潜力：\n'
         '- 最高订单量组合为 **$A=+1$（一等邮件）、$B=+1$（彩色宣传册）、$C=+1$（\\$24.95 高报价）**，平均订单达 **$55.0$ 单/千人**，既获得最高响应率又实现最高单价收入（约 \\$1372/千人）；\n'
         '- 其次为 **$A=-1$（三等邮件）、$B=-1$（黑白宣传册）、$C=-1$（\\$19.95 低报价）**，平均订单 **$52.0$ 单/千人**，寄送与印刷成本最低（但单价较低，总收入约 \\$1037/千人）。\n\n'
         '**建议**：结合强烈的 $AC, BC, ABC$ 交互作用，产品呈现“高端定位效应”——若定高价 \\$24.95，必须搭配高档的一等邮件与彩色宣传册才能赢得客户信任并实现最高订单数与利润；若要走低成本路线（三等邮件+黑白宣传册），则应配合低价 \\$19.95。综合边际成本与总收入，推荐优先评估 **$A=+1, B=+1, C=+1$** 方案。'),
])
add_page(22, '直邮营销客户响应率的 $2^3$ 因子试验', q22, ans22, '对应 `Exercises/ch06.pdf` 的 6.22。')

# ---- 6.23 ----
Y_EX62 = np.array([45, 71, 48, 65, 68, 60, 80, 65, 43, 100, 45, 104, 75, 86, 70, 96], dtype=float)
SOURCE_DATA['6.23'] = Y_EX62.tolist()
terms_12 = ['A', 'B', 'C', 'D', 'AB', 'AC', 'AD', 'BC', 'BD', 'CD']
res23_pool = analyze_2k(Y_EX62, 4, active_terms=terms_12, key='6.23_pool')
res23_ex62 = analyze_2k(Y_EX62, 4, active_terms=['A', 'C', 'D', 'AC', 'AD'], key='6.23_ex62')
q23 = (
    '考虑例 6.2 中单次重复的 $2^4$ 过滤速率试验（处理组合 $(1)$ 至 $abcd$ 依次为 $45,71,48,65,68,60,80,65,43,100,45,104,75,86,70,96$）。假设我们主观假定所有三因子和四因子交互作用均可忽略，据此分析数据并与例 6.2 的结果比较。你认为即使对于较高阶交互作用，武断假定其可忽略是否是好做法？'
)
ans23 = (
    desc_2k(res23_pool, '温度（$A$）、压力（$B$）、甲醛浓度（$C$）与搅拌速率（$D$）', '过滤速率（gal/h）') + '\n\n将 4 个三因子交互作用（$ABC,ABD,ACD,BCD$）与 1 个四因子交互作用（$ABCD$）合并作为误差项（$df_E=5$）。包含全部主效应和二阶交互作用的方差分析表如下：\n\n'
    + anova_table(res23_pool['anova_rows'])
    + f'\n\n**与例 6.2 结果比较**：\n'
    f'- 在本例中，合并三、四阶交互作用后在 $\\alpha=0.05$ 下检出的显著效应恰好仍是 **$A, C, D, AC, AD$**（$P$ 值均 $\\le 0.0113$），与例 6.2 用正态概率图得到的结论一致；不过由于仅剩 $df_E=5$ 且误差均方 $MS_E=25.5625$ 略大于例 6.2 约简模型（$df_E=10, MS_E={f(res23_ex62["mse"])}$），各检验的 $F$ 值有所下降、检验功效降低。\n\n'
    '**评价**：**一般不建议武断假定高阶交互作用一定可忽略**。尽管效应稀疏原理表明高阶交互作用通常较小，但偶尔也会出现真实显著的三阶交互作用（例如习题 6.11 中的 $ABC, ABD$）。一旦真实的高阶交互作用被武断并入误差，会导致 $MS_E$ 被严重高估，从而掩盖真正重要的主效应或二阶交互作用。正确做法是先用效应的正态/半正态概率图（或 Lenth 方法）客观识别活跃效应，再合并落于参考直线上的非活跃项估计误差。'
)
add_page(23, '例 6.2 单次重复 $2^4$ 设计合并高阶交互作用的讨论', q23, ans23, '对应 `Exercises/ch06.pdf` 的 6.23。')

# ---- 6.24 ----
Y24 = np.array([
    7, 9, 34, 55, 16, 20, 40, 60,
    8, 10, 32, 50, 18, 21, 44, 61,
    8, 12, 35, 52, 15, 22, 45, 65,
    6, 10, 30, 53, 15, 20, 41, 63,
], dtype=float)
SOURCE_DATA['6.24'] = Y24.tolist()
res24_full = analyze_2k(Y24, 5, active_terms=None, key='6.24_full')
res24_red = analyze_2k(Y24, 5, active_terms=['A', 'B', 'C', 'AB'], key='6.24_red')
plot_effect_prob(res24_full['effects'], ['A', 'B', 'C', 'AB'], 'ch6-24-eff.png', '习题 6.24 半导体产率 $2^5$ 因子效应正态概率图')
X24, lbl24, _, _ = design_2k(5)
plot_diag(
    res24_red['yh_all_lin'], res24_red['resid_all_lin'],
    'ch6-24-diag.png', '习题 6.24 半导体产率残差诊断与各因子残差图',
    factor_panels=[(f'因子 {chr(65 + j)}', X24[:, j]) for j in range(5)],
)
plot_interaction(
    ['小孔径（A=-1）', '大孔径（A=+1）'],
    {'低曝光时间（B=-1）': [Y24[(X24[:, 0] == a) & (X24[:, 1] == -1)].mean() for a in (-1, 1)],
     '高曝光时间（B=+1）': [Y24[(X24[:, 0] == a) & (X24[:, 1] == 1)].mean() for a in (-1, 1)]},
    '孔径设置（A）', '平均产率', '曝光时间（B）',
    'ch6-24-inter.png', '习题 6.24 孔径（A）× 曝光时间（B）交互作用图',
)
# Project to 2^3 in (A, B, C) with 4 replicates per corner
corners24 = {}
ranges24 = {}
for a in (-1, 1):
    for b in (-1, 1):
        for c in (-1, 1):
            sub = Y24[(X24[:, 0] == a) & (X24[:, 1] == b) & (X24[:, 2] == c)]
            corners24[(a, b, c)] = float(sub.mean())
            ranges24[(a, b, c)] = float(sub.max() - sub.min())
plot_cube(corners24, ('A 孔径', 'B 曝光时间', 'C 显影时间'), 'ch6-24-cube.png',
          '习题 6.24 投影为 A、B、C 的 $2^3$ 立方图（均值与极差 R）', ranges=ranges24)

raw24_rows = []
for i in range(8):
    raw24_rows.append([
        f'${lbl24[i]}={int(Y24[i])}$', f'${lbl24[i+8]}={int(Y24[i+8])}$',
        f'${lbl24[i+16]}={int(Y24[i+16])}$', f'${lbl24[i+24]}={int(Y24[i+24])}$',
    ])
q24 = (
    '某半导体制造厂为提高产率实施了一项单次重复的 $2^5$ 因子试验，五个两水平因子分别为：$A=$ 孔径设置（小、大）、$B=$ 曝光时间（低于标称 20%、高于标称 20%）、$C=$ 显影时间（30 s、45 s）、$D=$ 掩模尺寸（小、大）和 $E=$ 刻蚀时间（14.5 min、15.5 min），试验结果如下：\n\n'
    + tab(['第 1 列', '第 2 列', '第 3 列', '第 4 列'], raw24_rows)
    + '\n\n**（a）** 构造效应估计的正态概率图。哪些效应看起来较大？\n\n'
    '**（b）** 进行方差分析以确认（a）的发现。\n\n'
    '**（c）** 写出将产率与显著过程变量联系起来的回归模型。\n\n'
    '**（d）** 在正态概率尺度上绘制残差图，图形是否令人满意？\n\n'
    '**（e）** 绘制残差对预测产率以及残差对五个因子的散点图，并加以评论。\n\n'
    '**（f）** 解释所有显著的交互作用。\n\n'
    '**（g）** 你对工艺操作条件有何建议？\n\n'
    '**（h）** 将该 $2^5$ 设计投影为仅含重要因子的 $2^k$ 设计，画出立方图并在各顶点标注产率均值与极差。该图是否有助于解释试验结果？'
)
ans24 = '\n\n'.join([
    part('a', '效应估计与正态概率图',
         '![习题 6.24 效应正态概率图](../../images/ch6-24-eff.png)\n\n'
         f'由正态概率图清晰可见，仅有四个效应显著偏离参考直线：**$B=+33.9375$、$A=+11.1375$（精确值 $11.125$）、$C=+9.6875$ 和 $AB=+7.9375$**（Lenth $PSE={f(res24_full["lenth"]["pse"])}, SME={f(res24_full["lenth"]["sme"])}$，恰好这四个效应远大于 $SME$）；涉及 $D$ 和 $E$ 的全部效应均接近零。'),
    part('b', '方差分析确认',
         desc_2k(res24_red, '光圈设置（$A$）、曝光时间（$B$）、显影时间（$C$）、掩模尺寸（$D$）与刻蚀时间（$E$）', '半导体晶圆产率') + '\n\n合并其余 27 个非活跃效应作为残差（$df_E=27$），约简模型方差分析表如下：\n\n'
         + anova_table(res24_red['anova_rows'])
         + f'\n\n四个效应 $A, B, C, AB$ 的 $P$ 值均 $<0.0001$，$R^2={res24_red["r2"]*100:.2f}\\%$，$MS_E={f(res24_red["mse"])}$，完全证实了（a）的结论。'),
    part('c', '产率回归预测模型',
         f'$${reg_eq_coded(res24_red)}$$\n\n其中 $x_1,x_2,x_3\\in[-1,+1]$ 分别对应孔径 $A$、曝光时间 $B$ 和显影时间 $C$。'),
    part('d', '残差正态概率图评价',
         '![习题 6.24 残差诊断图](../../images/ch6-24-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 上排左图残差正态 Q–Q 图中的点紧密沿直线分布，无明显偏离正态性或极端离群值，正态性假定令人满意。'),
    part('e', '残差 vs 预测值与各因子散点图评论',
         '上排右图（残差 vs 拟合值）与下排五张（残差 vs $A,B,C,D,E$）散点图均呈以零为中心的均匀水平带状分布，无漏斗形异方差或遗漏因子迹象；尤其是 $D$、$E$ 两图中正负水平下的残差离散度一致，进一步确认 $D,E$ 既不影响均值也不影响方差。'),
    part('f', '显著交互作用 $AB$ 的解释',
         '![习题 6.24 AB 交互作用图](../../images/ch6-24-inter.png)\n\n'
         '当曝光时间取低水平（$B=-1$）时，增大孔径（$A$ 从小到大）仅使平均产率增加约 $3.19$（从 $11.63$ 升至 $14.81$）；而当曝光时间取高水平（$B=+1$）时，增大孔径可使平均产率大幅增加 $19.06$（从 $37.63$ 跃升至 $56.69$），呈现显著的协同增效作用。'),
    part('g', '工艺操作条件建议',
         '为使产率最大化，应将三个活跃因子均设定在高水平：**大孔径（$A=+1$）、高曝光时间（$B=+1$，高于标称 20%）和长显影时间（$C=+1, 45\\text{ s}$）**（预测产率 $61.88$，实测均值 $62.25$）。非显著因子 $D$（掩模尺寸）和 $E$（刻蚀时间）可按成本最低或生产最便利的条件设定。'),
    part('h', '投影为 $2^3$ 设计立方图与解释',
         '舍弃不显著的 $D$ 和 $E$ 后，原单次重复 $2^5$ 设计精确投影为关于 $(A,B,C)$ 的 **$4$ 次重复 $2^3$ 因子设计**（每顶点含 4 个观测）：\n\n'
         '![习题 6.24 投影立方图](../../images/ch6-24-cube.png)\n\n'
         '立方图非常直观地展示了强 $AB$ 交互作用（$B=+$ 顶面的 $A$ 增幅远大于 $B=-$ 底面）、$C$ 的稳定正向提升（前后对应顶点均增加约 $9\\sim 10$），以及最优顶点 $(A+, B+, C+)$ 的高均值 $62.25$ 与较小的极差 $R=5$（与其余顶点 $R\\in[2,5]$ 相当，显示方差稳定）。'),
])
add_page(24, '半导体制造产率的 $2^5$ 因子试验与设计投影', q24, ans24, '对应 `Exercises/ch06.pdf` 的 6.24S。')

# ---- 6.25 ----
C25 = np.array([68.0, 74.0, 76.0, 70.0])
SOURCE_DATA['6.25'] = dict(factorial=Y24.tolist(), center=C25.tolist())
res25 = analyze_2k(Y24, 5, active_terms=['A', 'B', 'C', 'AB'], center=C25, key='6.25')
q25 = (
    '续习题 6.24。假设试验者在原有 32 次试验之外又增加了 4 个中心点，中心点处测得的产率分别为 $68, 74, 76, 70$。\n\n'
    '**（a）** 重新分析该试验，并包括纯二次弯曲检验。\n\n'
    '**（b）** 讨论你的下一步工作应当是什么。'
)
ans25 = '\n\n'.join([
    part('a', '含纯二次弯曲检验的重新分析',
         desc_2k(res25, '光圈设置（$A$）、曝光时间（$B$）、显影时间（$C$）、掩模尺寸（$D$）与刻蚀时间（$E$）', '半导体晶圆产率') + f'\n\n中心点纯误差 $SS_{{PE}}={f(res25["ss_pe"])}$，$df_{{PE}}=3$，$MS_{{PE}}={f(res25["ss_pe"]/3)}$。'
         '约简模型（含 $A,B,C,AB$ 与纯二次弯曲检验）的方差分析表如下：\n\n'
         + anova_table(res25['anova_rows'])
         + f'\n\n纯二次弯曲统计量 $F_{{\\text{{弯曲}}}} = {f(res25["ss_curv"]/res25["mse"])}$，$P < 0.0001$（即使以中心点纯误差 $MS_{{PE}}={f(res25["ss_pe"]/3)}$ 检验，$F_0={f(res25["ss_curv"]/(res25["ss_pe"]/3))}, P<0.0001$），**存在极强的纯二次弯曲**！且中心点平均产率（$72.0$）显著高于全部因子点均值（$30.53$）甚至高于最优角点（$62.25$），表明真实产率响应曲面在试验区域内部呈上凸（极大值）形态，一阶加交互模型不再充分。'),
    part('b', '下一步试验建议',
         '1. 由于 $D,E$ 不显著，可固定 $D,E$ 并将设计投影到活跃因子上；注意 $A$（孔径设置：小/大）若为定性或仅取两水平，则对定量活跃因子 **$B$（曝光时间）与 $C$（显影时间）**（若 $A$ 也可连续调节则包括 $A$）**补充轴向点（星号点）和若干额外中心点**，将现有因子设计扩充为**中心复合设计（CCD）**，并把新旧阶段设为区组以分离时间区组效应；\n'
         '2. 拟合完整二阶响应曲面模型，利用响应曲面法（RSM）精确定位使产率最大的最优工艺参数点。'),
])
add_page(25, '带中心点的半导体产率 $2^5$ 试验与弯曲检验', q25, ans25, '对应 `Exercises/ch06.pdf` 的 6.25。', related=['6.24'])

# ---- 6.26 ----
Y26 = np.array([12, 18, 13, 16, 17, 15, 20, 15, 10, 25, 13, 24, 19, 21, 17, 23], dtype=float)
ORD26 = np.array([5, 9, 8, 13, 3, 7, 14, 1, 6, 11, 2, 15, 4, 16, 10, 12], dtype=int)
SOURCE_DATA['6.26'] = dict(y=Y26.tolist(), run_order=ORD26.tolist())
res26_full = analyze_2k(Y26, 4, active_terms=None, key='6.26_full')
res26_red = analyze_2k(Y26, 4, active_terms=['A', 'C', 'D', 'AC', 'AD'], key='6.26_red')
plot_effect_prob(res26_full['effects'], ['A', 'C', 'D', 'AC', 'AD'], 'ch6-26-eff.png', '习题 6.26 工艺开发产率 $2^4$ 效应正态概率图')
plot_diag(res26_red['yh_all_lin'], res26_red['resid_all_lin'], 'ch6-26-diag.png',
          '习题 6.26 工艺开发产率残差诊断图（按真实运行顺序）', run_order=ORD26)
X26, _, _, _ = design_2k(4)
corners26, ranges26 = {}, {}
for a in (-1, 1):
    for c in (-1, 1):
        for d in (-1, 1):
            sub = Y26[(X26[:, 0] == a) & (X26[:, 2] == c) & (X26[:, 3] == d)]
            corners26[(a, c, d)] = float(sub.mean())
            ranges26[(a, c, d)] = float(sub.max() - sub.min())
plot_cube(corners26, ('A 时间', 'C 压力', 'D 温度'), 'ch6-26-cube.png',
          '习题 6.26 坍缩为 A、C、D 的 $2^3$ 立方图（均值与极差 R）', ranges=ranges26)

raw26_rows = []
for i in range(16):
    raw26_rows.append([
        str(i + 1), str(ORD26[i]),
        '$+$' if X26[i, 0] == 1 else '$-$', '$' + ('+' if X26[i, 1] == 1 else '-') + '$',
        '$+$' if X26[i, 2] == 1 else '$-$', '$+$' if X26[i, 3] == 1 else '$-$',
        f(Y26[i]),
    ])
q26 = (
    '在一项关于产率的工艺开发研究中，考察了四个两水平因子：时间（$A$：2.5 与 3 h）、浓度（$B$：14% 与 18%）、压力（$C$：60 与 80 psi）和温度（$D$：225 与 250 °C）。实施了单次重复的 $2^4$ 设计，结果见表 P6.5：\n\n'
    + tab(['标准序号', '实际运行顺序', '$A$', '$B$', '$C$', '$D$', '产率（lbs）'], raw26_rows)
    + '\n\n**（a）** 构造效应估计的正态概率图，哪些因子看起来有较大效应？\n\n'
    '**（b）** 以（a）中正态概率图为指导构造误差项并进行方差分析，你的结论是什么？\n\n'
    '**（c）** 写出将产率与重要过程变量联系起来的回归模型。\n\n'
    '**（d）** 分析该试验的残差，分析结果是否提示任何潜在问题？\n\n'
    '**（e）** 能否将该设计坍缩为一个两次重复的 $2^3$ 设计？如果可以，画出该设计立方图并在各顶点标注产率均值与极差，并解释结果。'
)
ans26 = '\n\n'.join([
    part('a', '效应估计与正态概率图',
         effects_table(res26_full) + '\n\n![习题 6.26 效应正态概率图](../../images/ch6-26-eff.png)\n\n'
         '由效应表和正态概率图可见，**$A$（$+5.50$）、$AC$（$-4.25$）、$AD$（$+4.25$）、$D$（$+3.00$）和 $C$（$+2.00$）** 偏离零均值参考直线，而涉及浓度 $B$ 的所有效应均很小。'),
    part('b', '方差分析与结论',
         desc_2k(res26_red, '反应时间（$A$）、浓度（$B$）、温度（$C$）与催化剂类型（$D$）', '工艺开发产率') + '\n\n保留活跃项 $A, C, D, AC, AD$，将其余 10 个非活跃效应合并作为残差（$df_E=10$），方差分析表如下：\n\n'
         + anova_table(res26_red['anova_rows'])
         + f'\n\n在 $\\alpha=0.05$ 下，**$A, C, D, AC, AD$ 全部高度显著**（$P\\le 0.0068$），$MS_E={f(res26_red["mse"])}$，$R^2={res26_red["r2"]*100:.2f}\\%$，浓度 $B$ 不显著。'),
    part('c', '产率回归预测模型',
         f'$${reg_eq_coded(res26_red)}$$\n\n其中 $x_1=(A-2.75)/0.25$，$x_3=(C-70)/10$，$x_4=(D-237.5)/12.5$。'),
    part('d', '残差诊断分析',
         '![习题 6.26 残差诊断图](../../images/ch6-26-diag.png)\n\n'
         + RESID_NOTE_WITH_ORDER + ' 残差正态 Q–Q 图接近直线，按实际运行顺序绘制的残差时序图无明显漂移或自相关，残差 vs 拟合值图散布均匀，未见明显潜在问题。'),
    part('e', '坍缩为两次重复 $2^3$ 设计的立方图与解读',
         '**可以**。由于浓度 $B$ 及其所有交互作用均不显著，舍弃 $B$ 后原 $2^4$ 单次重复精确坍缩为关于 $(A,C,D)$ 的**两次重复 $2^3$ 设计**：\n\n'
         '![习题 6.26 坍缩立方图](../../images/ch6-26-cube.png)\n\n'
         '立方图直观显示：当时间取高水平（$A=+1, 3\\text{ h}$）、温度取高水平（$D=+1, 250\\,^\\circ\\text{C}$）且压力取低水平（$C=-1, 60\\text{ psi}$）时，平均产率达到最大值 **$24.50\\text{ lbs}$**（且极差仅 $R=1.00$，重复性极佳）；当压力升至高水平 $C=+1$ 时，$(A+,C+,D+)$ 均值为 $22.00\\text{ lbs}$。因此推荐运行在 **$A=+1, C=-1, D=+1$**，$B$ 取经济水平（如低浓度 14%）。'),
])
add_page(26, '工艺开发产率的 $2^4$ 试验与设计坍缩', q26, ans26, '对应 `Exercises/ch06.pdf` 的 6.26S。')

# ---- 6.27 ----
plot_contour(
    lambda A, D: res26_red['y_grand'] + (res26_red['effects']['A'] / 2) * ((A - 2.75) / 0.25)
                 + (res26_red['effects']['C'] / 2) * (-1.0)
                 + (res26_red['effects']['D'] / 2) * ((D - 237.5) / 12.5)
                 + (res26_red['effects']['AC'] / 2) * ((A - 2.75) / 0.25) * (-1.0)
                 + (res26_red['effects']['AD'] / 2) * ((A - 2.75) / 0.25) * ((D - 237.5) / 12.5),
    (2.5, 3.0), (225.0, 250.0), '反应时间 A（h）', '反应温度 D（°C）', '产率（lbs）',
    'ch6-27-contour.png', '习题 6.27 产率响应曲面与等高线图（固定压力 C = 60 psi）', show_3d=True,
)
q27 = (
    '续习题 6.26。利用习题 6.26（c）的回归模型生成产率的响应曲面等高线图，并讨论该响应曲面图的实用价值。'
)
ans27 = (
    '由于压力 $C$ 在高时间（$A=+1$）下具有负向交互效应（$AC=-4.25$），将压力固定在更优的低水平 $C=60\\text{ psi}$（$x_3=-1$），回归方程化为：\n\n'
    '$$\\hat y(x_1, x_3=-1, x_4) = 16.3750 + 4.8750 x_1 + 1.5000 x_4 + 2.1250 x_1 x_4.$$\n\n'
    '![习题 6.27 响应曲面与等高线图](../../images/ch6-27-contour.png)\n\n'
    '**实用价值**：\n'
    '1. 图形直观标示出产率上升的最陡方向指向右上角（长时间 $A=3\\text{ h}$、高温度 $D=250\\,^\\circ\\text{C}$，预测产率达 $24.88\\text{ lbs}$），并且等高线在右上角向设计边界外继续攀升，提示后续可沿该方向开展最速上升试验以进一步提高产率；\n'
    '2. 工程师可直接从等高线读取满足任意目标产率（例如 $\\ge 22\\text{ lbs}$）的时间–温度折中组合，便于在能耗（温度）与产能周期（时间）之间做经济权衡。'
)
add_page(27, '工艺开发产率的响应曲面图与实用价值', q27, ans27, '对应 `Exercises/ch06.pdf` 的 6.27S。', related=['6.26'])

# ---- 6.28 ----
Y28 = np.array([
    [11, 9, 10, 10, 11, 10, 8, 9],
    [15, 10, 16, 14, 12, 9, 6, 15],
    [9, 12, 11, 11, 11, 11, 11, 12],
    [16, 17, 15, 12, 13, 13, 11, 11],
    [10, 11, 15, 8, 6, 8, 9, 14],
    [12, 13, 14, 13, 9, 13, 14, 9],
    [10, 12, 13, 10, 7, 7, 17, 13],
    [15, 12, 15, 13, 12, 12, 9, 14],
], dtype=float)
SOURCE_DATA['6.28'] = Y28.tolist()
res28_a = analyze_2k(Y28, 3, active_terms=None, key='6.28_naive')
y28_mean = Y28.mean(axis=1)
y28_sd = Y28.std(axis=1, ddof=1)
res28_mean = analyze_2k(y28_mean, 3, active_terms=['A', 'B'], key='6.28_mean')
res28_sd = analyze_2k(y28_sd, 3, active_terms=['A', 'C', 'AC'], key='6.28_sd')
plot_effect_prob(res28_mean['effects'], ['A', 'B'], 'ch6-28-eff-mean.png', '习题 6.28 批次均值效应正态概率图')
plot_effect_prob(res28_sd['effects'], ['A', 'C', 'AC'], 'ch6-28-eff-sd.png', '习题 6.28 批次标准差效应正态概率图')

X28, _, _, _ = design_2k(3)
raw28_rows = []
for i in range(8):
    raw28_rows.append([
        str(i + 1), '$' + ('+' if X28[i, 0] == 1 else '-') + '$',
        '$' + ('+' if X28[i, 1] == 1 else '-') + '$', '$' + ('+' if X28[i, 2] == 1 else '-') + '$',
    ] + [str(int(v)) for v in Y28[i]] + [f(y28_mean[i], 4), f(y28_sd[i], 4)])
q28 = (
    '**美味布朗尼试验**。作者在课程中安排了一项由 Gretchen Krueger 在亚利桑那州立大学完成的实际烘焙试验，研究三个因子对布朗尼美味程度评分的影响：$A=$ 烤盘材质（玻璃 $-$、铝 $+$）、$B=$ 搅拌方式（勺子 $-$、搅拌机 $+$）和 $C=$ 预拌粉品牌（昂贵 $-$、便宜 $+$）。共烤制 8 批布朗尼，每批由 8 名品尝评委打分（注：原书表 P-37 将第 8 批误印为批号 `9`），数据如下：\n\n'
    + tab(['批次', '$A$', '$B$', '$C$', '1', '2', '3', '4', '5', '6', '7', '8', '批次均值', '批次标准差'], raw28_rows)
    + '\n\n**（a）** 将该试验数据当作 8 次重复的 $2^3$ 因子设计进行分析，并对结果加以评论。\n\n'
    '**（b）** （a）中的分析方法是否正确？试验一共只烤了 8 批布朗尼，我们真的有 $2^3$ 设计的 8 次重复吗？\n\n'
    '**（c）** 改对每批美味评分的均值和标准差分别进行分析，并对结果加以评论。这种分析是否比（a）更合适？为什么？'
)
ans28 = '\n\n'.join([
    part('a', '当作 8 次重复 $2^3$ 设计的分析',
         desc_2k(res28_a, '烤盘材质（$A$）、搅拌方式（$B$）与配方（$C$）', '布朗尼品尝评分') + '\n\n按 $n=8$ 重复（$N=64, df_E=56$）计算的方差分析表如下：\n\n'
         + anova_table(res28_a['anova_rows'])
         + f'\n\n表面上，在 $\\alpha=0.05$ 下因子 **$A$（烤盘材质，$P={fp(stats.f.sf(res28_a["ss_map"]["A"]/res28_a["mse"],1,56))}$）** 和 **$B$（搅拌方式，$P={fp(stats.f.sf(res28_a["ss_map"]["B"]/res28_a["mse"],1,56))}$）** 显著（铝盘和搅拌机评分更高），其余效应不显著。'),
    part('b', '对（a）分析方法正确性的批判',
         '**不正确**。我们**并没有** $2^3$ 设计的 8 次真正重复！\n'
         '- 真正重复（true replication）要求对同一处理组合独立重新配料、搅拌并烘烤 8 批布朗尼；而本试验每个处理组合仅烤制了 **1 批**，8 名评委对同一批布朗尼的打分属于**重复测量/子抽样（repeated measurements / subsampling）**，仅反映“批内评委间变异”，完全没有包含“批次间工艺准备与烘烤变异”。\n'
         '- 将子样本误差当作纯试验误差（假性重复 pseudoreplication）会系统性低估真实试验误差并虚增自由度（将单次重复误夸大为 $df_E=56$），导致 I 类错误率失控。'),
    part('c', '基于批次均值与批次标准差的分析及评价',
         '将每批 8 位评委的评分汇总为**批次均值 $\\bar y$** 和**批次标准差 $s$**，从而还原为真实的**单次重复 $2^3$ 设计**：\n\n'
         '**1. 批次均值 $\\bar y$ 分析**：\n\n'
         + effects_table(res28_mean) + '\n\n'
         '![习题 6.28 批次均值效应图](../../images/ch6-28-eff-mean.png)\n\n'
         '以非活跃项合并作为误差的约简方差分析表（保留 $A, B$）：\n\n'
         + anova_table(res28_mean['anova_rows'])
         + f'\n\n均值分析表明 **$A$（铝盘均值高 $2.22$，$P={fp(stats.f.sf(res28_mean["ss_map"]["A"]/res28_mean["mse"],1,5))}$）** 和 **$B$（搅拌机均值高 $1.16$，$P={fp(stats.f.sf(res28_mean["ss_map"]["B"]/res28_mean["mse"],1,5))}$）** 显著提升美味评分均值。\n\n'
         '**2. 批次标准差 $s$ 分析**：\n\n'
         + effects_table(res28_sd) + '\n\n'
         '![习题 6.28 批次标准差效应图](../../images/ch6-28-eff-sd.png)\n\n'
         '保留 $A, C, AC$ 的约简方差分析表：\n\n'
         + anova_table(res28_sd['anova_rows'])
         + f'\n\n标准差分析揭示了一个（a）完全无法发现的关键现象：**$AC$ 交互作用（$P={fp(stats.f.sf(res28_sd["ss_map"]["AC"]/res28_sd["mse"],1,4))}$）** 显著影响评分的一致性（方差）：使用玻璃盘配昂贵预拌粉或铝盘配便宜预拌粉时评委意见更一致（标准差更小），而玻璃盘配便宜预拌粉或铝盘配昂贵预拌粉时评分离散度显著增大。\n\n'
         '**为何更合适**：因为真正的试验单元是“批次”而非“评委”，按批次均值分析避免了假性重复错误；同时分析批次标准差还能识别影响品质稳定性（变异）的因子。'),
])
add_page(28, '美味布朗尼试验：真重复与重复测量的辨析', q28, ans28, '对应 `Exercises/ch06.pdf` 的 6.28S；注记原书表 P-37 第 8 批批号误印为 9。')

# ---- 6.29 ----
Y29_MW = np.array([2400, 2410, 2315, 2510, 2615, 2625, 2400, 2750,
                   2400, 2390, 2300, 2520, 2625, 2630, 2500, 2710], dtype=float)
C29_MW = np.array([2515, 2500, 2400, 2475], dtype=float)
Y29_VIS = np.array([1400, 1500, 1520, 1630, 1380, 1525, 1500, 1620,
                    1400, 1525, 1500, 1500, 1420, 1490, 1500, 1600], dtype=float)
C29_VIS = np.array([1500, 1460, 1525, 1500], dtype=float)
ORD29 = np.array([18, 9, 13, 8, 3, 11, 14, 17, 6, 7, 2, 10, 4, 19, 15, 20, 1, 5, 16, 12], dtype=int)
SOURCE_DATA['6.29'] = dict(mw=Y29_MW.tolist(), mw_c=C29_MW.tolist(), vis=Y29_VIS.tolist(), vis_c=C29_VIS.tolist(), run_order=ORD29.tolist())

res29_mw_full = analyze_2k(Y29_MW, 4, active_terms=None, center=C29_MW, key='6.29_mw_full')
res29_mw_red = analyze_2k(Y29_MW, 4, active_terms=['A', 'B', 'C', 'AB'], center=C29_MW, key='6.29_mw_red')
res29_vis_full = analyze_2k(Y29_VIS, 4, active_terms=None, center=C29_VIS, key='6.29_vis_full')
res29_vis_red = analyze_2k(Y29_VIS, 4, active_terms=['A', 'B'], center=C29_VIS, key='6.29_vis_red')

plot_effect_prob(res29_mw_full['effects'], ['A', 'B', 'C', 'AB'], 'ch6-29-eff-mw.png', '习题 6.29 分子量效应正态概率图')
plot_diag(res29_mw_red['yh_curv_sep'], res29_mw_red['resid_curv_sep'], 'ch6-29-diag-mw.png',
          '习题 6.29 分子量模型残差诊断图（按真实运行顺序）', run_order=ORD29)
plot_effect_prob(res29_vis_full['effects'], ['A', 'B'], 'ch6-29-eff-vis.png', '习题 6.29 黏度效应正态概率图')
plot_diag(res29_vis_red['yh_curv_sep'], res29_vis_red['resid_curv_sep'], 'ch6-29-diag-vis.png',
          '习题 6.29 黏度模型残差诊断图（按真实运行顺序）', run_order=ORD29)

X29, _, _, _ = design_2k(4)
raw29_rows = []
for i in range(16):
    raw29_rows.append([
        str(i + 1), str(ORD29[i]),
        '$+$' if X29[i, 0] == 1 else '$-$', '$' + ('+' if X29[i, 1] == 1 else '-') + '$',
        '$+$' if X29[i, 2] == 1 else '$-$', '$+$' if X29[i, 3] == 1 else '$-$',
        f(Y29_MW[i]), f(Y29_VIS[i]),
    ])
for i in range(4):
    raw29_rows.append([str(17 + i), str(ORD29[16 + i]), '0', '0', '0', '0', f(C29_MW[i]), f(C29_VIS[i])])

q29 = (
    '对某聚合物生产化学过程进行了一项带 4 个中心点的 $2^4$ 因子试验，研究四个因子：温度（$A$：100 与 120 °C）、催化剂浓度（$B$：4% 与 8%）、时间（$C$：20 与 30 min）和压力（$D$：60 与 75 psi），观测两个响应：分子量和黏度，数据见表 P6.6：\n\n'
    + tab(['标准序号', '实际运行顺序', '$A$', '$B$', '$C$', '$D$', '分子量', '黏度'], raw29_rows)
    + '\n\n**（a）** 仅考虑分子量响应，绘制效应估计的正态概率图，哪些效应看起来重要？\n\n'
    '**（b）** 用方差分析确认（a）的结果，是否存在弯曲迹象？\n\n'
    '**（c）** 写出以重要变量预测分子量的回归模型。\n\n'
    '**（d）** 分析残差并评价模型充分性。\n\n'
    '**（e）** 对黏度响应重复（a）–（d）。'
)
ans29 = '\n\n'.join([
    part('a', '分子量效应正态概率图与判别',
         effects_table(res29_mw_full) + '\n\n![习题 6.29 分子量效应图](../../images/ch6-29-eff-mw.png)\n\n'
         '效应正态概率图清晰标示出四个活跃项：**时间 $C$（$+197.50$）、温度 $A$（$+118.75$）、交互作用 $AB$（$+118.75$）**（以及按分层原则保留的 $B=+12.50$）。'),
    part('b', '分子量方差分析与弯曲检验',
         desc_2k(res29_mw_red, '温度（$A$）、催化剂（$B$）、时间（$C$）与浓度（$D$）', '聚合物分子量') + '\n\n约简模型（保留 $A, B, C, AB$）的方差分析表如下：\n\n'
         + anova_table(res29_mw_red['anova_rows'])
         + f'\n\n**结论**：$A$、$C$、$AB$ 高度显著（$P<0.0001$）；纯二次弯曲 $F_0={f(res29_mw_red["ss_curv"]/res29_mw_red["mse"])}, P={fp(stats.f.sf(res29_mw_red["ss_curv"]/res29_mw_red["mse"],1,14))}$，失拟检验 $P={fp(stats.f.sf((res29_mw_red["ss_lof"]/11)/(res29_mw_red["ss_pe"]/3),11,3))}$，**均无显著弯曲或失拟迹象**。'),
    part('c', '分子量回归模型',
         '由于弯曲不显著，使用全部 20 次观测总均值作为截距，得编码变量预测模型：\n\n'
         f'$${reg_eq_coded(res29_mw_red, response_sym=r"\hat y_{\text{MW}}", use_grand=True)}$$\n\n'
         '其中 $x_1=(A-110)/10, x_2=(B-6)/2, x_3=(C-25)/5$。'),
    part('d', '分子量残差诊断',
         '![习题 6.29 分子量残差诊断图](../../images/ch6-29-diag-mw.png)\n\n'
         + RESID_NOTE_WITH_ORDER + ' 残差正态 Q–Q 图接近直线，按实际运行顺序绘制的残差时序图和残差 vs 拟合值图均无异常结构，模型充分。'),
    part('e', '黏度响应的完整分析（重复 a–d）',
         '**1. 效应估计与正态概率图**：\n\n'
         + effects_table(res29_vis_full) + '\n\n![习题 6.29 黏度效应图](../../images/ch6-29-eff-vis.png)\n\n'
         '图中仅有两个主效应显著偏离参考直线：**温度 $A$（$+97.50$）和催化剂浓度 $B$（$+82.50$）**。\n\n'
         '**2. 方差分析与弯曲检验**（保留 $A, B$）：\n\n'
         + anova_table(res29_vis_red['anova_rows'])
         + f'\n\n$A$ 与 $B$ 均高度显著（$P<0.0001$）；纯二次弯曲检验 $F_0={f(res29_vis_red["ss_curv"]/res29_vis_red["mse"])}, P={fp(stats.f.sf(res29_vis_red["ss_curv"]/res29_vis_red["mse"],1,16))}$，**无弯曲迹象**。\n\n'
         '**3. 黏度编码回归模型**：\n\n'
         f'$${reg_eq_coded(res29_vis_red, response_sym=r"\hat y_{\text{Vis}}", use_grand=True)}$$\n\n'
         '**4. 黏度残差诊断**：\n\n![习题 6.29 黏度残差诊断图](../../images/ch6-29-diag-vis.png)\n\n'
         + RESID_NOTE_WITH_ORDER + ' 残差满足正态性、独立性与方差齐性假定，模型充分。'),
])
add_page(29, '聚合物分子量与黏度的带中心点 $2^4$ 双响应试验', q29, ans29, '对应 `Exercises/ch06.pdf` 的 6.29S。')

# ---- 6.30 ----
b_mw0 = res29_mw_red['y_grand']
b_mwA = res29_mw_red['effects']['A'] / 2.0
b_mwB = res29_mw_red['effects']['B'] / 2.0
b_mwC = res29_mw_red['effects']['C'] / 2.0
b_mwAB = res29_mw_red['effects']['AB'] / 2.0
b_vis0 = res29_vis_red['y_grand']
b_visA = res29_vis_red['effects']['A'] / 2.0
b_visB = res29_vis_red['effects']['B'] / 2.0

plot_contour(
    lambda A, B: b_mw0 + b_mwA * ((A - 110) / 10) + b_mwB * ((B - 6) / 2) + b_mwC * 0.0
                 + b_mwAB * ((A - 110) / 10) * ((B - 6) / 2),
    (100, 120), (4, 8), '温度 A（°C）', '催化剂浓度 B（%）', '分子量',
    'ch6-30-mw.png', '习题 6.30（a）分子量等高线图（固定时间 C = 25 min）', levels=10,
)
plot_contour(
    lambda A, B: b_vis0 + b_visA * ((A - 110) / 10) + b_visB * ((B - 6) / 2),
    (100, 120), (4, 8), '温度 A（°C）', '催化剂浓度 B（%）', '黏度',
    'ch6-30-vis.png', '习题 6.30（b）黏度等高线图', levels=10,
)
# Overlay feasible region plot for (c) at C = 25 min (and note C can tune MW)
fig, ax = plt.subplots(figsize=(6.2, 4.6))
AA, BB = np.meshgrid(np.linspace(100, 120, 120), np.linspace(4, 8, 120))
X1g, X2g = (AA - 110) / 10, (BB - 6) / 2
# At optimal lowest viscosity corner A=100, B=4 (x1=-1, x2=-1), MW = b_mw0 - b_mwA - b_mwB + b_mwAB + b_mwC*x3
# Let's plot overlay at C = 25 min (x3=0)
MWg = b_mw0 + b_mwA * X1g + b_mwB * X2g + b_mwAB * X1g * X2g
VISg = b_vis0 + b_visA * X1g + b_visB * X2g
ax.contourf(AA, BB, ((MWg >= 2400) & (MWg <= 2500)).astype(float), levels=[0.5, 1.5], colors=['#a9dfbf'], alpha=0.55)
cs1 = ax.contour(AA, BB, MWg, levels=[2400, 2450, 2500], colors='#1f5a96', linewidths=1.8)
ax.clabel(cs1, inline=True, fontsize=8.5, fmt='MW=%.0f')
cs2 = ax.contour(AA, BB, VISg, levels=[1420, 1450, 1480, 1510, 1540], colors='#d64933', linestyles='--', linewidths=1.4)
ax.clabel(cs2, inline=True, fontsize=8.5, fmt='Vis=%.0f')
ax.set_xlabel('温度 A（°C）')
ax.set_ylabel('催化剂浓度 B（%）')
ax.set_title('习题 6.30（c）双响应叠合图（C = 25 min，绿区为 2400 ≤ MW ≤ 2500）')
ax.grid(alpha=0.25)
fig.tight_layout()
fig.savefig(IMG / 'ch6-30-overlay.png', dpi=150, bbox_inches='tight')
plt.close(fig)

q30 = (
    '续习题 6.29。利用分子量和黏度的回归模型回答下列问题：\n\n'
    '**（a）** 绘制分子量的响应曲面等高线图。应朝哪个方向调整过程变量以提高分子量？\n\n'
    '**（b）** 绘制黏度的响应曲面等高线图。应朝哪个方向调整过程变量以降低黏度？\n\n'
    '**（c）** 如果要求生产出分子量在 $2400$ 至 $2500$ 之间且黏度尽可能低的产品，你会推荐怎样的操作条件？'
)
ans30 = '\n\n'.join([
    part('a', '分子量等高线图与提升方向',
         '![习题 6.30 分子量等高线图](../../images/ch6-30-mw.png)\n\n'
         '要提高分子量，应**同时提高温度 $A$、催化剂浓度 $B$（利用正 $AB$ 交互作用，朝右上角移动）并延长反应时间 $C$（$x_3=+1$ 处再增加约 $98.75$）**。'),
    part('b', '黏度等高线图与降低方向',
         '![习题 6.30 黏度等高线图](../../images/ch6-30-vis.png)\n\n'
         '黏度仅受 $A,B$ 正主效应影响，等高线为平行直线。要降低黏度，应**同时降低温度 $A$ 和催化剂浓度 $B$（朝左下角 $A=100\\,^\\circ\\text{C}, B=4\\%$ 方向移动）**，最低预测黏度约 $1405.8$。'),
    part('c', '双响应联合优化与推荐操作条件',
         '![习题 6.30 双响应叠合图](../../images/ch6-30-overlay.png)\n\n'
         '关键洞察在于**反应时间 $C$ 只影响分子量而不影响黏度**：\n'
         '- 为使黏度最低，直接将温度与催化剂浓度取在设计左下角 **$A=100\\,^\\circ\\text{C}$（$x_1=-1$）、$B=4\\%$（$x_2=-1$）**，此时黏度达最小值 $\\hat y_{\\text{Vis}}\\approx 1405.8$；\n'
         '- 代入分子量方程：$\\hat y_{\\text{MW}}(x_1=-1, x_2=-1, x_3) = 2494.75 - 59.375 - 6.25 + 59.375 + 98.75 x_3 = 2488.50 + 98.75 x_3$；\n'
         '- 当时间 $C=25\\text{ min}$（$x_3=0$，或 $C\\in[20.5, 25.6]\\text{ min}$，即 $x_3\\in[-0.90, +0.12]$，如取 $C\\approx 23\\sim 24.5\\text{ min}$）时，分子量稳落于 $2400\\sim 2500$ 目标带中心（约 $2450$），同时黏度保持最低！\n'
         '- 压力 $D$ 对两项响应均无显著影响，可按成本最低或工艺最便利条件设定。'),
])
add_page(30, '聚合物分子量与黏度的双响应等高线优化', q30, ans30, '对应 `Exercises/ch06.pdf` 的 6.30S。', related=['6.29'])

# ---- 6.31 ----
C31 = np.array([93.0, 95.0, 91.0, 89.0, 96.0])
SOURCE_DATA['6.31'] = dict(factorial=Y_EX62.tolist(), center=C31.tolist())
res31 = analyze_2k(Y_EX62, 4, active_terms=['A', 'C', 'D', 'AC', 'AD'], center=C31, key='6.31')
q31 = (
    '考虑例 6.2 中单次重复的 $2^4$ 过滤速率试验（处理组合 $(1)$ 至 $abcd$ 依次为 $45,71,48,65,68,60,80,65,43,100,45,104,75,86,70,96$）。假设我们在中心点 $(0,0,0,0)$ 处增加了 5 次试验，测得响应值为 $93, 95, 91, 89, 96$。检验该试验中的弯曲，并解释结果。'
)
ans31 = (
    desc_2k(res31, '温度（$A$）、压力（$B$）、甲醛浓度（$C$）与搅拌速率（$D$）', '过滤速率（gal/h）') + f'\n\n中心点纯误差 $SS_{{PE}}={f(res31["ss_pe"])}$，$df_{{PE}}=4$，$MS_{{PE}}={f(res31["ss_pe"]/4)}$。'
    '约简模型（保留例 6.2 活跃项 $A,C,D,AC,AD$ 并检验纯二次弯曲）的方差分析表如下：\n\n'
    + anova_table(res31['anova_rows'])
    + f'\n\n**结论与解释**：纯二次弯曲检验统计量 $F_{{\\text{{弯曲}}}} = {f(res31["ss_curv"]/res31["mse"])}$（$P < 0.0001$；若仅以中心点纯误差 $MS_{{PE}}={f(res31["ss_pe"]/4)}$ 检验，则 $F_0={f(res31["ss_curv"]/(res31["ss_pe"]/4))}, P<0.0001$），**强烈拒绝 $H_0:\\sum_{{j=1}}^4 \\beta_{{jj}}=0$**，表明响应曲面存在极显著的纯二次弯曲！中心点均值 $92.8$ 远高于因子点均值 $70.0625$，说明真实过滤速率曲面在设计中心附近高度隆起，需补充轴向点构成中心复合设计（CCD）以拟合二阶响应曲面模型。'
)
add_page(31, '例 6.2 过滤速率试验加 5 个中心点的弯曲检验', q31, ans31, '对应 `Exercises/ch06.pdf` 的 6.31。', related=['6.23'])

# ---- 6.32 ----
Y32 = np.array([
    0.00340, 0.00362, 0.00301, 0.00182, 0.00280, 0.00290, 0.00252, 0.00160,
    0.00336, 0.00344, 0.00308, 0.00184, 0.00269, 0.00284, 0.00253, 0.00163,
], dtype=float)
SOURCE_DATA['6.32'] = Y32.tolist()
res32_raw_full = analyze_2k(Y32, 4, active_terms=None, key='6.32_raw_full')
res32_raw_red = analyze_2k(Y32, 4, active_terms=['A', 'B', 'C', 'AB'], key='6.32_raw_red')
Y32_inv = 1.0 / Y32
res32_inv_full = analyze_2k(Y32_inv, 4, active_terms=None, key='6.32_inv_full')
res32_inv_red = analyze_2k(Y32_inv, 4, active_terms=['A', 'B', 'C', 'AB'], key='6.32_inv_red')

plot_effect_prob(res32_raw_full['effects'], ['A', 'B', 'C', 'AB'], 'ch6-32-eff-raw.png', '习题 6.32 表面粗糙度原始尺度效应正态概率图')
plot_diag(res32_raw_red['yh_all_lin'], res32_raw_red['resid_all_lin'], 'ch6-32-diag-raw.png', '习题 6.32 表面粗糙度原始尺度残差诊断图')
plot_effect_prob(res32_inv_full['effects'], ['A', 'B', 'C', 'AB'], 'ch6-32-eff-inv.png', '习题 6.32 倒数变换 1/y 效应正态概率图')
plot_diag(res32_inv_red['yh_all_lin'], res32_inv_red['resid_all_lin'], 'ch6-32-diag-inv.png', '习题 6.32 倒数变换 1/y 残差诊断图')

# Convert coded 1/y model to natural variables:
# x1 = (A - 13.5)/1.5, x2 = (B - 350)/50, x3 = (C - 12.5)/2.5
c0 = res32_inv_red['y_grand']
cA = res32_inv_red['effects']['A'] / 2.0
cB = res32_inv_red['effects']['B'] / 2.0
cC = res32_inv_red['effects']['C'] / 2.0
cAB = res32_inv_red['effects']['AB'] / 2.0
# Expand: c0 + cA*(A-13.5)/1.5 + cB*(B-350)/50 + cC*(C-12.5)/2.5 + cAB*(A-13.5)*(B-350)/75
nat_0 = c0 - cA * 13.5 / 1.5 - cB * 350.0 / 50.0 - cC * 12.5 / 2.5 + cAB * 13.5 * 350.0 / 75.0
nat_A = cA / 1.5 - cAB * 350.0 / 75.0
nat_B = cB / 50.0 - cAB * 13.5 / 75.0
nat_C = cC / 2.5
nat_AB = cAB / 75.0
RESULTS['6.32_nat_inv'] = dict(b0=nat_0, bA=nat_A, bB=nat_B, bC=nat_C, bAB=nat_AB)

X32, _, _, _ = design_2k(4)
raw32_rows = [[str(i + 1), '$' + ('+' if X32[i, 0] == 1 else '-') + '$', '$' + ('+' if X32[i, 1] == 1 else '-') + '$',
               '$' + ('+' if X32[i, 2] == 1 else '-') + '$', '$' + ('+' if X32[i, 3] == 1 else '-') + '$', f'{Y32[i]:.5f}'] for i in range(16)]
q32 = (
    '一名工程师研究了四个因子对机加工零件表面粗糙度的影响：$A=$ 刀具角度（$12^\\circ, 15^\\circ$）、$B=$ 切削液黏度（300, 400）、$C=$ 进给速度（10, 15 in/min）和 $D=$ 是否使用切削液冷却器（否、是）。单次重复 $2^4$ 试验数据见表 P6.7：\n\n'
    + tab(['序号', '$A$', '$B$', '$C$', '$D$', '表面粗糙度 $y$'], raw32_rows)
    + '\n\n**（a）** 估计各因子效应，绘制效应正态概率图并选择初步模型。\n\n'
    '**（b）** 拟合（a）中选定的模型并分析残差，是否存在模型不充分的迹象？\n\n'
    '**（c）** 用 $1/y$ 作为响应变量重复（a）和（b）的分析，是否有迹象表明该变换是有益的？\n\n'
    '**（d）** 拟合编码变量模型用于预测表面粗糙度，并将其转化为自然变量预测方程。'
)
ans32 = '\n\n'.join([
    part('a', '原始尺度效应估计与初步模型',
         effects_table(res32_raw_full) + '\n\n![习题 6.32 原始尺度效应图](../../images/ch6-32-eff-raw.png)\n\n'
         '正态概率图清晰标出四个活跃效应：**$B, AB, C, A$**（其中 $B$ 和 $AB$ 最突出），冷却器 $D$ 及其所有交互作用可忽略。'),
    part('b', '原始尺度方差分析与残差诊断',
         desc_2k(res32_raw_red, '进给速度（$A$）、切削深度（$B$）、刀具角度（$C$）与冷却液（$D$）', '表面粗糙度') + '\n\n约简模型（$A,B,C,AB$）方差分析表如下：\n\n'
         + anova_table(res32_raw_red['anova_rows'])
         + '\n\n![习题 6.32 原始尺度残差诊断图](../../images/ch6-32-diag-raw.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 尽管 $R^2=97.66\\%$ 很高，但残差 vs 拟合值图呈现清晰的**弯曲/漏斗结构**（低拟合值与高拟合值处残差偏正、中间偏负，且高拟合值处残差跨度明显更宽），提示存在一定模型不充分与方差不齐，值得尝试响应变换。'),
    part('c', '倒数变换 $y^* = 1/y$ 后的重复分析与评价',
         '对 $y^*=1/y$ 重复计算，效应表与正态概率图如下：\n\n'
         + effects_table(res32_inv_full) + '\n\n![习题 6.32 倒数变换效应图](../../images/ch6-32-eff-inv.png)\n\n'
         '保留活跃项 $A,B,C,AB$ 的方差分析表：\n\n'
         + anova_table(res32_inv_red['anova_rows'])
         + '\n\n![习题 6.32 倒数变换残差诊断图](../../images/ch6-32-diag-inv.png)\n\n'
         f'**变换评价**：$1/y$ 变换后，模型判定系数从 $97.66\\%$ 跃升至 **${res32_inv_red["r2"]*100:.2f}\\%$**（整体 $F_0$ 从 $114.97$ 飙升至 **${f((res32_inv_red["ss_model"]/4)/res32_inv_red["mse"])}$**！），且残差 vs 拟合值图中的弯曲形态与异方差彻底消除，残差正态性也更佳，**充分证明 $1/y$ 变换极为有效**。'),
    part('d', '编码变量与自然变量预测方程',
         '基于更优的 $1/y$ 变换模型：\n'
         '- **编码变量方程**（$x_1=(A-13.5)/1.5, x_2=(B-350)/50, x_3=(C-12.5)/2.5$）：\n\n'
         f'$${reg_eq_coded(res32_inv_red, response_sym=r"\widehat{1/y}")}$$\n\n'
         '- **自然变量方程**（代入编码换算并合并同类项）：\n\n'
         f'$$\\widehat{{1/y}} = {nat_0:.4f} {nat_A:+.4f}A {nat_B:+.4f}B {nat_C:+.4f}C {nat_AB:+.4f}AB,$$\n\n'
         '相应地，预测表面粗糙度为 $\\hat y = (\\widehat{1/y})^{-1}$。'),
])
add_page(32, '机加工表面粗糙度的 $2^4$ 试验与倒数变换', q32, ans32, '对应 `Exercises/ch06.pdf` 的 6.32。')

# ---- 6.33 ----
Y33 = np.array([
    1.92, 11.28, 1.09, 5.75, 2.13, 9.53, 1.03, 5.35,
    1.60, 11.73, 1.16, 4.68, 2.16, 9.11, 1.07, 5.30,
], dtype=float)
SOURCE_DATA['6.33'] = Y33.tolist()
res33_raw_full = analyze_2k(Y33, 4, active_terms=None, key='6.33_raw_full')
res33_raw_red = analyze_2k(Y33, 4, active_terms=['A', 'B', 'AB'], key='6.33_raw_red')
Y33_ln = np.log(Y33)
res33_ln_full = analyze_2k(Y33_ln, 4, active_terms=None, key='6.33_ln_full')
res33_ln_red = analyze_2k(Y33_ln, 4, active_terms=['A', 'B'], key='6.33_ln_red')

plot_effect_prob(res33_raw_full['effects'], ['A', 'B', 'AB'], 'ch6-33-eff-raw.png', '习题 6.33 电阻率原始尺度效应正态概率图')
plot_diag(res33_raw_red['yh_all_lin'], res33_raw_red['resid_all_lin'], 'ch6-33-diag-raw.png', '习题 6.33 电阻率原始尺度残差诊断图')
plot_effect_prob(res33_ln_full['effects'], ['A', 'B'], 'ch6-33-eff-ln.png', '习题 6.33 对数变换 ln(y) 效应正态概率图')
plot_diag(res33_ln_red['yh_all_lin'], res33_ln_red['resid_all_lin'], 'ch6-33-diag-ln.png', '习题 6.33 对数变换 ln(y) 残差诊断图')

X33, _, _, _ = design_2k(4)
raw33_rows = [[str(i + 1), '$' + ('+' if X33[i, 0] == 1 else '-') + '$', '$' + ('+' if X33[i, 1] == 1 else '-') + '$',
               '$' + ('+' if X33[i, 2] == 1 else '-') + '$', '$' + ('+' if X33[i, 3] == 1 else '-') + '$', f'{Y33[i]:.2f}'] for i in range(16)]
q33 = (
    '硅片电阻率受多个因子影响，在某关键工艺步骤中实施了单次重复的 $2^4$ 因子试验，数据见表 P6.8：\n\n'
    + tab(['序号', '$A$', '$B$', '$C$', '$D$', '电阻率 $y$'], raw33_rows)
    + '\n\n**（a）** 估计各因子效应，绘制正态概率图并选择初步模型。\n\n'
    '**（b）** 拟合（a）中选定的模型并分析残差，是否存在模型不充分的迹象？\n\n'
    '**（c）** 用 $\\ln(y)$ 作为响应变量重复（a）和（b）的分析，该变换是否有益？\n\n'
    '**（d）** 拟合一个编码变量模型用于预测电阻率。'
)
ans33 = '\n\n'.join([
    part('a', '原始尺度效应估计与初步模型',
         effects_table(res33_raw_full) + '\n\n![习题 6.33 原始尺度效应图](../../images/ch6-33-eff-raw.png)\n\n'
         '正态概率图显示 **$A$（$+6.32125$）、$B$（$-3.00375$）和 $AB$（$-2.13875$）** 为显著效应。'),
    part('b', '原始尺度方差分析与残差诊断',
         desc_2k(res33_raw_red, '四因子 $A,B,C,D$', '硅片电阻率') + '\n\n约简模型（$A,B,AB$）方差分析表如下：\n\n'
         + anova_table(res33_raw_red['anova_rows'])
         + '\n\n![习题 6.33 原始尺度残差诊断图](../../images/ch6-33-diag-raw.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差 vs 拟合值图呈现出**非常典型的向外扩张漏斗形**（拟合值在 $1.1$ 附近时残差几乎为零，拟合值达 $10.4$ 时残差跨度超过 $\\pm 1.3$），表明方差随均值显著增大，违背方差齐性假定。'),
    part('c', '对数变换 $\\ln(y)$ 后的重复分析与评价',
         '对 $\\ln(y)$ 重复分析：\n\n'
         + effects_table(res33_ln_full) + '\n\n![习题 6.33 对数变换效应图](../../images/ch6-33-eff-ln.png)\n\n'
         '令人惊喜的是，在对数尺度下原来的 $AB$ 交互作用（效应仅 $-0.0772$）完全消失，仅剩两个纯主效应 **$A$（$+1.6305$）和 $B$（$-0.6197$）**！方差分析表如下：\n\n'
         + anova_table(res33_ln_red['anova_rows'])
         + '\n\n![习题 6.33 对数变换残差诊断图](../../images/ch6-33-diag-ln.png)\n\n'
         f'**变换评价**：$\\ln(y)$ 变换不仅彻底消除了漏斗形异方差、显著改善了残差正态性，还将原来需 3 项的模型简化为仅含 $A,B$ 两个主效应的可加模型（$R^2={res33_ln_red["r2"]*100:.2f}\\%, F_0={f((res33_ln_red["ss_model"]/2)/res33_ln_red["mse"])}$），因此该变换**极为有益**。'),
    part('d', '编码变量预测模型',
         '在对数尺度下的编码变量预测模型为：\n\n'
         f'$${reg_eq_coded(res33_ln_red, response_sym=r"\widehat{\ln y}")}$$\n\n'
         f'还原至原始电阻率尺度：$\\hat y = \\exp({res33_ln_red["y_grand"]:.4f} + {res33_ln_red["effects"]["A"]/2:.4f}x_1 {res33_ln_red["effects"]["B"]/2:+.4f}x_2)$。'),
])
add_page(33, '硅片电阻率的 $2^4$ 试验与对数变换', q33, ans33, '对应 `Exercises/ch06.pdf` 的 6.33。')

# ---- 6.34 ----
C34 = np.array([8.15, 7.63, 8.95, 6.48])
SOURCE_DATA['6.34'] = dict(factorial=Y33.tolist(), center=C34.tolist())
res34_raw = analyze_2k(Y33, 4, active_terms=['A', 'B', 'AB'], center=C34, key='6.34_raw')
res34_ln = analyze_2k(np.log(Y33), 4, active_terms=['A', 'B'], center=np.log(C34), key='6.34_ln')
q34 = (
    '续习题 6.33。假设试验者在习题 6.33 的 16 次试验之外还增加了 4 个中心点，中心点处测得的电阻率分别为 $8.15, 7.63, 8.95, 6.48$。将中心点纳入分析，你现在能得出什么结论？'
)
ans34 = (
    desc_2k(res34_raw, '四因子 $A,B,C,D$', '硅片电阻率（原始尺度 $y$）') + '\n\n分别在原始尺度 $y$ 与对数尺度 $\\ln(y)$ 下进行含中心点的方差分析与纯二次弯曲检验：\n\n'
    f'**1. 原始尺度 $y$**：$\\bar y_F={f(res34_raw["yF_mean"])}, \\bar y_C={f(res34_raw["yC_mean"])}$，$SS_{{\\text{{纯二次}}}}={f(res34_raw["ss_curv"])}$：\n\n'
    + anova_table(res34_raw['anova_rows'])
    + f'\n\n**2. 对数尺度 $\\ln(y)$**：$\\overline{{\\ln y}}_F={f(res34_ln["yF_mean"])}, \\overline{{\\ln y}}_C={f(res34_ln["yC_mean"])}$，$SS_{{\\text{{纯二次}}}}={f(res34_ln["ss_curv"])}$：\n\n'
    + anova_table(res34_ln['anova_rows'])
    + f'\n\n**结论**：无论在原始尺度（$F_{{\\text{{弯曲}}}}={f(res34_raw["ss_curv"]/res34_raw["mse"])}, P<0.0001$）还是在对数尺度（$F_{{\\text{{弯曲}}}}={f(res34_ln["ss_curv"]/res34_ln["mse"])}, P<0.0001$）下，**纯二次弯曲均高度显著**（且失拟项均不显著，说明弯曲确由二次项引起而非遗漏高阶交互作用）。同时活跃因子仍为 $A$ 与 $B$（原始尺度含 $AB$，对数尺度无 $AB$）。因此仅靠一阶模型不足以描述电阻率响应，下一步应针对活跃因子 $A,B$ 补充轴向点以构建二阶响应曲面设计（CCD）。'
)
add_page(34, '带中心点的硅片电阻率 $2^4$ 试验与弯曲检验', q34, ans34, '对应 `Exercises/ch06.pdf` 的 6.34。', related=['6.33'])


# ===========================================================================
# Exercises 6.35 – 6.53
# ===========================================================================

# ---- 6.35 (and duplicate 6.42) ----
Y35 = np.array([
    8.11, 5.56, 5.77, 5.82, 9.17, 7.80, 3.23, 5.69,
    8.82, 14.23, 9.20, 8.94, 8.68, 11.49, 6.25, 9.12,
    7.93, 5.00, 7.47, 12.00, 9.86, 3.65, 6.40, 11.61,
    12.43, 17.55, 8.87, 25.38, 13.06, 18.85, 11.78, 26.05,
], dtype=float)
SOURCE_DATA['6.35'] = Y35.tolist()
res35_full = analyze_2k(Y35, 5, active_terms=None, key='6.35_full')
act35 = ['A', 'B', 'D', 'E', 'AB', 'AD', 'AE', 'BE', 'DE', 'ABE']
res35_red = analyze_2k(Y35, 5, active_terms=act35, key='6.35_red')

# Drop C -> 2 replicates of 2^4 in (A, B, D, E)
X35, _, _, _ = design_2k(5)
# Build (16, 2) matrix in Yates order for (A, B, D, E)
Y35_proj = np.zeros((16, 2), dtype=float)
for r in range(16):
    a = 1.0 if ((r >> 0) & 1) else -1.0
    b = 1.0 if ((r >> 1) & 1) else -1.0
    d = 1.0 if ((r >> 2) & 1) else -1.0
    e = 1.0 if ((r >> 3) & 1) else -1.0
    vals = Y35[(X35[:, 0] == a) & (X35[:, 1] == b) & (X35[:, 3] == d) & (X35[:, 4] == e)]
    Y35_proj[r, :] = vals
res35_proj = analyze_2k(Y35_proj, 4, active_terms=None, key='6.35_proj')

plot_effect_prob(res35_full['effects'], act35, 'ch6-35-eff.png', '习题 6.35（及 6.42）$2^5$ 因子效应正态概率图')
plot_diag(res35_red['yh_all_lin'], res35_red['resid_all_lin'], 'ch6-35-diag.png', '习题 6.35（及 6.42）约简模型残差诊断图')

# Rename projected 2^4 terms (A,B,C,D -> A,B,D,E) for display
def map_abde(s):
    return s.replace('D', 'E').replace('C', 'D')

proj35_rows = []
for src, df, ss, ms, F, p in res35_proj['anova_rows']:
    lbl = map_abde(src) if src in res35_proj['all_terms'] else src
    proj35_rows.append([lbl, df, ss, ms, F, p])

raw35_rows = []
for i in range(16):
    r1, r2 = i, i + 16
    raw35_rows.append([
        f'{int(X35[r1,0]):+d}', f'{int(X35[r1,1]):+d}', f'{int(X35[r1,2]):+d}', f'{int(X35[r1,3]):+d}', f'{int(X35[r1,4]):+d}', f(Y35[r1]),
        f'{int(X35[r2,0]):+d}', f'{int(X35[r2,1]):+d}', f'{int(X35[r2,2]):+d}', f'{int(X35[r2,3]):+d}', f'{int(X35[r2,4]):+d}', f(Y35[r2]),
    ])
tbl35 = tab(['$A$', '$B$', '$C$', '$D$', '$E$', '$y$', '$A$', '$B$', '$C$', '$D$', '$E$', '$y$'], raw35_rows)

# Max predicted response over all 16 combinations of (A, B, D, E)
best_idx35 = int(np.argmax(res35_red['yh_all_lin']))
best_yhat35 = float(res35_red['yh_all_lin'][best_idx35])

q35 = (
    '《Quality and Reliability Engineering International》（2010 年，第 26 卷，第 223–233 页）报道了一项单次重复的 $2^5$ 因子试验，数据见表 P6.9：\n\n'
    + tbl35
    + '\n\n**（a）** 分析该试验数据，识别显著因子与交互作用。\n\n'
    '**（b）** 分析残差，是否存在模型不充分或违背假定的迹象？\n\n'
    '**（c）** 试验中有一个因子似乎并不重要。如果删去该因子，剩余部分构成什么类型的设计？仅对剩余四个活跃因子拟合完整因子模型分析数据，并与（a）的结果进行比较。\n\n'
    '**（d）** 找出使预测响应最大化的活跃因子设定。'
)
ans35 = '\n\n'.join([
    part('a', '效应识别与约简模型方差分析',
         '![习题 6.35 效应正态概率图](../../images/ch6-35-eff.png)\n\n'
         '由正态概率图及 Lenth 检验可见，主效应 **$D$（$+6.915$）、$E$（$+4.950$）、$A$（$+3.800$）、$B$（$+1.471$）**，二阶交互作用 **$AB$（$+2.809$）、$AD$（$+2.976$）、$BE$（$+3.214$）、$DE$（$+2.598$）、$AE$（$+1.116$）** 以及三阶交互作用 **$ABE$（$+1.630$）** 较为突出（其中主效应 $C=-0.1075$ 及所有涉及 $C$ 的交互作用均极小）。\n\n'
         + desc_2k(res35_red, '五因子 $A,B,C,D,E$', '响应 $y$') + '\n\n保留上述 10 个活跃项的约简方差分析表如下：\n\n'
         + anova_table(res35_red['anova_rows'])
         + f'\n\n全部 10 项在 $\\alpha=0.05$ 下均显著（$P\\le 0.0156$），$MS_E={f(res35_red["mse"])}$，$R^2={res35_red["r2"]*100:.2f}\\%$。'),
    part('b', '残差诊断分析',
         '![习题 6.35 残差诊断图](../../images/ch6-35-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图接近直线，残差时序图与残差 vs 拟合值图散布随机均匀，未见明显异方差、弯曲或严重离群点，模型充分性良好。'),
    part('c', '删去不重要因子 $C$ 后的投影设计分析',
         '因子 **$C$** 及其所有交互作用均不显著。删去 $C$ 后，原 32 次单次重复 $2^5$ 设计精确投影为关于活跃因子 **$A, B, D, E$ 的两次重复完整 $2^4$ 因子设计**（共 $16$ 个处理组合，每组合 $n=2$ 次重复，提供 $df_{PE}=16$ 个纯误差自由度）。\n\n'
         '对投影后的完整 $2^4$ 模型进行方差分析：\n\n'
         + anova_table(proj35_rows)
         + f'\n\n**结果比较**：在完整 $2^4$ 模型（$MS_{{PE}}={f(res35_proj["mse"])}, df_E=16$）下，显著项仍是 **$A, B, D, E, AB, AD, AE, BE, DE, ABE$**（共 10 项，全部 $P\\le 0.0365$），与（a）的筛选结果**完全一致**，但直接利用了 16 个纯误差自由度而无需依赖主观合并非活跃项。'),
    part('d', '最大化预测响应的活跃因子设定',
         f'由于四个活跃主效应 $A,B,D,E$ 及全部显著交互作用（$AB,AD,AE,BE,DE,ABE$）均为**正值**，编码预测模型在四个活跃因子全部取高水平时达到全局最大值：\n\n'
         f'$$A=+1,\\quad B=+1,\\quad D=+1,\\quad E=+1$$\n\n'
         f'此时约简模型预测响应为 **$\\hat y = {f(best_yhat35)}$**（对应原始数据中 $(A+,B+,C-,D+,E+)$ 的 $25.38$ 与 $(A+,B+,C+,D+,E+)$ 的 $26.05$，均值 $25.715$）；不显著因子 $C$ 可按最经济条件设定。'),
])
add_page(35, '单次重复 $2^5$ 因子试验、投影为 $2^4$ 与最优化', q35, ans35, '对应 `Exercises/ch06.pdf` 的 6.35；注记第 9 版原书习题 6.42 与本题数据及设问完全重复。', related=['6.42'])

# ---- 6.36 ----
Y36 = np.array([23, 15, 16, 18, 25, 16, 17, 26, 28, 16, 18, 21, 36, 24, 33, 34], dtype=float)
SOURCE_DATA['6.36'] = Y36.tolist()
res36_full = analyze_2k(Y36, 4, active_terms=None, key='6.36_full')
act36 = ['A', 'B', 'C', 'D', 'AB', 'AD', 'BC', 'CD']
res36_red = analyze_2k(Y36, 4, active_terms=act36, key='6.36_red')
plot_effect_prob(res36_full['effects'], ['A', 'C', 'D', 'AB', 'AD', 'BC', 'CD'], 'ch6-36-eff.png', '习题 6.36 表面活性素产量效应正态概率图')
plot_diag(res36_red['yh_all_lin'], res36_red['resid_all_lin'], 'ch6-36-diag.png', '习题 6.36 表面活性素产量约简模型残差诊断图')

X36, _, _, _ = design_2k(4)
raw36_rows = []
for i in range(16):
    raw36_rows.append([
        str(i + 1),
        '20.00' if X36[i, 0] == -1 else '60.00',
        '2.00' if X36[i, 1] == -1 else '6.00',
        '6.00' if X36[i, 2] == -1 else '30.00',
        '4.00' if X36[i, 3] == -1 else '20.00',
        str(int(Y36[i])),
    ])
q36 = (
    '《Journal of Chemical Technology and Biotechnology》（1997 年，第 68 卷，第 263–270 页）报道了一项优化表面活性素（surfactin）产量的试验，部分数据如表 P6.10 所示。四个培养基成分因子为：葡萄糖 $A$（20 与 $60\\text{ g}\\cdot\\text{dm}^{-3}$）、$\\text{NH}_4\\text{NO}_3$ $B$（2 与 $6\\text{ g}\\cdot\\text{dm}^{-3}$）、$\\text{FeSO}_4$ $C$（6 与 $30\\times 10^{-4}\\text{ g}\\cdot\\text{dm}^{-3}$）和 $\\text{MnSO}_4$ $D$（4 与 $20\\times 10^{-2}\\text{ g}\\cdot\\text{dm}^{-3}$），响应 $y$ 为相对浓度指标 $\\text{CMC}^{-1}$：\n\n'
    + tab(['序号', '葡萄糖 $A$', '$\\text{NH}_4\\text{NO}_3$ $B$', '$\\text{FeSO}_4$ $C$', '$\\text{MnSO}_4$ $D$', '$y\\ (\\text{CMC}^{-1})$'], raw36_rows)
    + '\n\n**（a）** 分析该试验数据，识别显著因子与交互作用。\n\n'
    '**（b）** 分析残差，是否存在模型不充分或违背假定的迹象？\n\n'
    '**（c）** 什么条件可使表面活性素产量达到最优？'
)
ans36 = '\n\n'.join([
    part('a', '效应识别与方差分析',
         effects_table(res36_full) + '\n\n![习题 6.36 效应正态概率图](../../images/ch6-36-eff.png)\n\n'
         + desc_2k(res36_red, '培养基四因子 $A,B,C,D$', '表面活性素产量') + '\n\n由正态概率图识别出显著项 $C, D, AB, CD, A, BC$（及边缘项 $AD$，并按分层原则保留主效应 $B$）。保留 $A,B,C,D,AB,AD,BC,CD$ 的约简方差分析表如下：\n\n'
         + anova_table(res36_red['anova_rows'])
         + f'\n\n在 $\\alpha=0.05$ 下，**$A, C, D, AB, BC, CD$ 高度显著**（$P\\le 0.0176$），$AD$ 呈边缘显著（$P={fp(stats.f.sf(res36_red["ss_map"]["AD"]/res36_red["mse"],1,7))}$），$B$ 主效应为零但因参与强交互 $AB$ 和 $BC$ 而按分层原则保留。'),
    part('b', '残差诊断分析',
         '![习题 6.36 残差诊断图](../../images/ch6-36-diag.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图大致呈直线，残差时序图与残差 vs 拟合值图无明显异方差或离群点，约简模型拟合良好（$R^2=97.70\\%$）。'),
    part('c', '最优培养条件',
         '在编码模型 $\\hat y = 22.875 - 1.625x_1 + 3.50x_3 + 3.375x_4 + 3.50x_1x_2 - 0.875x_1x_4 + 1.125x_2x_3 + 2.00x_3x_4$ 下，枚举全部 16 个顶点可见：\n'
         '- 最高响应位于 **$A=-1$（葡萄糖 20）、$B=-1$（$\\text{NH}_4\\text{NO}_3$ 2）、$C=+1$（$\\text{FeSO}_4$ 30）、$D=+1$（$\\text{MnSO}_4$ 20）**，实测值达 **$36$**（模型预测 **$35.75$**）；\n'
         '- 另一相近高产条件为 **$A=+1, B=+1, C=+1, D=+1$**（实测 $34$，预测 $34.75$）。\n'
         '考虑到低葡萄糖与低硝酸铵原料成本更低且产量最高，推荐采用 **$A=20, B=2, C=30, D=20$**。'),
])
add_page(36, '表面活性素产量优化的 $2^4$ 因子试验', q36, ans36, '对应 `Exercises/ch06.pdf` 的 6.36。')

# ---- 6.37 ----
C37 = np.array([35.0, 35.0, 35.0, 36.0, 36.0, 34.0])
SOURCE_DATA['6.37'] = dict(factorial=Y36.tolist(), center=C37.tolist())
res37 = analyze_2k(Y36, 4, active_terms=act36, center=C37, key='6.37')
q37 = (
    '续习题 6.36。习题 6.36 的试验实际上还包括 6 个中心点，中心点处的响应值为 $35, 35, 35, 36, 36, 34$。响应函数中是否存在弯曲迹象？是否需要开展补充试验？你建议下一步做什么？'
)
ans37 = (
    desc_2k(res37, '培养基四因子 $A,B,C,D$', '表面活性素产量') + f'\n\n中心点纯误差 $SS_{{PE}}={f(res37["ss_pe"])}$，$df_{{PE}}=5$，$MS_{{PE}}={f(res37["ss_pe"]/5)}$。'
    '含中心点纯二次弯曲检验的约简方差分析表如下：\n\n'
    + anova_table(res37['anova_rows'])
    + f'\n\n**结论与建议**：\n'
    f'1. **存在极显著的纯二次弯曲**：$F_{{\\text{{弯曲}}}} = {f(res37["ss_curv"]/res37["mse"])}$，$P < 0.0001$（中心点均值高达 $35.17$，远超因子点均值 $22.875$ 且接近最优顶点 $36$），说明响应曲面在设计内部呈明显上凸形态；\n'
    '2. **需要补充试验**：一阶加交互模型无法刻画曲面极值点。建议针对四个定量因子**补充 8 个轴向点（星号点）以及若干中心点**（作为新区组），将当前试验扩充为**中心复合设计（CCD）**，拟合完整二阶响应曲面模型以精确定位表面活性素产量的全局最优点。'
)
add_page(37, '带 6 个中心点的表面活性素 $2^4$ 试验与弯曲检验', q37, ans37, '对应 `Exercises/ch06.pdf` 的 6.37。', related=['6.36'])

# ---- 6.38 ----
# Map Table P6.11 to standard Yates order: A=Apatite (30/60mg), B=initial pH (4 or 5 / 7), C=Pb (0.483/2.41 mM)
Y38_FPb = np.array([
    [0.05, 0.05], [0.00, 0.01], [0.03, 0.05], [0.01, 0.00],
    [1.70, 1.69], [1.11, 1.04], [2.11, 2.18], [1.82, 1.81],
], dtype=float)
Y38_FpH = np.array([
    [4.50, 4.74], [5.77, 6.25], [5.93, 6.02], [6.84, 6.61],
    [3.39, 3.34], [3.35, 3.34], [5.29, 5.06], [5.22, 5.12],
], dtype=float)
Y38_HPb = np.array([
    [0.06, 0.07], [0.03, 0.05], [0.00, 0.00], [0.00, 0.00],
    [1.34, 1.26], [0.80, 0.76], [1.03, 1.05], [0.11, 0.12],
], dtype=float)
Y38_HpH = np.array([
    [3.28, 3.28], [3.36, 3.24], [5.53, 5.43], [5.84, 5.90],
    [2.82, 2.79], [2.70, 2.74], [3.22, 3.22], [3.49, 3.46],
], dtype=float)
SOURCE_DATA['6.38'] = dict(FPb=Y38_FPb.tolist(), FpH=Y38_FpH.tolist(), HPb=Y38_HPb.tolist(), HpH=Y38_HpH.tolist())

r38_fpb = analyze_2k(Y38_FPb, 3, active_terms=None, key='6.38_fpb')
r38_fph = analyze_2k(Y38_FpH, 3, active_terms=None, key='6.38_fph')
r38_hpb = analyze_2k(Y38_HPb, 3, active_terms=None, key='6.38_hpb')
r38_hph = analyze_2k(Y38_HpH, 3, active_terms=None, key='6.38_hph')

plot_diag(r38_fpb['yh_all_lin'], r38_fpb['resid_all_lin'], 'ch6-38-diag-fpb.png', '习题 6.38（b）鱼骨磷灰石 Pb 响应残差诊断图')
plot_diag(r38_fph['yh_all_lin'], r38_fph['resid_all_lin'], 'ch6-38-diag-fph.png', '习题 6.38（d）鱼骨磷灰石 pH 响应残差诊断图')
plot_diag(r38_hpb['yh_all_lin'], r38_hpb['resid_all_lin'], 'ch6-38-diag-hpb.png', '习题 6.38（f）羟基磷灰石 Pb 响应残差诊断图')
plot_diag(r38_hph['yh_all_lin'], r38_hph['resid_all_lin'], 'ch6-38-diag-hph.png', '习题 6.38（h）羟基磷灰石 pH 响应残差诊断图')

# Display table in original Table P6.11 order
X38, _, _, _ = design_2k(3)
raw38_rows = []
for idx in range(7, -1, -1):
    sa = '$+$' if X38[idx, 0] == 1 else '$-$'
    sb = '$+$' if X38[idx, 1] == 1 else '$-$'
    sc = '$+$' if X38[idx, 2] == 1 else '$-$'
    for rep in range(2):
        raw38_rows.append([sa, sb, sc, f'{Y38_FPb[idx,rep]:.2f}', f'{Y38_FpH[idx,rep]:.2f}', f'{Y38_HPb[idx,rep]:.2f}', f'{Y38_HpH[idx,rep]:.2f}'])

q38 = (
    '《Journal of Hazardous Materials》（1999 年，第 69 卷第 2 期，第 187–196 页）报道了一项研究天然鱼骨磷灰石（Fishbone apatite）替代合成羟基磷灰石（Hydroxyapatite）去除水中二价重金属离子的试验。试验对两种材料分别实施了两次重复的 $2^3$ 因子设计：磷灰石用量 $A$（$-$: 30 mg，$+$: 60 mg）、初始 pH $B$（正文记作 5 与 7，表 P6.11 标题记作 $-$: 4 与 $+$: 7）以及铅初始浓度 $C$（$-$: 0.483 mM，$+$: 2.41 mM），观测去除后的剩余铅浓度（Pb, mM）与最终溶液 pH，数据见表 P6.11：\n\n'
    + tab(['磷灰石 $A$', '初始 pH $B$', '初始 Pb $C$', '鱼骨 Pb (mM)', '鱼骨 pH', '羟基 Pb (mM)', '羟基 pH'], raw38_rows)
    + '\n\n**（a）** 分析鱼骨磷灰石的铅（Pb）响应，哪些因子重要？\n\n'
    '**（b）** 分析该响应的残差并评价模型充分性。\n\n'
    '**（c）** 分析鱼骨磷灰石的 pH 响应，哪些因子重要？\n\n'
    '**（d）** 分析该响应的残差并评价模型充分性。\n\n'
    '**（e）** 分析羟基磷灰石的铅（Pb）响应，哪些因子重要？\n\n'
    '**（f）** 分析该响应的残差并评价模型充分性。\n\n'
    '**（g）** 分析羟基磷灰石的 pH 响应，哪些因子重要？\n\n'
    '**（h）** 分析该响应的残差并评价模型充分性。\n\n'
    '**（i）** 鱼骨磷灰石与羟基磷灰石有何差异？论文作者认为鱼骨磷灰石与羟基磷灰石效果相当且成本更低，建议推广采用。你是否同意这一结论？'
)
ans38 = '\n\n'.join([
    part('a', '鱼骨磷灰石 Pb 响应方差分析',
         desc_2k(r38_fpb, '磷灰石用量（$A$）、初始 pH（$B$）与初始铅浓度（$C$）', '鱼骨磷灰石残余铅浓度 Pb（mM）') + '\n\n' + anova_table(r38_fpb['anova_rows'])
         + '\n\n**结论**：在 $\\alpha=0.05$ 下，**全部 7 个项（$A,B,C,AB,AC,BC,ABC$）均高度显著**（$P\\le 0.0006$），其中初始铅浓度 $C$ 贡献最大（$SS_C=10.9727$），其次为 $BC, B, A, AC$。高初始铅浓度时鱼骨磷灰石未能完全去除铅（残余浓度达 $1.04\\sim 2.18\\text{ mM}$）。'),
    part('b', '鱼骨磷灰石 Pb 响应残差诊断',
         '![习题 6.38 鱼骨 Pb 残差图](../../images/ch6-38-diag-fpb.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图与时序图总体合理，但残差 vs 拟合值图显示在低拟合值（接近 $0$ 的检测下限）处方差极小而在高拟合值处方差略大，属边界截断引起的轻微方差不齐。'),
    part('c', '鱼骨磷灰石 pH 响应方差分析',
         anova_table(r38_fph['anova_rows'])
         + '\n\n**结论**：**$A, B, C, AC, BC$ 五项显著**（$P\\le 0.0014$），其中初始 pH $B$ 和铅浓度 $C$ 影响最大，而 $AB$（$P=0.2225$）与 $ABC$（$P=0.1450$）不显著。'),
    part('d', '鱼骨磷灰石 pH 响应残差诊断',
         '![习题 6.38 鱼骨 pH 残差图](../../images/ch6-38-diag-fph.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图与时序图基本满意，但在高拟合值（$pH\\approx 6.0$）处残差离散度略大于低 pH 处，存在轻度方差不齐但总体可接受。'),
    part('e', '羟基磷灰石 Pb 响应方差分析',
         anova_table(r38_hpb['anova_rows'])
         + '\n\n**结论**：在 $\\alpha=0.05$ 下，**全部 7 个项（$A,B,C,AB,AC,BC,ABC$）均高度显著**（$P\\le 0.0002$），纯误差均方极小（$MS_E=0.0006875$）。特别是当 $A=+1, B=+1, C=+1$ 时，羟基磷灰石可将高浓度铅降至仅 **$0.115\\text{ mM}$**（去除率约 95%）。'),
    part('f', '羟基磷灰石 Pb 响应残差诊断',
         '![习题 6.38 羟基 Pb 残差图](../../images/ch6-38-diag-hpb.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 与鱼骨组类似，低拟合值（$0.00$）处残差为零、高拟合值处方差稍大，整体正态性与独立性基本可接受。'),
    part('g', '羟基磷灰石 pH 响应方差分析',
         anova_table(r38_hph['anova_rows'])
         + '\n\n**结论**：在 $\\alpha=0.05$ 下，**$A, B, C, AB, BC$ 五项显著**（$P\\le 0.0011$），$AC$（$P=0.2784$）与 $ABC$（$P=0.5179$）不显著。'),
    part('h', '羟基磷灰石 pH 响应残差诊断',
         '![习题 6.38 羟基 pH 残差图](../../images/ch6-38-diag-hph.png)\n\n'
         + RESID_NOTE_NO_ORDER + ' 残差正态 Q–Q 图大致沿直线分布，残差时序图与残差 vs 拟合值图散布均匀，模型充分性良好。'),
    part('i', '两种磷灰石的对比与作者结论评价',
         '**不同意作者“两者效果相当”的笼统结论**：\n'
         '1. **除铅性能存在巨大差异**：在低铅浓度（$C=-1, 0.483\\text{ mM}$）下两者都能几乎完全除铅（残余均 $\\le 0.07\\text{ mM}$）；但在高铅浓度（$C=+1, 2.41\\text{ mM}$）下，**合成羟基磷灰石的除铅能力远优于鱼骨磷灰石**（羟基磷灰石四个高铅条件均值依次为 $1.30, 0.78, 1.04, 0.115\\text{ mM}$，总均值 $0.81\\text{ mM}$；而鱼骨磷灰石为 $1.695, 1.075, 2.145, 1.815\\text{ mM}$，总均值高达 $1.68\\text{ mM}$，在 $A+,B+,C+$ 处更是相差 15 倍！）；\n'
         '2. **最终 pH 行为不同**：鱼骨磷灰石处理后的溶液 pH 系统性高于羟基磷灰石（平均高出约 $1.4\\sim 2.0$ 个 pH 单位）。\n\n'
         '因此，仅在低铅浓度废水处理中鱼骨磷灰石才可作为廉价替代品；若针对高浓度含铅废水，鱼骨磷灰石与羟基磷灰石**并不相当**，需综合除铅达标要求与投加成本重新评估。'),
])
add_page(38, '鱼骨磷灰石与羟基磷灰石除铅性能的 $2^3$ 对比试验', q38, ans38, '对应 `Exercises/ch06.pdf` 的 6.38；注记原书正文与表 P6.11 标题对初始 pH 低水平（5 与 4）记载略有出入。')

# ---- 6.39 ----
q39 = (
    '由 $2^k$ 因子设计拟合的回归模型常用于在设计空间中感兴趣的点处进行预测。假定模型包含所有主效应和两因子交互作用。\n\n'
    '**（a）** 求设计空间中任意点 $(x_1,x_2,\\ldots,x_k)$ 处预测响应 $\\hat y$ 的方差。（提示：记住 $x_j$ 为编码变量；假定 $2^k$ 设计在每个设计点有相等的重复次数 $n$，从而任一回归系数估计 $\\hat\\beta$ 的方差为 $\\sigma^2/(n2^k)$，且任意两个回归系数估计的协方差为零。）\n\n'
    '**（b）** 利用（a）的结果，写出设计空间中点 $(x_1,x_2,\\ldots,x_k)$ 处真实平均响应的 $100(1-\\alpha)\\%$ 置信区间公式。'
)
ans39 = '\n\n'.join([
    part('a', '预测响应 $\\hat y(\\mathbf{x})$ 的方差推导',
         '设包含截距、全部 $k$ 个主效应和全部 $\\binom{k}{2}$ 个两因子交互作用的拟合模型为\n\n'
         '$$\\hat y(\\mathbf{x}) = \\hat\\beta_0 + \\sum_{j=1}^k \\hat\\beta_j x_j + \\sum_{1\\le i < j \\le k} \\hat\\beta_{ij} x_i x_j.$$\n\n'
         '在均衡重复 $n$ 次的 $2^k$ 正交设计中，设计矩阵满足 $\\mathbf{X}^\\top\\mathbf{X} = n2^k \\mathbf{I}_p$（其中参数个数 $p = 1 + k + \\binom{k}{2}$），因此各系数估计相互独立（协方差均为 $0$），且方差均为 $\\mathrm{Var}(\\hat\\beta)=\\sigma^2/(n2^k)$。于是：\n\n'
         '$$\\mathrm{Var}[\\hat y(\\mathbf{x})] = \\mathrm{Var}(\\hat\\beta_0) + \\sum_{j=1}^k x_j^2\\,\\mathrm{Var}(\\hat\\beta_j) + \\sum_{1\\le i < j\\le k} (x_i x_j)^2\\,\\mathrm{Var}(\\hat\\beta_{ij})$$\n\n'
         '$$= \\frac{\\sigma^2}{n2^k}\\left(1 + \\sum_{j=1}^k x_j^2 + \\sum_{1\\le i < j\\le k} x_i^2 x_j^2\\right).$$\n\n'
         '（若将模型简记为 $\\hat y(\\mathbf{x})=\\hat\\beta_0+\\sum_{m=1}^{p-1}\\hat\\beta_m z_m$，其中 $z_m$ 包含主效应与交互项，则等价写作 $\\mathrm{Var}[\\hat y(\\mathbf{x})]=\\frac{\\sigma^2}{n2^k}\\left(1+\\sum_{m=1}^{p-1} z_m^2\\right)$。）'),
    part('b', '真实平均响应的 $100(1-\\alpha)\\%$ 置信区间',
         '用误差均方 $MS_E$（自由度 $df_E = n2^k - p$，若仅用纯误差则为 $2^k(n-1)$）替代未知 $\\sigma^2$，得预测响应的标准误：\n\n'
         '$$\\mathrm{se}[\\hat y(\\mathbf{x})] = \\sqrt{\\widehat{\\mathrm{Var}}[\\hat y(\\mathbf{x})]} = \\sqrt{\\frac{MS_E}{n2^k}\\left(1 + \\sum_{j=1}^k x_j^2 + \\sum_{1\\le i < j\\le k} x_i^2 x_j^2\\right)}.$$\n\n'
         '因此在点 $\\mathbf{x}=(x_1,\\ldots,x_k)$ 处真实平均响应 $E[y(\\mathbf{x})]$ 的 $100(1-\\alpha)\\%$ 双侧置信区间为：\n\n'
         '$$\\hat y(\\mathbf{x}) - t_{\\alpha/2,\\,df_E}\\,\\mathrm{se}[\\hat y(\\mathbf{x})] \\;\\le\\; E[y(\\mathbf{x})] \\;\\le\\; \\hat y(\\mathbf{x}) + t_{\\alpha/2,\\,df_E}\\,\\mathrm{se}[\\hat y(\\mathbf{x})].$$'),
])
add_page(39, '$2^k$ 设计预测响应方差与平均响应置信区间推导', q39, ans39, '对应 `Exercises/ch06.pdf` 的 6.39S。')

# ---- 6.40 ----
rows40 = []
for n_rep in [12, 13, 14, 15]:
    se_val = np.sqrt(4.0 * 4.0 / (8.0 * n_rep))
    df_val = 8 * (n_rep - 1)
    t_val = float(stats.t.ppf(0.975, df_val))
    length_val = 2.0 * t_val * se_val
    rows40.append([str(n_rep), str(df_val), f(se_val, 5), f(t_val, 5), f(length_val, 5), '满足' if length_val <= 1.5 else '不满足'])
RESULTS['6.40'] = dict(required_n=14, len_13=float(2 * stats.t.ppf(0.975, 96) * np.sqrt(2 / 13)),
                       len_14=float(2 * stats.t.ppf(0.975, 104) * np.sqrt(2 / 14)))
q40 = (
    '假设你计划实施一个 $2^3$ 因子设计，单个观测值的方差预期约为 $4$。如果希望任意因子效应的 95% 置信区间总长度不超过 $1.5$，需要运行多少次重复？'
)
ans40 = (
    '**公式推导**：对于重复 $n$ 次的 $2^3$ 因子设计（总观测数 $N=8n$，完整模型误差自由度 $df_E = 2^3(n-1) = 8(n-1)$），任意因子效应估计的标准误为\n\n'
    '$$\\mathrm{se}(\\text{Effect}) = \\sqrt{\\frac{4\\sigma^2}{n2^k}} = \\sqrt{\\frac{4\\times 4}{8n}} = \\sqrt{\\frac{2}{n}}.$$\n\n'
    '95% 置信区间的总长度为 $L = 2\\,t_{0.025,\\,8(n-1)}\\,\\mathrm{se}(\\text{Effect}) = 2\\,t_{0.025,\\,8(n-1)}\\sqrt{\\frac{2}{n}}$，要求 $L \\le 1.5$。\n\n'
    '先以正态分位数 $z_{0.025}=1.96$ 初估：$n \\ge \\frac{8\\times 1.96^2}{1.5^2} \\approx 13.66$，故从 $n=12,13,14,15$ 迭代精算：\n\n'
    + tab(['重复次数 $n$', '$df_E=8(n-1)$', '$\\mathrm{se}(\\text{Effect})$', '$t_{0.025,df_E}$', '95% 置信区间长度 $L$', '是否满足 $L\\le 1.5$'], rows40)
    + '\n\n因此至少需要运行 **$n = 14$ 次重复**（总计 $112$ 次试验；当 $n=14$ 时 $L=1.4990 \\le 1.5$）。'
)
add_page(40, '由效应置信区间长度确定 $2^3$ 设计的重复次数', q40, ans40, '对应 `Exercises/ch06.pdf` 的 6.40。')

# ---- 6.41 ----
pts41 = [
    ('a', 89, 20, 38, 66),
    ('b', 90, 16, 40, 70),
    ('c', 87, 28, 42, 61),
    ('d', 90, 27, 37, 69),
]
parts41 = []
res41_dict = {}
for ltr, A, B, C, D in pts41:
    x1 = (A - 90.0) / 5.0
    x2 = (B - 25.0) / 10.0
    x3 = (C - 40.0) / 5.0
    x4 = (D - 70.0) / 10.0
    yhat = 24.0 + 16.0 * x1 - 34.0 * x2 + 12.0 * x3 + 6.0 * x4 - 10.0 * x1 * x2 + 16.0 * x1 * x3
    res41_dict[ltr] = float(yhat)
    parts41.append(part(
        ltr, f'点 $A={A}, B={B}, C={C}, D={D}$ 处的预测响应',
        f'编码坐标为 $x_1={f(x1)}, x_2={f(x2)}, x_3={f(x3)}, x_4={f(x4)}$，代入拟合方程得：\n\n'
        f'$$\\hat y = 24 + 16({f(x1)}) - 34({f(x2)}) + 12({f(x3)}) + 6({f(x4)}) - 10({f(x1)})({f(x2)}) + 16({f(x1)})({f(x3)}) = {yhat:.2f}.$$'
    ))
RESULTS['6.41'] = res41_dict
q41 = (
    '假定一个完整 $2^4$ 因子设计采用如下因子水平：\n\n'
    + tab(
        ['因子', '低水平（$-$）', '高水平（$+$）', '编码换算公式'],
        [
            ['$A$：酸强度（%）', '85', '95', '$x_1=(A-90)/5$'],
            ['$B$：反应时间（min）', '15', '35', '$x_2=(B-25)/10$'],
            ['$C$：用酸量（mL）', '35', '45', '$x_3=(C-40)/5$'],
            ['$D$：反应温度（°C）', '60', '80', '$x_4=(D-70)/10$'],
        ],
    )
    + '\n\n拟合的编码变量回归模型为 $\\hat y = 24 + 16x_1 - 34x_2 + 12x_3 + 6x_4 - 10x_1 x_2 + 16x_1 x_3$。预测下列各点处的响应：\n\n'
    '**（a）** $A=89, B=20, C=38, D=66$\n\n'
    '**（b）** $A=90, B=16, C=40, D=70$\n\n'
    '**（c）** $A=87, B=28, C=42, D=61$\n\n'
    '**（d）** $A=90, B=27, C=37, D=69$'
)
add_page(41, '$2^4$ 编码变量回归模型的自然变量点预测', q41, '\n\n'.join(parts41), '对应 `Exercises/ch06.pdf` 的 6.41。')

# ---- 6.42 (Duplicate of 6.35 in 9th edition) ----
q42 = (
    '《Quality and Reliability Engineering International》（2010 年，第 26 卷，第 223–233 页）报道了一项单次重复的 $2^5$ 因子试验，数据见表 P6.12（注：第 9 版原书中本题的题干、数据表 P6.12 与全部 4 个子问均与习题 6.35 表 P6.9 完全重复）：\n\n'
    + tbl35
    + '\n\n**（a）** 分析该试验数据，识别显著因子与交互作用。\n\n'
    '**（b）** 分析残差，是否存在模型不充分或违背假定的迹象？\n\n'
    '**（c）** 试验中有一个因子似乎并不重要。如果删去该因子，剩余部分构成什么类型的设计？仅对剩余四个活跃因子拟合完整因子模型分析数据，并与（a）的结果进行比较。\n\n'
    '**（d）** 找出使预测响应最大化的活跃因子设定。'
)
add_page(42, '单次重复 $2^5$ 因子试验分析（第 9 版重题，同习题 6.35）', q42, ans35,
         '对应 `Exercises/ch06.pdf` 的 6.42；注记第 9 版原书习题 6.42 与习题 6.35 完全重复，此处保留完整独立解答。', related=['6.35'])

# ---- 6.43 ----
X43_orig = np.array([
    [-1, -1, -1], [1, -1, -1], [-1, 1, -1], [1, 1, -1],
    [-1, -1, 1], [1, -1, 1], [-1, 1, 1], [1, 1, 1],
    [0, 0, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0],
], dtype=float)
Y43 = np.array([32, 46, 57, 65, 36, 48, 57, 68, 50, 44, 53, 56], dtype=float)
X43_rev_book = np.array([
    [-0.75, -0.95, -1.133], [0.90, -1.0, -1.0], [-0.95, 1.1, -1.0], [1.0, 1.0, -1.0],
    [-1.10, -1.05, 1.14], [1.15, -1.0, 1.0], [-0.90, 1.0, 1.0], [1.25, 1.15, 1.0],
    [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0],
], dtype=float)
X43_rev_exact = X43_rev_book.copy()
X43_rev_exact[0, 2] = (14.0 - 22.5) / 7.5
X43_rev_exact[4, 2] = (33.0 - 22.5) / 7.5
SOURCE_DATA['6.43'] = dict(y=Y43.tolist(), X_orig=X43_orig.tolist(), X_rev_book=X43_rev_book.tolist(), X_rev_exact=X43_rev_exact.tolist())

def ols_summary(X, y):
    Xd = np.column_stack([np.ones(len(y)), X])
    b = np.linalg.lstsq(Xd, y, rcond=None)[0]
    yh = Xd @ b
    e = y - yh
    sse = float(np.sum(e ** 2))
    sst = float(np.sum((y - y.mean()) ** 2))
    ssr = sst - sse
    df_e = len(y) - Xd.shape[1]
    mse = sse / df_e
    cov = np.linalg.inv(Xd.T @ Xd) * mse
    se = np.sqrt(np.diag(cov))
    tval = b / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df_e)
    ss_pe = float(np.sum((y[8:] - y[8:].mean()) ** 2))
    ss_lof = sse - ss_pe
    F_reg = (ssr / 3.0) / mse
    p_reg = float(stats.f.sf(F_reg, 3, df_e))
    # VIF
    R = np.corrcoef(X, rowvar=False)
    vifs = np.diag(np.linalg.inv(R))
    return dict(b=b, se=se, tval=tval, pval=pval, ssr=ssr, sse=sse, sst=sst, mse=mse,
                r2=ssr / sst, ss_pe=ss_pe, ss_lof=ss_lof, F_reg=F_reg, p_reg=p_reg, vifs=vifs)

o43_orig = ols_summary(X43_orig, Y43)
o43_book = ols_summary(X43_rev_book, Y43)
o43_exact = ols_summary(X43_rev_exact, Y43)
RESULTS['6.43'] = dict(orig_coef=o43_orig['b'].tolist(), book_coef=o43_book['b'].tolist(), exact_coef=o43_exact['b'].tolist(),
                       orig_mse=o43_orig['mse'], book_mse=o43_book['mse'], exact_mse=o43_exact['mse'])

raw43_rows = []
proc_orig = [(120,40,15),(160,40,15),(120,80,15),(160,80,15),(120,40,30),(160,40,30),(120,80,30),(160,80,30),
             (140,60,22.5),(140,60,22.5),(140,60,22.5),(140,60,22.5)]
proc_rev = [(125,41,14),(158,40,15),(121,82,15),(160,80,15),(118,39,33),(163,40,30),(122,80,30),(165,83,30),
            (140,60,22.5),(140,60,22.5),(140,60,22.5),(140,60,22.5)]
for i in range(12):
    t0, p0, c0 = proc_orig[i]
    t1, p1, c1 = proc_rev[i]
    raw43_rows.append([
        str(i + 1), f'{t0}, {p0}, {c0}', f'({X43_orig[i,0]:g}, {X43_orig[i,1]:g}, {X43_orig[i,2]:g})',
        f'{t1}, {p1}, {c1}', f'({X43_rev_book[i,0]:g}, {X43_rev_book[i,1]:g}, {X43_rev_book[i,2]:g})',
        str(int(Y43[i])),
    ])

def coef_tbl_43(o):
    names = ['截距', '$x_1$（温度）', '$x_2$（压力）', '$x_3$（浓度）']
    rows = []
    for i in range(4):
        vif_s = '—' if i == 0 else f'{o["vifs"][i-1]:.3f}'
        rows.append([names[i], f'{o["b"][i]:.4f}', f'{o["se"][i]:.4f}', f'{o["tval"][i]:.3f}', fp(o["pval"][i]), vif_s])
    return tab(['项', '回归系数', '标准误', '$t_0$', '$P$ 值', 'VIF'], rows)

q43 = (
    '考虑下表所示的带 4 个中心点的 $2^3$ 试验（原设计中 $x_1=(\\text{Temp}-140)/20, x_2=(\\text{Pressure}-60)/20, x_3=(\\text{Conc}-22.5)/7.5$）。实际运行中常难以精确控制设定水平，表 P6.13 给出了存在水平偏差（主要发生在温度变量上）的修正数据：\n\n'
    + tab(['序号', '原设计 (Temp, Press, Conc)', '原编码 $(x_1,x_2,x_3)$', '表 P6.13 实际水平', '表 P6.13 印制编码', '产率 $y$'], raw43_rows)
    + '\n\n请对原始数据和表 P6.13 的修正数据分别拟合一阶回归模型，比较两个模型的统计推断结果，你能从这个简单例子中得出什么结论？'
)
ans43 = (
    '**1. 原始理想设计的一阶回归模型**（$R^2 = 92.86\\%, MS_E = 11.2031, F_0 = 34.70, P < 0.0001$，失拟 $P = 0.990$）：\n\n'
    f'$$\\hat y_{{\\text{{原设计}}}} = {o43_orig["b"][0]:.4f} + {o43_orig["b"][1]:.4f}x_1 + {o43_orig["b"][2]:.4f}x_2 + {o43_orig["b"][3]:.4f}x_3$$\n\n'
    + coef_tbl_43(o43_orig)
    + '\n\n**2. 表 P6.13 修正数据（按表列编码值）的一阶回归模型**（$R^2 = 91.83\\%, MS_E = 12.8276, F_0 = 29.97, P = 0.0001$，失拟 $P = 0.951$）：\n\n'
    f'$$\\hat y_{{\\text{{修正表}}}} = {o43_book["b"][0]:.4f} + {o43_book["b"][1]:.4f}x_1 + {o43_book["b"][2]:.4f}x_2 + {o43_book["b"][3]:.4f}x_3$$\n\n'
    + coef_tbl_43(o43_book)
    + f'\n\n（**勘误注记**：表 P6.13 第 5 次试验的实际浓度为 $33\\text{{ g/L}}$，精确编码应为 $x_3=(33-22.5)/7.5 = 1.40$，而原书表 P6.13 与 `Exercises/ch06.pdf` 均误印为 $1.14$；此外 `Exercises/ch06.pdf` 第 110 页还将第 1 次试验的温度误印为 $120$ 而非原书的 $125$。若改用精确编码 $x_3=1.40$ 与 $x_3=-1.1333$ 重算，回归方程为 $\\hat y = {o43_exact["b"][0]:.4f} + {o43_exact["b"][1]:.4f}x_1 + {o43_exact["b"][2]:.4f}x_2 + {o43_exact["b"][3]:.4f}x_3$，$MS_E = {o43_exact["mse"]:.4f}$，结论完全一致。）\n\n'
    '**3. 推断对比与结论**：\n'
    '- 两个模型的回归系数、标准误、$t$ 统计量及 $P$ 值非常接近（$x_1$ 与 $x_2$ 均高度显著，$x_3$ 均不显著，且修正设计的 VIF 仍极接近 $1.00$，说明轻微偏离并未造成严重多重共线性）；\n'
    '- **实践启示**：$2^k$ 因子设计对试验因子水平的**轻微执行偏差具有很强的稳健性**。只要如实记录实际达到的因子水平并用最小二乘回归（而非死板套用理想 $\\pm 1$ 对照公式）建模，轻微偏差几乎不会改变科学推断结论。'
)
add_page(43, '因子水平偏离设定值对 $2^3$ 一阶回归推断的影响', q43, ans43,
         '对应 `Exercises/ch06.pdf` 的 6.43；指出并校核原书表 P6.13 第 5 行 $x_3=1.14$（精确值 $1.40$）及 `ch06.pdf` 第 1 行温度误印为 120 的勘误。')

# ---- 6.44 – 6.51 (True / False conceptual questions) ----
tf_items = [
    (44, '两水平设计中非显著因子效应的期望值',
     '在两水平设计中，不显著（无真实效应）因子效应估计的期望值为零。\n\n(a) 正确（True）\u3000\u3000(b) 错误（False）',
     '正确选项为 **（a）正确（True）**。\n\n对于真实效应为零的因子（即 $\\beta_Q = 0$），其效应估计 $\\widehat{Q} = \\frac{1}{n2^{k-1}}\\sum c_{Qi} y_{i\\cdot}$ 是真实效应的无偏估计，故 $E(\\widehat{Q}) = 0$。'),
    (45, '半正态效应概率图的横纵坐标定义',
     '因子效应的半正态概率图绘制的是期望正态百分位数对效应估计值本身（带符号）的散点图。\n\n(a) 正确（True）\u3000\u3000(b) 错误（False）',
     '正确选项为 **（b）错误（False）**。\n\n半正态概率图（half-normal plot）绘制的是效应估计的**绝对值** $|\\widehat{Q}|$（而非带符号的效应估计值 $\\widehat{Q}$）对其对应的半正态分位数/累积概率，从而将所有大效应统一集中在图右上角便于辨识。'),
    (46, '无重复因子设计的纯误差自由度',
     '在无重复因子设计中，与误差的“纯误差（pure error）”分量相关联的自由度为零。\n\n(a) 正确（True）\u3000\u3000(b) 错误（False）',
     '正确选项为 **（a）正确（True）**。\n\n在不加中心点且无任何重复试验点的单次重复 $2^k$ 设计中，每个处理组合仅有 $n=1$ 个观测，故 $df_{\\text{纯误差}} = 2^k(n-1) = 0$。'),
    (47, '两次重复 $2^3$ 设计中模型截距的估计',
     '在重复两次的 $2^3$ 设计（共 16 次试验）中，模型截距的估计值等于全部 16 次试验观测值总和的一半。\n\n(a) 正确（True）\u3000\u3000(b) 错误（False）',
     '正确选项为 **（b）错误（False）**。\n\n在正交编码的 $2^k$ 回归模型中，截距估计 $\\hat\\beta_0$ 等于全部观测值的**总均值** $\\bar y = \\frac{1}{16}\\sum_{i=1}^{16} y_i$，而不是观测总和的一半。'),
    (48, '加入中心点对截距与因子效应估计的影响',
     '在 $2^k$ 设计中加入中心点会影响截距项的估计，但不会影响任何其他因子效应的估计。\n\n(a) 正确（True）\u3000\u3000(b) 错误（False）',
     '正确选项为 **（a）正确（True）**。\n\n中心点的编码坐标全为 $0$，与所有主效应和交互作用对照列正交，因此加入中心点完全不改变各因子效应估计 $\\widehat{Q}$，仅改变总均值（一阶模型截距 $\\hat\\beta_0$）。'),
    (49, '向模型中加入不显著项对纯误差均方的影响',
     '在有重复的因子设计中，如果向模型中加入不显著项，纯误差均方（$MS_{\\text{纯误差}}$）可能会变小。\n\n(a) 正确（True）\u3000\u3000(b) 错误（False）',
     '正确选项为 **（b）错误（False）**。\n\n纯误差仅由同一处理组合内部的重复观测变异决定（$SS_{PE}=\\sum_i\\sum_r (y_{ir}-\\bar y_{i\\cdot})^2$，$df_{PE}=2^k(n-1)$），完全独立于模型中纳入了哪些效应项，因此 $MS_{PE}$ 恒定不变（加入不显著项只会减少失拟自由度并可能增大或改变合并残差均方，绝不会改变纯误差均方）。'),
    (50, '$2^k$ 因子设计的 $D$ 最优性',
     '对于拟合一阶模型，$2^k$ 因子设计是 $D$ 最优设计。\n\n(a) 正确（True）\u3000\u3000(b) 错误（False）',
     '正确选项为 **（a）正确（True）**。\n\n如第 6.7 节所证，在立方体设计空间 $[-1,+1]^k$ 上，$2^k$ 因子设计使信息矩阵行列式 $|\\mathbf{X}^\\top\\mathbf{X}|$ 达到全局最大（且同时满足 $G$ 最优与 $I$ 最优），因此是拟合一阶模型（及含交互作用模型）的 $D$ 最优设计。'),
    (51, '12 次试验 $D$ 最优设计算法是否会选出 4 个中心点',
     '如果使用 $D$ 最优设计算法构造一个 12 次试验的设计，用于拟合含全部三个两因子交互作用的三变量一阶模型，该算法会构造出一个带 4 个中心点的 $2^3$ 因子设计。\n\n(a) 正确（True）\u3000\u3000(b) 错误（False）',
     '正确选项为 **（b）错误（False）**。\n\n$D$ 最优准则最大化 $|\\mathbf{X}^\\top\\mathbf{X}|$，对不含二次项的一阶加两因子交互模型，中心点 $(0,0,0)$ 仅对截距列有贡献而对全部 $x_i$ 和 $x_ix_j$ 列贡献为零，因此 $D$ 最优算法会将额外的 4 次试验配置在 $2^3$ 立方体的**角点（重复 4 个角点，例如一个 $2^{3-1}$ 半分式）**，绝不会配置中心点。'),
]
for num, ttl, qq, aa in tf_items:
    add_page(num, ttl, qq, aa, f'对应 `Exercises/ch06.pdf` 的 6.{num}。')

# ---- 6.52 ----
X8_52 = np.array([[a, b, c] for c in (-1, 1) for b in (-1, 1) for a in (-1, 1)], dtype=float)
X10_52 = np.vstack([X8_52, [-1, -1, -1], [1, 1, 1]])
M10_52 = np.column_stack([np.ones(10), X10_52[:, 0], X10_52[:, 1], X10_52[:, 2],
                          X10_52[:, 0] * X10_52[:, 1], X10_52[:, 0] * X10_52[:, 2], X10_52[:, 1] * X10_52[:, 2]])
cov10_52 = np.linalg.inv(M10_52.T @ M10_52)
diag52 = np.diag(cov10_52)
se52 = np.sqrt(diag52)
Xc52 = M10_52[:, 1:] - M10_52[:, 1:].mean(axis=0)
vifs52 = np.diag(np.linalg.inv(np.corrcoef(Xc52, rowvar=False)))
fcrit52 = float(stats.f.ppf(0.95, 1, 3))
pwr52_main = float(stats.ncf.sf(fcrit52, 1, 3, 1.0 / diag52[1]))
pwr52_2fi = float(stats.ncf.sf(fcrit52, 1, 3, 1.0 / diag52[4]))
RESULTS['6.52'] = dict(ways=28, diag_cov=diag52.tolist(), vifs=vifs52.tolist(),
                       pwr_main=pwr52_main, pwr_2fi=pwr52_2fi)

q52 = (
    '假设你希望在 $2^3$ 因子设计的 8 次试验中重复其中 2 次试验。共有多少种选择这 2 次重复试验的方式？假设你决定重复三个因子均取高水平（$+,+,+$）和均取低水平（$-,-,-$）的那两次试验：\n\n'
    '**（a）** 所得 10 次试验设计是否正交？\n\n'
    '**（b）** 如果用该设计的数据拟合主效应加两因子交互作用模型，各模型系数的相对方差（及方差膨胀因子 VIF）是多少？\n\n'
    '**（c）** 检出幅度为两个标准差（$2\\sigma$）的效应的检验功效是多少？'
)
ans52 = (
    '从 $8$ 次试验中任选 $2$ 次重复，共有 $\\binom{8}{2} = \\frac{8\\times 7}{2} = \\mathbf{28}$ 种选法（在部分重复策略中，重复一对对角点构成一个 $2^{3-2}$ 部分分式）。\n\n'
    + '\n\n'.join([
        part('a', '设计正交性检验',
             '**不正交（No）**。记新增的两行分别为 $(-1,-1,-1)$ 与 $(+1,+1,+1)$。虽然主效应列 $A,B,C$ 的列和仍为 $0$，但三个两因子交互作用列在两个重复点上的取值均为 $+1$，导致\n\n'
             '$$\\sum x_1x_2 = \\sum x_1x_3 = \\sum x_2x_3 = 2 \\ne 0,$$\n\n'
             '且交互列与截距列以及两两之间内积非零（$\\mathbf{X}^\\top\\mathbf{X}$ 不再是对角阵），故该设计**不是正交设计**。'),
        part('b', '模型系数的相对方差与方差膨胀因子',
             '对模型 $y=\\beta_0+\\beta_1 x_1+\\beta_2 x_2+\\beta_3 x_3+\\beta_{12}x_1x_2+\\beta_{13}x_1x_3+\\beta_{23}x_2x_3+\\epsilon$（$p=7, N=10, df_E=3$），计算信息矩阵逆阵 $(\\mathbf{X}^\\top\\mathbf{X})^{-1}$ 的对角元（即单位方差 $\\sigma^2=1$ 下的系数相对方差 $\\mathrm{Var}(\\hat\\beta)/\\sigma^2$）以及 VIF 如下：\n\n'
             + tab(
                 ['模型项', '相对方差 $(\\mathbf{X}^\\top\\mathbf{X})^{-1}_{ii}$', '相对标准误 $\\mathrm{se}(\\hat\\beta)/\\sigma$', 'VIF', '$R_i^2$'],
                 [
                     ['截距 $\\beta_0$', f'{diag52[0]:.5f}（$=7/64$）', f'{se52[0]:.4f}', '—', '—'],
                     ['主效应 $A, B, C$', f'{diag52[1]:.5f}（$=3/28$）', f'{se52[1]:.4f}', f'{vifs52[0]:.4f}（$=15/14$）', f'{1 - 1/vifs52[0]:.4f}'],
                     ['交互项 $AB, AC, BC$', f'{diag52[4]:.5f}（$=7/64$）', f'{se52[4]:.4f}', f'{vifs52[3]:.4f}（$=21/20$）', f'{1 - 1/vifs52[3]:.4f}'],
                 ],
             )
             + '\n\n可见与理想正交设计（$\\text{VIF}=1.00$）相比，非正交性仅带来非常轻微的方差膨胀（主效应 $\\text{VIF}=1.071$，两因子交互项 $\\text{VIF}=1.050$）。'),
        part('c', '检出 $2\\sigma$ 效应的检验功效',
             '效应幅度 $\\Delta = 2\\sigma$ 对应回归系数 $|\\beta| = \\Delta/2 = 1\\sigma$。在 $\\alpha=0.05$、误差自由度 $df_E = 10 - 7 = 3$（临界值 $F_{0.05;1,3} = 10.1280$）下，非中心参数 $\\lambda = \\beta^2 / [\\sigma^2(\\mathbf{X}^\\top\\mathbf{X})^{-1}_{ii}] = 1 / (\\mathbf{X}^\\top\\mathbf{X})^{-1}_{ii}$：\n'
             f'- **主效应 $A, B, C$**：$\\lambda = 28/3 \\approx 9.3333$，检验功效 $= P(F\'_{{1,3}}(\\lambda) > 10.1280) = \\mathbf{{{pwr52_main*100:.2f}\\%}}$（约 $54.6\\%$）；\n'
             f'- **两因子交互项 $AB, AC, BC$**：$\\lambda = 64/7 \\approx 9.1429$，检验功效 $= \\mathbf{{{pwr52_2fi*100:.2f}\\%}}$（约 $53.9\\%$）。'),
    ])
)
add_page(52, '部分重复 $2^3$ 设计的正交性、相对方差与功效分析', q52, ans52, '对应 `Exercises/ch06.pdf` 的 6.52。')

# ---- 6.53 ----
E53 = {
    'A': 1.25, 'B': 5.25, 'C': 3.5, 'D': 0.75,
    'AB': 0.75, 'AC': -0.5, 'AD': 0.75, 'BC': 1.5, 'BD': 0.25, 'CD': 0.5,
    'ABC': -1.0, 'ABD': 0.75, 'ACD': -0.5, 'BCD': 0.0, 'ABCD': -0.5,
}
SS53 = {k: 4.0 * v * v for k, v in E53.items()}
SST53 = sum(SS53.values())
PCT53 = {k: 100.0 * v / SST53 for k, v in SS53.items()}
RESULTS['6.53'] = dict(sst=SST53, ss=SS53, pct=PCT53)
plot_effect_prob(E53, ['B', 'C'], 'ch6-53-eff.png', '习题 6.53 $2^4$ 因子效应正态概率图')

q53_rows = [
    ['$A$', '?', '6.25', '3.25945'],
    ['$B$', '5.25', '110.25', '57.4967'],
    ['$C$', '3.5', '49', '25.5541'],
    ['$D$', '0.75', '?', '1.1734'],
    ['$AB$', '0.75', '2.25', '1.1734'],
    ['$AC$', '-0.5', '1', '0.521512'],
    ['$AD$', '0.75', '2.25', '1.1734'],
    ['$BC$', '1.5', '9', '?'],
    ['$BD$', '0.25', '0.25', '0.130378'],
    ['$CD$', '0.5', '1', '0.521512'],
    ['$ABC$', '-1', '4', '2.08605'],
    ['$ABD$', '?', '2.25', '1.1734'],
    ['$ACD$', '-0.5', '?', '0.521512'],
    ['$BCD$', '0', '0', '0'],
    ['$ABCD$', '-0.5', '1', '?'],
]
a53_rows = []
for term in ['A','B','C','D','AB','AC','AD','BC','BD','CD','ABC','ABD','ACD','BCD','ABCD']:
    eff_str = f'**$\\pm {E53[term]:g}$**' if term in ('A', 'ABD') else f'{E53[term]:g}'
    ss_str = f'**{SS53[term]:g}**' if term in ('D', 'ACD') else f'{SS53[term]:g}'
    pct_str = f'**{PCT53[term]:.5g}**' if term in ('BC', 'ABCD') else f'{PCT53[term]:.6g}'
    a53_rows.append([f'${term}$', eff_str, ss_str, pct_str])

q53 = (
    '下表汇总了一项单次重复 $2^4$ 因子设计的分析结果（部分单元格空缺）：\n\n'
    + tab(['项', '效应估计', '平方和', '贡献率（%）'], q53_rows)
    + '\n\n**（a）** 补全表中的缺失信息。\n\n'
    '**（b）** 构造效应的正态概率图，哪些因子似乎是活跃的？'
)
ans53 = '\n\n'.join([
    part('a', '补全分析表（含符号说明）',
         '在单次重复 $2^4$ 设计（$N=16$）中，任意效应的平方和与效应估计满足\n\n'
         '$$SS_Q = \\frac{N}{4}\\widehat{Q}^2 = 4\\,\\widehat{Q}^2,\\qquad |\\widehat{Q}| = \\frac{\\sqrt{SS_Q}}{2},$$\n\n'
         '且总平方和 $SS_T = \\sum SS_Q = 191.75$（可由 $SS_A / 0.0325945 = 6.25 / 0.0325945 = 191.75$ 独立验证）。逐项补全如下（加粗为补全项）：\n\n'
         + tab(['项', '效应估计', '平方和', '贡献率（%）'], a53_rows)
         + '\n\n注：仅由平方和 $SS_A=6.25$ 与 $SS_{ABD}=2.25$ 只能唯一确定其绝对值 $|A|=1.25$、$|ABD|=0.75$，而无法反推正负号（`Exercises/ch06.pdf` 第 114 页直接取正号 $+1.25$ 与 $+0.75$）。无论取正号还是负号，均不影响（b）中活跃因子的识别。'),
    part('b', '效应正态概率图与活跃因子识别',
         '![习题 6.53 效应正态概率图](../../images/ch6-53-eff.png)\n\n'
         '由正态概率图（以及贡献率 $B: 57.50\\%, C: 25.55\\%$，两者合计占总平方和的 $83.05\\%$）清晰可见，只有主效应 **$B$（$5.25$）与 $C$（$3.50$）** 显著偏离参考直线，是该试验的活跃因子；其余效应均可视为随机噪声（无论 $A, ABD$ 取正或负均落在参考直线附近）。'),
])
add_page(53, '补全 $2^4$ 因子设计效应贡献率表与正态概率图判别', q53, ans53,
         '对应 `Exercises/ch06.pdf` 的 6.53；补充指出由平方和反推 $A$ 与 $ABD$ 效应估计时正负号不可唯一确定（应为 $\\pm 1.25$ 与 $\\pm 0.75$）。')


# ===========================================================================
# Write all 53 Markdown pages, chapter index, and Chapter 6 JSON manifests
# ===========================================================================
assert sorted(P) == list(range(1, 54)), f'Expected 1..53, got {sorted(P)}'


def ex_link_6(ref):
    ch, num = map(int, ref.split('.'))
    return f'./exercise-6-{num}.md' if ch == 6 else f'../chapter{ch:02}/exercise-{ch}-{num}.md'


manifest = []
for n, (title, q, a, source) in sorted(P.items()):
    if source is None:
        source = f'对应 `Exercises/ch06.pdf` 的 6.{n}；公式、数值与图表均由编者独立复算绘制。'
    nav = [
        f'← [上一题 {"5.52" if n == 1 else "6." + str(n - 1)}]({"../chapter05/exercise-5-52.md" if n == 1 else "./exercise-6-" + str(n - 1) + ".md"})',
        '[本章题目目录](../chapter06.md)',
    ]
    if n < 53:
        nav.append(f'[下一题 6.{n + 1}](./exercise-6-{n + 1}.md) →')
    elif (ROOT / 'Exercises/translations_zh/chapter07/exercise-7-1.md').is_file():
        nav.append('[下一题 7.1](../chapter07/exercise-7-1.md) →')
    rel_block = ''
    if n in RELATED:
        rel_links = ' · '.join(f'[{r}]({ex_link_6(r)})' for r in RELATED[n])
        rel_block = f'\n**关联题目**：{rel_links}\n'

    content = f'''---
title: 习题 6.{n}：{title}
short_title: 6.{n} {title}
description: 第9版习题6.{n}的中文题目、数据与答案解析
---

(exercise-6-{n})=
# 习题 6.{n}：{title}

[习题与答案](../../index.md) / [第 6 章　$2^k$ 因子设计](../chapter06.md)

第 9 版 · 第 6 章 · 原书章末习题见印刷页 P-31～P-43（PDF 第 591～603 页）。题目依据第 9 版，所有数值与图表均独立复算绘制。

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
    (OUT / f'exercise-6-{n}.md').write_text(content, encoding='utf8')
    manifest.append(dict(number=f'6.{n}', title=title, file=f'Exercises/translations_zh/chapter06/exercise-6-{n}.md'))

(OUT.parent / 'chapter06.md').write_text(
    '''---
title: 第 6 章习题：$2^k$ 因子设计
short_title: 第 6 章习题
description: 第9版第六章53道习题及解答
---

# 第 6 章习题：$2^k$ 因子设计

[全部章节](../index.md) · [本章正文](../../Chapter%2006/translations_zh/00_The_2_k_Factorial_Design_zh.md)

本章收录第 **9 版 6.1～6.53，共 53 题**（原书章末习题印刷页 **P-31～P-43**），系统涵盖 $2^2$、$2^3$、$2^4$ 与 $2^5$ 因子设计的效应估计与对照、方差分析与模型自由度、回归建模与响应曲面/等高线优化、无重复设计的正态/半正态概率图与 Lenth 检验、设计投影与立方图、数据变换（倒数与对数）、中心点纯二次弯曲检验、真重复与子抽样辨析、水平偏离稳健性、$D$ 最优性及部分重复设计的相对方差与功效分析。

参考答案文件 `Exercises/ch06.pdf` 完整收录了 6.1～6.53 共 53 题，无缺题或题号错位；第 9 版原书自身的 6.42 与 6.35 题干及数据完全重复（本栏目保留两题并互链）。独立编程复算校订了参考答案及原书中的多处差错：
- **6.8**：`ch06.pdf` 误将缩放 $t$ 参考分布的尺度因子算作单元均值标准误 $\\sqrt{MS_E/n}\\approx 3.173$，正确值应为因子效应标准误 $\\mathrm{se}(\\text{Effect})=\\sqrt{4MS_E/24}\\approx 2.2423$；
- **6.28**：原书表 P-37 将第 8 批布朗尼的批号误印为 `9`；
- **6.38**：原书正文记初始 pH 低水平为 `5`，而表 P6.11 标题记作 `4`；
- **6.43**：原书表 P6.13 与 `ch06.pdf` 将第 5 次试验（浓度 $33\\text{ g/L}$）的编码 $x_3=(33-22.5)/7.5=1.40$ 误印并误算作 $1.14$，且 `ch06.pdf` 第 110 页将第 1 次试验温度误印为 `120`（原书为 `125`），本解答同时给出按表列值与精确编码值的对比；
- **6.53**：`ch06.pdf` 由平方和反推 $A$ 与 $ABD$ 效应估计时仅给出正号（$1.25$ 与 $0.75$），本解答明确注明正负号不可唯一确定（$\\pm 1.25$ 与 $\\pm 0.75$）。

## 题目目录

'''
    + tab(['题号', '题目'], [[f'[6.{n}](./chapter06/exercise-6-{n}.md)', P[n][0]] for n in range(1, 54)])
    + '\n',
    encoding='utf8',
)

(ROOT / 'Exercises/data/chapter06-pages.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
(ROOT / 'Exercises/data/chapter06-results.json').write_text(json.dumps(RESULTS, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
(ROOT / 'Exercises/data/chapter06-source.json').write_text(json.dumps(SOURCE_DATA, ensure_ascii=False, indent=2) + '\n', encoding='utf8')

manifest_path = ROOT / 'Exercises/data/pages.json'
existing = json.loads(manifest_path.read_text(encoding='utf8'))
before = [v for v in existing if int(v['number'].split('.')[0]) < 6]
after = [v for v in existing if int(v['number'].split('.')[0]) > 6]
manifest_path.write_text(json.dumps(before + manifest + after, ensure_ascii=False, indent=2) + '\n', encoding='utf8')

tocpath = ROOT / 'toc.yml'
toc = tocpath.read_text(encoding='utf8')
start = toc.find('        - file: Exercises/translations_zh/chapter06.md')
next_pos = toc.find('        - file: Exercises/translations_zh/chapter07.md')
end = next_pos if next_pos >= 0 else toc.index('    - file: Chapter 01/')
if start >= 0:
    toc = toc[:start] + toc[end:]
next_pos = toc.find('        - file: Exercises/translations_zh/chapter07.md')
end = next_pos if next_pos >= 0 else toc.index('    - file: Chapter 01/')
lines = [
    '        - file: Exercises/translations_zh/chapter06.md',
    '          title: "第 6 章　$2^k$ 因子设计习题"',
    '          children:',
]
for v in manifest:
    lines.extend([f'            - file: {v["file"]}', f'              title: {json.dumps(v["number"] + " " + v["title"], ensure_ascii=False)}'])
toc_updated = toc[:end] + '\n'.join(lines) + '\n' + toc[end:]
tocpath.write_bytes(toc_updated.replace('\r\n', '\n').replace('\n', '\r\n').encode('utf8'))

last_ch5 = ROOT / 'Exercises/translations_zh/chapter05/exercise-5-52.md'
if last_ch5.is_file():
    s5 = last_ch5.read_text(encoding='utf8')
    if '[下一题 6.1]' not in s5:
        last_ch5.write_text(s5.rstrip() + ' · [下一题 6.1](../chapter06/exercise-6-1.md) →\n', encoding='utf8')

print(f'Generated {len(manifest)} Chapter 6 exercise pages, chapter index, numerical results and figures.')
