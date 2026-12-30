"""Independent GF(2) fractional factorial algebra, OLS/ANOVA, and plotting engine for Chapter 8."""
from pathlib import Path
from itertools import combinations
import os
import math

ROOT = Path(__file__).resolve().parents[2]
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '_out/exercises/matplotlib'))

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.font_manager import FontProperties

IMG = ROOT / 'Exercises/images'
IMG.mkdir(parents=True, exist_ok=True)

font_manager.fontManager.addfont(str(ROOT / 'LXGWWenKai-Regular.ttf'))
FONT = FontProperties(fname=str(ROOT / 'LXGWWenKai-Regular.ttf'))
plt.rcParams.update({
    'font.family': FONT.get_name(),
    'axes.unicode_minus': False,
    'font.size': 10,
})

RESULTS = {}

LETTERS_DEFAULT = list('ABCDEFGHJKLMNPQRST')  # Note: some problems skip I (e.g. 8.41 uses A..H,J), others use A..S (8.30 uses I!)


def f(x):
    if x is None:
        return '—'
    v = float(x)
    if abs(v) < 1e-12:
        v = 0.0
    if 0 < abs(v) < 1e-4:
        return f'{v:.4e}'
    return f'{v:.6g}'


def tab(head, rows):
    return '\n'.join(
        ['| ' + ' | '.join(map(str, head)) + ' |', '| ' + ' | '.join(['---'] * len(head)) + ' |']
        + ['| ' + ' | '.join(map(str, r)) + ' |' for r in rows]
    )


def part(letter, title, text):
    return f'### （{letter}）{title}\n\n{text}'


def anova_table(rows):
    formatted = []
    for r in rows:
        formatted.append([r[0], int(r[1])] + ['—' if v is None else f(v) for v in r[2:]])
    return tab(['来源', '自由度', '平方和', '均方', '$F$', '$P$ 值'], formatted)


# ---------------------------------------------------------------------------
# GF(2) Fractional Factorial Algebra Engine
# ---------------------------------------------------------------------------
def parse_word(s):
    """Parse signed word like '-ABCD' or 'ABD' into (sign, frozenset_of_letters)."""
    s = s.strip()
    sign = 1
    if s.startswith('-'):
        sign = -1
        s = s[1:].strip()
    elif s.startswith('+'):
        s = s[1:].strip()
    if s == 'I' or s == '':
        return (sign, frozenset())
    return (sign, frozenset(s))


def format_word(sign, letters, order_map=None, show_plus=False):
    if not letters:
        w = 'I'
    else:
        if order_map:
            w = ''.join(sorted(letters, key=lambda c: order_map.get(c, 999)))
        else:
            w = ''.join(sorted(letters))
    if sign < 0:
        return '-' + w
    return ('+' + w) if show_plus else w


def mul_words(w1, w2):
    """Multiply two signed words modulo 2."""
    return (w1[0] * w2[0], w1[1] ^ w2[1])


def defining_relation(generators, factor_names=None):
    """Given list of generator words (e.g. ['ABD', '-ACE']), return complete defining relation (excluding I)."""
    gens = [parse_word(g) for g in generators]
    order_map = {c: i for i, c in enumerate(factor_names)} if factor_names else None
    words = [(1, frozenset())]
    for g in gens:
        words = words + [mul_words(w, g) for w in words]
    non_trivial = words[1:]
    # Sort by length then alphabetically
    non_trivial.sort(key=lambda w: (len(w[1]), format_word(1, w[1], order_map)))
    return non_trivial


def design_resolution(def_rel):
    if not def_rel:
        return None
    return min(len(w[1]) for w in def_rel)


def roman_res(r):
    return {3: 'III', 4: 'IV', 5: 'V', 6: 'VI', 7: 'VII', 8: 'VIII'}.get(r, str(r))


def word_length_pattern(def_rel, max_len=None):
    if not def_rel:
        return {}
    if max_len is None:
        max_len = max(len(w[1]) for w in def_rel)
    return {L: sum(1 for _, s in def_rel if len(s) == L) for L in range(3, max_len + 1)}


def format_defining_relation(def_rel, factor_names=None):
    order_map = {c: i for i, c in enumerate(factor_names)} if factor_names else None
    parts = [format_word(sgn, let, order_map) for sgn, let in def_rel]
    return 'I = ' + ' = '.join(parts)


def alias_chains(factor_names, generators, max_display_order=2):
    """Return list of alias chains [(rep_str, chain_str, full_list)] for a regular 2^{k-p} design."""
    order_map = {c: i for i, c in enumerate(factor_names)}
    def_rel = defining_relation(generators, factor_names)
    all_def = [(1, frozenset())] + def_rel
    seen = {w for _, w in all_def}
    chains = []
    # Iterate over all possible effects ordered by length then lex
    for r in range(1, len(factor_names) + 1):
        for comb in combinations(factor_names, r):
            fs = frozenset(comb)
            if fs in seen:
                continue
            members = []
            for sgn, dw in all_def:
                ns, nf = mul_words((1, fs), (sgn, dw))
                seen.add(nf)
                members.append((ns, nf))
            members.sort(key=lambda x: (len(x[1]), format_word(1, x[1], order_map)))
            # Normalize sign so first member is positive
            lead_sign = members[0][0]
            members = [(s * lead_sign, w) for s, w in members]
            rep = format_word(1, members[0][1], order_map)
            disp = [m for m in members if len(m[1]) <= max_display_order]
            if not disp:
                disp = [members[0]]
            chain_parts = []
            for idx, (s, w) in enumerate(disp):
                wstr = format_word(1, w, order_map)
                if idx == 0:
                    chain_parts.append(wstr)
                else:
                    chain_parts.append(f'+ {wstr}' if s > 0 else f'- {wstr}')
            chains.append((rep, ' '.join(chain_parts), members))
    return chains


def build_standard_2k(k):
    """Return (2^k, k) array of -1/+1 in Yates standard order (A varies fastest)."""
    n = 1 << k
    X = np.zeros((n, k), dtype=int)
    for row in range(n):
        for col in range(k):
            X[row, col] = 1 if (row >> col) & 1 else -1
    return X


def build_regular_design(basic_names, extra_defs):
    """Build regular 2^{k-p} design matrix in standard order of basic_names.
    extra_defs: list of (name, signed_expr), e.g. [('D', 'ABC'), ('E', '-AC')].
    Returns (all_names, X) where X has shape (2^m, k) of -1/+1.
    """
    m = len(basic_names)
    X_base = build_standard_2k(m)
    cols = {name: X_base[:, i] for i, name in enumerate(basic_names)}
    all_names = list(basic_names)
    for name, expr in extra_defs:
        sgn, lets = parse_word(expr)
        col = np.full(1 << m, sgn, dtype=int)
        for ch in lets:
            col = col * cols[ch]
        cols[name] = col
        all_names.append(name)
    X = np.column_stack([cols[nm] for nm in all_names])
    return all_names, X


def tc_label(row, factor_names):
    """Return Yates treatment combination label like '(1)', 'ad', 'abcde'."""
    s = ''.join(nm.lower() for val, nm in zip(row, factor_names) if val > 0)
    return s if s else '(1)'


def term_column(X, factor_names, term):
    """Compute +/-1 column for an effect string like 'AB', 'ACD', or 'Intercept'."""
    if term in ('Intercept', '1') or (term == 'I' and 'I' not in factor_names):
        return np.ones(X.shape[0], dtype=float)
    idx = {nm: i for i, nm in enumerate(factor_names)}
    col = np.ones(X.shape[0], dtype=float)
    for ch in term:
        col = col * X[:, idx[ch]]
    return col


def compute_alias_matrix(X_model, X_extra, tol=1e-9):
    """Compute exact alias matrix A = (X1^T X1)^{-1} X1^T X2."""
    XtX_inv = np.linalg.pinv(X_model.T @ X_model)
    A = XtX_inv @ (X_model.T @ X_extra)
    A[np.abs(A) < tol] = 0.0
    return A


def format_partial_aliases(model_names, extra_names, A, tol=1e-6):
    """Format alias equations [term] = term + sum(a_ij * extra_j)."""
    lines = []
    for i, mname in enumerate(model_names):
        rhs = [mname]
        for j, ename in enumerate(extra_names):
            coef = A[i, j]
            if abs(coef) > tol:
                sign_str = '+' if coef > 0 else '-'
                ac = abs(coef)
                if abs(ac - 1.0) < 1e-6:
                    rhs.append(f'{sign_str} {ename}')
                else:
                    rhs.append(f'{sign_str} {ac:.4g}\\,{ename}')
        lines.append((mname, ' '.join(rhs)))
    return lines


# ---------------------------------------------------------------------------
# Factorial Effect & Lenth Method & OLS/ANOVA Engine
# ---------------------------------------------------------------------------
def lenth_stats(effects):
    """Compute Lenth's s0, PSE, ME, and SME for an unreplicated 2^{k-p} design."""
    e = np.abs(np.asarray(effects, dtype=float))
    m = len(e)
    s0 = 1.5 * float(np.median(e))
    kept = e[e < 2.5 * s0]
    pse = 1.5 * float(np.median(kept)) if len(kept) > 0 else s0
    df = m / 3.0
    me = float(stats.t.ppf(0.975, df)) * pse
    gamma = (1.0 + 0.95 ** (1.0 / m)) / 2.0
    sme = float(stats.t.ppf(gamma, df)) * pse
    return dict(s0=s0, pse=pse, me=me, sme=sme, df=df)


def orthogonal_effects(X, factor_names, y, terms):
    """Compute factorial effects, SS, and % contribution for orthogonal +/-1 columns."""
    y = np.asarray(y, dtype=float)
    N = len(y)
    sst = float(np.sum((y - y.mean()) ** 2))
    out = []
    for t in terms:
        col = term_column(X, factor_names, t)
        # Effect = mean(+) - mean(-) = 2 * (col @ y) / N for balanced +/-1 column
        eff = float(np.mean(y[col > 0]) - np.mean(y[col < 0]))
        ss = float((col @ y) ** 2 / N)
        pct = 100.0 * ss / sst if sst > 0 else 0.0
        out.append(dict(term=t, effect=eff, ss=ss, pct=pct))
    return out, sst


def fit_factorial_ols(X, factor_names, y, model_terms, block_col=None, center_mask=None):
    """Fit OLS regression on coded +/-1 factorial terms (+ optional block column + optional center points).
    Returns dict with coef, se, t_stat, p_val, anova_rows, yh, e, r2, r2_adj, mse, dfe, sw, etc.
    """
    y = np.asarray(y, dtype=float)
    N = len(y)
    cols = [np.ones(N, dtype=float)]
    col_names = ['截距']
    if block_col is not None:
        cols.append(np.asarray(block_col, dtype=float))
        col_names.append('区组')
    for t in model_terms:
        cols.append(term_column(X, factor_names, t))
        col_names.append(t)
    if center_mask is not None:
        # Pure quadratic curvature indicator (1 for center, 0 for factorial)
        cols.append(np.asarray(center_mask, dtype=float))
        col_names.append('弯曲（中心点）')

    M = np.column_stack(cols)
    p = M.shape[1]
    beta, _, _, _ = np.linalg.lstsq(M, y, rcond=None)
    yh = M @ beta
    e = y - yh
    sse = float(np.sum(e ** 2))
    dfe = N - p
    mse = sse / dfe if dfe > 0 else np.nan
    sst = float(np.sum((y - y.mean()) ** 2))
    ssm = sst - sse
    dfm = p - 1
    r2 = ssm / sst if sst > 0 else 1.0
    r2_adj = 1.0 - (sse / dfe) / (sst / (N - 1)) if dfe > 0 and sst > 0 else np.nan

    XtX_inv = np.linalg.pinv(M.T @ M)
    se = np.sqrt(np.maximum(np.diag(XtX_inv) * mse, 0.0)) if dfe > 0 else np.full(p, np.nan)
    t_vals = np.where(se > 0, beta / se, np.nan)
    p_vals = np.where(np.isfinite(t_vals) & (dfe > 0), 2.0 * stats.t.sf(np.abs(t_vals), dfe), np.nan)

    # Type III SS for each non-intercept term: ss_j = (beta_j^2) / (XtX_inv[j,j])
    anova_rows = []
    if dfm > 0 and dfe > 0:
        msm = ssm / dfm
        fm = msm / mse
        pm = float(stats.f.sf(fm, dfm, dfe))
        anova_rows.append(['模型（Model）', dfm, ssm, msm, fm, pm])
    for j in range(1, p):
        ss_j = float((beta[j] ** 2) / XtX_inv[j, j]) if XtX_inv[j, j] > 0 else 0.0
        ms_j = ss_j
        if dfe > 0 and mse > 0:
            fj = ms_j / mse
            pj = float(stats.f.sf(fj, 1, dfe))
        else:
            fj, pj = None, None
        anova_rows.append([col_names[j], 1, ss_j, ms_j, fj, pj])
    anova_rows.append(['残差（误差）', dfe, sse, mse if dfe > 0 else None, None, None])
    anova_rows.append(['总计', N - 1, sst, None, None, None])

    sw = stats.shapiro(e) if len(e) >= 3 and np.std(e) > 1e-12 else None
    return dict(
        names=col_names, beta=beta, se=se, t=t_vals, p=p_vals,
        yh=yh, e=e, sse=sse, dfe=dfe, mse=mse, sst=sst, ssm=ssm, dfm=dfm,
        r2=r2, r2_adj=r2_adj, rows=anova_rows, sw=sw,
    )


def format_coded_eq(fit, response_name=r'\hat y'):
    """Format coded regression equation from fit_factorial_ols."""
    terms = [f'{f(fit["beta"][0])}']
    for name, b in zip(fit['names'][1:], fit['beta'][1:]):
        if name in ('区组', '弯曲（中心点）'):
            continue
        sgn = ' + ' if b >= 0 else ' - '
        var_str = ''.join(f'x_{{{ch}}}' for ch in name) if len(name) <= 3 else name
        terms.append(f'{sgn}{f(abs(b))}\\,{var_str}')
    return f'$${response_name} = ' + ''.join(terms) + '$$'


# Standard 5-element ANOVA prose block for 2^{k-p} designs
MODEL_2KP = r'''**模型、假定、假设与检验统计量**：设所选显著主效应与交互作用（按层次性原则补齐必要主效应）组成编码回归模型

$$y = \beta_0 + \sum_{j\in \mathcal{M}} \beta_j x_j + \sum_{(i,j)\in \mathcal{I}} \beta_{ij} x_i x_j + \cdots + \epsilon,$$

其中编码变量 $x_j\in\{-1,+1\}$，各回归系数 $\beta_Q$ 等于对应因子效应 $\ell_Q$ 的一半（$\beta_Q=\ell_Q/2$）。假定试验按完全随机化顺序实施，随机误差 $\epsilon\overset{\mathrm{iid}}{\sim}N(0,\sigma^2)$ 相互独立、服从正态分布且方差齐同；未被纳入模型的高阶交互作用（或重复观测的组内差异）用于估计误差方差 $\sigma^2$。

对模型中的每一项效应 $Q$，检验原假设 $H_0^{(Q)}:\beta_Q=0$（即效应 $\ell_Q=0$）对备择假设 $H_1^{(Q)}:\beta_Q\ne 0$；对整体模型检验 $H_0:\text{全部模型系数为零}$ 对 $H_1:\text{至少一个系数非零}$。在正交 $2^{k-p}$ 设计（$N$ 次总运行）中，任一单自由度效应 $Q$ 的平方和与检验统计量为

$$SS_Q = \frac{(\text{Contrast}_Q)^2}{N} = \frac{N}{4}\,\hat\ell_Q^2,\qquad MS_Q = SS_Q,\qquad MS_E = \frac{SS_E}{df_E},\qquad F_Q = \frac{MS_Q}{MS_E}\overset{H_0}{\sim}F_{1,df_E}$$

（非正交或含区组/折叠增广设计中各项采用 Type III 偏平方和）。除另有说明外，显著性水平取 $\alpha=0.05$。'''


def desc_2kp(fit, design_desc='', response='响应值'):
    """Build a concrete, data-substituted 5-element ANOVA narrative from fit_factorial_ols output."""
    N = int(fit['dfm'] + fit['dfe'] + 1)
    dfe = int(fit['dfe']); dfm = int(fit['dfm'])
    sse = float(fit['sse']); mse = float(fit['mse']); sst = float(fit['sst']); ssm = float(fit['ssm'])
    terms = [nm for nm in fit['names'][1:]]
    fac_terms = [nm for nm in terms if nm not in ('区组', '弯曲（中心点）')]
    has_blk = '区组' in terms
    has_curv = '弯曲（中心点）' in terms

    # Build concrete model equation
    eq_parts = []
    if has_blk:
        eq_parts.append(r'\delta_{\text{区组}} x_{\text{区组}}')
    for t in fac_terms[:8]:
        vstr = ''.join(f'x_{{{ch}}}' for ch in t) if len(t) <= 3 else f'x_{{{t}}}'
        eq_parts.append(f'\\beta_{{{t}}} {vstr}')
    if len(fac_terms) > 8:
        eq_parts.append(r'\cdots')
    if has_curv:
        eq_parts.append(r'\beta_{\text{弯曲}} I_{\text{中心}}')
    eq_str = ' + '.join(eq_parts) if eq_parts else r'\sum \beta_Q x_Q'

    d_hdr = f'（{design_desc}，$N={N}$）' if design_desc else f'（$N={N}$）'
    hdr = (
        f'**模型与模型假定**{d_hdr}：针对{response}，拟合包含 {", ".join(terms)} 的编码回归模型：\n\n'
        f'$$y = \\beta_0 + {eq_str} + \\epsilon,\\qquad \\epsilon\\overset{{\\mathrm{{iid}}}}{{\\sim}}N(0,\\sigma^2),$$\n\n'
        f'其中编码变量 $x_j\\in\\{{-1,+1\\}}$，假定试验随机化实施，误差独立、正态且方差齐同，未入选高阶交互作用（或重复纯误差）合并估计误差方差 $\\sigma^2$（$df_E={dfe}$）。'
    )
    hyp = (
        f'**原假设与备择假设**（$\\alpha=0.05$）：对模型中各项 $Q\\in\\{{{", ".join(fac_terms)}\\}}$，'
        f'检验 $H_0^{{(Q)}}:\\beta_Q=0$ 对 $H_1^{{(Q)}}:\\beta_Q\\ne 0$；'
        f'对整体模型检验 $H_0$：全部模型系数为零，对 $H_1$：至少一个系数非零。'
    )
    # Extract term rows from fit['rows']
    term_rows = [r for r in fit['rows'] if r[0] not in ('模型（Model）', '残差（误差）', '总计') and r[4] is not None]
    top_rows = sorted(term_rows, key=lambda r: r[2], reverse=True)[:3]
    ss_ex = '，'.join(f'$SS_{{{r[0]}}}={f(r[2])}$' for r in top_rows)
    f_ex = '，'.join(f'$F_{{{r[0]}}}=\\frac{{{f(r[3])}}}{{{f(mse)}}}={f(r[4])}$' for r in top_rows)
    msm = ssm / dfm if dfm > 0 else 0.0
    f_mod = msm / mse if (dfe > 0 and mse > 0) else 0.0
    calc = (
        f'**平方和与检验统计量（代入本题数据计算）**：总平方和 $SS_T={f(sst)}$，模型平方和 $SS_{{\\text{{模型}}}}={f(ssm)}$（$df={dfm}$，$MS_{{\\text{{模型}}}}={f(msm)}$），'
        f'各单自由度效应平方和 $SS_Q$ 如 {ss_ex}，\n\n'
        f'$$SS_E=SS_T-SS_{{\\text{{模型}}}}={f(sst)}-{f(ssm)}={f(sse)},\\qquad MS_E=\\frac{{{f(sse)}}}{{{dfe}}}={f(mse)},$$\n\n'
        f'整体检验 $F_{{\\text{{模型}}}}=\\frac{{{f(msm)}}}{{{f(mse)}}}={f(f_mod)}\\sim F_{{{dfm},{dfe}}}$；'
        f'各单项检验统计量 $F_Q=MS_Q/MS_E\\sim F_{{1,{dfe}}}$，如 {f_ex}（完整 ANOVA 表见下）。'
    )
    return hdr + '\n\n' + hyp + '\n\n' + calc


# ---------------------------------------------------------------------------
# Plotting Engine
# ---------------------------------------------------------------------------
def plot_effect_prob(ex_label, names, effects, half=True, highlight=None, suffix='', title=None):
    """Plot Normal or Half-Normal probability plot of factorial effects."""
    effects = np.asarray(effects, dtype=float)
    n = len(effects)
    highlight = set(highlight or [])
    fn = f'ch8-{ex_label}{suffix}-{"halfnormal" if half else "normal"}-effects.png'
    fig, ax = plt.subplots(figsize=(6.8, 4.4), layout='constrained')

    if half:
        vals = np.abs(effects)
        order = np.argsort(vals)
        sv = vals[order]
        sn = [names[i] for i in order]
        # Half-normal quantiles: Phi^{-1}(0.5 + 0.5*(i-0.5)/n)
        probs = (np.arange(1, n + 1) - 0.5) / n
        z = stats.norm.ppf(0.5 + 0.5 * probs)
        xlabel = '|效应估计值|'
        ylabel = '半正态理论分位数'
        default_title = f'习题 8.{ex_label}：效应半正态概率图'
    else:
        order = np.argsort(effects)
        sv = effects[order]
        sn = [names[i] for i in order]
        probs = (np.arange(1, n + 1) - 0.5) / n
        z = stats.norm.ppf(probs)
        xlabel = '效应估计值'
        ylabel = '标准正态理论分位数'
        default_title = f'习题 8.{ex_label}：效应正态概率图'

    # Reference line through lower/middle points
    if half:
        k_fit = max(3, int(round(0.6 * n)))
        slope = float(np.dot(sv[:k_fit], z[:k_fit]) / max(np.dot(sv[:k_fit], sv[:k_fit]), 1e-12))
        xline = np.linspace(0, sv.max() * 1.05, 50)
        ax.plot(xline, slope * xline, '--', color='#888888', lw=1.0, label='噪声参考线')
    else:
        q25, q75 = int(0.25 * n), min(n - 1, int(0.75 * n))
        if sv[q75] > sv[q25]:
            sl = (z[q75] - z[q25]) / (sv[q75] - sv[q25])
            ic = z[q25] - sl * sv[q25]
            xline = np.linspace(sv.min(), sv.max(), 50)
            ax.plot(xline, sl * xline + ic, '--', color='#888888', lw=1.0, label='参考直线')

    is_hi = np.array([nm in highlight for nm in sn])
    if np.any(~is_hi):
        ax.scatter(sv[~is_hi], z[~is_hi], s=32, color='#2b6cb0', alpha=0.85, label='非显著/噪声效应')
    if np.any(is_hi):
        ax.scatter(sv[is_hi], z[is_hi], s=48, color='#c53030', marker='D', zorder=4, label='识别显著效应')

    # Label highlighted points (or top 5 if none specified)
    to_label = [i for i, nm in enumerate(sn) if nm in highlight]
    if not to_label:
        to_label = list(range(max(0, n - 4), n))
    for k_idx, i in enumerate(to_label):
        dx = -6 if sv[i] > 0.75 * sv.max() else 6
        ha = 'right' if dx < 0 else 'left'
        dy = 4 if (k_idx % 2 == 0) else -10
        ax.annotate(sn[i], (sv[i], z[i]), xytext=(dx, dy), textcoords='offset points',
                    fontsize=9, color='#9b2c2c' if sn[i] in highlight else '#222222', ha=ha)

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title or default_title)
    ax.legend(loc='lower right', fontsize=8.5)
    ax.grid(alpha=0.2)
    fig.savefig(IMG / fn, dpi=150)
    plt.close(fig)
    return f'![{title or default_title}](../../images/{fn})'


def plot_diagnostics(ex_label, yh, e, run_order=None, suffix='', title_prefix=None):
    """Generate required 3-panel diagnostic plots (Normal Q-Q, sequence/run-order, res vs fitted)."""
    yh_flat = np.asarray(yh, dtype=float).ravel()
    e_flat = np.asarray(e, dtype=float).ravel()
    fn = f'ch8-{ex_label}{suffix}-diagnostics.png'
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9), layout='constrained')

    stats.probplot(e_flat, plot=axes[0])
    axes[0].set_title('残差正态 Q–Q 图')
    axes[0].set_xlabel('理论正态分位数')
    axes[0].set_ylabel('有序残差')

    if run_order is not None:
        ro = np.asarray(run_order, dtype=int).ravel()
        ord_idx = np.argsort(ro)
        axes[1].plot(ro[ord_idx], e_flat[ord_idx], 'o-', ms=4, lw=0.9, color='#2b6cb0')
        axes[1].axhline(0, color='#a33c27', lw=0.9)
        axes[1].set_title('残差时序图（按真实运行顺序）')
        axes[1].set_xlabel('实际运行序号（Run Order）')
        axes[1].set_ylabel('残差')
        seq_note = '中图为按题干给出的实际随机化运行顺序（Run Order）绘制的真实残差时序图，用于检验误差随时间是否存在漂移或自相关；'
    else:
        axes[1].plot(np.arange(1, len(e_flat) + 1), e_flat, 'o-', ms=4, lw=0.9, color='#2b6cb0')
        axes[1].axhline(0, color='#a33c27', lw=0.9)
        axes[1].set_title('残差记录顺序图（非真实时序）')
        axes[1].set_xlabel('数据表记录序号')
        axes[1].set_ylabel('残差')
        seq_note = '中图为按数据表记录顺序绘制的残差顺序图（**原题未提供实际随机化运行时间次序，本图以数据表记录顺序替代绘制，并非真实残差时序图，不能据此验证时间独立性**，获得真实运行日志后应重画）；'

    axes[2].scatter(yh_flat, e_flat, s=26, alpha=0.85, color='#2b6cb0')
    axes[2].axhline(0, color='#a33c27', lw=0.9)
    axes[2].set_title('残差 vs 拟合值图')
    axes[2].set_xlabel('拟合值')
    axes[2].set_ylabel('残差')
    for ax in axes:
        ax.grid(alpha=0.18)
    fig.savefig(IMG / fn, dpi=150)
    plt.close(fig)

    sw = stats.shapiro(e_flat) if len(e_flat) >= 3 and np.std(e_flat) > 1e-12 else None
    sw_text = (
        f'残差 Shapiro–Wilk 统计量 $W={f(sw.statistic)}$，$P={f(sw.pvalue)}$（拟合残差受线性约束，仅作正态性辅助参考）。'
        if sw is not None else ''
    )
    cap = title_prefix or f'习题 8.{ex_label}：残差正态 Q–Q 图、{"残差时序图" if run_order is not None else "残差记录顺序图"}与残差 vs 拟合值图'
    return (
        f'![{cap}](../../images/{fn})\n\n'
        r'**残差定义与三项诊断**：残差定义为 $e=y-\hat y$。左图为残差正态 Q–Q 图，用于检查正态性假定与极端异常值；'
        + seq_note
        + '右图为残差 vs 拟合值图，用于检查误差方差齐性与漏项弯曲。\n\n'
        + sw_text
    )


def plot_interaction_2level(ex_label, x_code, tr_code, y, x_name, tr_name, y_name,
                            x_labels=('低 (-1)', '高 (+1)'), tr_labels=('低 (-1)', '高 (+1)'),
                            suffix='', title=None):
    """Plot 2-level interaction plot."""
    x_code = np.asarray(x_code, dtype=float)
    tr_code = np.asarray(tr_code, dtype=float)
    y = np.asarray(y, dtype=float)
    fn = f'ch8-{ex_label}{suffix}-interaction.png'
    fig, ax = plt.subplots(figsize=(6.2, 4.0), layout='constrained')
    markers = ['o', 's']
    colors = ['#2b6cb0', '#c53030']
    for idx, tv in enumerate([-1, 1]):
        means = [float(np.mean(y[(x_code == xv) & (tr_code == tv)])) for xv in [-1, 1]]
        ax.plot([0, 1], means, marker=markers[idx], color=colors[idx], lw=1.8, ms=6,
                label=f'{tr_name} = {tr_labels[idx]}')
    ax.set_xticks([0, 1])
    ax.set_xticklabels(x_labels)
    ax.set_xlabel(x_name)
    ax.set_ylabel(f'平均{y_name}')
    ax.set_title(title or f'习题 8.{ex_label}：{x_name} × {tr_name} 交互作用图')
    ax.legend()
    ax.grid(alpha=0.2)
    fig.savefig(IMG / fn, dpi=150)
    plt.close(fig)
    return f'![{title or f"习题 8.{ex_label}：{x_name} × {tr_name} 交互作用图"}](../../images/{fn})'
