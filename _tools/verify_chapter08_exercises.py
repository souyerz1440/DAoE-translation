"""Independent verification script for Chapter 8 exercises (8.1..8.68)."""
from pathlib import Path
from urllib.parse import unquote
import json
import math
import re
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
CH8_INDEX = ROOT / 'Exercises/translations_zh/chapter08.md'
CH8_DIR = ROOT / 'Exercises/translations_zh/chapter08'
MANIFEST = json.loads((ROOT / 'Exercises/data/chapter08-pages.json').read_text(encoding='utf8'))
RESULTS = json.loads((ROOT / 'Exercises/data/chapter08-results.json').read_text(encoding='utf8'))
SOURCE = json.loads((ROOT / 'Exercises/data/chapter08-source.json').read_text(encoding='utf8'))

# 1. Check manifest and chapter index
expected_nums = [f'8.{n}' for n in range(1, 69)]
assert [item['number'] for item in MANIFEST] == expected_nums, 'Manifest numbering mismatch'
assert len({item['file'] for item in MANIFEST}) == 68

index_text = CH8_INDEX.read_text(encoding='utf8')
index_nums = [int(x) for x in re.findall(r'^\| \[8\.(\d+)\]', index_text, re.M)]
assert index_nums == list(range(1, 69)), f'Index numbers mismatch: {index_nums}'
assert '## 答案与解析' not in index_text
assert '{{' not in index_text and '\ufffd' not in index_text

# 2. Check all 68 single pages
all_pages = [CH8_INDEX]
anova_pages = 0
diag_pages = 0
real_run_order_pages = {21, 29, 42, 43}

for n in range(1, 69):
    rel = f'Exercises/translations_zh/chapter08/exercise-8-{n}.md'
    page = ROOT / rel
    assert page.is_file(), f'Missing page: {rel}'
    body = page.read_text(encoding='utf8')
    all_pages.append(page)

    assert f'(exercise-8-{n})=' in body, f'Missing anchor on 8.{n}'
    assert body.count(f'\n# 习题 8.{n}：') == 1, f'Missing title on 8.{n}'
    assert body.count('\n## 题目\n') == 1 and body.count('\n## 答案与解析\n') == 1
    assert '{{' not in body and '\ufffd' not in body
    assert '**答案来源**' in body and '[本章题目目录](../chapter08.md)' in body

    # Navigation convention: 8.1 links back to 7.27; 8.68 omits 下一题
    if n == 1:
        assert '[上一题 7.27](../chapter07/exercise-7-27.md)' in body, '8.1 missing 上一题 7.27'
        assert '[下一题 8.2]' in body, '8.1 missing 下一题 8.2'
    elif n == 68:
        assert '[上一题 8.67]' in body, '8.68 missing 上一题 8.67'
        assert '[下一题' not in body, '8.68 must not have 下一题'
    else:
        assert f'[上一题 8.{n - 1}]' in body, f'8.{n} missing 上一题'
        assert f'[下一题 8.{n + 1}]' in body, f'8.{n} missing 下一题'

    # Subquestion label matching
    q_part = body.split('\n## 题目\n', 1)[1].split('\n## 答案与解析\n', 1)[0]
    a_part = body.split('\n## 答案与解析\n', 1)[1]
    q_subs = list(dict.fromkeys(re.findall(r'\*\*（([a-k])）\*\*', q_part)))
    a_subs = re.findall(r'^### （([a-k])）', a_part, re.M)
    assert q_subs == a_subs, f'8.{n} subquestion mismatch: Q={q_subs} vs A={a_subs}'

    # Balanced math delimiters on every line
    for lineno, line in enumerate(body.splitlines(), 1):
        cnt = len(re.findall(r'(?<!\\)\$', line))
        assert cnt % 2 == 0, f'8.{n} line {lineno}: unbalanced $ ({cnt}): {line}'

    # ANOVA 5 elements check
    if '| 来源 | 自由度 | 平方和 | 均方 | $F$ | $P$ 值 |' in a_part:
        anova_pages += 1
        for req in ['模型', '假定', 'H_0', 'H_1', 'SS_Q', 'MS_E']:
            assert req in a_part, f'8.{n} missing ANOVA element: {req}'

    # Residual diagnostics run-order disclosure check
    if '-diagnostics.png' in a_part:
        diag_pages += 1
        if n in real_run_order_pages:
            assert '实际随机化运行顺序' in a_part, f'8.{n} should note real run order'
        else:
            assert '并非真实残差时序图' in a_part, f'8.{n} must disclose table-order substitution'

# 3. Verify all local markdown links and image files exist
img_count = 0
for page in all_pages:
    for url in re.findall(r'\]\(([^)]+)\)', page.read_text(encoding='utf8')):
        if '://' in url or url.startswith('#'):
            continue
        target = (page.parent / unquote(url.split('#')[0])).resolve()
        assert target.is_file(), f'Broken link in {page.name}: {url} -> {target}'
        if url.endswith('.png'):
            img_count += 1

print(f'Structure check PASS: 68 pages, {anova_pages} ANOVA pages, {diag_pages} diagnostic pages, {img_count} figure refs')

# 4. Independent numerical verification of key results & corrected errata
# 8.32(c) corrected main effects
y32 = np.array(SOURCE['8.32_y'], float)
A32 = np.array([-1, 1, -1, 1, -1, 1, -1, 1])
B32 = np.array([-1, -1, 1, 1, -1, -1, 1, 1])
C32 = np.array([-1, -1, -1, -1, 1, 1, 1, 1])
D32 = A32 * B32 * C32
for nm, col, exp in [('A', A32, -1.0), ('B', B32, -0.5), ('C', C32, -0.5), ('D', D32, 5.0)]:
    actual = y32[col > 0].mean() - y32[col < 0].mean()
    assert np.isclose(actual, exp) and np.isclose(RESULTS['8.32']['effects'][nm], exp)

# 8.34(a) curvature SS and 8.34(b) corrected prediction
assert np.isclose(RESULTS['8.34']['ss_pq_8'], 8 * 4 * (95 - 100) ** 2 / 12.0)
assert np.isclose(RESULTS['8.34']['yhat'], 100 - 2 * 0.4 + 10 * 1.0 - 4 * 0.4 * 1.0)
assert np.isclose(RESULTS['8.34']['yhat'], 107.6)

# 8.35(a) 3 replicates -> N=48, df_E=44
assert RESULTS['8.35']['total_runs'] == 48 and RESULTS['8.35']['df_error'] == 44

# 8.36(d) and 8.37(d) corrected main effects (factor-of-2 errata)
y36 = np.array(SOURCE['8.36_y'], float)
y37 = np.array(SOURCE['8.37_y'], float)
X4 = np.array([[1 if (i >> b) & 1 else -1 for b in range(4)] for i in range(16)], float)
E36 = X4[:, 0] * X4[:, 1] * X4[:, 2]
E37 = -X4[:, 0] * X4[:, 1] * X4[:, 2] * X4[:, 3]
for idx, nm in enumerate(['A', 'B', 'C', 'D']):
    assert np.isclose(RESULTS['8.36']['effects'][nm], y36[X4[:, idx] > 0].mean() - y36[X4[:, idx] < 0].mean())
    assert np.isclose(RESULTS['8.37']['effects'][nm], y37[X4[:, idx] > 0].mean() - y37[X4[:, idx] < 0].mean())
assert np.isclose(RESULTS['8.36']['effects']['E'], y36[E36 > 0].mean() - y36[E36 < 0].mean())
assert np.isclose(RESULTS['8.37']['effects']['E'], y37[E37 > 0].mean() - y37[E37 < 0].mean())
assert np.isclose(RESULTS['8.37']['effects']['E'], -43.0)

# 8.20, 8.52, 8.53, 8.54, 8.55 structural verifications
assert RESULTS['8.20']['rank'] == 11
assert RESULTS['8.52']['rank'] == 12
assert RESULTS['8.53']['es2'] == 4.0 and np.isclose(RESULTS['8.53']['max_corr'], 1 / 3)
assert RESULTS['8.54']['max_2fi_alias_AB'] < 1e-9
assert np.isclose(RESULTS['8.55']['es2'], 392.0 / 66.0) and np.isclose(RESULTS['8.55']['max_corr'], 0.6)

# 8.30 PB20 correlations and (S,G,R) projection
assert np.isclose(RESULTS['8.30']['corr_R_SG'], -0.6)
assert RESULTS['8.30']['p_S'] < 0.001 and RESULTS['8.30']['p_G'] < 0.001
assert RESULTS['8.30']['p_SG'] < 0.05 and RESULTS['8.30']['p_R'] > 0.1

# 8.40 Peanut oil (E=-ABCD) R^2 > 0.93
assert RESULTS['8.40']['r2'] > 0.93

# 8.42 Transistor gain & 8.43 Heat treating R^2 checks
assert RESULTS['8.42']['r2'] > 0.98 and RESULTS['8.43']['r2'] > 0.84

print('PASS: All 68 Chapter 8 exercises, independent numerical checks, and corrected errata verified!')
