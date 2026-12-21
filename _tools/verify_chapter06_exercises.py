"""Independent verification for ninth-edition Chapter 6 exercises."""
from pathlib import Path
from urllib.parse import unquote
import json
import re
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
CH6_DIR = ROOT / 'Exercises/translations_zh/chapter06'
CH6_INDEX = ROOT / 'Exercises/translations_zh/chapter06.md'

manifest = json.loads((ROOT / 'Exercises/data/chapter06-pages.json').read_text(encoding='utf8'))
results = json.loads((ROOT / 'Exercises/data/chapter06-results.json').read_text(encoding='utf8'))
source = json.loads((ROOT / 'Exercises/data/chapter06-source.json').read_text(encoding='utf8'))

# 1. Coverage & index checks
expected_numbers = [f'6.{n}' for n in range(1, 54)]
assert [item['number'] for item in manifest] == expected_numbers, 'Manifest numbering mismatch'
assert len({item['file'] for item in manifest}) == 53, 'Duplicate manifest files'

idx_text = CH6_INDEX.read_text(encoding='utf8')
idx_nums = [int(x) for x in re.findall(r'^\| \[6\.(\d+)\]', idx_text, re.M)]
assert idx_nums == list(range(1, 54)), f'Chapter index numbers mismatch: {idx_nums}'
assert '## 答案与解析' not in idx_text
assert '{{' not in idx_text and '\ufffd' not in idx_text

# 2. Per-page structural, link, math, subquestion, and navigation checks
all_pages = [CH6_INDEX]
for n in range(1, 54):
    rel = f'Exercises/translations_zh/chapter06/exercise-6-{n}.md'
    page = ROOT / rel
    assert page.is_file(), f'Missing page: {rel}'
    body = page.read_text(encoding='utf8')
    assert f'(exercise-6-{n})=' in body, f'Missing anchor on 6.{n}'
    assert body.count(f'\n# 习题 6.{n}：') == 1, f'Heading mismatch on 6.{n}'
    assert body.count('\n## 题目\n') == 1 and body.count('\n## 答案与解析\n') == 1
    assert ':::{admonition}' not in body and '{{' not in body and '\ufffd' not in body
    assert not re.search(r'[\x00-\x09\x0b\x0c\x0e-\x1f]', body), f'Control char on 6.{n}'
    assert '**答案来源**' in body and '[本章题目目录](../chapter06.md)' in body

    # Navigation links
    if n == 1:
        assert '[上一题 5.52](../chapter05/exercise-5-52.md)' in body
    else:
        assert f'[上一题 6.{n - 1}](./exercise-6-{n - 1}.md)' in body
    if n < 53:
        assert f'[下一题 6.{n + 1}](./exercise-6-{n + 1}.md)' in body
    else:
        assert '[下一题 7.1](../chapter07/exercise-7-1.md)' in body

    # Subquestion matching
    question = body.split('\n## 题目\n', 1)[1].split('\n## 答案与解析\n', 1)[0]
    answer = body.split('\n## 答案与解析\n', 1)[1]
    q_parts = list(dict.fromkeys(re.findall(r'\*\*（([a-k])）\*\*', question)))
    a_parts = re.findall(r'^### （([a-k])）', answer, re.M)
    assert q_parts == a_parts, f'Subquestion mismatch on 6.{n}: q={q_parts} vs a={a_parts}'

    # Balanced $ delimiters on each line
    for lineno, line in enumerate(body.splitlines(), 1):
        assert len(re.findall(r'(?<!\\)\$', line)) % 2 == 0, f'Unbalanced $ on 6.{n} line {lineno}: {line}'

    all_pages.append(page)

# 3. Link & image existence check
img_count = 0
for page in all_pages:
    text = page.read_text(encoding='utf8')
    for url in re.findall(r'\]\(([^)]+)\)', text):
        if '://' in url or url.startswith('#'):
            continue
        target = (page.parent / unquote(url.split('#')[0])).resolve()
        assert target.is_file(), f'Broken link in {page.name}: {url} -> {target}'
        if target.suffix.lower() == '.png':
            img_count += 1

# 4. ANOVA 5-element check on ANOVA exercises
anova_exercises = [5, 9, 10, 11, 12, 13, 14, 20, 21, 22, 23, 24, 25, 26, 28, 29, 31, 32, 33, 34, 35, 36, 37, 38, 42]
for n in anova_exercises:
    ans = (CH6_DIR / f'exercise-6-{n}.md').read_text(encoding='utf8').split('\n## 答案与解析\n', 1)[1]
    for req in ['模型', '假设', 'H_0', 'H_1', 'SS_', 'MS_', '| 变异来源 |', '自由度']:
        assert req in ans, f'Missing ANOVA element {req} in 6.{n}'

# 5. Residual run-order note check on diagnostic exercises
diag_with_order = [26, 29]
diag_no_order = [5, 9, 10, 11, 12, 13, 14, 20, 21, 22, 24, 32, 33, 35, 36, 38, 42]
for n in diag_with_order:
    ans = (CH6_DIR / f'exercise-6-{n}.md').read_text(encoding='utf8')
    assert '真实随机化运行次序' in ans and '严格按真实运行顺序绘制' in ans, f'Missing true run-order note on 6.{n}'
for n in diag_no_order:
    ans = (CH6_DIR / f'exercise-6-{n}.md').read_text(encoding='utf8')
    assert '题干未给出真实随机化运行次序' in ans, f'Missing surrogate run-order note on 6.{n}'

# 6. Independent numerical recomputation checks
# 6.5: 2^3, n=3
y5 = np.array(source['6.5'], float)
mse5 = float(np.sum((y5 - y5.mean(axis=1, keepdims=True)) ** 2) / 16.0)
assert np.isclose(mse5, 30.1666666667)
assert np.isclose(results['6.5_full']['mse'], mse5)
assert np.isclose(results['6.5_full']['effects']['B'], 11.3333333333)
assert np.isclose(results['6.5_full']['effects']['AC'], -8.8333333333)
assert np.isclose(results['6.7']['se_eff'], np.sqrt(4.0 * mse5 / 24.0))
assert '2.2423' in (CH6_DIR / 'exercise-6-8.md').read_text(encoding='utf8')

# 6.10: curvature
y10_f = np.array(source['6.10']['factorial'], float)
y10_c = np.array(source['6.10']['center'], float)
ss_curv10 = 8 * 4 * (y10_f.mean() - y10_c.mean()) ** 2 / 12.0
assert np.isclose(ss_curv10, results['6.10_full']['ss_curv'])

# 6.20: 2^3, n=2
assert np.isclose(results['6.20_full']['ss_map']['A'], 36.0)
assert np.isclose(results['6.20_full']['ss_map']['B'], 20.25)
assert np.isclose(results['6.20_full']['ss_map']['C'], 12.25)
assert np.isclose(results['6.20_full']['ss_map']['AB'], 2.25)

# 6.24 & 6.25: 2^5 + 4 center points
y24 = np.array(source['6.24'], float)
c25 = np.array(source['6.25']['center'], float)
ss_curv25 = 32 * 4 * (y24.mean() - c25.mean()) ** 2 / 36.0
assert np.isclose(ss_curv25, results['6.25']['ss_curv'])
assert np.isclose(results['6.24_full']['effects']['B'], 33.9375)
assert np.isclose(results['6.24_full']['effects']['AB'], 7.9375)

# 6.31: Example 6.2 + 5 center points
yex = np.array(source['6.31']['factorial'], float)
c31 = np.array(source['6.31']['center'], float)
ss_curv31 = 16 * 5 * (yex.mean() - c31.mean()) ** 2 / 21.0
assert np.isclose(ss_curv31, results['6.31']['ss_curv'])

# 6.32: 1/y transformation improvement
assert results['6.32_inv_red']['mse'] < 50.0 and results['6.32_raw_red']['ss_model'] / results['6.32_raw_red']['ss_total'] < 0.98

# 6.33 & 6.34: ln(y) eliminates AB, curvature significant
assert abs(results['6.33_ln_full']['effects']['AB']) < 0.1
assert results['6.34_ln']['ss_curv'] / results['6.34_ln']['mse'] > 100.0

# 6.37: 6 center points curvature
y36 = np.array(source['6.37']['factorial'], float)
c37 = np.array(source['6.37']['center'], float)
ss_curv37 = 16 * 6 * (y36.mean() - c37.mean()) ** 2 / 22.0
assert np.isclose(ss_curv37, results['6.37']['ss_curv'])

# 6.40: sample size n=14
assert results['6.40']['required_n'] == 14
assert results['6.40']['len_13'] > 1.5 and results['6.40']['len_14'] <= 1.5

# 6.41: point predictions
assert np.isclose(results['6.41']['a'], 30.88)
assert np.isclose(results['6.41']['b'], 54.60)
assert np.isclose(results['6.41']['c'], 1.56)
assert np.isclose(results['6.41']['d'], 9.40)

# 6.43: original vs revised OLS
assert np.isclose(results['6.43']['orig_coef'][0], 51.0)
assert np.isclose(results['6.43']['orig_mse'], 89.625 / 8.0)

# 6.52: relative variances, VIFs, power
assert results['6.52']['ways'] == 28
assert np.isclose(results['6.52']['vifs'][0], 15.0 / 14.0)
assert np.isclose(results['6.52']['vifs'][3], 21.0 / 20.0)
assert np.isclose(results['6.52']['pwr_main'], 0.5464, atol=1e-3)

# 6.53: SST = 191.75
assert np.isclose(results['6.53']['sst'], 191.75)

print(f'PASS: Chapter 6 verified — 53 pages, {img_count} image references, {len(anova_exercises)} ANOVA checks, {len(diag_with_order) + len(diag_no_order)} residual-order checks, and all independent numerical benchmarks.')
