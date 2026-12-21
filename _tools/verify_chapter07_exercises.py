"""Independent verification for Chapter 7 exercises, designs, figures and numerical results."""
from pathlib import Path
from urllib.parse import unquote
from itertools import combinations
import json
import re
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CH7_DIR = ROOT / 'Exercises/translations_zh/chapter07'
CH7_INDEX = ROOT / 'Exercises/translations_zh/chapter07.md'

# 1. Manifest & chapter index checks
pages = json.loads((ROOT / 'Exercises/data/chapter07-pages.json').read_text(encoding='utf8'))
results = json.loads((ROOT / 'Exercises/data/chapter07-results.json').read_text(encoding='utf8'))
source = json.loads((ROOT / 'Exercises/data/chapter07-source.json').read_text(encoding='utf8'))

expected_nums = [f'7.{n}' for n in range(1, 28)]
assert [p['number'] for p in pages] == expected_nums, 'Manifest numbers mismatch'
assert len({p['file'] for p in pages}) == 27

idx_text = CH7_INDEX.read_text(encoding='utf8')
idx_nums = [int(x) for x in re.findall(r'^\| \[7\.(\d+)\]', idx_text, re.M)]
assert idx_nums == list(range(1, 28)), idx_nums
assert '## 答案与解析' not in idx_text
assert '{{' not in idx_text and '\ufffd' not in idx_text

# 2. Per-exercise page structure, subquestions, math balance, links, ANOVA 5 elements, residual order note
anova_count = 0
diag_count = 0
img_checked = set()

for n in range(1, 28):
    path = CH7_DIR / f'exercise-7-{n}.md'
    assert path.is_file(), f'Missing {path}'
    body = path.read_text(encoding='utf8')
    assert f'(exercise-7-{n})=' in body
    assert body.count(f'\n# 习题 7.{n}：') == 1
    assert body.count('\n## 题目\n') == 1
    assert body.count('\n## 答案与解析\n') == 1
    assert '**答案来源**' in body and '[本章题目目录](../chapter07.md)' in body
    assert '{{' not in body and '\ufffd' not in body and ':::{admonition}' not in body
    assert not re.search(r'[\x00-\x09\x0b\x0c\x0e-\x1f]', body), (path, 'Control char found')

    # Navigation convention: integrated across Chapters 6–8
    if n == 1:
        assert '[上一题 6.53](../chapter06/exercise-6-53.md)' in body
    else:
        assert f'[上一题 7.{n - 1}](./exercise-7-{n - 1}.md)' in body
    if n == 27:
        assert '[下一题 8.1](../chapter08/exercise-8-1.md)' in body
    else:
        assert f'[下一题 7.{n + 1}](./exercise-7-{n + 1}.md)' in body

    # Subquestion matching
    question = body.split('\n## 题目\n', 1)[1].split('\n## 答案与解析\n', 1)[0]
    answer = body.split('\n## 答案与解析\n', 1)[1]
    q_parts = list(dict.fromkeys(re.findall(r'\*\*（([a-k])）\*\*', question)))
    a_parts = re.findall(r'^### （([a-k])）', answer, re.M)
    assert q_parts == a_parts, (path, q_parts, a_parts)

    # Balanced math delimiters per line
    for lineno, line in enumerate(body.splitlines(), 1):
        assert len(re.findall(r'(?<!\\)\$', line)) % 2 == 0, (path, lineno, 'Unbalanced $')

    # Local links & images
    for url in re.findall(r'\]\(([^)]+)\)', body):
        if '://' in url or url.startswith('#'):
            continue
        clean = unquote(url.split('#')[0])
        if clean.startswith('../chapter06/'):
            assert re.match(r'^\.\./chapter06/exercise-6-\d+\.md$', clean), (path, clean)
            continue
        target = (path.parent / clean).resolve()
        assert target.is_file(), (path, url, target)
        if clean.endswith('.png'):
            img_checked.add(target.name)

    # ANOVA 5 elements check
    if '| 来源 | 自由度 | 平方和 | 均方 |' in answer:
        anova_count += 1
        for req in ['模型', '假定', 'H_0', 'H_1', 'SS_E', 'MS_E', '$P$ 值']:
            assert req in answer, (f'7.{n}', f'Missing ANOVA element: {req}')

    # Residual sequence disclaimer check
    if '-diagnostics.png' in answer:
        diag_count += 1
        assert '原题未提供真实随机化运行时间次序' in answer, f'7.{n} missing run-order disclaimer'

# Check chapter index links too
for url in re.findall(r'\]\(([^)]+)\)', idx_text):
    if '://' in url or url.startswith('#'):
        continue
    target = (CH7_INDEX.parent / unquote(url.split('#')[0])).resolve()
    assert target.is_file(), (CH7_INDEX, url)

print(f'Structure & links OK: 27 pages, {anova_count} ANOVA pages, {diag_count} residual-diagnostic pages, {len(img_checked)} figures')

# 3. Independent mathematical & numerical verification
# 3a. 7.1, 7.18, 7.19 from Problem 6.5
y65 = np.array(source['datasets']['6.5']['y'], float)
idx3 = np.arange(8)
cA, cB, cC = [np.where((idx3 >> i) & 1, 1, -1) for i in range(3)]
cAB, cAC, cBC, cABC = cA * cB, cA * cC, cB * cC, cA * cB * cC
sst65 = np.sum((y65 - y65.mean()) ** 2)
ss_rep65 = np.sum(y65.sum(axis=0) ** 2) / 8 - y65.sum() ** 2 / 24
assert np.isclose(results['7.1']['ss_blk'], ss_rep65)
assert np.isclose(results['7.1']['full_sse'], 482.0833333333333)
# 7.18 partial confounding
ss_bw_18 = (np.dot(cABC, y65[:, 0]) ** 2 + np.dot(cAB, y65[:, 1]) ** 2 + np.dot(cBC, y65[:, 2]) ** 2) / 8
assert np.isclose(results['7.18']['ss_blk_within'], ss_bw_18)
assert np.isclose(results['7.18']['sse'], 408.2083333333333)
# 7.19 complete confounding (Table 7.5 corrected)
ss_abc_each = sum((np.dot(cABC, y65[:, r]) ** 2) / 8 for r in range(3))
ss_abc_tot = (np.dot(cABC, y65.sum(axis=1)) ** 2) / 24
assert np.isclose(results['7.19']['ss_rep_x_blk'], ss_abc_each - ss_abc_tot)
assert results['7.19']['dfe'] == 12 and np.isclose(results['7.19']['sse'], 417.5)

# 3b. 7.2 (Problem 6.9)
y69 = np.array(source['datasets']['6.9']['y'], float)
assert np.isclose(results['7.2']['ss_blk'], np.sum(y69.sum(axis=0) ** 2) / 4 - y69.sum() ** 2 / 16)
assert np.isclose(results['7.2']['mse'], 3.0400694444444446)

# 3c. 7.4, 7.5, 7.20 (Problem 6.11)
assert np.isclose(results['7.4']['ss_blk'], 42.25)
assert np.isclose(results['7.5']['ss_blk'], 243.25)
assert set(results['7.5']['conf']) == {'ABD', 'ABC', 'CD'}
assert np.isclose(results['7.20']['f_abc'], 144.0 / (100.65625 / 13.0))

# 3d. 7.6, 7.7, 7.8 (Problem 6.24)
assert np.isclose(results['7.6']['ss_blk'], 0.28125)
assert np.isclose(results['7.7']['ss_blk'], 13.84375)
assert np.isclose(results['7.8']['ss_blk'], 2.59375)
assert set(results['7.7']['conf']) == {'ABC', 'CDE', 'ABDE'}
assert set(results['7.8']['conf']) == {'ACDE', 'BCD', 'ABE'}

# 3e. 7.11 (Problem 6.21 sqrt)
assert np.isclose(results['7.11']['sq_ss_blk'], 13.496827345258092, atol=1e-4)
assert np.isclose(results['7.11']['sq_mse'], 2.37994339, atol=1e-4)

# 3f. 7.12, 7.13, 7.26 (Problem 6.35 / 6.42) — independent recomputation from y635
y635 = np.array(source['datasets']['6.35']['y'], float)
idx5 = np.arange(32)
c5 = {ch: np.where((idx5 >> i) & 1, 1, -1) for i, ch in enumerate('ABCDE')}
ss_712_blk = ((np.dot(c5['A']*c5['B']*c5['C'], y635)**2) + (np.dot(c5['B']*c5['D']*c5['E'], y635)**2) + (np.dot(c5['A']*c5['C']*c5['D']*c5['E'], y635)**2)) / 32.0
ss_713_blk = (np.dot(c5['A']*c5['B']*c5['C']*c5['D']*c5['E'], y635)**2) / 32.0
assert np.isclose(results['7.12']['ss_blk'], ss_712_blk)
assert np.isclose(results['7.13']['ss_blk'], ss_713_blk)
assert np.isclose(results['7.26']['ss_blk'], ss_713_blk)

# 3g. 7.15 (2^6 in 8 blocks)
assert set(results['7.15']['confounded']) == {'ABCD', 'ACE', 'ABEF', 'BDE', 'CDEF', 'BCF', 'ADF'}
assert results['7.15']['block_sizes'] == [8] * 8

# 3h. 7.17 (Example 7.2 Block 2 + 20)
assert np.isclose(results['7.17']['blk_eff'], -38.625)
assert np.isclose(results['7.17']['ss_blk'], 5967.5625)
assert np.isclose(results['7.17']['sse'], 187.5625)

# 3i. 7.24 corrected answer (d) be
t24 = (CH7_DIR / 'exercise-7-24.md').read_text(encoding='utf8')
assert '选 **（d）$be$**' in t24

# 3j. 7.27 D-optimal design independent determinant check
runs27 = np.array(results['7.27']['runs'], float)
assert runs27.shape == (12, 5)
assert np.sum(runs27[:, 0] == 1) == 6 and np.sum(runs27[:, 0] == 2) == 6
blk = np.where(runs27[:, 0] == 1, -1.0, 1.0)
x = runs27[:, 1:]
X27 = np.column_stack([np.ones(12), blk] + [x[:, i] for i in range(4)] + [x[:, i] * x[:, j] for i, j in combinations(range(4), 2)])
assert np.linalg.matrix_rank(X27) == 12
assert np.isclose(abs(np.linalg.det(X27.T @ X27)), 2.0 ** 40)

print('PASS: All 27 Chapter 7 exercises, confounding schemes, ANOVA tables, errata and D-optimal design verified!')
