"""Recompute Table 1 from saved forecasts and check the manuscript."""
from pathlib import Path
from csv import DictReader
from statistics import mean
from math import sqrt
folder = Path(__file__).resolve().parent
def read(name):
    with (folder / name).open() as file:
        rows = list(DictReader(file))
    index = {(int(r['era']), int(r['mask'])): r for r in rows}
    assert len(index) == len(rows) == 120
    return index

pairs = read("paired_results.csv")
full = read("scored_full.csv")
assert pairs.keys() == full.keys()
for key, r in pairs.items():
    assert abs(float(r['target']) - float(full[key]['target'])) < 1e-12
    assert abs(float(r['all_six']) - float(full[key]['nnm'])) < 1e-12

def error(row, col):
    return abs(float(row[col]) - float(row['target']))

def rms(rows, col):
    return sqrt(mean(error(r,col)**2 for r in rows))

cols = ['all_six','without_li_same_lambda','without_li_calibrated','without_li_same_fraction']
paper = (folder.parent / 'report.md').read_text()
for era in [2016,2018,2020,2022,2024,None]:
    subset = [r for (y,i),r in pairs.items() if y == era or era is None]
    scores = [rms(subset,c) for c in cols]
    values = ' & '.join(f'{x:.6f}' for x in scores)
    print(era or 'Pooled',len(subset),values)
    if 'end{tabular*}' in paper:
        assert values in paper
print('RMSE reductions (%)', [100*(1-scores[0]/x) for x in scores[1:]])
print('Wins', sum(error(r,cols[0]) < error(r,cols[1]) for r in subset))
print('Additive, TLS, gated', [rms(full.values(),c) for c in ('add','tls','gated')])
print('Active corrections',sum(int(r['active']) for r in full.values()))
