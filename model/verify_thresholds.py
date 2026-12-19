"""Verify the post hoc calculations and write results/thresholds.csv.

Uses scalar model calls and direct unit costs to check the vectorized
calculations in extension.py. This tests arithmetic within the same model.
"""
import csv, json
from pathlib import Path
from dataclasses import replace

root=Path(__file__).resolve().parent
import model as m
s=json.loads((root/'results/summary.json').read_text(encoding='utf-8'))
data=json.loads((root/'results/extension.json').read_text(encoding='utf-8'))
base=m.Settings(htn_scale=s['validation']['hypertension']['primary']['scale'])
budget=data['budget']
assert budget['classes_20']==140 and budget['classes_40']==80
size20 = budget['enrollees']/budget['classes_20']
size40 = budget['enrollees']/budget['classes_40']
rows=[]
errs=[]
for t in data['thresholds']:
    # Calculate costs directly from the mean delivery group size.
    size = 20. if t['delivery']=='20 full' else size20
    cfg=replace(base,group=size,ambulatory=t['ambulatory'],
                retention=() if t['stop_after_y1'] else base.retention)
    u=m.run('U',cfg)[0]
    def f(x):
        b=m.run('B',replace(cfg,transfer=x))[0]
        return (m.WTP*(b['qaly']-u['qaly'])-(b['cost']-u['cost'])).item()
    for k,rate in [('INMB_at_0',0.),('INMB_at_50',.5),('INMB_at_100',1.)]:
        assert abs(f(rate)-t[k])<1e-6
    p=t['minimum_direct_slope_fraction']
    # Bracket the reported root to one hundred-thousandth of a fraction.
    assert f(p-1e-5)<0<f(p+1e-5)
    residual=abs(f(p))
    assert residual<1e-5
    errs.append(residual)
    rows.append(dict(input='52-week ambulatory SBP' if t['ambulatory'] else 'Office SBP and DBP',
                continues='No' if t['stop_after_y1'] else 'Reference',
                mean_class_size=size,threshold_percent=100*p,
                INMB_0_CNY=t['INMB_at_0'],INMB_50_CNY=t['INMB_at_50'],
                INMB_100_CNY=t['INMB_at_100'],absolute_INMB_at_threshold_CNY=residual))
assert len(rows)==8
with (root/'results/thresholds.csv').open('w',encoding='utf-8',newline='') as out:
    writer=csv.DictWriter(out,fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
# Verify the cost-neutral year-2 share separately from the k thresholds.
p=budget['year2_cost_neutral_at_projected_fill']
cfg=replace(base,group=size20,retention=(p,.398*p))
assert abs((m.run('B',cfg)[0]['cost']-m.run('U',cfg)[0]['cost']).item())<1e-7

# Compare each attenuated scenario for B with group limits of 40 versus 20 at projected costs.
for t in data['B40_vs_B20']:
    cfg=replace(base,group=size20,ambulatory=t['ambulatory'])
    ref=m.run('B',cfg)[0]
    def value(x):
        b=m.run('B',replace(cfg,group=size40,transfer=x,progression=x))[0]
        return (m.WTP*(b['qaly']-ref['qaly'])-(b['cost']-ref['cost'])).item()
    h=t['minimum_retained_slope']
    assert value(h-1e-5)<0<value(h+1e-5)
    assert abs(value(h))<1e-5
    assert abs(value(1.)-t['unit_saving'])<1e-6
    assert abs(value(.9)-t['INMB_at_90pct'])<1e-6
assert len(data['B40_vs_B20'])==2

# Verify the fixed comparator (group limit 20) and all service mixes using per-person costs.
base_rows=[r for r in s['budget'] if r['capacity']==20 and r['sites']==10
           and r['watch']==100 and r['pool_mult']==1 and r['uptake']==.1]
assert len(base_rows)==5
medical=lambda a: sum(r['medical_'+a] for r in base_rows)
fixed_change=budget['program_B_40']-budget['program_U_20']+medical('B')-medical('U')
assert abs(fixed_change-budget['combined_B40_U20'])<1e-6
for t in data['service_mix_vs_all_walking']:
    fraction=t['B_share']
    spending=0.
    for a,share in [('B',fraction),('W',1-fraction)]:
        if share:
            n=budget['enrollees']*share
            spending+=n*m.costs(a,replace(base,group=n/t[a+'_classes']))
        else:
            assert t[a+'_classes']==0
    assert abs(spending-t['program_gross'])<1e-6
    net=spending-sum(r['gross_W'] for r in base_rows)+fraction*(medical('B')-medical('W'))
    assert abs(net-t['extra_combined_vs_all_W'])<1e-6
assert len(data['service_mix_vs_all_walking'])==10
print('Verified 8 direct-effect thresholds, 2 capacity thresholds, the cost-neutral')
print('continuation share, the fixed comparator and 10 program mixes.')
print('Largest absolute INMB residual for direct-effect thresholds (CNY):',max(errs))
