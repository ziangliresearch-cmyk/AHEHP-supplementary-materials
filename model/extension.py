"""Post hoc threshold, delivery, and service-mix analyses.

Run after analyse.py. All projections use aggregate data. Additional
scenarios are separate from the 65 rows of structural_scenarios.csv.
"""
import csv
import json
from dataclasses import replace
from pathlib import Path
from math import ceil
import numpy as np

import model as m
res = Path(__file__).resolve().parent / 'results'
s = json.loads((res/'summary.json').read_text(encoding='utf-8'))
base = m.Settings(htn_scale=s['validation']['hypertension']['primary']['scale'])
wtp = m.WTP
def budget(cap):
    rows = [r for r in s['budget'] if r['capacity']==cap and r['pool_mult']==1 and
            r['sites']==10 and r['watch']==100 and r['uptake']==.10]
    assert len(rows)==5
    return rows
def total(rows,key):
    return sum(row[key] for row in rows)
b20,b40 = budget(20),budget(40)
n = total(b20,'enrolled')
assert abs(n-total(b40,'enrolled'))<1e-7
def unit(rows,arm):
    return total(rows,'gross_'+arm)/n
def fill_adjustment(rows):
    return unit(rows,'B')-unit(rows,'U')-(m.costs('B',base)-m.costs('U',base))
adj = fill_adjustment(b20)
assert abs(adj-15.02)<.01
def run(arm,cfg,grid=None):
    # Zero perturbations give one deterministic replicate per grid point.
    err = None if grid is None else np.zeros((3,2,6,len(grid)))
    return m.run(arm,cfg,errors=err)[0]
def num(x): return float(np.asarray(x).item())
def value(arm,ref):
    return wtp*(arm['qaly']-ref['qaly'])-(arm['cost']-ref['cost'])
def root(grid,v):
    # Linear interpolation on a dense grid. Checks for monotonicity and a crossing.
    assert np.all(np.diff(v)>0), 'Check monotonicity before estimating break-even.'
    return float(np.interp(0,v,grid)) if v[0]<=0<=v[-1] else None
u=run('U',base)
b=run('B',base)
assert abs(num(value(b,u))-316.79807224)<1e-5
grid=np.linspace(0,1,2001)
thresholds=[]
for ambulatory in (False,True):
    for immediate_stop in (False,True):
        cfg=replace(base,ambulatory=ambulatory,retention=() if immediate_stop else base.retention)
        # Only direct BP effects on first CVD hazards are scaled on the log-hazard scale.
        # Leave the hypertension transition, drug exposure and catch-up unchanged.
        curve=value(run('B',replace(cfg,transfer=grid),grid),u)
        x=run('B',cfg)
        assert abs(curve[-1]-num(value(x,u)))<1e-6
        assert abs(curve[0]-num(value(run('B',replace(cfg,direct=False)),u)))<1e-6
        for label,add in [('20 full',0.),('20 modeled fill',adj)]:
            v=curve-add
            dc=num(x['cost']-u['cost'])+add
            dq=num(x['qaly']-u['qaly'])
            thresholds.append(dict(ambulatory=ambulatory,stop_after_y1=immediate_stop,
                delivery=label,minimum_direct_slope_fraction=root(grid,v),
                INMB_at_0=float(v[0]),INMB_at_50=float(v[1000]),INMB_at_100=float(v[-1]),
                delta_cost=dc,delta_Q=dq,ICER_if_positive=dc/dq if dc>0 and dq>0 else None,
                INMB_no_y1_CVD=num(value(run('B',replace(cfg,cuff_lag=0.)),u))-add))
# Keep equipment and medication inputs fixed. Scale both blood pressure
# pathways in B40 only to assess how much attenuation would offset savings.
saving=unit(b20,'B')-unit(b40,'B')
dilution=[]
for amb in (False,True):
    cfg=replace(base,ambulatory=amb)
    ref=run('B',cfg)
    scaled=run('B',replace(cfg,transfer=grid,progression=grid),grid)
    curve=value(scaled,ref)+saving
    assert abs(curve[-1]-saving)<1e-6
    cutoff=root(grid,curve)
    dilution.append(dict(ambulatory=amb,unit_saving=saving,minimum_retained_slope=cutoff,
            loss_at_break_even=1-cutoff,INMB_at_90pct=float(curve[1800]),
            INMB_at_100pct=float(curve[-1])))
# Illustrative split between B and W at fixed enrollment versus W for all enrollees.
# Same uptake, years, sites and case mix. Each site budgets separate delivery groups,
# with yearly enrollment evenly allocated across sites. No spillovers or shared fixed
# costs. Split medical offsets proportionately, using the budget model's five-year horizon.
hw=m.DATA['management_wage']
cw=m.DATA['coach_wage']
fixed={'B':14*hw+6*cw,'W':14*hw}
variable=5+base.watch+.5*hw
def classes(num,sites,cap):
    return sites*ceil(num/(cap*sites)-1e-12) if num>0 else 0
mix=[]
for cap_b in (20,40):
    for share in (0,.25,.5,.75,1):
        splits={'B':share,'W':1-share}
        counts={a:sum(classes(r['enrolled']*f,10,cap_b if a=='B' else 20) for r in b20)
                for a,f in splits.items()}
        gross=variable*n+sum(fixed[a]*counts[a] for a in splits)
        delta=gross-total(b20,'gross_W')
        med=share*(total(b20,'medical_B')-total(b20,'medical_W'))
        if share==0:
            assert abs(delta)<1e-6
            # Zero change by construction at the all-walking endpoint.
            gross,delta,med=total(b20,'gross_W'),0.,0.
        if share==1: assert abs(gross-total(budget(cap_b),'gross_B'))<1e-6
        mix.append(dict(B_capacity=cap_b,W_capacity=20,B_share=share,
                  B_classes=counts['B'],W_classes=counts['W'],program_gross=gross,
                  extra_delivery_vs_all_W=delta,extra_medical_vs_all_W=med,
                  extra_combined_vs_all_W=delta+med))
# Vary the capacity for B while keeping the U group limit at 20.
g40=total(b40,'gross_B')
# Cost neutrality at the projected mean group size, assuming year-3 share = 0.398 x year-2.
# Incremental cost is linear in the mixture weights of the three duration strata.
def cost_difference(p):
    cfg=replace(base,retention=(p,p*.398))
    return num(run('B',cfg)['cost']-u['cost'])+adj
cost0,cost1=cost_difference(0.),cost_difference(1.)
neutral=cost0/(cost0-cost1)
assert 0<neutral<1 and abs(cost_difference(neutral))<1e-7
budget_report=dict(enrollees=n,classes_20=total(b20,'classes'),classes_40=total(b40,'classes'),
    year2_cost_neutral_at_projected_fill=neutral,
    program_B_20=total(b20,'gross_B'),program_B_40=g40,
    average_B_20=unit(b20,'B'),average_B_40=unit(b40,'B'),
    program_U_20=total(b20,'gross_U'),program_U_40=total(b40,'gross_U'),
    combined_B20_U20=total(b20,'net_BvU'),combined_B40_U40=total(b40,'net_BvU'),
    combined_B40_U20=total(b40,'net_BvU')+total(b40,'gross_U')-total(b20,'gross_U'),
    extra_fixed_hours_per_B40_class_to_erase_savings_at_health_worker_wage=saving*n/(total(b40,'classes')*hw),
    adjustment_20=adj)
# Summarize the original scenario count and recheck pairwise vs 3-way probabilities.
with (res/'paired_draws.csv').open(encoding='utf-8-sig',newline='') as f:
    draws=list(csv.DictReader(f))
bv=np.array([wtp*float(i['dq_BU'])-float(i['dc_BU']) for i in draws])
wv=np.array([wtp*float(i['dq_WU'])-float(i['dc_WU']) for i in draws])
assert len(draws)==5000
office=dict(p_positive_BU=float(np.mean(bv>0)),p_best_B=float(np.mean((bv>0)&(bv>wv))),
            p_cheaper_BU=float(np.mean([float(i['dc_BU'])<0 for i in draws])),
            p_positive_BW=float(np.mean(bv>wv)),mean_INMB_BU=float(np.mean(bv)))
sc=s['scenarios']
assert sum(x['nmb_BU']>0 for x in sc)==60 and len(sc)==65
assert abs(office['p_best_B']-.816)<1e-8
assert abs(office['p_positive_BU']-.9864)<1e-8
assert abs(g40-422424.21)<.01
extension = dict(WTP_CNY_per_QALY=wtp, budget=budget_report,
                 reference_office_draws=office, thresholds=thresholds,
                 B40_vs_B20=dilution, service_mix_vs_all_walking=mix)
(res/'extension.json').write_text(json.dumps(extension,indent=2,allow_nan=False)+'\n', encoding='utf-8')
for name, line_items in [('class_capacity',dilution), ('service_mix',mix)]:
    with (res/(name+'.csv')).open('w', encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(line_items[0]))
        writer.writeheader()
        writer.writerows(line_items)
print('Generated extension.json, class_capacity.csv and service_mix.csv.')
