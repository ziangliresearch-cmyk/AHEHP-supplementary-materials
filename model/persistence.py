"""Persistence thresholds and the incremental value of renewing support for the same program."""
from dataclasses import replace
from pathlib import Path
import csv
import json

from model import Settings, WTP, run

OUT = Path(__file__).with_name('results')
summary = json.loads((OUT / 'summary.json').read_text())
base = Settings(htn_scale=summary['validation']['hypertension']['primary']['scale'])
hour_value = 5.19

def evaluate(arm, configuration, annual=False):
    values, rows = run(arm, configuration, yearly=annual)
    return {k: v.item() for k,v in values.items()}, rows

def export(name, rows):
    with (OUT / (name + '.csv')).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

thresholds = []
for arm in ['B','W']:
    baseline = summary['base']['U']['cost']
    def delta(p):
        return evaluate(arm,replace(base,retention=(p, p*.398)))[0]['cost'] - baseline
    start, end = delta(0.), delta(1.)
    root = -start / (end - start)
    residual = delta(root) if 0 <= root <= 1 else None
    if residual is not None:
        assert abs(residual) < 1e-7
    thresholds.append(dict(arm=arm, cost_at_zero=start, cost_at_one=end, year2_break_even=root if residual is not None else None,
                           year3_at_break_even=.398*root if residual is not None else None, residual=residual))
export('persistence_thresholds',thresholds)

# Lifetime contrasts versus supported self-directed exercise across year-2 continuation (year 3 = 0.398 x year 2).
curve = []
roots = [t['year2_break_even'] for t in thresholds if t['year2_break_even'] is not None]
reference_u = summary['base']['U']
for p in sorted(set([round(x,4) for x in [i/50 for i in range(51)]] + [.396] + roots)):
    for arm in ['B','W']:
        v = evaluate(arm,replace(base,retention=(p, p*.398)))[0]
        dc, dq = v['cost']-reference_u['cost'], v['qaly']-reference_u['qaly']
        curve.append(dict(arm=arm, year2_continuation=p, year3_continuation=.398*p, delta_cost=dc, delta_qaly=dq, inmb=WTP*dq-dc))
export('persistence_curve',curve)

grid = []
for catch in [0,.25,.5,.75,1]:
    for resource in [0,.5,1]:
        cfg = replace(base,catch_up=catch,htn_cost_mult=resource)
        u = evaluate('U',cfg)[0]
        b = evaluate('B',cfg)[0]
        grid.append(dict(catchup_on_stopping=catch,management_cost_share=resource,
                   delta_cost=b['cost']-u['cost'],delta_qaly=b['qaly']-u['qaly'],
                   management_savings=u['htn_management']-b['htn_management']))
export('catchup_resource_grid',grid)

support, annual = [], []
geom85 = tuple(.85**k for k in range(1,5))
for label, years, rb,rw, risk, resource in [
        ('central',4,.85,.85,1,1),('15% annual attrition',4,geom85,geom85,1,1),
        ('two renewals',2,.85,.85,1,1),('eight renewals',8,.85,.85,1,1),
        ('60% retained',4,.60,.60,1,1),('75% retained',4,.75,.75,1,1),('95% retained',4,.95,.95,1,1),
        ('150-minute trial criterion',4,.620,.759,1,1),('half BP-to-risk transfer',4,.85,.85,.5,1),
        ('zero BP-to-risk transfer',4,.85,.85,0,1),('no later hypertension care savings',4,.85,.85,1,0)]:
    natural = replace(base,progression=risk,transfer=risk,htn_cost_mult=resource)
    for arm,q in [('B',rb),('W',rw)]:
        ret = q if isinstance(q,tuple) else (q,)*years
        cfg = replace(natural,retention=ret,support_years=years)
        same, rows0 = evaluate(arm,natural,True)
        extended, rows1 = evaluate(arm,cfg,True)
        units = extended['renewal_units']
        spending = extended['renewal_spend']
        hours = extended['exercise_hours'] - same['exercise_hours']
        contacts = extended['reminder_hours']
        dq = extended['qaly']-same['qaly']
        dc = extended['cost']-same['cost']
        med = sum(same[k]-extended[k] for k in ['first_year_medication','htn_management','acute_cost','chronic_cost','future_cost'])
        assert abs(dc - spending + med) < 1e-7
        record = dict(scenario=label,arm=arm,renewal_years=years,retained=(q[0] if isinstance(q,tuple) else q),annual_fee=cfg.support_fee,
                      discounted_offers=units,renewal_spending=spending,incremental_cost=dc,delta_qaly=dq,
                      htn_person_years_delayed=same['hypertensive_py']-extended['hypertensive_py'],
                      management_savings=same['htn_management']-extended['htn_management'],all_medical_savings=med,
                      diagnoses_deferred_end_year5=sum((r['htn']-t['htn']).item() for r,t in zip(rows0[:5],rows1[:5])),
                      diagnoses_deferred_end_year6=sum((r['htn']-t['htn']).item() for r,t in zip(rows0[:6],rows1[:6])),
                      extra_exercise_hours=hours,contact_hours=contacts,net_benefit=WTP*dq-dc,
                      cash_neutral_fee=med/units,maximum_fee=(WTP*dq+med)/units)
        for frac in [0,25,50,100]:
            time = hour_value*(contacts+frac/100*hours)
            record['time_cost_'+str(frac)] = time
            record['maximum_fee_time_'+str(frac)] = (WTP*dq+med-time)/units
            record['net_benefit_time_'+str(frac)] = WTP*dq-dc-time
        support.append(record)
        if label=='central':
            assert abs(record['maximum_fee']*units-med-WTP*dq)<1e-7
            cumulative = 0.
            for i,(earlier,later) in enumerate(zip(rows0[:8],rows1[:8]),1):
                cumulative += (earlier['htn']-later['htn']).item()
                invited=later['renewals'].item()
                annual.append(dict(arm=arm,year=i,renewals_per_original_enrollee=invited,
                    undiscounted_support_cost=invited*cfg.support_fee,reminder_hours=invited*cfg.reminder_hours,
                    extra_practice_hours=(later['practice_hours']-earlier['practice_hours']).item(),
                    participant_time_cost_25=hour_value*(invited*cfg.reminder_hours+.25*(later['practice_hours']-earlier['practice_hours']).item()),
                    modelled_htn_care_savings=(earlier['management']-later['management']).item(),
                    diagnoses_deferred_per_1000_at_year_end=1000*cumulative,
                    modelled_medical_savings=(earlier['medical']-later['medical']).item()))
export('support_scenarios',support)
export('support_annual',annual)
(OUT/'persistence.json').write_text(json.dumps(dict(thresholds=thresholds,support=support,annual=annual,grid=grid),indent=2))
for r in thresholds+support[:2]:
    print(r)
