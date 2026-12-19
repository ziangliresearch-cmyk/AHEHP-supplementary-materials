"""Post-process paired draws, valuations and the survival check. Run after analyse.py and persistence.py."""
from pathlib import Path
from dataclasses import replace
import csv
import json
import numpy as np
from model import Settings, WTP, run

out=Path(__file__).with_name('results')
s=json.loads((out/'summary.json').read_text())
thresholds=np.unique(np.r_[np.arange(0,5001,100),[10000,25000,50000,WTP,199330]])
base=Settings(htn_scale=s['validation']['hypertension']['primary']['scale'])
draws=np.genfromtxt(out/'paired_draws.csv',delimiter=',',names=True)
zero=np.zeros(len(draws))
costs=np.column_stack([zero,draws['dc_WU'],draws['dc_BU']])
qalys=np.column_stack([zero,draws['dq_WU'],draws['dq_BU']])
arms=('U','W','B')
def save(name,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
threshold_rows=[]
for k in thresholds:
    nmb=k*qalys-costs
    most=nmb.argmax(axis=1)
    means=nmb.mean(axis=0)
    row=dict(threshold=k,highest_mean_NMB=arms[means.argmax()])
    for j,arm in enumerate(arms):
        row['prob_'+arm]=float((most==j).mean())
        row['mean_INMB_'+arm]=means[j]
    threshold_rows.append(row)
save('threshold_decisions',threshold_rows)
psa_mean_break_even=draws['dc_BU'].mean()/draws['dq_BU'].mean()
sc=s['scenarios'][0]
h_b=s['base']['B']['exercise_hours'];h_w=s['base']['W']['exercise_hours']
# Direct HRQoL, separate from exercise enjoyment included in a net hourly time valuation.
walking_utility_break_even=sc['nmb_BW']/(WTP*h_w/130)
cost_mcse=draws['dc_BU'].std(ddof=1)/np.sqrt(len(draws))
summary=dict(mean_cost_BU=draws['dc_BU'].mean(),mcse_mean_cost_BU=cost_mcse,
             mean_qaly_BU=draws['dq_BU'].mean(),expected_NMB_switch_U_to_B=psa_mean_break_even,
             walking_extra_utility_to_equal_B=walking_utility_break_even)
(out/'decision_summary.json').write_text(json.dumps(summary,indent=2))
clinical=[]
opts=[('reference',base),('aligned stroke survival',replace(base,stroke_excess_multiplier=s['validation']['stroke_alignment']['excess_multiplier'])),
      ('review chronic utilities',replace(base,chronic_stroke_mi_ratios=(.79,.83))),
      ('aligned survival and review utilities',replace(base,stroke_excess_multiplier=s['validation']['stroke_alignment']['excess_multiplier'],chronic_stroke_mi_ratios=(.79,.83)))]
for label,c in opts:
    vals={a:run(a,c)[0] for a in arms}
    for a,b in [('B','U'),('W','U'),('B','W')]:
        diff=lambda key:(vals[a][key]-vals[b][key]).item()
        clinical.append(dict(scenario=label,comparison=a+b,cost=diff('cost'),qaly=diff('qaly'),discounted_LY=diff('ly'),
             undiscounted_LY=diff('ly_raw'),survival_QALYs=diff('survival_qaly'),event_morbidity_QALYs=-diff('event_loss'),
             net_benefit=WTP*diff('qaly')-diff('cost')))
save('clinical_decomposition',clinical)
# Incremental participant time for renewals follows the same component-specific convention.
support=[]
for row in json.loads((out/'persistence.json').read_text())['support']:
    if row['scenario']!='central':continue
    for frac in (0,.25,.50,1):
        for rate in (-2.6,0,2.6,5.19,10.38):
            time=5.19*row['contact_hours']+frac*rate*row['extra_exercise_hours']
            support.append(dict(arm=row['arm'],displaced_share=frac,net_hour_value=rate,time_cost=time,
                                affordable_fee=row['maximum_fee']-time/row['discounted_offers'],net_benefit=row['net_benefit']-time))
save('renewal_time_valuation',support)
print(summary)
