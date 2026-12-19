"""Verify archived contrasts, budget balances, trial integration and initial transition results."""
import csv,json
from pathlib import Path
from dataclasses import replace
from math import isclose
import numpy as np
from model import DATA,ARMS,SEX_WEIGHT,Settings,run_sex,run,WTP
root=Path(__file__).parent/'results'
s=json.loads((root/'summary.json').read_text())
base=Settings(htn_scale=s['validation']['hypertension']['primary']['scale'])
def eq(a,b,tol=1e-7):
    assert abs(a-b)<tol,(a,b)
def tab(key):
    return list(csv.DictReader((root/(key+'.csv')).open()))
draw=tab('paired_draws')
assert len(draw)==5000
for i,(a,b) in enumerate([('B','U'),('W','U'),('B','W')]):
    ab=a+b
    cost=s['base'][a]['cost']-s['base'][b]['cost']
    q=s['base'][a]['qaly']-s['base'][b]['qaly']
    eq(WTP*q-cost,s['scenarios'][0]['nmb_'+ab])
    qs=np.array([float(x['dq_'+ab]) for x in draw]);cs=np.array([float(x['dc_'+ab]) for x in draw])
    for key,values in [('dq',qs),('dc',cs),('nmb',WTP*qs-cs)]:
        for name,v in zip(('_025','_975'),np.quantile(values,(.025,.975))):
            eq(v,s['psa'][i][key+name])
for key,targets in [('office_SBP',[-4.89230769,-2.94230769]),('office_DBP',[-2.12692308,-2.54615385])]:
    for a,target in zip('BW',targets):
        y=[0]+[r['B-U'][0]-(r['B-W'][0] if a=='W' else 0) for r in DATA[key]]
        average=sum((y[i]+y[i+1])*(v-u)/104 for i,(u,v) in enumerate(zip(DATA['weeks'],DATA['weeks'][1:])))
        eq(average,target)
for r in s['budget']:
    for a in ('B','W'):
        eq(r['net_'+a+'vU'],r['gross_'+a]-r['gross_U']+r['medical_'+a]-r['medical_U'])
trace=[]
for a in ARMS:
    _,t=run(a,base,yearly=True)
    for i,r in enumerate(t):
        trace.append(dict(arm=a,age=57+i,eligible=r['eligible'].item(),hypertensive=r['hypertensive'].item(),alive=r['alive'].item(),
                          cumulative_dead=1-r['alive'].item(),incident_hypertension=r['htn'].item(),catchup=r['catchup'].item(),incident_events=r['first_events'].item()))
with (root/'annual_trace.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=trace[0]);w.writeheader();w.writerows(trace)
# A group limit of 40 instead of 20 yields fewer delivery groups and lower costs at the same enrollment.
b20=[r for r in s['budget'] if r['uptake']==.1 and r['capacity']==20 and r['sites']==10 and r['watch']==100 and r.get('pool_mult',1.0)==1.0]
b40=[r for r in s['budget'] if r['uptake']==.1 and r['capacity']==40 and r['sites']==10 and r['watch']==100 and r.get('pool_mult',1.0)==1.0]
assert len(b20)==len(b40)==5
for x,y in zip(b20,b40):
    eq(x['enrolled'],y['enrolled']);assert y['classes']<=x['classes'] and y['mean_size']<=40+1e-9
    for a in ('U','W','B'):eq(x['medical_'+a],y['medical_'+a])
assert sum(r['gross_B'] for r in b40)<sum(r['gross_B'] for r in b20)
print('Verified reference contrasts, 5000 paired draws, intervals, office BP integration, five-year budgets and annual traces.')

# Check the fixed-duration limits, the continuous catch-up control and the reference mixture.
archived = {x['scenario']:x for x in s['scenarios']}
eq(archived['one year, no extra catch-up']['dc_BU'], -100.9028616, 1e-5)
eq(archived['full diagnostic catch-up at start of year 2']['dc_BU'], 43.4960013, 1e-5)
assert 'immediate year-1 cessation and 24-hour ambulatory SBP' in archived
half = archived['one year, half catch-up']['dc_BU']
eq(half, (archived['one year, no extra catch-up']['dc_BU'] + archived['full diagnostic catch-up at start of year 2']['dc_BU'])/2)
for arm in ('B','W'):
    components = [run(arm,replace(base,retention=(1.,)*i))[0] for i in range(3)]
    for key in ('cost','qaly','htn_management','exercise_hours','catchup_cases'):
        shares=(1-.396,.396*(1-.398),.396*.398)
        eq(s['base'][arm][key],sum(weight*part[key].item() for weight,part in zip(shares,components)))
    tr = next(x for x in tab('persistence_thresholds') if x['arm']==arm)
    pr = float(tr['year2_break_even'])
    eq(run(arm,replace(base,retention=(pr,pr*.398)))[0]['cost'].item(),s['base']['U']['cost'])
    support = next(x for x in tab('support_scenarios') if x['arm']==arm and x['scenario']=='central')
    def value(k):return float(support[k])
    yearly = [x for x in tab('support_annual') if x['arm']==arm]
    def present(k):return sum(float(x[k])*(1+base.discount)**(-int(x['year'])+.5) for x in yearly)
    eq(present('undiscounted_support_cost'),value('renewal_spending'))
    eq(present('participant_time_cost_25'),value('time_cost_25'))
    eq(value('incremental_cost'),value('renewal_spending')-value('all_medical_savings'))
    eq((value('maximum_fee_time_25')-value('annual_fee'))*value('discounted_offers'),value('net_benefit_time_25'))
    assert 0 < value('diagnoses_deferred_end_year6') < value('diagnoses_deferred_end_year5')
    eq(value('discounted_offers')*value('cash_neutral_fee'),value('all_medical_savings'))
print('Verified fixed-duration endpoints, continuous catch-up, persistence mixture, break-even roots, annual renewal spending, time and fee ceilings.')

# Verify the independent utility ratios, survival denominator, rankings and program-specific valuations.
from model import index_stroke_survival
alignment=s['validation']['stroke_alignment']
eq(alignment['target_year5_from_index'],.89*.83)
eq(index_stroke_survival(base),next(x for x in s['event_survival'] if x['event']=='stroke' and x['age']==67)['survival5'])
eq(index_stroke_survival(replace(base,stroke_excess_multiplier=alignment['excess_multiplier'])),.7387)
for row in tab('clinical_decomposition'):
    eq(float(row['qaly']),float(row['survival_QALYs'])+float(row['event_morbidity_QALYs']))
    eq(float(row['net_benefit']), WTP*float(row['qaly'])-float(row['cost']))
ref=archived['reference']
review=archived['review post-stroke and post-MI multipliers']
eq(review['dc_BU'],ref['dc_BU'])
eq(review['dq_BU']-ref['dq_BU'],sum(archived[x]['dq_BU']-ref['dq_BU'] for x in ['review post-stroke multiplier only','review post-MI multiplier only']))
time=tab('participant_time')
assert len(time)==len({(r['additional_share'],r['net_hour_B'],r['net_hour_W']) for r in time})==100
for row in time:
    for arm in ('B','W'):
        shift=5.19*(s['base'][arm]['startup_hours']-s['base']['U']['startup_hours'])
        shift+=float(row['additional_share'])*float(row['net_hour_'+arm])*s['base'][arm]['exercise_hours']
        eq(float(row['inmb_'+arm+'U']),ref['nmb_'+arm+'U']-shift)
    eq(float(row['inmb_BW']),float(row['inmb_BU'])-float(row['inmb_WU']))
decision=json.loads((root/'decision_summary.json').read_text())
dc=np.array([float(r['dc_BU']) for r in draw]);dq=np.array([float(r['dq_BU']) for r in draw])
eq(np.mean(decision['expected_NMB_switch_U_to_B']*dq-dc),0)
eq(decision['mcse_mean_cost_BU'],np.std(dc,ddof=1)/np.sqrt(len(dc)))
for row in tab('threshold_decisions'):
    eq(sum(float(row['prob_'+k]) for k in 'UWB'),1.)
    assert row['highest_mean_NMB']!='W'
    if float(row['threshold'])==WTP:
        for a in 'UWB':eq(float(row['prob_'+a]),next(x for x in s['ceac'] if x['threshold']==WTP)[a])
for arm,label in [('B','Baduanjin'),('W','walking')]:
    direct=archived[label+'-specific direct benefit of 0.002 QALY per eligible practice-year']
    eq(direct['dq_'+arm+'U']-ref['dq_'+arm+'U'],.002*s['base'][arm]['exercise_hours']/130)
eq(decision['walking_extra_utility_to_equal_B']*WTP*s['base']['W']['exercise_hours']/130,ref['nmb_BW'])
for r in tab('renewal_time_valuation'):
    if float(r['net_hour_value'])==5.19:
        orig=next(t for t in tab('support_scenarios') if t['scenario']=='central' and t['arm']==r['arm'])
        eq(float(r['affordable_fee']),float(orig['maximum_fee_time_'+str(round(100*float(r['displaced_share'])))]))
print('Verified clinical decompositions, denominator-matched stroke survival, symmetric direct benefits, all 100 time valuations, renewal fees and threshold decisions.')

# Steady-state (replenished) entry, persistence curve and life-table / ambulatory additions.
rep=tab('budget_replenished')
closed1=next(r for r in s['budget'] if r['uptake']==.1 and r['capacity']==20 and r['sites']==10 and r['watch']==100 and r.get('pool_mult',1.0)==1.0 and r['year']==1)
for r in rep:
    eq(float(r['enrolled']),closed1['enrolled'])
    for a in ('U','W','B'):eq(float(r['gross_'+a]),closed1['gross_'+a],1e-6)
    for a in ('B','W'):eq(float(r['net_'+a+'vU']),float(r['gross_'+a])-float(r['gross_U'])+float(r['medical_'+a])-float(r['medical_U']),1e-6)
eq(float(rep[0]['medical_B']),closed1['medical_B'],1e-6)
curve=tab('persistence_curve')
for arm in ('B','W'):
    at=next(x for x in curve if x['arm']==arm and isclose(float(x['year2_continuation']),.396))
    eq(float(at['delta_cost']),s['base'][arm]['cost']-s['base']['U']['cost'],1e-6)
    eq(float(at['delta_qaly']),s['base'][arm]['qaly']-s['base']['U']['qaly'],1e-9)
    zero=float(next(x for x in tab('persistence_thresholds') if x['arm']==arm)['year2_break_even'])
    eq(float(next(x for x in curve if x['arm']==arm and isclose(float(x['year2_continuation']),zero))['delta_cost']),0.,1e-6)
assert len(tab('psa_ambulatory'))==3 and len(tab('ceac_ambulatory'))==len(s['ceac'])
assert 'WHO GHE 2023 China life table (released October 2026)' in archived
print('Verified replenished five-year budgets, persistence curve, ambulatory PSA outputs and the WHO 2023 life-table scenario.')
