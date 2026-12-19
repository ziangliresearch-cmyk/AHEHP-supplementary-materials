"""Run from any directory with Python >=3.10 and NumPy >=1.24. Creates results/ beside this file."""
from pathlib import Path
from dataclasses import replace
import csv,json,math
import numpy as np
from model import *

OUT=Path(__file__).with_name('results')
OUT.mkdir(exist_ok=True)
F=lambda x:float(np.asarray(x).item())
def scalar_dic(d):return {k:F(v) for k,v in d.items()}
def csvout(name,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def scalar_arms(cfg,age=57):
    return {a:scalar_dic(run(a,cfg,age)[0]) for a in ARMS}
def pair(res,a,b):
    dc=res[a]['cost']-res[b]['cost'];dq=res[a]['qaly']-res[b]['qaly']
    return dict(dc=dc,dq=dq,nmb=WTP*dq-dc,icer=(dc/dq if dc>0 and dq>0 else None))
def cumulative(cfg,months):
    years=months/12; whole=int(years);fraction=years-whole
    _,r=run('U',cfg,n_years=whole+bool(fraction),yearly=True)
    return F(sum(k['htn'] for k in r[:whole])+(fraction*r[-1]['htn'] if fraction else 0.))
def calibrate(target,months):
    lo,hi=.001,3.
    for i in range(38):
        mid=(lo+hi)/2
        if cumulative(Settings(htn_scale=mid),months)<target:lo=mid
        else:hi=mid
    return (lo+hi)/2

primary_scale=calibrate(.324,28); worker_scale=calibrate(.1405,48)
base=Settings(htn_scale=primary_scale)
stroke_target=(1-.11)*(1-.17)
stroke_fitted=fit_stroke_survival(base,stroke_target)
results=scalar_arms(base)
csvout('arm_totals',[dict(arm=a,**results[a]) for a in ARMS])
pairs=[('B','U'),('W','U'),('B','W')]
cases=[
 ('reference',{}),('year-one diagnoses at least observed week-52 medication prevalence',{'medication_floor':True}),('walking-specific direct benefit of 0.002 QALY per eligible practice-year',{'direct_utility':(0,.002,0)}),('full diagnostic catch-up at start of year 2',{'retention':(),'catch_up':1.}),('one year, no extra catch-up',{'retention':(),'catch_up':0.}),('one year, half catch-up',{'retention':(),'catch_up':0.5}),('higher Baduanjin persistence',{'retention':(.55,.25),'walking_retention':(.396,.396*.398)}),('Sydney questionnaire nonresponders assumed to stop',{'retention':(108/344,43/344)}),('Sydney questionnaire exact responder fractions',{'retention':(108/273,43/273)}),('low persistence',{'retention':(.20,.08)}),('50% of BP contrast among continuing practitioners',{'late_bp_multiplier':.5}),('greater per-continuer BP contrast',{'late_bp_multiplier':1/.85}),('differential persistence favoring walking',{'walking_retention':(.60,.30)}),('urban two-year external anchor',{'htn_scale':calibrate(.30,24)}),('uncalibrated Chien',{'htn_scale':1.}),('alternative 4-year occupational anchor',{'htn_scale':worker_scale}),
 ('no direct hypertension utility loss; no hypertension management or later drug saving',{'htn_cost_mult':0}),
 ('half hypertension management and treatment package',{'htn_cost_mult':.5}),('no differential first-year medication',{'no_drugdifference':True}),
 ('50% transfer to incident hypertension',{'progression':.5}),('no causal effect on incident hypertension',{'progression':0.}),
 ('new hypertension pathway only',{'direct':False}),('no first-year CVD effect',{'cuff_lag':0.}),
 ('no causal BP effect on any transition',{'progression':0.,'transfer':0.}),
 ('hypertension utility gap 0.02',{'gap':.02}),('Liang utility gap 0.131',{'gap':.131}),
 ('fade through year 5',{'years':4,'retention':None,'catch_up':0.}),('ambulatory SBP only, reference persistence',{'ambulatory':True}),('immediate year-1 cessation and 24-hour ambulatory SBP',{'retention':(),'catch_up':1.,'ambulatory':True}),
 ('no devices; common 1 mmHg loss',{'watch':0.,'shifts':(1.,1.,1.)}),
 ('no devices; greatest loss in B',{'watch':0.,'shifts':(.5,1.,3.)}),
 ('no devices; greatest loss in W',{'watch':0.,'shifts':(.5,3.,1.)}),
 ('no devices; greatest loss in U',{'watch':0.,'shifts':(3.,1.,1.)}),
 ('ten-person classes',{'group':10}),('forty-person classes',{'group':40}),
 ('low-risk profile',{'absolute_risk':'low'}),('high-risk profile',{'absolute_risk':'high'}),
 ('lower background mortality target',{'natural_scale':.85}),('higher background mortality target',{'natural_scale':1.15}),
 ('constant excess mortality',{'late_excess':1.}),('no excess after year 5',{'late_excess':0.}),
 ('higher newly hypertensive BP: Liang 156.21/92.48',{'post_bp':(156.21,92.48)}),
 ('no BP jump at diagnosis',{'post_bp':tuple(MEAN_BP)}),('event disutility 50% larger',{'state_utility_mult':1.5}),
 ('heart failure chronic cost fivefold',{'hf_post_mult':5.}),('unrelated medical expenditure: CNY 5000 per life-year',{'future':5000.}),
 ('unrelated expenditure upper illustration: CNY 20000 per life-year',{'future':20000.}),
 ('unrelated expenditure: Chinese age pattern, CNY 5000 at 55-59',{'future':5000.,'age_patterned_future':True}),
 ('discount 0%',{'discount':0.}),('discount 3%',{'discount':.03}),('discount 5%',{'discount':.05}),
 ('joint: small groups, no devices, low transfer, low management costs',{'group':10,'watch':0.,'shifts':(.5,1.,2.5),'progression':.25,'transfer':.5,'htn_cost_mult':.5}),
 ('joint: occupational anchor, no progression benefit, high delivery costs',{'htn_scale':worker_scale,'group':10,'watch':0.,'shifts':(.5,1.,2.5),'progression':0.,'transfer':.5,'prog_mult':1.5,'htn_cost_mult':.5}),
 ('joint: lower risk, no devices, low transfer',{'absolute_risk':'low','watch':0.,'shifts':(.5,1.,3.),'progression':.25,'transfer':.5}),
 ('joint: full groups, equal device loss, fade through year 5',{'group':40,'watch':0.,'shifts':(1.,1.,1.),'years':4,'retention':None,'catch_up':0.})]
cases.extend([
 ('review post-stroke multiplier only',{'chronic_stroke_mi_ratios':(.79,.950/.983)}),
 ('review post-MI multiplier only',{'chronic_stroke_mi_ratios':(.846/.983,.83)}),
 ('review post-stroke and post-MI multipliers',{'chronic_stroke_mi_ratios':(.79,.83)}),
 ('review acute and chronic multipliers',{'acute_stroke_mi_ratios':(.81,.82),'chronic_stroke_mi_ratios':(.79,.83)}),
 ('older UK post-stroke severity mix',{'chronic_stroke_mi_ratios':(.63,.83)}),
 ('stroke survival aligned to Chinese cohort denominator',{'stroke_excess_multiplier':stroke_fitted}),
 ('joint aligned survival and review chronic utilities',{'stroke_excess_multiplier':stroke_fitted,'chronic_stroke_mi_ratios':(.79,.83)}),
 ('Baduanjin-specific direct benefit of 0.002 QALY per eligible practice-year',{'direct_utility':(0,0,.002)}),
 ('both structured programs gain 0.002 QALY per eligible practice-year',{'direct_utility':(0,.002,.002)}),
 ('WHO GHE 2023 China life table (released October 2026)',{'life_table':'_who2023'})
])
sc=[]
for name,changes in cases:
    res=results if not changes else scalar_arms(replace(base,**changes))
    best=max(ARMS,key=lambda a:WTP*res[a]['qaly']-res[a]['cost'])
    sc.append(dict(scenario=name,best=best,**{k+'_'+a+b:v for a,b in pairs for k,v in pair(res,a,b).items()}))
csvout('structural_scenarios',sc)

def normal_errors(rng,n,rho_time=.75,rho_bp=.5):
    shared=rng.normal(size=(3,2,1,n)); e=rng.normal(size=(3,2,6,n))
    raw=shared*np.sqrt(rho_time)+e*np.sqrt(1-rho_time)
    raw[:,1]=rho_bp*raw[:,0]+np.sqrt(1-rho_bp**2)*raw[:,1]
    return raw
def psa(n=5000,rt=.75,rb=.5,seed=2701,**structure):
    rng=np.random.default_rng(seed);err=normal_errors(rng,n,rt,rb)
    def lognoise(cv):
        sig=np.sqrt(np.log(1+cv*cv));return np.exp(rng.normal(-sig*sig/2,sig,n))
    c=replace(replace(base,**structure),htn_scale=base.htn_scale*lognoise(.25),cvd_scale=lognoise(.20),prog_mult=lognoise(.25),
              cost_mult=lognoise(.20),htn_cost_mult=lognoise(.30),state_utility_mult=lognoise(.15))
    return {a:run(a,c,errors=err)[0] for a in ARMS}
def psa_stats(draws):
    sums=[];ceac=[]
    for a,b in pairs:
        v=pair_draws(draws,a,b)
        r={'pair':a+b}
        for key,x in v.items():
            r[key+'_mean']=np.mean(x);r[key+'_025'],r[key+'_975']=np.quantile(x,[.025,.975])
            r[key+'_positive']=np.mean(x>0)
        sums.append(r)
    for k in [0,5000,10000,25000,50000,WTP,199330]:
        best=np.argmax(np.stack([k*(draws[a]['qaly']-draws['U']['qaly'])-(draws[a]['cost']-draws['U']['cost']) for a in ARMS]),axis=0)
        ceac.append(dict(threshold=k,**{a:np.mean(best==i) for i,a in enumerate(ARMS)}))
    return sums,ceac
def pair_draws(ds,a,b):
    dc=ds[a]['cost']-ds[b]['cost'];dq=ds[a]['qaly']-ds[b]['qaly'];return {'dc':dc,'dq':dq,'nmb':WTP*dq-dc}
ds=psa()
ps,ceac=psa_stats(ds);csvout('psa_summary',ps);csvout('ceac',ceac)
draws={a+b:pair_draws(ds,a,b) for a,b in pairs}
csvout('paired_draws',[{k+'_'+ab:values[k][i] for ab,values in draws.items() for k in ('dc','dq')} for i in range(5000)])
corr=[]
for rt,rb in [(0,0),(.75,.5),(1,.8)]:
    stats,probs=(ps,ceac) if (rt,rb)==(.75,.5) else psa_stats(psa(rt=rt,rb=rb))
    corr.append({'repeat_visit_correlation':rt,'SBP_DBP_correlation':rb,**probs[-2],'Pr_B_higher_QALY_than_W':stats[-1]['dq_positive']})
csvout('psa_dependence',corr)
# Same seed and parameter draws, with week-52 24-hour ambulatory SBP contrasts as the effect input.
amb_stats,amb_ceac=psa_stats(psa(ambulatory=True))
csvout('psa_ambulatory',amb_stats);csvout('ceac_ambulatory',amb_ceac)

# Fixed catchments; successive cohorts age and permanently leave eligibility on an event, diagnosis or death.
# Allocate shared staff time by delivery group. Each arm retains its own per-person costs.
def budget(uptake,cfg,sites=10,replenish=False,pool_mult=1.0):
    # replenish=True: each year enrolls the same number and age-sex mix as year 1 (steady-state entry of newly eligible adults).
    # pool_mult < 1.0 tests practical screening/exclusion losses (e.g., recent medication, smartphone access, comorbidities).
    pool={(int(a),sex):v*w*pool_mult for a,v in DATA['eligible_age'].items() for sex,w in SEX_WEIGHT.items()}
    initial=dict(pool)
    yr={a:np.zeros((5,2)) for a in ARMS}
    rows=[]
    for t in range(5):
        source=initial if replenish else pool
        en={age:num*uptake for age,num in source.items()};n=sum(en.values())
        classes=sites*math.ceil(n/sites/cfg.group-1e-12) if n else 0
        for a in ARMS:
            wh,ws=DATA['management_wage'],DATA['coach_wage']
            fixed=2*wh+(12*wh if a!='U' else 0)+(6*ws if a=='B' else 0)
            gross=(fixed*classes+(5+(.5*wh if a!='U' else 0))*n)*cfg.prog_mult+cfg.watch*n
            yr[a][t,0]=gross
        for (age,sex),num in list(source.items()):
            for a in ARMS:
                _,trace=run_sex(a,sex,cfg,age if replenish else age+t,5-t,yearly=True)
                for j,r in enumerate(trace):yr[a][t+j,1]+=en[age,sex]*F(r['medical'])
                if a=='U':stay=F(trace[0]['eligible'])
            if not replenish:pool[age,sex]=(num-en[age,sex])*stay
        rows.append(dict(uptake=uptake,sites=sites,capacity=cfg.group,watch=cfg.watch,pool_mult=pool_mult,year=t+1,enrolled=n,classes=classes,mean_size=n/classes if classes else 0.))
    for i,row in enumerate(rows):
        for a in ARMS:
            row['gross_'+a]=yr[a][i,0]
            row['medical_'+a]=yr[a][i,1]
            row['net_'+a+'vU']=sum(yr[a][i]-yr['U'][i])
    return rows
bud=[]
for u,g,sites,watch,pm in [(.05,20,10,100,1.0),(.1,20,10,100,1.0),(.2,20,10,100,1.0),(.1,10,10,100,1.0),(.1,20,30,100,1.0),(.1,20,10,0,1.0),(.1,20,10,100,.75),(.1,20,10,100,.50),(.1,40,10,100,1.0)]:
    bud+=budget(u,replace(base,group=g,watch=watch),sites,pool_mult=pm)
csvout('budget_by_year',bud)
replenished=budget(.1,base,10,replenish=True)
csvout('budget_replenished',replenished)
time=[]
for f in (0,.25,.5,1.):
    for wb,ww in ((b,w) for b in (-2.60,0.,2.60,5.19,10.38) for w in (-2.60,0.,2.60,5.19,10.38)):
        tc={a:results[a]['cost']+5.19*results[a]['startup_hours']+f*{'B':wb,'W':ww,'U':0}[a]*results[a]['exercise_hours'] for a in ARMS}
        nmb={a:WTP*(results[a]['qaly']-results['U']['qaly'])-(tc[a]-tc['U']) for a in ARMS}
        time.append(dict(additional_share=f,net_hour_B=wb,net_hour_W=ww,best=max(nmb,key=nmb.get),inmb_BU=nmb['B'],inmb_WU=nmb['W'],inmb_BW=nmb['B']-nmb['W']))
csvout('participant_time',time)
def conditional_le(j,age,follow):
    # Surviving the first event year contributes the full first year. Death within that year contributes half.
    cond=1.;survival=1.
    for sex,wt in SEX_WEIGHT.items():
        _,rr=run_sex('U',sex,base,age+1,follow-1,initial=j,yearly=True)
        old=1.
        for row in rr:
            after=F(row['alive']);cond+=wt*(old+after)/2;old=after
        survival+=wt*(old-1)
    return cond,.5*CF[j]+(1-CF[j])*cond,(1-CF[j])*survival
post=[]
for age in [57,67,69,72]:
    for j,name in enumerate(EVENTS):
        cond,unc,_=conditional_le(j,age,100-age)
        post.append(dict(age=age,event=name,LE_conditional=cond,LE_including_acute=unc,survival1=1-CF[j],
                         survival3=conditional_le(j,age,3)[2],survival5=conditional_le(j,age,5)[2]))
csvout('event_survival',post)
scalecheck={}
for label,cfg in [('uncalibrated',Settings()),('primary',base),('occupational',replace(base,htn_scale=worker_scale))]:
    scalecheck[label]=dict(scale=cfg.htn_scale,at28months=cumulative(cfg,28),at4years=cumulative(cfg,48))
def cvd10(age,sex):
    _,trace=run_sex('U',sex,base,age,10,yearly=True)
    v,_=run_sex('U',sex,base,age,10)
    return F(v['stroke']+v['MI'])
def le_table(age,sex):
    alive=1.;ly=0.
    for a in range(age,100):
        end=alive*np.exp(-life_h(a,sex));ly+=(alive+end)*.5;alive=end
    return ly
vld={'hypertension':scalecheck,'life_table':sum(w*le_table(57,s) for s,w in SEX_WEIGHT.items()),
     'U_le':results['U']['ly_raw'],'ten_year_stroke_MI_age60':{s:cvd10(60,s) for s in SEX_WEIGHT}}
for s in SEX_WEIGHT:
    for age in range(40,100):
        hz=incident_hazards(age,s,base)
        f=(event_probs(hz)*CF[:,None]).sum();qb=other_mortality(age,s,hz,1.)
        assert abs(F(qb)+(1-F(qb))*float(f)-(1-np.exp(-life_h(age,s))))<1e-10
vld['other_mortality_residual_exact_ages_40_99']=True
vld['stroke_alignment']={'age_at_index':67,'observed_day28_survival':.89,
    'observed_year5_given_day28':.83,'target_year5_from_index':stroke_target,
    'base_year5_from_index':index_stroke_survival(base),'excess_multiplier':stroke_fitted,
    'fitted_year5_from_index':index_stroke_survival(replace(base,stroke_excess_multiplier=stroke_fitted))}
assert abs(vld['stroke_alignment']['fitted_year5_from_index']-stroke_target)<1e-10
assert abs(vld['hypertension']['primary']['at28months']-.324)<1e-9
for a in ARMS:
    res_arm=results[a]
    assert abs(res_arm['qaly']-(res_arm['survival_qaly']-res_arm['event_loss']-res_arm['hypertension_loss']))<1e-9
assert np.max(abs(draws['BU']['dq']-draws['WU']['dq']-draws['BW']['dq']))<1e-10
assert np.max(abs(draws['BU']['dc']-draws['WU']['dc']-draws['BW']['dc']))<1e-8
for a in ARMS:
    c=replace(base,transfer=0.,progression=0.)
    assert abs(scalar_dic(run(a,c)[0])['qaly']-results['U']['qaly'])<1e-9
summary={'validation':vld,'base':results,'scenarios':sc,'psa':ps,'ceac':ceac,'event_survival':post,'budget':bud,'time':time,'correlation':corr,
         'psa_ambulatory':amb_stats,'ceac_ambulatory':amb_ceac,'budget_replenished':replenished}
(OUT/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
print('Reference incidence scale',primary_scale,'alternative',worker_scale)
for a,b in pairs: print(a+b,pair(results,a,b))
print('PSA:',[(r['pair'],round(r['nmb_positive'],4)) for r in ps],ceac[-2]);print('Validation',vld)
