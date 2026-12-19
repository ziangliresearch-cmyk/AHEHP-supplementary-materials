"""Nine-state Markov cohort model adapted from Liang et al. (2023) for the BLESS decision problem."""
from dataclasses import dataclass
from pathlib import Path
import json
import numpy as np

DATA = json.loads(Path(__file__).with_name('inputs.json').read_text())
ARMS = ('U','W','B')
EVENTS = ('stroke','MI','HF')
CF = np.array([.1456,.17,.138])
NAMES = ('program','first_year_medication','htn_management','acute_cost','chronic_cost','future_cost',
         'qaly','ly','ly_raw','htn','stroke','MI','HF','pre_py','hypertensive_py',
         'survival_qaly','hypertension_loss','event_loss','exercise_hours','startup_hours','common_device','catchup_cases','renewal_units','renewal_spend','reminder_hours')
WTP=99665.
SEX_WEIGHT={'F':.648,'M':.352}
MEAN_BP=np.average(DATA['office_baseline_BUW'],axis=1,weights=DATA['sample_BUW'])

@dataclass
class Settings:
    years: int=1                 # last year with an observed or extrapolated effect; 1 = evidence horizon
    gap: float=0.0               # absolute uncomplicated hypertension utility decrement
    group: int=20
    watch: float=100.
    shifts: tuple=(0.,0.,0.)     # actual arm-specific SBP increase on removal, U/W/B, mmHg
    transfer: float=1.0
    progression: float=1.0       # causal transfer for new hypertension, separate from event effects
    cvd_scale: float=1.0
    htn_scale: float=1.0
    natural_scale: float=1.0
    late_excess: float=.5
    direct: bool=True
    post_bp: tuple=(145.,90.)
    discount: float=.045
    monitor: float=2*.25*DATA['management_wage']
    prog_mult: float=1.
    cost_mult: float=1.
    htn_cost_mult: float=1.
    state_utility_mult: float=1.
    # Ratios to the event-free norm for the same age. Heart failure stays at the reference value.
    chronic_stroke_mi_ratios: tuple=(.846/.983,.950/.983)
    acute_stroke_mi_ratios: tuple=(.779/.983,.820/.983)
    stroke_excess_multiplier: float=1.
    age_patterned_future: bool=False
    future: float=0.
    hf_post_mult: float=1.
    cuff_lag: float=1.          # first-year translation to clinical events
    hypertension_lag: float=1.
    direct_utility: tuple=(0.,0.,0.)  # per effect-weighted year, U/W/B
    htn_exposure: float=1.       # hypothetical baseline progression heterogeneity
    # Fraction of the outstanding diagnosis gap closed when practice ends.
    catch_up: float=1.0
    retention: tuple | None=(0.396, 0.396*0.398)
    walking_retention: tuple | None=None
    support_years: int=0
    support_fee: float=50.0+DATA['management_wage']/3
    reminder_hours: float=1/3
    late_bp_multiplier: float=1.0
    medication_floor: bool=False
    no_drugdifference: bool=False
    absolute_risk: str='reference'
    ambulatory: bool=False
    life_table: str=''           # '' = WHO 2021 China life table (base); '_who2023' = WHO GHE 2023 release (sensitivity)

def quant(age,mapping):
    ages=sorted(map(int,mapping))
    return mapping[str(max([a for a in ages if a<=age],default=ages[0]))]

def life_h(age,sex,table=''):
    if age>=85: return DATA['life_table_85_hazard'+table][sex]
    return -np.log1p(-quant(age,DATA['life_table_5q'+table][sex]))/5

def costs(arm,cfg):
    wh,ws=DATA['management_wage'],DATA['coach_wage']
    fixed=2*wh+(12*wh if arm!='U' else 0)+(6*ws if arm=='B' else 0)
    variable=5+(.5*wh if arm!='U' else 0)
    return (fixed/cfg.group+variable)*cfg.prog_mult+cfg.watch

def clinic_effects(arm, errors=None):
    """Trial reported contrasts; uncertainties derive from arm-specific change intervals."""
    out=[]
    for k,outcome in enumerate(['office_SBP','office_DBP']):
        curve=[np.zeros(1) if errors is None else np.zeros(errors.shape[-1])]
        for j,row in enumerate(DATA[outcome]):
            point={'B':row['B-U'][0],'W':row['B-U'][0]-row['B-W'][0],'U':0.}[arm]
            if errors is not None:
                ses=[(ci[2]-ci[1])/3.92 for ci in row['arms_BUW']]
                a=['B','U','W'].index(arm)
                point=point+errors[a,k,j]*ses[a]-errors[1,k,j]*ses[1]
            curve.append(np.broadcast_to(point,curve[0].shape))
        curve=np.array(curve)
        avg=np.sum((curve[:-1]+curve[1:])*.5*np.diff(DATA['weeks'])[:,None]/52,axis=0)
        out.append((avg,curve[-1]))
    return out

def wane(t,years):
    if t==0:return 1.
    return max(0.,1-t/years) if years>1 else 0.

def incident_hazards(age,sex,cfg):
    table=DATA['stroke_incidence']
    anchors=sorted(map(int,table))
    stroke=np.exp(np.interp(age,anchors,[np.log(table[str(a)]) for a in anchors]))/1e5
    stroke*= (568.8 if sex=='M' else 440.9)/505.3*quant(age,DATA['HN_scaling'])
    mi=stroke*quant(age,DATA['MI_stroke_ratio'][sex])
    idx=0 if age<65 else 1 if age<80 else 2
    hf=({'M':[175,960,1575],'F':[140,824,1713]}[sex][idx])/1e5
    return np.array([stroke,mi,hf])[:,None]*cfg.cvd_scale

def htn_hazard(age,sex):
    # Chien et al. (2011) Table 2 biochemical Weibull AFT model: sex indicator is 1 for women vs. 0 for men (+0.037).
    # Historical Liang et al. (2023) reconstruction retains its original coding in benchmark.py.
    sbp,dbp=MEAN_BP
    scale=(.037*(1 if sex=='F' else 0)-.01*age-.036*24.01-.028*sbp-.013*dbp
           -.035*6.25-.001*99.91-.038*5.07+8.604)
    return np.exp((np.log(10)-scale)/.589)/10

def event_rr(s,d):
    # Stroke and coronary slopes of Liang's code; the HF SBP slope operates on a rare-event hazard approximation.
    return np.stack(np.broadcast_arrays(np.exp(.016*s+.017*d),np.exp(.0229901*s),np.exp(.00804*s)))

def event_probs(hz):
    total=hz.sum(axis=0)
    return hz*(-np.expm1(-total))/np.maximum(total,1e-30)

def other_mortality(age,sex,hz,scale,table=''):
    # First draw residual death, then incident CVD in the survivors. Match their total fatal probability.
    fatal=np.sum(event_probs(hz)*CF[:,None],axis=0)
    target=-np.expm1(-life_h(age,sex,table)*scale)
    return np.maximum(0.,(target-fatal)/(1-fatal))

def chronic_haz(age,sex,table=''):
    # Annual all-cause hazards conditional on surviving the index year.
    rates=-np.log([(.83/.96)**.25,(.69/.83)**.25,(.718/.863)**.5])
    ref=np.array([sum(w*life_h(a,s,table) for s,w in SEX_WEIGHT.items()) for a in (67,69,72)])
    return life_h(age,sex,table),np.maximum(0.,rates-ref)

def drug_year(arm):
    shares=np.r_[0,np.array(DATA['drug_pct'][arm])/100]
    return np.sum((shares[1:]+shares[:-1])*.5*np.diff(DATA['weeks'])/52)

def _course(arm,sex,cfg,age0,n_years,errors,initial,yearly,duration,control):
    bps=clinic_effects(arm,errors)
    n=bps[0][0].size
    z=lambda:np.zeros(n)
    p=np.ones(n); h=z()
    # At cycle close: acute survivors; four annual bookkeeping slots preserve time since event;
    # all slots after the acute period belong to the same three clinical post-event states.
    history=np.zeros((3,5,n))
    if initial is not None:
        p.fill(0)
        history[initial,0]=1
    total={k:z() for k in NAMES}
    total['program']+=costs(arm,cfg); total['common_device']+=cfg.watch
    total['startup_hours']+=1+(4 if arm=='B' else 0)+(.5 if arm!='U' else 0)
    rows=[]
    yrs=min(n_years if n_years is not None else 100-age0,100-age0)
    for t in range(yrs):
        age=age0+t
        catch=z()
        stop_cycle = 1 if duration is None else duration
        if control and t == stop_cycle and cfg.catch_up:
            reference = control[t-1]
            target = reference['hypertensive']/(reference['eligible']+reference['hypertensive'])
            catch = cfg.catch_up*np.maximum(0.,(p+h)*target-h)
            p=p-catch; h=h+catch
        survival_before=p+h+history.sum(axis=(0,1))
        weight=wane(t,cfg.years) if duration is None else float(t < duration)
        bp_weight=weight*(cfg.late_bp_multiplier if t else 1.)
        a=ARMS.index(arm)
        jump=cfg.shifts[a]*weight
        s=bps[0][int(t>0)]*bp_weight+jump
        d=bps[1][int(t>0)]*bp_weight+.5*jump
        if cfg.ambulatory:
            # A separate endpoint scenario. No ambulatory DBP effect imposed.
            # Probabilistic runs add arm-level week-52 change uncertainty (BLESS Figure 3), as for office BP.
            point=np.full(n,{'U':0.,'B':-3.3,'W':-2.6}[arm])
            if errors is not None and arm!='U':
                ses=[(ci[2]-ci[1])/3.92 for ci in DATA['ambulatory_SBP_52w_arms_BUW']]
                a_idx=['B','U','W'].index(arm)
                point=point+errors[a_idx,0,-1]*ses[a_idx]-errors[1,0,-1]*ses[1]
            s=point*bp_weight+jump
            d=np.zeros(n)
        hz=incident_hazards(age,sex,cfg)
        # Reference no-event residual is invariant to the intervention or risk-profile multiplier.
        qb=other_mortality(age,sex,hz,cfg.natural_scale,cfg.life_table)
        # Illustrative profiles anchored to published Liang risk-factor means; scenario use only.
        bmi,tc,glucose,smoke,dm={'reference':(24.01,192.14,99.91,.3133,.0268),
                                 'low':(22,170,90,0,0),'high':(28,240,125,1,1)}[cfg.absolute_risk]
        delta_bmi,delta_tc,delta_fg=bmi-24.01,tc-192.14,glucose-99.91
        profile_mult=np.exp([.003*delta_tc+.005*delta_fg,
                             .0105563*delta_tc+.1269031*delta_bmi+.8426276*(smoke-.3133),
                             .2244*(dm-.0268)])
        event_hz=hz*profile_mult[:,None]
        inc_s=s*cfg.transfer*(cfg.cuff_lag if t==0 else 1.)*cfg.direct
        inc_d=d*cfg.transfer*(cfg.cuff_lag if t==0 else 1.)*cfg.direct
        probs_p=event_probs(event_hz*event_rr(inc_s,inc_d))
        probs_h=event_probs(event_hz*event_rr(cfg.post_bp[0]-MEAN_BP[0],cfg.post_bp[1]-MEAN_BP[1]).reshape(3,1))
        ep=p*(1-qb)*probs_p
        eh=h*(1-qb)*probs_h
        events=ep+eh
        no_p=p*(1-qb)-ep.sum(axis=0)
        no_h=h*(1-qb)-eh.sum(axis=0)
        hp=htn_hazard(age,sex)*cfg.htn_scale*cfg.htn_exposure*np.exp((.036*delta_bmi+.001*delta_fg)/.589)*np.exp((.028*s+.013*d)/.589*cfg.progression*(cfg.hypertension_lag if t==0 else 1.))
        diagnosed=no_p*(-np.expm1(-hp))
        if cfg.medication_floor and t==0:
            minimum=p*DATA['drug_pct'][arm][-1]/100
            diagnosed=np.minimum(no_p,np.maximum(diagnosed,minimum))
        newp=no_p-diagnosed; newh=no_h+diagnosed
        acute=events*(1-CF[:,None])
        popmort,excess=chronic_haz(age,sex,cfg.life_table)
        excess[0] *= cfg.stroke_excess_multiplier
        late=np.array([1.,1.,1.,1.,cfg.late_excess])
        endhist=history*np.exp(-(popmort+excess[:,None]*late)[...,None])
        person=(history+endhist)*.5
        chronic_py=person.sum(axis=1)
        survival_after=newp+newh+acute.sum(axis=0)+endhist.sum(axis=(0,1))
        ly=(survival_before+survival_after)*.5
        # The period before incident events is assigned to its origin; surviving incident cases get half an acute year.
        py_h=.5*(h+newh); py_p=.5*(p+newp)
        # Endpoint occupancy weights sum to LY, including all prior-event survivors.
        assert np.max(abs(ly-py_h-py_p-.5*acute.sum(axis=0)-chronic_py.sum(axis=0)))<1e-9
        assert min(newp.min(),newh.min(),survival_after.min())>=-1e-11
        assert (survival_after<=survival_before+1e-9).all()
        norm=quant(age,DATA['age_utility'])
        acu=np.array([*cfg.acute_stroke_mi_ratios,.63/.983])
        chronic=np.array([*cfg.chronic_stroke_mi_ratios,.73/.983])
        event_loss=norm*((.5*acute*(1-acu[:,None])+chronic_py*(1-chronic[:,None])).sum(axis=0))*cfg.state_utility_mult
        h_loss=py_h*cfg.gap
        q=ly*norm-event_loss-h_loss+cfg.direct_utility[a]*weight*py_p
        medication=(drug_year('U' if cfg.no_drugdifference else arm)*(DATA['annual_drug']+cfg.monitor)*survival_before if t==0 else 0.)
        management=(py_h*DATA['annual_management'] if t==0 else py_h*(DATA['annual_management']+DATA['annual_drug']))*cfg.htn_cost_mult
        # Year 1 monitored medication among all enrollees; remove the modeled two visits for shared HTN person-time
        # to avoid double counting monitoring of treated cases in the same year (bounded by both person-times).
        if t==0:
            medication-=np.minimum(py_h,drug_year('U' if cfg.no_drugdifference else arm)*survival_before)*cfg.monitor
        cacute=(events*np.array(DATA['acute_costs'])[:,None]).sum(axis=0)
        cc=(chronic_py*np.array(DATA['post_costs'])[:,None]*np.array([1,1,cfg.hf_post_mult])[:,None]).sum(axis=0)
        offered=p.copy() if arm!='U' and 1<=t<=cfg.support_years else z()
        v={'catchup_cases':catch,'renewal_units':offered,'renewal_spend':offered*cfg.support_fee,'reminder_hours':offered*cfg.reminder_hours,'first_year_medication':medication*cfg.cost_mult,'htn_management':management*cfg.cost_mult,'acute_cost':cacute*cfg.cost_mult,'chronic_cost':cc*cfg.cost_mult,
           'qaly':q,'ly':ly,'ly_raw':ly,'htn':diagnosed+catch,'stroke':events[0],'MI':events[1],'HF':events[2],
           'pre_py':py_p,'hypertensive_py':py_h,'survival_qaly':ly*norm,'hypertension_loss':h_loss,'event_loss':event_loss,
           'exercise_hours':(130*weight*py_p if arm!='U' else 0.),'future_cost':ly*cfg.future*(quant(age,DATA['future_age_profile'])/773.4 if cfg.age_patterned_future else 1.)}
        disc=(1+cfg.discount)**(-t-.5)
        raw={'ly_raw','htn','stroke','MI','HF','catchup_cases'}
        for k,val in v.items():total[k]+=val*(1 if k in raw else disc)
        if yearly:
            rows.append({'eligible':newp.copy(),'hypertensive':newh.copy(),'alive':survival_after.copy(),'medical':sum(v[k] for k in ['first_year_medication','htn_management','acute_cost','chronic_cost','future_cost']),
                         'practice_hours':np.broadcast_to(v['exercise_hours'],p.shape).copy(),'management':management*cfg.cost_mult,'htn':(diagnosed+catch).copy(),'catchup':catch.copy(),'renewals':offered.copy(),'first_events':events.sum(axis=0).copy()})
        p,h=newp,newh
        history[:,4]=endhist[:,4]+endhist[:,3]
        history[:,1:4]=endhist[:,:3]; history[:,0]=acute
    total['cost']=sum(total[k] for k in ['program','renewal_spend','first_year_medication','htn_management','acute_cost','chronic_cost','future_cost'])
    return total,rows

def run_sex(arm,sex,cfg,age0=57,n_years=None,errors=None,initial=None,yearly=False):
    """Mix enrollment strata by the time of stopping, without extra clinical states."""
    if not 0 <= cfg.catch_up <= 1:
        raise ValueError('catch_up must lie in [0, 1]')
    if arm=='U' or initial is not None:
        return _course(arm,sex,cfg,age0,n_years,errors,initial,yearly,None,[])
    schedule=cfg.walking_retention if arm=='W' and cfg.walking_retention is not None else cfg.retention
    if schedule is None:
        strata=[(None,1.)]
        last_stop=1
    else:
        survival=[1.,*schedule,0.]
        masses=np.subtract(survival[:-1],survival[1:])
        if np.any(masses<0) or not np.all(np.isfinite(masses)):
            raise ValueError('retention must be non-increasing in [0, 1]')
        strata=[(t,float(w)) for t,w in enumerate(masses,1) if w>0]
        last_stop=len(survival)-1
    horizon=min(100-age0,100-age0 if n_years is None else n_years)
    control=[]
    if cfg.catch_up and horizon>1:
        _,control=_course('U',sex,cfg,age0,min(last_stop,horizon-1),errors,None,True,None,[])
    totals=None
    annual=None
    for duration,share in strata:
        values,rows=_course(arm,sex,cfg,age0,n_years,errors,None,yearly,duration,control)
        if totals is None:
            totals={k:share*v for k,v in values.items()}
            annual=[{k:share*v for k,v in row.items()} for row in rows]
        else:
            for k,v in values.items():totals[k]+=share*v
            for dest,row in zip(annual,rows):
                for k,v in row.items():dest[k]+=share*v
    return totals,annual

def run(arm,cfg,age0=57,n_years=None,errors=None,yearly=False):
    res=[run_sex(arm,s,cfg,age0,n_years,errors,yearly=yearly) for s in SEX_WEIGHT]
    out={k:sum(w*x[0][k] for w,x in zip(SEX_WEIGHT.values(),res)) for k in res[0][0]}
    timeline=[{k:sum(w*x[1][i][k] for w,x in zip(SEX_WEIGHT.values(),res)) for k in res[0][1][i]} for i in range(len(res[0][1]))]
    return out,timeline


def index_stroke_survival(cfg, age=67, years=5):
    """Survival from stroke onset, keeping the index year's case fatality."""
    survival = 0.
    for sex,share in SEX_WEIGHT.items():
        _, timeline = run_sex('U',sex,cfg,age+1,years-1,initial=0,yearly=True)
        survival += share*(timeline[-1]['alive'].item() if timeline else 1.)
    return (1-CF[0])*survival

def fit_stroke_survival(cfg, target):
    """Fit a nonnegative multiplier of the chronic stroke excess at age 67."""
    from dataclasses import replace
    lo, hi = 0., 1.
    def projected(multiplier):
        return index_stroke_survival(replace(cfg,stroke_excess_multiplier=multiplier))
    if not (0 < target <= projected(lo)):
        raise ValueError('Target outside feasible onset-survival range')
    while projected(hi)>target:
        hi *= 2
    for _ in range(40):
        mid=(lo+hi)/2
        if projected(mid)>target:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2
