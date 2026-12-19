"""Derive per-wave expected eligibility and medical spending for the five-year calculator."""
from model import *
out=Path(__file__).with_name('results')
ref=json.loads((out/'summary.json').read_text())
c=Settings(htn_scale=ref['validation']['hypertension']['primary']['scale'])
pool={(int(a),s):v*w for a,v in DATA['eligible_age'].items() for s,w in SEX_WEIGHT.items()}
waves=[]
for year in range(5):
    n=sum(pool.values())
    by_arm={a:np.zeros(5-year) for a in ARMS}
    for (age,sex),num in list(pool.items()):
        for arm in ARMS:
            _,trace=run_sex(arm,sex,c,age+year,5-year,yearly=True)
            by_arm[arm]+=num*np.array([x['medical'].item() for x in trace])/n
            if arm=='U':stay=trace[0]['eligible'].item()
        pool[age,sex]=num*stay
    waves.append({'year':year+1,'eligible':n,'W':(by_arm['W']-by_arm['U']).tolist(),'B':(by_arm['B']-by_arm['U']).tolist()})
(out/'budget_inputs.json').write_text(json.dumps(waves,indent=2))
