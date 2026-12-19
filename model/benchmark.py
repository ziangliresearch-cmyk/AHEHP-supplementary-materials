"""Two-arm diagnostic using the published deterministic R equations; never a BLESS model."""
from math import exp,log
from pathlib import Path
import json
data=json.loads(Path(__file__).with_name('liang_benchmark_inputs.json').read_text())
deaths=data['deaths']
params={int(k):v for k,v in data['params'].items()}
assert len(params)==33 and len(deaths)==55
def probs(age, sbp, dbp, high):
    bmi,wbc,fg,ua,fh,tc,dm,smoke,chd,lvh=(24.99,6.32,106.94,5.55,.404,201.22,.066,.3152,.0263,.046) if high else (24.01,6.25,99.91,5.07,.349,192.14,.0268,.3133,.0042,.0180)
    hscale=.037*(.45*2)-.01*age-.036*bmi-.028*sbp-.013*dbp-.035*wbc-.001*fg-.038*ua+8.604
    h=1-exp(-exp((log(10)-hscale)/.589)/10)
    sscale=.073*(age-54.6)-.458*((.45+.55*2)-1.53)+.016*(sbp-125.1)+.017*(dbp-77)+.457*(fh-.2)+1.247*(.0103-.01)+.003*(tc-197.8)+.081*(wbc-6.3)+.005*(fg-109.9)
    s=1-.9783**(exp(sscale)/10)
    fscale=.0412*age+.9026*lvh+.0166*78+.00804*sbp+1.6079*chd+.9714*.004+.2244*dm-9.2087
    f=1-(1-1/(1+exp(-fscale)))**.25
    mscale=.040129*age+.0229901*sbp+.0105563*tc+.1269031*bmi+.8426276*smoke-7
    m=1-.98**(exp(mscale-4.43)/10)
    return h,s,m,f
def calc(exercise, paper_util):
    pre,h,ds,dm,df,ps,pm,pf,dead=1,0,0,0,0,0,0,0,0
    up,uh=(.931,.80) if paper_util else (params[33],params[23])
    cost_pre=params[11] if exercise else 0
    cost=cost_pre+(3923.44/10000 if exercise else 0)
    q=up
    s0,d0=(126.63-6.5,81.8-3.73) if exercise else (126.63,81.8)
    nht=timeht=0
    for t,mort in enumerate(deaths,1):
        age=45+t
        ph,s,m,f=probs(age,s0,d0,False)
        _,hs,hm,hf=probs(age,156.21,92.48,True)
        nht+=pre*ph
        timeht+=t*pre*ph
        new_dead=(1-dead)*mort+ds*params[1]+dm*params[2]+df*params[3]+ps*params[4]+pm*params[5]+pf*params[6]
        pre,h,ds,dm,df,ps,pm,pf,dead=(pre*(1-ph-s-m-f-mort),h*(1-hs-hm-hf-mort)+pre*ph,pre*s+h*hs-ds*(mort+params[1]),pre*m+h*hm-dm*(mort+params[2]),pre*f+h*hf-df*(mort+params[3]),ds+ps*(1-params[4]-mort),dm+pm*(1-params[5]-mort),df+pf*(1-params[6]-mort),dead+new_dead)
        assert abs(sum((pre,h,ds,dm,df,ps,pm,pf,dead))-1)<1e-10
        cost+=(pre*cost_pre+h*(params[8]+params[30])+ds*params[17]+dm*params[18]+df*params[19]+ps*params[20]+pm*params[21]+pf*params[22]+new_dead*params[31])/(1+params[32])**t
        q+=(pre*up+h*uh+ds*params[24]+dm*params[25]+df*params[26]+ps*params[27]+pm*params[28]+pf*params[29])/(1+params[32])**t
    return cost,q,timeht/nht
for paper in (False,True):
    a,b=calc(False,paper),calc(True,paper)
    print(('publication utilities' if paper else 'repository utilities'),a,b,'dC',b[0]-a[0],'dQ',b[1]-a[1],'ICER',(b[0]-a[0])/(b[1]-a[1]))
