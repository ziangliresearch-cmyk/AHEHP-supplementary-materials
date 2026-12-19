"""Check post hoc comparisons from saved outputs without refitting the model."""
import csv
import math
from pathlib import Path
from model import DATA

root = Path(__file__).resolve().parent / 'results'


def read(stem):
    with (root / (stem + '.csv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def get(rows, **criteria):
    subset = [r for r in rows if all(str(val) == r[col] for col, val in criteria.items())]
    if len(subset) != 1:
        raise ValueError(criteria)
    return subset[0]


def close(left, right):
    if not math.isclose(float(left),float(right),rel_tol=1e-10,abs_tol=1e-6):
        raise ValueError((left,right))


def main():
    lifetime, budgets, psa, staff, extra = [
        read('policy_'+s) for s in ('clinical','budget','device_psa','staffing','overheads')]
    anchor = read('planned_pairs')
    for a in anchor:
        ref = get(lifetime, input=('Office' if a['input']=='Office' else 'Ambulatory_52'),
                  scenario='reference', pair=a['pair'])
        for key in ('nmb','dc','dq'):
            close(a[key],ref[key])
    for spec in ('Office','Ambulatory_52'):
        for scen in {r['scenario'] for r in lifetime}:
            pairs = [get(lifetime,input=spec,scenario=scen,pair=p) for p in ['BU','WU','BW']]
            for key in ['dc','dq','nmb']:
                close(float(pairs[0][key])-float(pairs[1][key]),pairs[2][key])
        for arm in ('B','W'):
            b = get(psa,input=spec,arm=arm,band_U='100.0')
            v = get(psa,input=spec,arm=arm,band_U='0.0')
            close(float(b['mean_INMB_vU'])-100.,v['mean_INMB_vU'])
        for pair in ('BU','WU','BW'):
            ref,drug,watch = [get(budgets,input=spec,pair=pair,scenario=s)
                              for s in ('reference','common_year1_medication','band_prescriptions_only')]
            close(ref['delivery'],drug['delivery'])
            close(ref['medical'],watch['medical'])
            close(float(watch['combined'])-float(ref['combined']),
                  0 if pair=='BW' else 100*float(ref['enrolled']))
    for b in budgets:
        close(b['combined'],float(b['medical'])+float(b['delivery']))
    for r in staff:
        s,p = int(r['sites']),int(r['intakes_per_site_year'])
        expected = {(10,1):140,(10,2):160,(10,4):200,(30,1):180,(30,2):300,(30,4):600}
        g = expected[s,p]
        close(g,r['groups'])
        close(6*g,r['instructor_hours_B'])
        cost = 6*g*DATA['coach_wage']
        close(cost,float(r['delivery_B'])-float(r['delivery_W']))
        for spec in ('Office','Ambulatory_52'):
            bw=get(budgets,input=spec,pair='BW',scenario='reference')
            close(cost+float(bw['medical']),r['combined_'+spec+'_BW'])
    for v in extra:
        r=get(staff,sites=v['sites'],intakes_per_site_year=1,monitoring='per_group')
        close(float(v['break_even_instructor_hours_per_group'])*float(v['groups'])*
              DATA['coach_wage'],-float(v['medical_BW']))
        close(float(v['INMB_BW_after'])+float(v['per_enrollee']),
              r['lifetime_inmb_'+v['input']+'_BW'])
    office = read('policy_office_contrasts')
    for code in ('BU','WU','BW'):
        fixed = get(office,baseline_fraction='0.0',pair=code)
        ref = get(lifetime,input='Office',scenario='reference',pair=code)
        close(fixed['nmb'],ref['nmb'])
        close(fixed['five_year_combined'],
              get(budgets,input='Office',scenario='reference',pair=code)['combined'])
    for f in ('0.0','0.5','1.0'):
        arm = [get(office,baseline_fraction=f,pair=k) for k in ('BU','WU','BW')]
        for key in ('nmb','dq','dc','year1_sbp','year1_dbp','five_year_combined'):
            close(float(arm[0][key])-float(arm[1][key]),arm[2][key])
        if not (float(arm[0]['nmb'])>0 and float(arm[1]['nmb'])>0):
            raise ArithmeticError('Office contrast results changed')
    method=read('policy_site_allocation')
    for r in method:
        groups=float(r['expected_groups'])
        close(sum(float(r['groups_year'+str(i)]) for i in range(1,6)),groups)
        close(float(r['instructor_hours']),groups*6)
        close(float(r['health_worker_hours']),14*groups+1122)
        # Second implementation with binomial coefficients.
        count=0.
        m=int(r['sites'])
        for i in range(1,6):
            n=int(r['enrollment_year'+str(i)])
            count+=m*math.fsum(math.ceil(k/20)*math.comb(n,k)*(m-1)**(n-k)/m**n
                               for k in range(1,n+1))
        close(count,groups)
    print('Verified Appendix A.15 clinical contrasts, staff hours, wristband scenarios and overheads.')


if __name__ == '__main__':
    main()
