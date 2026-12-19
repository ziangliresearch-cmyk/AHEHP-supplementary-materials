"""Additional post hoc checks in Appendix A.15.

Called once by implementation.py after the reference analyses. Both the lifetime
model and the budget engine are the original functions. For delivery scenarios
only, change the one-time cost after computing clinical events and medical costs.
No efficacy or participation change is attributed to these accounting choices.
"""
from dataclasses import replace
from math import ceil
import numpy as np
from model import ARMS, DATA, MEAN_BP, WTP

# Illustrative CNY amounts, not quoted prices or observed BLESS expenditures.
TRAINING_PER_SITE = 3000.
ROOM_PER_GROUP = 400.
SCHEDULES = (1, 2, 4)
CAPACITY = 20
BAND = 100.
SHARED_CONTACT = 12.
TEACHING = 6.
EDUCATION = 2.
GUIDANCE = .5
MATERIALS = 5.


def generate(an, primary, reference, seeds, draws):
    """Use the same paired draws and eligibility weights as the primary run."""
    def total(rows, key):
        return sum(row[key] for row in rows)

    def close(a, b):
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-6)

    n = total(reference, 'enrolled')
    groups0 = total(reference, 'classes')
    close(n / groups0, primary.group)
    close(primary.watch, BAND)
    close(groups0, 140)
    wh, wi = DATA['management_wage'], DATA['coach_wage']
    pairs = [('B', 'U'), ('W', 'U'), ('B', 'W')]
    life, device, health, scheduling, fixed = [], [], [], [], []
    budgets, clinical = {}, {}
    for spec, ambulatory in [('Office', False), ('Ambulatory_52', True)]:
        cfg = replace(primary, ambulatory=ambulatory)
        for scenario, opt in [
                ('reference', {}),
                ('no_direct_year1', dict(cuff_lag=0.)),
                ('no_direct_active_years', dict(direct=False)),
                ('medication_floor', dict(medication_floor=True)),
                ('floor_no_bp_jump', dict(medication_floor=True, post_bp=tuple(MEAN_BP))),
                ('common_year1_medication', dict(no_drugdifference=True)),
                ('stop_after_year1', dict(retention=())),
                ('band_prescriptions_only', dict()),
                ('band_prescriptions_only_stop', dict(retention=()))]:
            arms = an.scalar_arms(replace(cfg, **opt))
            if scenario.startswith('band_prescriptions_only'):
                arms['U']['cost'] -= BAND
                arms['U']['program'] -= BAND
            if scenario == 'reference':
                clinical[spec] = arms
            for a, b in pairs:
                res = an.pair(arms, a, b)
                life.append(dict(input=spec, scenario=scenario, pair=a+b,
                                 mean_size=primary.group, **res))
                if scenario in ('common_year1_medication','band_prescriptions_only'):
                    ref = an.pair(clinical[spec], a, b)
                    close(res['dq'], ref['dq'])
                    if scenario.startswith('band'):
                        close(res['nmb'], ref['nmb']-(BAND if b == 'U' else 0.))
                if scenario == 'no_direct_year1' and a+b == 'BU':
                    close(res['nmb'], -16.54398124 if ambulatory else 62.70147877)
        # Equalize the time-weighted first-year exposure for drug/monitoring
        # costs only. Later costs and all state transitions remain endogenous.
        for name, changes in [('reference',{}),
                              ('common_year1_medication',dict(no_drugdifference=True)),
                              ('band_prescriptions_only',{})]:
            if name == 'reference' and not ambulatory:
                rows = reference
            elif name == 'band_prescriptions_only':
                rows = budgets[spec]
            else:
                rows = an.budget(.10, replace(cfg, group=CAPACITY, **changes), sites=10)
            if name == 'reference':
                budgets[spec] = rows
            close(n, total(rows, 'enrolled'))
            close(groups0, total(rows, 'classes'))
            for a, b in pairs:
                gross = total(rows,'gross_'+a) - total(rows,'gross_'+b)
                if name == 'band_prescriptions_only' and b == 'U':
                    gross += BAND*n
                med = total(rows,'medical_'+a) - total(rows,'medical_'+b)
                health.append(dict(input=spec, scenario=name, pair=a+b, sites=10,
                                   groups=groups0, enrolled=n, delivery=gross,
                                   medical=med, combined=gross+med))
        sample = an.psa(n=draws, seed=seeds, group=primary.group, ambulatory=ambulatory)
        for band_u in (BAND, 0.):
            dc = {a:sample[a]['cost']-sample['U']['cost']+(BAND-band_u)
                  for a in ('B','W')}
            inc = {a:WTP*(sample[a]['qaly']-sample['U']['qaly'])-dc[a] for a in dc}
            best = np.stack([np.zeros(draws),inc['W'],inc['B']]).argmax(axis=0)
            probs = np.bincount(best,minlength=3)/draws
            close(sum(probs), 1.)
            if band_u == BAND:
                close(probs[2], .5296 if ambulatory else .8014)
            for j,a in enumerate(('U','W','B')):
                device.append(dict(input=spec,band_U=band_u,band_W=BAND,band_B=BAND,
                                   arm=a,draws=draws,seed=seeds,
                                   mean_INMB_vU=inc[a].mean() if j else 0.,
                                   prob_INMB_positive_vU=(inc[a]>0).mean() if j else None,
                                   prob_cost_saving_vU=(dc[a]<0).mean() if j else None,
                                   prob_first=probs[j]))
    # Group limits apply separately to each site and intake. Exposure time
    # within each budget year stays fixed. No delays, new enrollees or changes
    # in case mix, instructor productivity or health effects are simulated.
    for sites in (10,30):
        for periods in SCHEDULES:
            by_year = [sites*periods*ceil(r['enrolled']/(sites*periods*CAPACITY)-1e-12)
                       for r in reference]
            g = sum(by_year)
            if sites==10 and periods==1:
                close(g,groups0)
            for contact in ('per_group','per_person'):
                monitored = (SHARED_CONTACT*g if contact=='per_group' else
                             SHARED_CONTACT/CAPACITY*n)
                staff = EDUCATION*g + GUIDANCE*n + monitored
                extra = TEACHING*g
                cost_u = (BAND+MATERIALS)*n + wh*EDUCATION*g
                cost_w = (BAND+MATERIALS)*n + wh*staff
                cost_b = cost_w + wi*extra
                cost = {'U':cost_u,'W':cost_w,'B':cost_b}
                if periods == 1 and contact=='per_group':
                    checkrows = [r for r in an.bud if r['sites']==sites
                                 and r['uptake']==.1 and r['capacity']==CAPACITY
                                 and r['pool_mult']==1 and r['watch']==BAND]
                    for arm in ARMS:
                        close(total(checkrows,'gross_'+arm),cost[arm])
                rec = dict(sites=sites,intakes_per_site_year=periods,monitoring=contact,
                           enrolled=n,groups=g,mean_size=n/g,health_hours_U=EDUCATION*g,
                           health_hours_B_or_W=staff,monitoring_hours=monitored,
                           instructor_hours_B=extra,delivery_U=cost_u,
                           delivery_W=cost_w,delivery_B=cost_b)
                for i,count in enumerate(by_year,1):
                    rec['groups_year'+str(i)]=count
                for spec,rows in budgets.items():
                    for a,b in pairs:
                        key=spec+'_'+a+b
                        med=total(rows,'medical_'+a)-total(rows,'medical_'+b)
                        rec['combined_'+key]=cost[a]-cost[b]+med
                        base_nmb=an.pair(clinical[spec],a,b)['nmb']
                        base_delta=total(rows,'gross_'+a)-total(rows,'gross_'+b)
                        rec['lifetime_inmb_'+key]=base_nmb-(cost[a]-cost[b]-base_delta)/n
                scheduling.append(rec)
                if periods==1 and contact=='per_group':
                    addon=sites*TRAINING_PER_SITE+g*ROOM_PER_GROUP
                    for spec,rows in budgets.items():
                        med_bw=total(rows,'medical_B')-total(rows,'medical_W')
                        bw=rec['lifetime_inmb_'+spec+'_BW']
                        bu=rec['lifetime_inmb_'+spec+'_BU']
                        fixed.append(dict(input=spec,sites=sites,groups=g,enrolled=n,
                            instructor_hourly_wage=wi,medical_BW=med_bw,
                            break_even_instructor_hours_per_group=-med_bw/(g*wi),
                            training_per_site=TRAINING_PER_SITE,room_per_group=ROOM_PER_GROUP,
                            extra_delivery_B=addon,per_enrollee=addon/n,
                            INMB_BW_before=bw,INMB_BW_after=bw-addon/n,
                            INMB_BU_before=bu,INMB_BU_after=bu-addon/n))
    for fn,records in [('clinical',life),('budget',health),('device_psa',device),
                       ('staffing',scheduling),('overheads',fixed)]:
        an.csvout('policy_'+fn,records)
    print('Verified post hoc clinical, medication, wristband, staffing and overhead checks.')
