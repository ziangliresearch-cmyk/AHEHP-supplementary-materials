"""Primary economic results at projected enrollment and post hoc timing checks.

Run offline. Importing analyse first reconstructs the standardized comparisons,
including the ten-site budget with a group limit of 20. Only the mean size
derived from this budget enters lifetime costing. It is not a capacity limit.
"""
from dataclasses import replace
import json

import numpy as np

import analyse as an
from model import ARMS, WTP, run


def close(actual, expected, atol=1e-7):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=atol)


def planned_output(name, rows):
    an.csvout('planned_' + name, rows)


def total(rows, key):
    return sum(r[key] for r in rows)


def results_by_arm(cfg):
    return {arm: an.scalar_dic(run(arm, cfg)[0]) for arm in ARMS}


def extract_draws(sample):
    by_pair = {a + b: an.pair_draws(sample, a, b) for a, b in an.pairs}
    for key in ('dc', 'dq', 'nmb'):
        close(by_pair['BU'][key] - by_pair['WU'][key], by_pair['BW'][key])
    return by_pair


def decision_rows(draws, grid):
    cost = np.column_stack([np.zeros(N), draws['WU']['dc'], draws['BU']['dc']])
    qaly = np.column_stack([np.zeros(N), draws['WU']['dq'], draws['BU']['dq']])
    assert ARMS == ('U', 'W', 'B')
    rows = []
    for k in grid:
        nm = k * qaly - cost
        best = nm.argmax(axis=1)
        avg = nm.mean(axis=0)
        row = dict(threshold=k, highest_mean_NMB=ARMS[avg.argmax()])
        for i, arm in enumerate(ARMS):
            row['prob_' + arm] = (best == i).mean()
            row['mean_INMB_' + arm] = avg[i]
        close(sum(row['prob_' + a] for a in ARMS), 1.)
        rows.append(row)
    return rows


# The five-year budget allocates fixed staff costs once per group at each site
# in each year. Divide by total enrollment, not by an unweighted annual mean.
reference = [r for r in an.bud if r['capacity'] == 20 and r['sites'] == 10
             and r['uptake'] == .1 and r['watch'] == 100 and r['pool_mult'] == 1.]
assert len(reference) == 5
enrolled = total(reference, 'enrolled')
groups = total(reference, 'classes')
average = enrolled / groups
assert groups == 140
close(average, 16.0281867018)
primary = replace(an.base, group=average)
N = 5000
SEED = 2701

points = []
for label, cfg in [('Office', primary), ('Ambulatory', replace(primary, ambulatory=True))]:
    arms = results_by_arm(cfg)
    for arm in ARMS:
        close(arms[arm]['program'] * enrolled, total(reference, 'gross_' + arm))
    if label == 'Office':
        office = arms
        planned_output('arm_totals', [dict(arm=a, **arms[a]) for a in ARMS])
        for arm in ARMS:
            close(arms[arm]['qaly'], an.results[arm]['qaly'])
            close(arms[arm]['cost'] - an.results[arm]['cost'],
                  arms[arm]['program'] - an.results[arm]['program'])
    for a, b in an.pairs:
        points.append(dict(input=label, pair=a + b, **an.pair(arms, a, b)))
planned_output('pairs', points)
close(points[0]['nmb'], 301.77405643)
close(points[3]['nmb'], 110.69172819)

# Hold draws and structural parameters fixed between specifications. Rankings
# are conditional on each model, never averaged across blood pressure inputs.
dependence = []
for ambulatory in (False, True):
    sample = an.psa(n=N, seed=SEED, group=average, ambulatory=ambulatory)
    stats, base_probs = an.psa_stats(sample)
    contrasts = extract_draws(sample)
    grid = np.unique(np.r_[np.arange(0, 10001, 100), 25000, 50000, WTP, 199330])
    decisions = decision_rows(contrasts, grid)
    ceac = [dict(threshold=r['threshold'], **{a: r['prob_' + a] for a in ARMS})
            for r in decisions]
    row = next(r for r in decisions if r['threshold'] == WTP)
    for arm in ARMS:
        close(row['prob_' + arm], base_probs[-2][arm])
    close(row['mean_INMB_B'], stats[0]['nmb_mean'])
    close(row['mean_INMB_W'], stats[1]['nmb_mean'])
    close(row['prob_B'], .5296 if ambulatory else .8014)
    close(stats[0]['nmb_positive'], .8202 if ambulatory else .9802)
    suffix = '_ambulatory' if ambulatory else ''
    planned_output('ceac' + suffix, ceac)
    planned_output('psa_ambulatory' if ambulatory else 'psa_summary', stats)
    if ambulatory:
        continue
    planned_output('threshold_decisions', decisions)
    planned_output('paired_draws', [
        {key + '_' + ab: result[key][i] for ab, result in contrasts.items()
         for key in ('dc', 'dq')} for i in range(N)])
    for rt, rb in ((0., 0.), (.75, .5), (1., .8)):
        if (rt, rb) == (.75, .5):
            alt_stats, alt_probs = stats, base_probs
        else:
            alt_stats, alt_probs = an.psa_stats(
                an.psa(n=N, seed=SEED, rt=rt, rb=rb, group=average))
        dependence.append(dict(repeat_visit_correlation=rt,
                               SBP_DBP_correlation=rb, **alt_probs[-2],
                               Pr_B_higher_QALY_than_W=alt_stats[-1]['dq_positive']))
    planned_output('psa_dependence', dependence)
    bu = contrasts['BU']
    decision = dict(
        group_limit=20, enrollment=enrolled, groups=groups, mean_group_size=average,
        WTP_CNY_per_QALY=WTP, draws=N, seed=SEED,
        mean_cost_BU=bu['dc'].mean(), mcse_mean_cost_BU=bu['dc'].std(ddof=1)/np.sqrt(N),
        mean_qaly_BU=bu['dq'].mean(),
        expected_NMB_switch_U_to_B=bu['dc'].mean()/bu['dq'].mean(),
        walking_extra_utility_to_equal_B=points[2]['nmb'] / (WTP * office['W']['exercise_hours'] / 130),
        p_cheaper_BU=(bu['dc'] < 0.).mean())
close(decision['expected_NMB_switch_U_to_B'], 4924.88865251)
close(decision['p_cheaper_BU'], .3552)


# As in the standardized analysis, year 3 retains 39.8% of year 2.
# Mixture weights are linear in p. Re-evaluate each root with the full model.
def continuation(arm, p):
    v = an.scalar_dic(run(arm, replace(primary, retention=(p, p * .398)))[0])
    dc = v['cost'] - office['U']['cost']
    dq = v['qaly'] - office['U']['qaly']
    return dict(arm=arm, year2_continuation=p, year3_continuation=.398*p,
                delta_cost=dc, delta_qaly=dq, inmb=WTP*dq-dc)


roots = []
for arm in ('B', 'W'):
    c0 = continuation(arm, 0.)['delta_cost']
    c1 = continuation(arm, 1.)['delta_cost']
    assert c0 > 0 > c1
    p = c0 / (c0 - c1)
    residual = continuation(arm, p)['delta_cost']
    close(residual, 0.)
    roots.append(dict(arm=arm, cost_at_zero=c0, cost_at_one=c1, year2_break_even=p,
                      year3_at_break_even=.398*p, residual=residual))
    decision['cost_neutral_year2_' + arm] = p
planned_output('persistence_thresholds', roots)
curve_grid = sorted({i/50 for i in range(51)} | {.396} |
                    {r['year2_break_even'] for r in roots})
planned_output('persistence_curve', [continuation(a, p) for p in curve_grid for a in ('B', 'W')])
(an.OUT/'planned_decision_summary.json').write_text(
    json.dumps(decision, indent=2, allow_nan=False) + '\n', encoding='utf-8')


# BLESS (Pu et al., 2026): only B-U has both of these reported
# 24-hour SBP contrasts. Linear interpolation from zero at enrollment is
# an assumption, not a third observation. With no DBP contrast, multiplying
# both year-one log-hazard inputs by the ratio below substitutes the
# integrated SBP for the week-52 effect in both paths, only for year 1.
# This calculation neither supplies a week-12 W effect nor changes its data.
weeks = (0, 12, 52)
sbp = (0., -3.1, -3.3)
weighted = sum((weeks[i+1] - weeks[i]) * (sbp[i] + sbp[i+1]) / 2
               for i in range(len(weeks) - 1)) / weeks[-1]
close(weighted, -2.81923076923)
ratio = weighted / sbp[-1]


def timing_result(c, name, continuation, lag, first_year_sbp):
    x = {a: an.scalar_dic(run(a, c)[0]) for a in ('B', 'U')}
    return dict(input=name, pair='BU', continuation=continuation,
                mean_group_size=c.group, year1_sbp=first_year_sbp,
                year1_direct_effect=lag, **an.pair(x, 'B', 'U'))


timing = []
for stop in (False, True):
    label = 'Stop' if stop else 'Reference'
    cfg = replace(primary, retention=() if stop else primary.retention)
    for ambulatory in (False, True):
        name = 'Ambulatory_52' if ambulatory else 'Office'
        active = replace(cfg, ambulatory=ambulatory)
        s1 = sbp[-1] if ambulatory else an.clinic_effects('B')[0][0].item()
        timing.append(timing_result(active, name, label, 'Full', s1))
        # Remove the direct first-event effect during year 1 only.
        # Hypertension progression and effects during later practice remain.
        delayed = timing_result(replace(active, cuff_lag=0.), name, label, 'None', s1)
        timing.append(delayed)
        if not stop:
            close(delayed['nmb'], -16.54398124 if ambulatory else 62.70147877)
        else:
            close(delayed['nmb'], -96.81534294 if ambulatory else -91.88616837)
    integrated = replace(cfg, ambulatory=True, cuff_lag=ratio, hypertension_lag=ratio)
    row = timing_result(integrated, 'Ambulatory_12_52', label, 'Full', weighted)
    close(row['nmb'], 11.28189782 if stop else 89.12347336)
    timing.append(row)
planned_output('timing', timing)


# For actual enrollment, keep the CAPACITY of 20 in the budget engine.
# Let each site round up groups every year. No use of the average as a cap.
walking = []
for label, cfg, expected in [
        ('Office', an.base, -20907.34),
        ('Ambulatory_52', replace(an.base, ambulatory=True), 5594.17),
        ('Ambulatory_52_stop', replace(an.base, ambulatory=True, retention=()), 13464.60)]:
    rows = reference if label == 'Office' else an.budget(.1, cfg, sites=10)
    close(total(rows, 'enrolled'), enrolled)
    close(total(rows, 'classes'), groups)
    delivery = total(rows, 'gross_B') - total(rows, 'gross_W')
    medical = total(rows, 'medical_B') - total(rows, 'medical_W')
    close(delivery, 52076.37931034)
    close(delivery + medical, expected, atol=.005)
    walking.append(dict(scenario=label, pair='BW', years=5, adults=100000,
                        enrolled=enrolled, groups=groups, delivery=delivery,
                        medical=medical, combined=delivery + medical))
an.csvout('budget_walking', walking)
print('Verified projected-size lifetime comparisons, paired simulations, '
      'continuation thresholds, timing checks and five-year B-W budgets.')


if __name__ == '__main__':
    from policy_scenarios import generate
    generate(an, primary, reference, SEED, N)
    from contrast_and_sites import generate as check_contrasts_and_sites
    check_contrasts_and_sites(an, primary, reference)
