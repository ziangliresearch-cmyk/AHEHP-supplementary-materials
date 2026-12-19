"""Deterministic checks of office contrasts and site allocation, Appendix A.15.3.

Called by implementation.py. All scenario outputs are separate from the primary
analysis. Only aggregate contrasts and annual expected counts are used.
"""
from contextlib import contextmanager
from copy import deepcopy
from dataclasses import replace
from math import floor, ceil, fsum

from model import DATA


@contextmanager
def shifted_office_contrasts(fraction):
    """Alter only fixed follow-up contrasts and restore immediately after use.

    The arm order in office_baseline_BUW is B, U, W. For each pressure
    measure, change the follow-up differences by the same fraction of the
    corresponding initial arm difference. The time-zero effect remains zero.
    These are illustrative sensitivity points, not fitted ANCOVA coefficients.
    """
    keys = ('office_SBP', 'office_DBP')
    source = {k: DATA[k] for k in keys}
    try:
        for j, k in enumerate(keys):
            b, u, w = DATA['office_baseline_BUW'][j]
            DATA[k] = deepcopy(source[k])
            for visit in DATA[k]:
                visit['B-U'][0] += fraction*(b-u)
                visit['B-W'][0] += fraction*(b-w)
        yield
    finally:
        DATA.update(source)


def distribute(expected):
    """Preserve the rounded total using the largest fractional remainders."""
    counts = [floor(x) for x in expected]
    remainder = round(fsum(expected)) - sum(counts)
    order = sorted(range(len(counts)),key=lambda i:expected[i]-counts[i],reverse=True)
    for i in order[:remainder]:
        counts[i] += 1
    return counts


def expected_groups(n, sites, capacity):
    """Independent site choice. One site's marginal count is binomial.

    The recursion evaluates the exact finite sum, without drawing samples.
    Empty sites form zero groups. Independence of site counts is not required.
    """
    p = 1./sites
    probabilities = [(1.-p)**n]
    for k in range(n):
        probabilities.append(probabilities[-1] * (n-k)/(k+1)*p/(1.-p))
    if abs(fsum(probabilities)-1.) > 1.e-10:
        raise ArithmeticError('Probability mass error')
    return sites*fsum(prob * ceil(k/capacity) for k,prob in enumerate(probabilities))


def generate(an,primary,reference):
    office = []
    for fraction in (0.,.5,1.):
        with shifted_office_contrasts(fraction):
            arms = an.scalar_arms(primary)
            annual = an.budget(.1,replace(primary,group=20),sites=10)
            for a,b in (('B','U'),('W','U'),('B','W')):
                outcome = an.pair(arms,a,b)
                combined = fsum(r['net_'+a+'vU']-r['net_'+b+'vU'] for r in annual)
                sbp,dbp = [an.F(x[0])-an.F(y[0]) for x,y in
                           zip(an.clinic_effects(a),an.clinic_effects(b))]
                office.append(dict(baseline_fraction=fraction,pair=a+b,
                                   year1_sbp=sbp,year1_dbp=dbp,**outcome,
                                   quality_adjusted_days=365*outcome['dq'],
                                   five_year_combined=combined))
    an.csvout('policy_office_contrasts',office)
    counts = distribute([r['enrolled'] for r in reference])
    if counts != [740,553,413,309,229]:
        raise ValueError(counts)
    site_rows = []
    for sites in (10,30):
        data = [expected_groups(n,sites,20) for n in counts]
        groups = fsum(data)
        result = dict(sites=sites,annual_intakes=1,capacity=20,
                      total_enrolled=sum(counts),expected_groups=groups,
                      instructor_hours=6*groups,
                      health_worker_hours=14*groups+.5*sum(counts))
        result.update({'enrollment_year'+str(i+1):n for i,n in enumerate(counts)})
        result.update({'groups_year'+str(i+1):g for i,g in enumerate(data)})
        site_rows.append(result)
    an.csvout('policy_site_allocation',site_rows)
