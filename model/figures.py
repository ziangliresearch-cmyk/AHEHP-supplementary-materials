"""Generate print-ready vector PDF figures and optional raster copies.

Run with --dpi 1200 for high-resolution line art. The default 350 dpi suits
embedding in the Word supplement. The PDF graphics remain vector at any DPI.
"""
import argparse
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

ROOT = Path(__file__).parent
OUT = ROOT / 'figures'
DPI = 350
FX = 7.1429  # 2025 NBS annual average CNY/USD exchange rate
K = 'black'
GREY = '#E4E4E4'
DOT = (0, (1, 1.6))
DASH = (0, (5, 2.5))

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans'],
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'mathtext.fontset': 'dejavusans', 'font.size': 9.5, 'text.color': K,
    'axes.linewidth': 0.8, 'axes.edgecolor': K, 'axes.labelcolor': K,
    'axes.spines.top': True, 'axes.spines.right': True,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'ytick.right': True,
    'xtick.color': K, 'ytick.color': K, 'xtick.major.width': 0.8, 'ytick.major.width': 0.8,
    'legend.frameon': True, 'legend.edgecolor': K, 'legend.fancybox': False, 'legend.framealpha': 1,
})


def load_rows(filename):
    with (ROOT / 'results' / filename).open() as f:
        return list(csv.DictReader(f))


def build_figS3_markov():
    """Appendix Fig. A.3: Nine-state clinical progression model with post-program persistence and diagnostic catch-up."""
    from matplotlib.font_manager import FontProperties

    # Draw in points at the appendix's final width to preserve the type size.
    fig = plt.figure(figsize=(6.72, 4.80))
    ax = fig.add_axes((0, 0, 1, 1))
    width, height = fig.get_size_inches() * 72
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.axis('off')

    # DejaVu Sans, the cross-platform fallback, has wider glyphs than Arial.
    wide_font = FontProperties().get_name() == 'DejaVu Sans'

    def type_size(pt):
        return max(7.55, pt * 0.95) if wide_font else pt

    def box(x, y, w, h, title, body, fc='white', lw=0.9, ts=8.2, bs=7.8, ty=0.30, by=0.73):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='square,pad=0', facecolor=fc,
                                    edgecolor=K, linewidth=lw, zorder=3))
        ax.text(x + w / 2, y + h * ty, title, ha='center', va='center', fontsize=type_size(ts),
                fontweight='bold', linespacing=1.12, zorder=4)
        ax.text(x + w / 2, y + h * by, body, ha='center', va='center', fontsize=type_size(bs),
                linespacing=1.20, zorder=4)

    def label(x, y, text, size=7.8):
        ax.text(x, y, text, ha='center', va='center', fontsize=type_size(size), linespacing=1.12, zorder=5,
                bbox=dict(boxstyle='square,pad=0.12', fc='white', ec='none'))

    def arrow(x1, y1, x2, y2, lw=0.8, ls='-'):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>,head_length=4,head_width=2.1',
                                     shrinkA=0, shrinkB=0, color=K, linewidth=lw, linestyle=ls, zorder=2))

    def line(xs, ys, lw=0.8, ls='-'):
        ax.plot(xs, ys, color=K, lw=lw, ls=ls, zorder=1, solid_capstyle='projecting')

    # Target cohort
    box(4, 4, 476, 42,
        'BLESS multicenter trial (216 participants, 64.8% women) and modeled cohort (starting age 57 years)',
        'Urban Chinese adults aged ≥40 with high-normal blood pressure, no CVD, and no regular exercise\n'
        'Baduanjin (n = 108)   |   Brisk walking (n = 54)   |   Supported self-directed exercise (n = 54)',
        lw=1.0, ts=8.4, bs=8.0, ty=0.25, by=0.66)

    # Event-free states
    box(4, 85, 146, 80, '1. High-normal blood pressure\nNo prior CVD',
        'Year 1 uses time-weighted office BP.\n39.6% continue in year 2 and 15.8%\n'
        'in year 3. Practice ends by year 4\nwithout renewal.',
        lw=1.25, ts=8.1, ty=0.22, by=0.65)
    box(4, 210, 146, 70, '2. Hypertension\nNo prior CVD',
        'BP of 145/90 mm Hg after diagnosis\nRoutine care and medication\nNo further exercise effect',
        lw=1.25, ts=8.1, ty=0.25, by=0.68)

    # Acute first events and post-event states
    events = [
        (88, '3. Acute stroke', '14.6%', '6. After stroke'),
        (154, '4. Acute myocardial\ninfarction', '17.0%', '7. After myocardial\ninfarction'),
        (220, '5. Acute heart failure', '13.8%', '8. After heart failure'),
    ]
    for y, acute, fatal, post in events:
        box(167, y, 95, 52, acute, f'{fatal} first-year fatality', ts=8.0, ty=0.36, by=0.75)
        box(308, y, 95, 52, post, 'Care and excess\nmortality*', fc=GREY, ts=8.0)
    box(415, 104, 65, 152, '9. Death\n(absorbing)',
        'Residual deaths,\nfirst-year case\nfatality or later\nmortality', lw=1.4, ty=0.32, by=0.62)

    # Transitions
    arrow(77, 46, 77, 85, lw=1)
    arrow(65, 165, 65, 210)
    label(34, 187.5, 'Incident\nhypertension')
    arrow(89, 165, 89, 210, ls=DASH)
    label(119, 187.5, 'Diagnostic\ncatch-up\non stopping')
    line([150, 158], [125, 125])
    line([150, 158], [246, 246])
    line([158, 158], [114, 246])
    label(214.5, 74, 'Competing first-event risks\ndepend on blood pressure')
    for y, *_ in events:
        arrow(158, y + 26, 167, y + 26)
        arrow(262, y + 32, 308, y + 32)
        ax.text(287, y + 19, 'Survive\nindex year', fontsize=type_size(7.8),
                ha='center', va='center', linespacing=1.12, zorder=5)
    arrow(403, 114, 415, 120, ls=DOT)
    arrow(403, 180, 415, 180, ls=DOT)
    arrow(403, 246, 415, 240, ls=DOT)

    # Deaths
    line([122, 122, 447.5], [85, 57, 57], ls=DOT)
    arrow(447.5, 57, 447.5, 104, ls=DOT)
    label(285.5, 57, 'Residual mortality (WHO China 2021 life tables)')
    for y, *_ in events:
        line([262, 265], [y + 44, y + 44], ls=DOT)
    line([265, 265], [events[0][0] + 44, 295], ls=DOT)
    line([77, 77, 447.5], [280, 295, 295], ls=DOT)
    arrow(447.5, 295, 447.5, 256, ls=DOT)
    label(171, 295, 'Residual mortality (state 2)')
    label(356.25, 295, 'First-year case fatality (states 3–5)')

    ax.text(4, 325,
            'Annual cycles end at death or age 100. *Excess mortality halves after 5 years.\n'
            'The dashed arrow shows diagnostic catch-up. Dotted lines show deaths.\n'
            'BP = blood pressure. CVD = cardiovascular disease. WHO = World Health Organization.',
            ha='left', va='center', fontsize=7.8, linespacing=1.25)
    fig.savefig(OUT / 'figS3_markov_model.png', dpi=DPI)
    fig.savefig(OUT / 'figS3_markov_model.pdf')
    plt.close(fig)


def build_fig1_persistence():
    """Figure 1: Lifetime incremental cost by post-program continuation at the projected mean group size."""
    curve = load_rows('planned_persistence_curve.csv')
    roots = {r['arm']: float(r['year2_break_even']) for r in load_rows('planned_persistence_thresholds.csv')}
    budget = [r for r in load_rows('budget_by_year.csv') if float(r['uptake']) == .10
              and int(r['sites']) == 10 and int(r['capacity']) == 20
              and float(r['watch']) == 100 and float(r['pool_mult']) == 1]
    assert len(budget) == 5
    group = sum(float(r['enrolled']) for r in budget) / sum(int(r['classes']) for r in budget)
    fig, a1 = plt.subplots(figsize=(7.6, 4.1))
    for arm, name, ls, mk, fc in [('B', 'Baduanjin', '-', 'o', K), ('W', 'Brisk walking', (0, (6, 2, 1.2, 2)), 'D', 'white')]:
        rows = sorted((r for r in curve if r['arm'] == arm), key=lambda r: float(r['year2_continuation']))
        x = np.array([100 * float(r['year2_continuation']) for r in rows])
        y = np.array([float(r['delta_cost']) for r in rows])
        assert abs(np.interp(100 * roots[arm], x, y)) < 1e-6
        a1.plot(x, y, color=K, lw=1.25, ls=ls, label=name)
        a1.scatter([100 * roots[arm]], [0], marker=mk, s=36, facecolor=fc, edgecolor=K, lw=0.9, zorder=5)
    a1.axhline(0, color=K, lw=0.8)
    a1.axvline(39.6, color=K, ls=(0, (1, 2)), lw=0.8)
    a1.text(41.0, 54, f'Projected mean of {group:.2f} enrollees per group\n'
            'Reference continuation of 39.6% in year 2\nand 15.8% in year 3', fontsize=8.6, va='center',
            bbox=dict(boxstyle='square,pad=0.35', facecolor='white', edgecolor=K, lw=0.6))
    a1.annotate('Cost-neutral at %.1f%%' % (100 * roots['B']), xy=(100 * roots['B'], 0), xytext=(43, -40), fontsize=8.6,
                arrowprops=dict(arrowstyle='-', color=K, lw=0.6, shrinkA=0, shrinkB=3))
    a1.annotate('Cost-neutral at %.1f%%' % (100 * roots['W']), xy=(100 * roots['W'], 0), xytext=(74, 27), fontsize=8.6,
                arrowprops=dict(arrowstyle='-', color=K, lw=0.6, shrinkA=0, shrinkB=3))
    a1.set_xlim(0, 100)
    a1.set_ylim(-60, 80)
    a1.set_xlabel('Enrollees continuing practice in year 2 (%)', fontsize=9.2)
    a1.set_ylabel('Lifetime cost vs. supported self-directed\nexercise (2025 CNY per enrollee)', fontsize=9.2)
    a1.legend(loc='lower left', fontsize=9, handlelength=3.2, borderpad=0.4)
    fig.savefig(OUT / 'fig1_persistence_cost.png', dpi=DPI, bbox_inches='tight', pad_inches=0.14)
    fig.savefig(OUT / 'fig1_persistence_cost.pdf', bbox_inches='tight', pad_inches=0.14)
    plt.close(fig)


def build_fig2_budgets():
    """Figure 2: Five-year community delivery budgets by delivery design."""
    brows = load_rows('budget_by_year.csv')
    rrows = load_rows('budget_replenished.csv')

    def sum_budget(uptake, sites, cap, watch, pm='1.0'):
        sub = [
            r for r in brows
            if abs(float(r['uptake']) - float(uptake)) < 1e-9
            and int(r['sites']) == int(sites)
            and int(r['capacity']) == int(cap)
            and abs(float(r['watch']) - float(watch)) < 1e-9
            and abs(float(r['pool_mult']) - float(pm)) < 1e-9
        ]
        assert len(sub) == 5, (uptake, sites, cap, watch, pm, len(sub))
        return {k: sum(float(r[k]) for r in sub) for k in ('gross_U', 'gross_W', 'gross_B', 'net_WvU', 'net_BvU')}

    b_base = sum_budget('0.1', '10', '20', '100')
    b_10 = sum_budget('0.1', '10', '10', '100')
    b_40 = sum_budget('0.1', '10', '40', '100')
    b_30 = sum_budget('0.1', '30', '20', '100')
    b_now = sum_budget('0.1', '10', '20', '0')
    b_75 = sum_budget('0.1', '10', '20', '100', '0.75')
    b_rep = {k: sum(float(r[k]) for r in rrows) for k in ('gross_U', 'gross_W', 'gross_B', 'net_WvU', 'net_BvU')}

    items = [
        ('Baduanjin\nGroup limit 20, wristbands', b_base['gross_B'] / 1000.0, b_base['net_BvU'] / 1000.0),
        ('Brisk walking\nGroup limit 20, wristbands', b_base['gross_W'] / 1000.0, b_base['net_WvU'] / 1000.0),
        ('Baduanjin\nGroup limit 10 in both arms', b_10['gross_B'] / 1000.0, b_10['net_BvU'] / 1000.0),
        ('Baduanjin\nGroup limit 40 in both arms', b_40['gross_B'] / 1000.0, b_40['net_BvU'] / 1000.0),
        ('Baduanjin\n30 sites, group limit 20', b_30['gross_B'] / 1000.0, b_30['net_BvU'] / 1000.0),
        ('Baduanjin\nNo wristbands in either arm', b_now['gross_B'] / 1000.0, b_now['net_BvU'] / 1000.0),
        ('Baduanjin\n75% eligible after screening', b_75['gross_B'] / 1000.0, b_75['net_BvU'] / 1000.0),
        ('Baduanjin\nConstant annual enrollment', b_rep['gross_B'] / 1000.0, b_rep['net_BvU'] / 1000.0),
    ]
    fig, a2 = plt.subplots(figsize=(7.6, 5.7))
    y_pos = np.arange(len(items))
    bar_h = 0.35
    gross_vals = [it[1] for it in items]
    comb_vals = [it[2] for it in items]
    a2.barh(y_pos - bar_h / 2, gross_vals, height=bar_h, color=K, edgecolor=K, lw=0.7,
            label='Five-year gross delivery spending', zorder=3)
    a2.barh(y_pos + bar_h / 2, comb_vals, height=bar_h, color='#D4D4D4', edgecolor=K, lw=0.7,
            label='Combined increase vs. supported self-directed exercise, including medical costs', zorder=3)
    ref_u = b_base['gross_U'] / 1000.0
    a2.axvline(ref_u, color=K, ls=(0, (1, 2)), lw=0.8, zorder=2)
    a2.annotate(f'Reference comparator cost ({ref_u:.1f}k)', xy=(ref_u, 4.50), xytext=(470, 4.50), fontsize=8.2, va='center',
                bbox=dict(boxstyle='square,pad=0.28', facecolor='white', edgecolor=K, lw=0.55),
                arrowprops=dict(arrowstyle='-', color=K, lw=0.6, shrinkA=0, shrinkB=2), zorder=5)
    for i, (g, c) in enumerate(zip(gross_vals, comb_vals)):
        a2.text(g + 10, i - bar_h / 2, f'{g:.1f}', va='center', ha='left', fontsize=8.1)
        # Leave space to the right of the dotted guide for nearby bar labels.
        label_x = ref_u + 10 if 0 <= ref_u - c <= 20 else c + 10
        a2.text(label_x, i + bar_h / 2, f'+{c:.1f}', va='center', ha='left', fontsize=8.1,
                bbox=dict(boxstyle='square,pad=0.05', fc='white', ec='none', alpha=0.85))
    a2.set_yticks(y_pos, [it[0] for it in items], fontsize=8.5)
    a2.set_ylim(len(items) - 0.35, -0.65)
    a2.set_xlim(0, 890)
    a2.set_xlabel('Five-year spending per 100,000 adults (thousand 2025 CNY)', fontsize=9.1)
    a2.legend(loc='upper center', bbox_to_anchor=(0.375, -0.106), ncol=1, fontsize=8.5, borderpad=0.4)
    t2 = a2.secondary_xaxis('top', functions=(lambda c: c / FX, lambda u: u * FX))
    t2.set_xlabel('Approximate five-year spending (thousand 2025 USD)', fontsize=8.8)
    t2.tick_params(direction='in', labelsize=8.8)
    fig.savefig(OUT / 'fig2_community_budgets.png', dpi=DPI, bbox_inches='tight', pad_inches=0.14)
    fig.savefig(OUT / 'fig2_community_budgets.pdf', bbox_inches='tight', pad_inches=0.14)
    plt.close(fig)


def build_figS1():
    """Appendix Fig. A.1: deterministic scenario INMB versus supported self-directed exercise."""
    data = load_rows('structural_scenarios.csv')
    labels = [
        ('reference', 'Reference continuation and office BP'),
        ('full diagnostic catch-up at start of year 2', 'Practice stops after year 1'),
        ('ambulatory SBP only, reference persistence', 'Week-52 ambulatory SBP'),
        ('immediate year-1 cessation and 24-hour ambulatory SBP', 'Cessation and ambulatory SBP'),
        ('new hypertension pathway only', 'Hypertension pathway only'),
        ('no causal effect on incident hypertension', 'No causal effect on hypertension onset'),
        ('alternative 4-year occupational anchor', 'Occupational cohort incidence'),
        ('WHO GHE 2023 China life table (released October 2026)', 'WHO 2023 China life table'),
        ('no devices; greatest loss in B', 'No wristbands (greatest loss in Baduanjin)'),
        ('joint: small groups, no devices, low transfer, low management costs', 'Combined adverse implementation scenario*'),
    ]
    fig, a1 = plt.subplots(figsize=(7.6, 4.6))
    a1.axvline(0, color=K, lw=0.8, zorder=2)
    for i, (scenario, lbl) in enumerate(labels):
        r = next(v for v in data if v['scenario'] == scenario)
        vb, vw = float(r['nmb_BU']), float(r['nmb_WU'])
        a1.plot([vb, vw], [i, i], color=K, lw=0.6, zorder=3)
        a1.scatter(vb, i, marker='o', s=34, facecolor=K, edgecolor=K, lw=0.8, zorder=4, label='Baduanjin' if i == 0 else None)
        a1.scatter(vw, i, marker='D', s=30, facecolor='white', edgecolor=K, lw=0.9, zorder=5, label='Brisk walking' if i == 0 else None)
    a1.set_yticks(range(len(labels)), [l for _, l in labels], fontsize=8.8)
    a1.set_ylim(len(labels) - 0.4, -0.6)
    a1.set_xlim(-65, 345)
    a1.set_xlabel('Incremental net monetary benefit vs. supported self-directed exercise\n(2025 CNY per enrollee at CNY 99,665/QALY)', fontsize=9)
    a1.legend(loc='lower right', fontsize=9, handletextpad=0.4, borderpad=0.4)
    t = a1.secondary_xaxis('top', functions=(lambda c: c / FX, lambda u: u * FX))
    t.set_xlabel('Approximate 2025 USD per enrollee', fontsize=8.8)
    t.tick_params(direction='in', labelsize=8.8)
    fig.savefig(OUT / 'figS1_scenarios.png', dpi=DPI, bbox_inches='tight', pad_inches=0.14)
    fig.savefig(OUT / 'figS1_scenarios.pdf', bbox_inches='tight', pad_inches=0.14)
    plt.close(fig)


def build_figS2():
    """Appendix Fig. A.2: three-arm cost-effectiveness acceptability curves for projected groups (5,000 paired draws)."""
    dr = load_rows('planned_paired_draws.csv')
    assert len(dr) == 5000
    cs = np.array([[0.0, float(x['dc_WU']), float(x['dc_BU'])] for x in dr])
    qs = np.array([[0.0, float(x['dq_WU']), float(x['dq_BU'])] for x in dr])
    ks = np.unique(np.concatenate([np.arange(0, 5001, 100), np.arange(0, 200001, 2500), [99665]]))
    probs = np.array([np.bincount((k * qs - cs).argmax(axis=1), minlength=3) / len(dr) for k in ks])
    reference = next(r for r in load_rows('planned_ceac.csv') if float(r['threshold']) == 99665)
    np.testing.assert_allclose(probs[ks == 99665][0], [float(reference[a]) for a in 'UWB'])
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    for i, (name, ls) in enumerate([('Supported self-directed exercise', (0, (4, 2.5))), ('Brisk walking', (0, (6, 2, 1.2, 2))), ('Baduanjin', '-')]):
        ax.plot(ks / 1000.0, probs[:, i] * 100.0, color=K, lw=1.2, ls=ls, label=name)
    ax.axvline(99.665, color=K, ls=(0, (1, 2)), lw=0.8)
    ax.text(103, 62, 'Reference threshold per QALY\nCNY 99,665 (USD 13,953)', fontsize=8.6, va='center',
            bbox=dict(boxstyle='square,pad=0.35', facecolor='white', edgecolor=K, lw=0.6))
    ax.set_ylim(0, 100)
    ax.set_xlim(0, 200)
    ax.set_ylabel('Probability of highest net benefit (%)', fontsize=9)
    ax.set_xlabel('Willingness-to-pay threshold (thousand 2025 CNY per QALY)', fontsize=9)
    ax.legend(loc='center right', bbox_to_anchor=(0.985, 0.34), fontsize=9, handlelength=3.2, borderpad=0.4)
    t = ax.secondary_xaxis('top', functions=(lambda c: c / FX, lambda u: u * FX))
    t.set_xlabel('Approximate willingness-to-pay threshold (thousand 2025 USD per QALY)', fontsize=8.8)
    t.tick_params(direction='in', labelsize=8.8)
    fig.savefig(OUT / 'figS2_ceac.png', dpi=DPI, bbox_inches='tight', pad_inches=0.14)
    fig.savefig(OUT / 'figS2_ceac.pdf', bbox_inches='tight', pad_inches=0.14)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dpi', type=int, default=DPI)
    parser.add_argument('--output-dir', type=Path, default=OUT)
    args = parser.parse_args()
    DPI, OUT = args.dpi, args.output_dir
    OUT.mkdir(exist_ok=True, parents=True)
    build_fig1_persistence()
    build_fig2_budgets()
    build_figS1()
    build_figS2()
    build_figS3_markov()
    print(f'Saved {DPI}-DPI PNG and vector PDF figures to', OUT)
