"""Post hoc visit timing sensitivity using unchanged observed contrasts and shares.

Run after analyse.py, extension.py and verify_thresholds.py. The week vector
is swapped in memory only and restored in a finally block. No file in the
main analysis and no input data file is edited by this script.
"""
from dataclasses import replace
from pathlib import Path
import csv
import json

import numpy as np

import model as m

OUT = Path(__file__).resolve().parent / "results"
ref = json.loads((OUT / "summary.json").read_text(encoding="utf-8"))
ext = json.loads((OUT / "extension.json").read_text(encoding="utf-8"))
base = m.Settings(htn_scale=ref["validation"]["hypertension"]["primary"]["scale"])
original = m.DATA["weeks"]
assert original == [0, 4, 8, 12, 24, 36, 52]


def office_contrasts(week):
    """Use 20 enrollees per delivery group and the reference continuation distribution."""
    data = {a: m.run(a, base)[0] for a in m.ARMS}
    bp = {a: [component[0].item() for component in m.clinic_effects(a)] for a in m.ARMS}
    rows = []
    for a, b in (("B", "U"), ("W", "U"), ("B", "W")):
        dc = (data[a]["cost"] - data[b]["cost"]).item()
        dq = (data[a]["qaly"] - data[b]["qaly"]).item()
        inmb = m.WTP * dq - dc
        if week == 36:
            for name, value in (("dc", dc), ("dq", dq), ("nmb", inmb)):
                assert abs(ref["scenarios"][0][name + "_" + a + b] - value) < 1e-7
        rows.append(dict(penultimate_week=week, comparison=a+b,
                         year1_office_SBP_difference_mmHg=bp[a][0] - bp[b][0],
                         year1_office_DBP_difference_mmHg=bp[a][1] - bp[b][1],
                         year1_medication_share_first=m.drug_year(a),
                         year1_medication_share_second=m.drug_year(b),
                         delta_cost_CNY=dc, delta_QALY=dq, INMB_CNY=inmb))
    for key in ("delta_cost_CNY", "delta_QALY", "INMB_CNY"):
        assert abs(rows[0][key] - rows[1][key] - rows[2][key]) < 1e-7
    return rows


def alternative_thresholds():
    """Repeat Table A.17 at week 32, including the medication timing change."""
    grid = np.linspace(0., 1., 2001)
    errors = np.zeros((3, 2, 6, len(grid)))
    results = []
    for row in ext["thresholds"]:
        size = 20. if row["delivery"] == "20 full" else ext["budget"]["enrollees"] / ext["budget"]["classes_20"]
        cfg = replace(base, group=size, ambulatory=row["ambulatory"],
                      retention=() if row["stop_after_y1"] else base.retention)
        u = m.run("U", cfg)[0]

        def inmb(k, err=None):
            b = m.run("B", replace(cfg, transfer=k), errors=err)[0]
            return m.WTP * (b["qaly"] - u["qaly"]) - (b["cost"] - u["cost"])

        v = inmb(grid, errors)
        assert np.all(np.diff(v) > 0) and v[0] < 0 < v[-1]
        k = float(np.interp(0., v, grid))
        assert abs(inmb(k).item()) < 1e-5
        assert inmb(k - 1e-5).item() < 0 < inmb(k + 1e-5).item()
        results.append(dict(ambulatory=row["ambulatory"], stop_after_y1=row["stop_after_y1"],
                            mean_class_size=size, threshold_week36_percent=100 * row["minimum_direct_slope_fraction"],
                            threshold_week32_percent=100 * k,
                            INMB_week32_at_50_CNY=float(v[1000]), INMB_week32_at_100_CNY=float(v[-1])))
    assert len(results) == 8
    return results


def save(name, rows):
    with (OUT / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    rows = office_contrasts(36)
    try:
        m.DATA["weeks"] = [*original[:-2], 32, original[-1]]
        rows.extend(office_contrasts(32))
        thresholds = alternative_thresholds()
    finally:
        m.DATA["weeks"] = original
    assert m.DATA["weeks"] == [0, 4, 8, 12, 24, 36, 52]
    save("visit_timing.csv", rows)
    save("visit_timing_thresholds.csv", thresholds)
    print("Checked three pairwise contrasts and eight direct-effect thresholds under alternative visit timing.")
