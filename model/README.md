# Community exercise for high-normal blood pressure in urban China

Online Resource 4. Model archive for "Cost-effectiveness and budget impact of Baduanjin, brisk walking, and self-directed exercise for adults with high-normal blood pressure in urban China", Applied Health Economics and Health Policy.

Author: Ziang Li, University of Liverpool Management School, Liverpool, United Kingdom.

Corresponding author: Ziang Li, University of Liverpool Management School, Chatham Street, Liverpool L69 7ZH, United Kingdom (hszli82@liverpool.ac.uk).

## Scope

This archive reproduces a nine-state cohort model informed by the published BLESS trial and Chinese epidemiologic and cost inputs. It follows participants from age 57 to death or age 100 for lifetime comparisons. A separate five-year budget uses eight age groups and an initial catchment of 100,000 urban adults. The source data are aggregate values. No participant records are required.

The arm codes are B (Baduanjin), W (brisk walking) and U (supported self-directed exercise). A comparison such as BU subtracts U from B. Costs use 2025 Chinese yuan (CNY). The historical reconstruction of Liang et al. uses 2021 US dollars. Lifetime costs and quality-adjusted life-years (QALYs) are discounted at 4.5% annually. Five-year budgets are undiscounted.

### Which results correspond to the main analysis?

The primary lifetime analysis uses a projected mean of 16.03 enrollees per delivery group for **all three** strategies. At the 10 sites, a limit of 20 produces 140 groups over 5 years. The model divides unrounded projected enrollment (2,243.9461) by 140 and uses the unrounded quotient to allocate staff costs. Each budget year retains its site-level capacity limit of 20. The resulting five-year program cost per enrollee is also the program input to the lifetime cohort. Only costs of delivery are transferred between cohorts. The lifetime model follows 57-year-olds and the budget uses 8 age groups.

For Table 1, start with `results/planned_arm_totals.csv`, `planned_pairs.csv`, `planned_psa_summary.csv`, `planned_ceac.csv` and `planned_decision_summary.json`. The point estimates in the main table use the specified model inputs. Probability estimates and intervals come from paired simulations. Table A.15 reports the means across those simulations. Results for groups filled to capacity are a secondary, standardized comparison. They include the 65-scenario series in `structural_scenarios.csv` with group size 20 unless expressly varied. In `extension.json`, the field `reference_office_draws` also refers to full groups. Dual-size results in Table A.17 are labeled by group size.

### How to interpret delivery groups

In BLESS, participants in B practiced independently after initial instruction. Participants in W walked independently on a prescribed schedule. Both arms received remote monitoring during the first 12 weeks. Participants in U chose their own activities. All three arms received health education, printed materials and a wristband.

The model groups enrollees to allocate staff time for education in all arms, remote support in B and W, and initial instruction in B. It assumes no instructor-led walking sessions. The group limit is the maximum number of people sharing these fixed costs. Actual enrollment per group may be lower. The staffing hours and group limits are planning assumptions. The comparison of B with W holds the cost of remote support and onboarding equal. The comparison of B with U includes both these costs and the cost of initial instruction.

For reproducibility, names such as `classes`, `B_classes`, `W_classes`, `mean_class_size`, `class_capacity.csv` and the scenario names `ten-person classes` and `forty-person classes` retain the word “class.” In all these names, a class denotes one delivery group for costing. In `extension.json`, `20 full` assumes 20 enrollees per group and `20 modeled fill` uses the projected mean for a group limit of 20.

## Run offline

Use Python 3.10 or later and NumPy 1.24 or later. Matplotlib is needed only for figures. The archived results were regenerated with Python 3.14.7 and NumPy 2.4.4. Figures used Matplotlib 3.11.2 with Arial. On other systems, font selection may vary. Floating-point results may differ in the last digits.

From the extracted model directory, run one of the following commands with assertions enabled. The first rebuilds all numerical files and runs the checks. The second also rebuilds all five graphics.

```sh
python3 reproduce.py
python3 reproduce.py --figures
```

The launcher creates or updates `results/` and, when requested, `figures/`. It does not need the existing results to run. To keep the archived files unchanged, run in a copy of the directory. On systems where Python is available as `python`, substitute that command for `python3`.

For high-resolution raster line art after a numerical run, use `python3 figures.py --dpi 1200`. The default produces 350-dpi PNG files for embedding and vector PDFs with embedded fonts. PDF resolution is independent of the raster setting. The Word appendix uses the default PNGs. Fig. A.3 is designed for a width of 6.72 inches and a height of 4.80 inches.

## Analysis map

- `model.py` implements annual transitions, competing first-event risks, midpoint weighting, medication and care costs, utility and persistence. `inputs.json` contains the numeric inputs. `INPUTS.md` records their provenance, units and mapping. Additional model constants appear in `model.py`.
- `benchmark.py` reads `liang_benchmark_inputs.json` and reconstructs two historical examples. The launcher records both in `results/liang_reconstruction.txt`. It retains the original coding conventions for that comparison. The BLESS analysis uses an indicator equal to 1 for women and 0 for men in the Chien equation.
- `analyse.py` calibrates the hypertension hazard, evaluates the three arms in 65 deterministic scenarios including the reference case, and runs 5,000 paired probabilistic draws for each blood pressure specification (seed 2701). It also produces the five-year budgets. `results/summary.json` records the standardized analysis.
- `implementation.py` first runs `analyse.py` by import. It derives the primary group size from the budget, then computes the lifetime outcomes, paired simulations with the same random seed, acceptability curves and cost-neutral continuation rates at projected enrollment. It also evaluates the post hoc timing scenarios and the five-year B versus W comparison. It checks fixed cost allocation, pairwise differences and threshold values.
- `persistence.py` evaluates year-2 continuation, diagnostic catch-up, optional renewal and annual fee ceilings. `decision_checks.py` decomposes QALYs, tests participant time assumptions and calculates net benefit rankings. `budget_inputs.py` supplies the age-weighted medical costs and eligible pools for the accompanying budget workbook.
- `check_results.py` checks arm contrasts, simulation intervals, office blood pressure integration, budgets, state accounting, survival, persistence, renewal and time costs. It also creates `results/annual_trace.csv`.
- `extension.py` performs the post hoc threshold and delivery analyses below. `verify_thresholds.py` checks those results with scalar model evaluations and writes `results/thresholds.csv`. These are numerical consistency checks within the model. They do not validate the causal effect of exercise or the assumed duration of practice.

### Key output files in results/

| Question | Files |
|---|---|
| Primary lifetime point estimates | planned_arm_totals.csv, planned_pairs.csv |
| Primary paired simulations | planned_psa_summary.csv, planned_psa_ambulatory.csv, planned_psa_dependence.csv, planned_paired_draws.csv |
| Primary three-strategy decisions (Tables A.15 and A.16) | planned_threshold_decisions.csv, planned_ceac.csv, planned_ceac_ambulatory.csv, planned_decision_summary.json |
| Continuation at projected enrollment (Figure 1) | planned_persistence_thresholds.csv, planned_persistence_curve.csv |
| First-year direct effect and time-weighted ambulatory SBP | planned_timing.csv, extension.json |
| Five-year sensitivity for B versus W | budget_walking.csv |
| Standardized lifetime outcomes and pairwise uncertainty | arm_totals.csv, clinical_decomposition.csv, paired_draws.csv, psa_summary.csv |
| Structural scenarios and dependence assumptions | structural_scenarios.csv, psa_dependence.csv |
| Standardized office and ambulatory cost-effectiveness probabilities | ceac.csv, psa_ambulatory.csv, ceac_ambulatory.csv, threshold_decisions.csv, decision_summary.json |
| Standardized continuation and diagnostic catch-up | persistence_thresholds.csv, persistence_curve.csv, persistence.json, catchup_resource_grid.csv |
| Life expectancy and survival after a first event (Table A.7) | event_survival.csv |
| Annual spending and changing enrollment | budget_by_year.csv, budget_replenished.csv, budget_inputs.json |
| Longer support and participant time | support_scenarios.csv, support_annual.csv, renewal_time_valuation.csv, participant_time.csv |
| Direct cardiovascular effect thresholds (Table A.17) | thresholds.csv, extension.json |
| Capacity and comparator assumptions | class_capacity.csv, extension.json |
| Hypothetical split between B and W versus W for all (Table A.18) | service_mix.csv, extension.json |
| Paired clinical and medication scenarios (Tables A.19–A.20) | policy_clinical.csv, policy_budget.csv |
| Wristband costs and decision probabilities (Table A.21) | policy_device_psa.csv, policy_clinical.csv, policy_budget.csv |
| Grouping and workforce (Tables A.22–A.23) | policy_staffing.csv |
| Training, rooms and spending thresholds (Table A.24) | policy_overheads.csv |
| Baseline contrasts and site allocation (Tables A.25–A.26) | policy_office_contrasts.csv, policy_site_allocation.csv |
| Alternative visit timing | visit_timing.csv, visit_timing_thresholds.csv |

The life table comparison in Section A.11 uses the reference and WHO 2023 life table rows in `structural_scenarios.csv` (column `nmb_BU`, unrounded values). These standardized comparisons use groups of 20.

The output basenames in `figures.py` map to Figure 1 (fig1_persistence_cost), Figure 2 (fig2_community_budgets), Fig. A.1 (figS1_scenarios), Fig. A.2 (figS2_ceac) and Fig. A.3 (figS3_markov_model).

### Main figure export

The manuscript uses Figure_1.tif and Figure_2.tif. Each is a single-page grayscale rendering of its corresponding vector PDF at 1,200 dpi with LZW compression. The PDF copies are Figure_1.pdf and Figure_2.pdf. To create the submission copies after generating the figures, run the following optional Python code from the model directory with pypdfium2 and Pillow installed. This step writes files to a new `submission_art` directory and does not change the numerical results.

```python
from pathlib import Path
from shutil import copyfile
import pypdfium2 as pdfium

destination = Path("submission_art")
destination.mkdir(exist_ok=True)
for index, name in enumerate(("fig1_persistence_cost", "fig2_community_budgets"), start=1):
    source = Path("figures") / (name + ".pdf")
    copyfile(source, destination / f"Figure_{index}.pdf")
    pdf = pdfium.PdfDocument(source)
    page = pdf[0]
    bitmap = page.render(scale=1200 / 72, grayscale=True)
    image = bitmap.to_pil()
    image.save(destination / f"Figure_{index}.tif", dpi=(1200, 1200), compression="tiff_lzw")
    image.close()
    bitmap.close()
    page.close()
    pdf.close()
```


## Reading the estimates

At the reference willingness to pay of CNY 99,665 per QALY, incremental net monetary benefit (INMB) is 99,665 times the change in QALYs minus the change in costs. A positive value favors the intervention over its specified comparator. A zero difference in cost alone represents cost neutrality.

The office and ambulatory analyses share a baseline hypertension hazard calibrated in U to 32.4% cumulative incidence at 28 months. The office analysis uses first-year time-weighted systolic and diastolic differences, then the week-52 contrasts during continued practice. The ambulatory analysis applies the week-52 difference in 24-hour systolic pressure throughout active practice with a zero diastolic difference. The two specifications differ in measurement, timing and diastolic handling. The reference continuation assumption, based on a tai chi proxy, assigns 39.6% of enrollees to continue in year 2 and 15.7608% in year 3. Full diagnostic catch-up closes the remaining hypertension diagnosis gap on cessation among surviving participants who have not had a cardiovascular event.

At projected enrollment, the reference office analysis gives BU incremental cost of CNY 14.69, incremental QALYs of 0.003175 and INMB of CNY 301.77. In the 5,000 simulations, 35.52% show lower BU cost, 98.02% show positive BU INMB and 80.14% rank B first. With ambulatory inputs, 82.02% show positive BU INMB and 52.96% rank B first. These percentages are conditional on the specified clinical assumptions.

With 20 enrollees per delivery group and reference office inputs, BU yields a cost difference of −0.33 CNY, a QALY difference of +0.003175 and INMB of +316.80 CNY per enrollee. Of 5,000 draws, 98.64% favor B over U on INMB, 47.16% indicate lower cost for B than U and 81.60% place B first among all three arms. With ambulatory inputs, 85.68% favor B over U and 56.16% place B first. The deterministic count of 60 positive BU results among 65 scenarios has no associated probability weighting.

### Five-year comparison at projected enrollment

In `budget_by_year.csv`, select the five rows with `uptake=0.10`, `sites=10`, `capacity=20`, `watch=100` and `pool_mult=1`. Sum the unrounded annual values before rounding the five-year result.

Table 2 uses the `enrolled` and `classes` columns in these rows. Multiply each annual group count (`classes`) by 6 for Baduanjin instructor hours, including preparation and review. The 10-site scenario requires 40, 30, 30, 20 and 20 groups, or 840 hours in total. Changing only `sites` to 30 produces 60, 30, 30, 30 and 30 groups, or 1,080 hours. The change of 240 hours holds annual enrollment and the group limit fixed. Costs and enrollment totals use unrounded values.

The technical appendix has an independent reference list. Its section, table, and figure numbers have the prefix A. Model parameters and scripts retain their original identifiers.

| Projected spending in 2025 CNY per 100,000 urban adults | U | W | B |
|---|---:|---:|---:|
| Delivery spending (`gross_U`, `gross_W`, `gross_B`) | 255,229 | 451,509 | 503,585 |
| Additional delivery spending for B versus each comparator | 248,357 | 52,076 | — |

For each arm, combined spending is delivery spending plus medical spending. `net_BvU` and `net_WvU` report differences in combined spending relative to U. Subtract `net_WvU` from `net_BvU` to obtain the difference for B versus W. The amounts in these columns are undiscounted budget differences. They exclude the monetary value of health gains.

## Post hoc analyses

These calculations leave the original 65 deterministic scenarios unchanged. All cost projections use unrounded inputs.

### Direct cardiovascular effect

For Table A.17, the multiplier k changes the direct effect of the blood pressure contrast on first stroke, myocardial infarction and heart failure among participants still free of hypertension and cardiovascular disease. Each hazard ratio becomes exp(k × ln(HR)). The hypertension-onset pathway, medication rules and diagnostic catch-up rule remain fixed within each scenario. A value of 0 suppresses the direct pathway and 1 retains it in full. The threshold is the fraction of the modeled log hazard ratio required to reach zero BU INMB. It cannot be interpreted as an absolute event reduction, a probability or a continuation percentage.

The scenarios combine office or ambulatory inputs, reference continuation or cessation after year 1, and either 20 people per delivery group or the projected mean group size. Dividing five-year enrollment by 140 groups gives a mean of 16.03 enrollees. Using this mean adds 15.02 CNY to the incremental cost of B versus U in the age-57 cohort, leaving risks and cohort composition unchanged. The year-2 share needed for lifetime cost neutrality under office inputs rises from 39.30% to 52.87% when year-3 continuation equals 0.398 times the year-2 share.

The script tests monotonicity at 2,001 equally spaced k values from 0 to 1, then linearly interpolates the zero crossing. The verification script uses effective group sizes directly in each arm. It checks the signs at k ± 0.00001 and evaluates INMB at the crossing and at 0, 0.5 and 1. At the projected mean group size, ambulatory inputs yield thresholds of 38.98% with reference continuation and 75.65% with cessation after year 1.

### Timing of the cardiovascular effect and ambulatory blood pressure

In `planned_timing.csv`, the comparison is B minus U. The rows with `year1_direct_effect=None` suppress the direct effect on first cardiovascular events during the first year only. The effect on hypertension onset is preserved. Direct effects apply again during continued practice. At projected enrollment and reference continuation this gives BU INMB of CNY 62.70 for office inputs and −16.54 for week-52 ambulatory inputs. The corresponding last column of Table A.17 uses `INMB_no_y1_CVD` in `extension.json`. Setting k to 0 instead suppresses the direct effect in every year.

A separate calculation uses the two reported 24-hour SBP contrasts for B versus U (Pu et al., 2026). The assumed baseline contrast is zero. The two trapezoids from weeks 0 to 12 and 12 to 52 give [12 × (0 − 3.1) / 2 + 40 × (−3.1 − 3.3) / 2] / 52 = −2.81923 mm Hg. For `Ambulatory_12_52`, the first-year hypertension and first-event log hazard effects are both scaled by this mean divided by −3.3. Diastolic differences remain zero, and eligible continuing participants retain the week-52 contrast thereafter. BU INMB is CNY 89.12 with reference continuation and CNY 11.28 with cessation after year 1. Only B versus U is evaluated with this interpolation.

### Group capacity and choice of comparator

The five-year model holds enrollment fixed. Raising the group limit from 20 to 40 reduces the number of delivery groups from 140 to 80 and B delivery costs from 224.42 to 188.25 CNY per enrollee. The five-year increase for B versus U, including medical offsets, is 95,447 CNY with a limit of 20 in both arms and 22,692 CNY with a limit of 40 in both arms. If only B moves to 40 while U stays at 20, the increase is 14,286 CNY. Figure 2 applies the same group limit to both arms of each comparison.

A separate lifetime comparison of B at group limits of 40 and 20 applies the projected unit savings to the age-57 cohort. It scales both the hypertension-onset and direct first-event log hazard effects together in the larger groups only. Equipment cost, medication inputs and continuation remain fixed. The estimated savings offset a loss of up to 9.29% of both modeled log effects with office inputs or 17.17% with ambulatory inputs. These hypothetical tolerances do not estimate an observed effect of group size.

### Hypothetical allocation between B and W

Table A.18 compares a split between B and W with allocating everyone to W at a group limit of 20. This illustration budgets staff time separately for each arm at each of 10 sites. Annual enrollment, site distribution and clinical case mix remain fixed. For each arm and year, delivery groups = 10 × ceil(arm enrollment / (10 × group limit)). The calculation assumes no pooling of fixed costs and no effect of group capacity on outcomes. The model weights five-year medical costs by the share assigned to each arm.

With a group limit of 20, equal allocation gives 80 delivery groups per arm, compared with 140 groups if all enrollees receive W. Under these assumptions, delivery costs increase by 49,372 CNY and medical spending falls by 36,492 CNY, for a combined increase of 12,880 CNY. These group counts depend on the separate allocation of staff time. The scenario estimates neither demand for each activity nor the number of exercise sessions.

### Visit timing

The extraction in `inputs.json` assigns the penultimate visit to week 36. To check sensitivity to this timing assumption, `visit_timing.py` moves the penultimate office blood pressure and medication measurements to week 32 in memory. It preserves every observed value and the week-52 contrasts, recomputes first-year time-weighted exposures, then restores the original schedule. For the ambulatory analysis only medication timing changes. This comparison cannot establish actual visit dates.

Using office inputs, reference continuation and 20 enrollees per delivery group, BU INMB changes from 316.80 to 317.37 CNY, WU from 200.89 to 200.22 CNY, and BW from 115.91 to 117.14 CNY. The largest absolute change across the eight thresholds in Table A.17 is less than 0.07 percentage points. The timing analysis is reported separately from the 65 deterministic scenarios.

## Additional clinical and delivery scenarios (Appendix A.15)

The command above runs `implementation.py`, which calls `policy_scenarios.generate` after the reference calculations. The seven additional CSV files sit in `results/`. The launcher also runs `verify_policy.py`. These post hoc analyses are separate from the 65 standardized scenarios. Costs are in 2025 CNY, with no currency conversion in the workbook.

- `policy_clinical.csv` contains fixed-input lifetime differences per enrollee at the average 16.0282 people per group for the 10-site reference program. BU, WU, BW are first strategy minus second. Office and Ambulatory_52 designate distinct model specifications. The latter uses week-52 24-hour systolic contrasts and no diastolic contrast. Turning off direct event protection for year 1 or for all active years retains the hypertension-onset pathway. The medication floor uses week-52 medication prevalence as a lower bound on first-year diagnoses. The combined test uses the pooled initial BP after diagnosis. This is distinct from equalizing drug exposure for costing.
- `policy_budget.csv` reports five-year delivery, medical and combined spending differences. The common exposure scenario uses U's first-year exposure for medication and monitoring costs in each new cohort. It retains arm-specific BP effects. The wristband scenario changes only U's delivery costs. Every trial arm actually received a wristband.
- `policy_device_psa.csv` shows mean lifetime INMB and probabilities at CNY 99,665 per QALY. The 5,000 paired draws use seed 2701. The wristband price enters once, outside the uncertainty multiplier for other delivery inputs. The probability of ranking first is over all three options. The pairwise probability refers only to the specified prescription versus U. Missing probabilities for U versus itself are intentional.
- `policy_staffing.csv` holds total annual enrollment fixed and divides it evenly over sites and intakes before rounding up the group count within each site and intake. The reference allows one pool per year per site. Shorter windows do not change medical follow-up, waiting time or uptake. The per-person rule uses 12/20 hours of support per participant. Health workers also provide 2 hours of education per group and 0.5 hours of guidance per prescription enrollee. B requires another 6 instructor hours per group. Columns with prefix combined_ refer to five-year spending. Columns with prefix lifetime_inmb_ apply the change in delivery cost per person to the lifetime model. Clinical effects stay fixed.
- `policy_overheads.csv` starts from the site-specific group count and delivery cost. The five-year break-even hours keep medical spending fixed. The illustration adds CNY 3,000 for training per site and CNY 400 for a room per B group. Neither figure is a measured unit cost. The per-person increment reduces B's lifetime INMB.

### Office contrasts and allocation across sites (Section A.15.3)

The launcher also invokes `contrast_and_sites.py` through `implementation.py`. Its first check adds a fraction of each difference in baseline group means to the corresponding reported between-group change at every follow-up visit. A fraction of zero reproduces the original fixed-input results. One approximates the difference in follow-up means. Neither the intermediate fraction nor the full shift represents individual-level baseline adjustment. The time-zero effect stays zero. Inputs are restored in memory before the next analysis. No patient records are generated.

The second check converts the projected annual enrollments to integers by the largest remainder method, preserving the rounded total of 2,244. Each person chooses a site independently and with equal probability. For each year, with n enrollees and s sites, the expected number of groups is s times the probability-weighted sum of ceil(k / 20) for k = 0 through n under a binomial distribution with parameters n and 1/s. Zero participants require zero groups. The primary budget instead reserves groups for evenly divided expected enrollment. `verify_policy.py` checks the expectation using binomial coefficients independently of the probability recursion.

### Using the accompanying workbook

On Budget, B3:B6 control population, uptake, sites and capacity. B7 selects 1, 2 or 4 intakes per site per year. B8 selects the monitoring rule. B9 selects 2025 CNY or delivery-only mode. B33:B37 are the CNY prices. C33:C37 are separate local prices to be supplied in one currency. Enter zero for a resource that carries no charge. Local mode suppresses medical and combined spending. Eligibility patterns remain those of the Chinese model. For Table A.21's device scenario set the wristband price for U to zero while keeping the prescribed-arm price at 100. For Table A.23 retain 20 places, group-based monitoring and reference prices. Rows 27–30 show workforce hours. The workbook does not recalculate clinical scenarios, lifetime outcomes, or extra training and room fees.
