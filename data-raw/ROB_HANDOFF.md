# Risk-of-bias rework: handoff (started 2026-12-11)

## Status 2026-12-12
- `rob_adjudication.csv` is **final**: 116 rows, all `ok`, and every row has a reason written by Eric.
  - Convention: for self-report outcomes, outcome blinding follows participant blinding.
  - Convention: for clinician-rated outcomes, "double-blind" alone gives unclear.
  - Convention: unblinded personnel don't make blinding of participants and personnel high when participants were blinded and the outcome is self-report (Afsharfar, Khodadad, Jalali-Chimeh).
- **Rule A chosen** (already coded). It gives 42 low / 31 unclear / 44 high across the 117 quality rows.
- Text updated:
  - Manuscript Methods (`#sec-risk-bias`).
  - Appendix CINeMA within-study bias paragraph.
  - New bullet under Appendix "Deviations from the registered protocol". The protocol did not name key domains, so the text must not say "pre-specified".
- Still open:
  - Putranto year.
  - Search date is now "[MONTH DAY], 2026 [COAUTHORS: ...]" in Manuscript.qmd (abstract and Methods). The PRISMA counts hard-coded in R/tables.R (~line 389) still need the update-search numbers.
  - The adjudication table isn't in the Appendix yet. The Methods says "listed in the Appendix".
  - Next-steps 2–5 below.

## Why
Reviewer JAFD-D-26-07147 questioned the RoB overall judgments. The Methods say
overall = worst domain, but the ratings don't follow that. The analysis data
(`raw_clean.csv` → `data/quality.rds`) also departs from the Covidence
consensus in many cells, with no record of why:
- 5 overall ratings were downgraded, e.g. Mousa, Chassoux and Fazelian from high to low.
- About 40 domain cells were changed or filled in.

Goal: rebuild the ratings so they can be reproduced and every change is documented.
1. Start from the Covidence consensus.
2. Apply a third-reviewer adjudication table (Eric).
3. Derive the overall rating from the domains with a stated rule.

## Done so far (nothing downstream has been changed yet)
- `data-raw/local/review-461908-all-data-quality-assessment-20261212121620.csv`:
  the full Covidence export (all reviewers plus consensus), copied from Downloads.
- `data-raw/rob_adjudication.csv`: **draft** adjudication table, 94 rows.
  - Columns: study, domain, consensus, analysis_data (the current stored value),
    raters, adjudicated, status, reason.
  - `status = ok` (34 rows): the consensus cell was blank and both raters agreed. Safe.
  - `status = rule` (15 rows): "other bias" was rated high/unclear for a reason
    that isn't a bias (power, sample size, generalizability, population, dose,
    duration, no placebo arm). These are recoded to low. Mousa is one of them.
  - `status = check` (45 rows): **needs Eric's decision**. These are:
    - places where the analysis data departed from consensus (the draft reverts to consensus)
    - blank consensus cells where the raters split (the draft keeps the analysis-data value)
    - judgment calls on "other bias" (Chassoux, deVargas, Jalali-Chimeh, Nowak,
      Field, Adams, Wadud, America)
- `data-raw/rob_adjudicate.R`: plain script that does the following.
  1. Reads the consensus.
  2. Applies the `adjudicated` column.
  3. Checks there are no blanks and no unmatched rows.
  4. Applies the overall rule.
  5. Prints a comparison with the current data.
  6. Writes `data/quality_adjudicated.rds`, in the same format as `quality.rds`.
  - `data/quality.rds` is **not** overwritten.
- Run it with `Rscript data-raw/rob_adjudicate.R` from the project root.

## Overall rule currently coded (Rule A)
- high: any domain is high
- low: sequence, concealment, both blinding domains and incomplete outcome are all low
- unclear: otherwise

Under this rule, unclear selective reporting or other bias alone doesn't stop a
study from being low, which answers the reviewer's point about older trials.

Counts for the 106 studies in the analysis:

| | low | unclear | high |
|---|---|---|---|
| current analysis data | 55 | 19 | 32 |
| Rule A (strict, coded) | 39 | 23 | 44 |
| Rule B (alternative) | 45 | 17 | 44 |

Rule B is the same as Rule A, except a study can still be low if the blinding
and incomplete-outcome domains are low and only one of sequence/concealment is unclear.

The jump in high ratings comes mostly from studies the raters themselves gave a
high domain but didn't rate high overall: Bagheri, Bhudia, Frandsen, Gugger,
Porto, Resler, Zaromytidou, KhalighiSikaroudi. It also comes from reverting the
undocumented downgrades.

## Decisions for Eric (morning)
1. **Go through the `check` rows** in `rob_adjudication.csv`. Edit `adjudicated`
   (low/unclear/high) and set `status` to `ok`. The `reason` column is the change
   log, so keep it accurate.
2. **Mousa 2018 still ends up high.** "Other bias" goes to low, but the consensus
   rated incomplete outcome data high: 17 of 65 excluded, completers-only analysis.
   If you think that's wrong, re-read the paper and record it in the table with a
   reason. Don't change the overall rating directly.
3. **Choose Rule A or Rule B** (or another rule), then make the Methods say exactly that.
4. **Putranto: 2024 (Covidence) or 2025 (extraction)?** The script maps between them for now.
5. The Porto 2025 and Mikola 2026 years fall after the July 2024 search date.
   Explain this or update the search date in the text.

## Next steps for a worker (once the table is final)
1. Rerun `Rscript data-raw/rob_adjudicate.R`. It must finish without stopifnot
   errors and with no `check` rows left.
2. Make it the source of truth:
   - In `data-raw/final_clean.R` (around lines 804–947, `#### get quality data ####`),
     build `quality` from `data/quality_adjudicated.rds`, not from the `bias.*`
     columns of `raw_clean.csv`.
   - Make sure `full_data$bias`, `analysis_data$bias` and `dose_data$bias` pick up
     the new overall rating.
   - Keep `data/quality.rds` as the saved output. This also fixes the duplicate
     Bhudia row and the `bias.other = "heng"` typo.
   - `R/secondary.R` (the bias-by-domain model) uses the domain columns, so check
     where it gets them.
3. Rerun only what depends on RoB. **The primary analysis (all studies) does not change.**
   - the low-RoB and low+unclear sensitivity analyses
   - the bias-adjusted model and the bias-by-year/domain models in `R/secondary.R`
   - CINeMA inputs
   - RoB figures (`R/quality_plot.R`, `R/figures.R`)
4. Text, in `outputs/documents/Manuscript.qmd` and `Appendix.qmd`:
   - Methods (about line 524) and the Appendix CINeMA section: replace "highest
     level of concern across domains" with the chosen rule. Add a sentence on
     third-reviewer adjudication of blank or discordant consensus cells, and on
     "other bias" being restricted to genuine sources of bias.
   - Deduplicate `qual`.
   - Fix the `most_common_bias` logic. It currently reports selective reporting;
     the correct answer is incomplete outcome data.
   - Recheck every inline RoB percentage.
   - Add the adjudication table, or a summary of it, to the Appendix as the change log.
5. Draft the response to the reviewer's RoB comment from the points above.

## Other items from the earlier numbers audit (not yet done)
- The adverse-events text leaves out antidepressant + zinc, and its raw-count framing is misleading.
- Attrition probably reflects the ITT N.
- The hand-typed word counts are off.
- The bias-by-year models have no adapt_delta/treedepth settings.
