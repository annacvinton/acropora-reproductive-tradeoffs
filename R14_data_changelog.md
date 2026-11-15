# R1.4 data review — changelog

Reviewer 1 comment 1.4 asked about breakage records logged at visits after a
colony's death record. All such records were identified programmatically across
the full monitoring dataset (n = 263 colonies), and the colonies affected were
reviewed against field photographs by W. Million (August 2026).

## Changes applied to the source data

**Big Pine Tag 8 — `T6_BreakType`: blank → `1C`**
Photographs at T6 show the colony broken at the base with the puck still
attached to the substrate; at T9 it remains a nub and could not have broken
further. `T6_Break` was already coded 1, but the type cell was left blank and
the `1C` label was written at T9 instead. Total linear extension corroborates
the T6 timing: 23.735 cm at T3 → 0.519 cm at T6.
*Effect:* retains the colony in the analysis. Without the correction its
breakage pattern is unclassifiable and the colony is dropped entirely — see
coding (d) in the survival-coding sensitivity table (survival_coding_sensitivity.csv).

## Analysis rule applied (source records retained unchanged)

**Breakage records at visits after a colony's death record are excluded from
the mortality model.** These are real observations of skeleton fragmentation,
not data-entry errors, and are retained in the archived dataset. They are
excluded from the survival analysis because they cannot inform a model of
breakage in living colonies. The rule is applied programmatically to all
colonies in `r14_survival.R`; photographic review was used only where the rule
alone was insufficient.

Colonies affected:

| Colony | Photographic finding | Record excluded |
|---|---|---|
| Bahia Honda 27 | Dead by T3; algae-covered at T6; degrading to rubble by T18 | 2C at T6, 1C at T9, 1C at T18 |
| Bahia Honda 29 | Dead at T6; main branch intact at T9 | 1P at T9 |
| E. Sambo 16 | Puck absent from substrate at T6 and thereafter (see below re: survival coding) | 1C at T9 |

## Changes considered and their resolution

**E. Sambo 16 survival coding — recoded from `D` (dead at T6) to lost to
follow-up (censored at T3).**
Photographs show the substrate puck absent from T6 onward: the colony was
not observed dead, it was not observed at all. The dataset codes this
situation as `M` (missing), and the 35 colonies coded missing are treated
as censored by the analysis pipeline; E. Sambo 16 is recoded for
consistency with that convention. This is the one discretionary call in
the R1.4 review and it is not neutral with respect to the headline result:
the primary analysis gives HR 1.97 (p = 0.045), while retaining the field
record as written gives HR 1.81 (p = 0.068). Both are reported in Table
the survival-coding sensitivity table (codings b and c) so the dependence is explicit.

**EDR Tag 30 — death time corrected from T6 to T15 (field data-entry
notes).** Recorded dead at T6, alive at T9 and T12, dead at T15. The field
data-entry notes (C. He) record the T6 photo as missing; the T6 death
record is an error and death occurred at T15.

**Big Pine Tag 25 — recoded from dead (T6) to censored alive at T24
(field data-entry notes).** Recorded dead at T6 with alive records at T24.
The field data-entry notes (C. He) include photographs of the colony alive
at T24; the T6 death record is an error. Censored at T24, the last
assessment confirmed alive. The colony's primary break at T3 (recorded
while alive, TLE 7.491 → 0.629) is unaffected and it remains classified
Primary_Branch. This correction removes one primary-break death from the
model (events 96 → 95).

**Bahia Honda Tag 25 — no change required.**
Died at T3 with an untyped break flag at T9. Under the submitted coding this
pattern was unclassifiable and the colony was silently dropped; under the
corrected coding it resolves to No_Break and re-enters the analysis. This
accounts for the change in sample size from n = 258 to n = 259.

## Additional observations

A dataset-wide sweep found exactly two colonies recorded alive after a death
record (Big Pine 25, EDR 30) out of 267; both are resolved above from the
field data-entry notes, and the pattern is not systematic.

Sixteen colonies carry both `M` and `D` records. E. Sambo 16 is the case
where the ordering is anomalous (absent, then recorded dead); the remaining
fifteen follow the expected sequence and were not reviewed individually.

The `Survival` column contains `M` with trailing whitespace in 229 of 312
missing records. This is inert under the current pipeline, which routes any
non-`A`/`D` code to censored, but any comparison testing `Survival == "M"`
directly would silently miss them. `trimws()` is applied on read in
`revision_01_mixed_effects_models.R`.
