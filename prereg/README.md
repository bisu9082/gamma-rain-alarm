# Criteria fixed in advance for the tests of the combined rule

These are the working files that fixed each step before the data or results named in them existed. They are unchanged copies of the originals, which were written in Korean; the summaries below are translations. Times are Korea Standard Time (UTC+9) and are the times at which the originals were saved on the authors' computer.

| File | Saved | SHA-256 (first 12) | Content |
|---|---|---|---|
| `1_finland_2026_criteria_ko.md` | 2026-12-24 22:15 | 8711f4866efa | Combined rule, test in Finland |
| `2_us_2026_criteria_ko.md` | 2026-12-24 23:07 | 011eed1dca84 | Test in the United States, with checks of the new rain record |
| `3_us_2026_note_before_check_P3_ko.md` | 2026-12-24 23:08 | 39339a08026e | How check P3 is read, written before it was run |
| `4_us_2026_deviation_1_ko.md` | 2026-12-25 11:01 | fed2fe8b75a2 | First deviation: reading of empty hourly rain |
| `5_us_2026_deviation_2_ko.md` | 2026-12-25 11:12 | 19e23e15fe10 | Second deviation: verification against 5 min precipitation |

## 1. Finland, May to October 2026 (`16_combined_rule.py`)

Written before the Finnish records of 2026 were downloaded. Until then only the number of values in three hours at three stations had been counted, to see that data existed. The combined rule applies separate thresholds for wet and dry hours to the residual of the rain-based correction and gives half of the 12 false alarms per year to wet hours. The share of one half had been chosen from earlier results and was not to be changed. Stations: the 27 of the main analysis; a station is dropped when the season holds less than 0.25 years of usable hours or fewer than 100 release starts in rain. Criteria, for country means with the intervals of the main analysis:

- N1: 1 h release at the detection limit, dry start: combined minus uniform, interval entirely below 0.
- N2: same release, start in rain: combined minus uniform, upper limit of the interval below 10 points. The margin is the authors' choice, about one seventh of the loss of the rain-specific rule (72 points).
- N3: same release, start in rain: combined minus rain-specific, interval entirely below 0.
- N4: 6 h release at 0.75 times the limit, start in rain: combined minus uniform, interval entirely below 0.
- N5: false alarms of the combined rule in the season at most 1.25 times those of the uniform rule.

All five must hold. The result is reported either way. The same code must first reproduce the results of 2023 to 2025 for the other rules, and the test is run once. Results of the combined rule for 2023 to 2025 are estimates only.

## 2. United States, May to October 2026 (`19_combined_us2026.py`)

Written when the existence of the files had been checked by header requests and nothing had been downloaded. Same criteria N1 to N5, same margin, same rule for dropping stations, single run. Rain comes from GHCNh because the record of the main analysis ends in August 2025. Checks on 2025, before any file of 2026 is opened: P1, a station is used only if its hourly rain in the two records correlates at 0.90 or more from 1 May 2025 to the end of the older record; P2, at least 40 of 53 stations pass P1; P3, with the rain of 2025 taken from GHCNh, the mean shares of missed releases (five rules, four releases) change by at most 3.0 points. If P2 or P3 fails, 2026 is not opened. The reading of the rain variable is fixed on the overlap and not changed after 2026 is opened.

## 3. Note before P3

P1 had given identical values at all 53 stations. The note fixes that P3 compares the same period (GHCNh cut at the end of the older record) and that September and October 2025 are not evaluated.

## 4. First deviation

On opening the files of 2026: from September 2025 GHCNh gives an hourly value only when rain or a trace fell. Under the fixed reading (empty means unknown) no station had enough usable hours, and no alarm rule was evaluated. New reading for 2026: (1) an hour with a value of a routine report (FM-15) keeps it; (2) otherwise, rain above 0 in another type of report makes the hour unknown; (3) otherwise, a report within 3 min of the routine minute makes it 0 mm; (4) all other hours are unknown. Verification against the 6 h totals of the same files, May to October 2026: a station is kept with at least 20 totals above 0 and agreement of at least 0.80 (difference at most the larger of 1.0 mm and 10%); at least 40 stations must pass (V2); if V2 fails, 2026 is not evaluated and the criteria are not changed again.

## 5. Second deviation

The 6 h totals are absent from April 2026 onwards, so that no station could be checked and V2 failed. The corresponding author decided to set the stopping rule aside and to verify the reading against the 5 min precipitation of the same files. Before the criteria were written, the availability, unit and timing of that variable were surveyed (`survey_5min_precipitation.py`, `.csv`); the share of hours read as dry that show rain was not computed in the survey. Criteria, May to October 2026, for hours whose 60 min up to the routine report hold at least 11 values: V1a, at least 500 such hours read as 0 mm, of which at most 0.5% show more than 0.3 mm; V1b, at least 20 hours with more than 0.3 mm, of which at most 5% are read as 0 mm; V2, at least 40 stations pass both. If V2 fails, the test ends. The reading itself is unchanged.

Outcome: `out/combined_us2026_precheck.txt`, `out/combined_us2026_verify.txt`, `out/combined_us2026_test.txt`.
