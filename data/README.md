# Data and treatment coding

All trial inputs are aggregates. The numerator in [trials.csv](trials.csv) counts successes among recorded outcomes. The separate assigned count preserves exclusions and missing records.

## Trials with two components

| Study | First component | Second component | Sources and conventions |
|---|---|---|---|
| Kenya | Up front, harvest | No cash gift, cash gift | [Casaburi and Willis (2018), Fig. 4](https://doi.org/10.1257/aer.20171526). Group the [public cash experiment file](https://github.com/maestri-and/CasaburiWillis2018/blob/main/data/data_cashexp.dta) by `B` and `cash`, summing `tookup`. The four cells cover 120 assignments. |
| Australia | Current, simplified sign-up | Peer, senior sender | [BETA (2022), Tables 6 and 7](https://www.pmc.gov.au/sites/default/files/2025-06/report-workplace-giving-2_0.pdf). The arms in grid order are T2, T1, T4 and T3. Success is giving after the emails. |
| Scotland | Planning tool absent, present | No deadline, one week, two weeks, four weeks | [Robb et al. (2025), Table 3](https://doi.org/10.1016/S0140-6736(24)02813-7). Use the restricted cohort for usable returns within three months. The design calculation permits either outcome for the 266 exclusions from 40,000 assignments. |
| Canada | No academic services, services | No merit incentives, incentives | [Angrist, Lang and Oreopoulos (2009)](https://doi.org/10.1257/app.1.1.136), [MIT archive](https://economics.mit.edu/people/faculty/josh-angrist/angrist-data-archive). In STARdatapost.zip, sum and count nonmissing `goodstanding_year1` in STAR_public_use.dta for `control`, `sfp`, `ssp` and `sfsp`. All 22 missing outcomes are allowed either value. Complete randomization at the reported sizes is an assumption. |

[kenya_fields.csv](kenya_fields.csv) counts how many fields have each allocation pattern. Columns n00 through n11 count assignments in a field. The 36 fields are defined by `fid2` in the source file (Git blob `2007f8392536b26dd3d7518f1315651bf2d50ef5`). The program computes total variation between the field weights of each arm and the roster.

[australia_margins.csv](australia_margins.csv) records counts of prior givers, lower-income employees and departures. For each arm the program maximizes the weight adjustment over the joint tables consistent with both reported margins. One sensitivity calculation treats the 27 departures as unknown.

## Bangladesh

[bangladesh.csv](bangladesh.csv) contains diarrhoea cases and reports from [Luby et al. (2018)](https://doi.org/10.1016/S2214-109X(17)30490-4), as used in Table B.3. The outcome is a report free of diarrhoea. The four indicators are water, sanitation, handwashing and nutrition. In the nutrition arm the published count is 62 of 1,766, while the public archive count is 61. The analysis follows the published count. An individual causal interpretation requires the same visits to have reports under each assignment.

[bangladesh_design.csv](bangladesh_design.csv) supplies the 90 blocks and the sum of squared block maxima (7,065,988) from Online Appendix B.5. This last statistic is an input. The program does not reconstruct the baseline roster. Each block assigns two clusters to control and one to each other arm.

## Matching letters

[matching_letters.csv](matching_letters.csv) transcribes Table B.1 for the [Karlan and List (2007)](https://doi.org/10.1257/aer.97.5.1774) experiment. The 36 matching variants cover 736 donations and 33,396 letters. For the ordered grid, exclude the unstated ceiling, then index the ratio and ceiling in increasing order and the example multiplier in decreasing order. The remaining 27 variants cover 551 donations and 25,045 letters.

## Constructed inputs and validation

[proposition2.csv](proposition2.csv) is the constructed rate matrix and contrast in equation (5). The two four-component examples are defined by formula in [figures.py](../figures.py).

[table_c1_reference.csv](table_c1_reference.csv) holds the reported rounded values used for validation after solving the sensitivity programs. The unrestricted row is coded as a 100% cap.
