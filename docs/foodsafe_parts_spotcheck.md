# Spot-check sheet for D3

Five parts were drawn at random from the 53 part IDs in file order (Z01 to X17), using Python's `random.Random(20261214).sample(ids, 5)`. Seed: 20261214. Draw: Z06, F05, F07, Z05, Z03. The same seed over the original 49 IDs gave the same five, so adding X14 to X17 did not change the draw. X01 (gallic acid) is added by hand as a sixth part, because the draw contains no X row and X01 carries the one decision that depends on a rule of yours.

The FDA, JECFA and EU pages are web pages without line numbers, so "find" below means the field label and the value to look for. eCFR sections are given by section number and the entry to find. I read each FDA page and eCFR section below live on 2026-12-15 and each matched its CSV row. The JECFA and EU rows were read on 2026-12-14 only, except for X01, which I re-read on 2026-12-15.

A check by me does not test my own reading. Please compare two or three of these six parts with the pages yourself.

## Z06 pyruvic acid (CAS 127-17-3)

CSV row: status food_additive_regulation, regulation 21 CFR 172.515, FEMA 2970, EU FL 08.019 (CoE 19), JECFA flavouring no. 936.

| Source | Page | Find |
|---|---|---|
| FDA inventory entry | https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=FoodSubstances&id=PYRUVICACID | "CAS Reg. No. (or other ID)*: 127-17-3"; "Used for*† (Technical Effect): FLAVORING AGENT OR ADJUVANT"; "Food additive and GRAS regulations (21 CFR Parts 170-186)*: 172.515"; "FEMA No.*: 2970"; "FEMA GRAS Publication No(s).*: (3, 25)"; "JECFA Flavor Number*: 936" |
| eCFR 21 CFR 172.515 | https://www.ecfr.gov/api/versioner/v1/full/2026-12-01/title-21.xml?part=172&section=172.515 | "Pyruvic acid." in the list in paragraph (b) of synthetic flavoring substances and adjuvants; the condition in paragraph (a) that they are used in the minimum quantity required to produce the intended effect |
| JECFA database | https://apps.who.int/food-additives-contaminants-jecfa-database/Home/Chemical/4790 | JECFA no. 936, COE 19, FEMA 2970; the 2001 evaluation (TRS 909) of no safety concern at current intake as a flavouring agent; no CAS number on the page |
| EU flavourings table | https://ec.europa.eu/food/food-feed-portal/screen/food-flavourings/search | Search the name "pyruvic": FL 08.019, CoE 19, JECFA 936 |

## F05 cinnamic acid (CAS 621-82-9)

CSV row: status food_additive_regulation, regulation 21 CFR 172.515, FEMA 2288, EU FL 08.022 (CoE 22), JECFA flavouring no. 657. The CSV note says the file SMILES leaves the double bond geometry unspecified, while PubChem's record (CID 444539) specifies it.

| Source | Page | Find |
|---|---|---|
| FDA inventory entry | https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=FoodSubstances&id=CINNAMICACID | "CAS Reg. No. (or other ID)*: 621-82-9"; "Used for*† (Technical Effect): FLAVORING AGENT OR ADJUVANT"; "Food additive and GRAS regulations (21 CFR Parts 170-186)*: 172.515"; "FEMA No.*: 2288"; "FEMA GRAS Publication No(s).*: (3, 25)"; "JECFA Flavor Number*: 657" |
| eCFR 21 CFR 172.515 | https://www.ecfr.gov/api/versioner/v1/full/2026-12-01/title-21.xml?part=172&section=172.515 | "Cinnamic acid." in the paragraph (b) list |
| JECFA database | https://apps.who.int/food-additives-contaminants-jecfa-database/Home/Chemical/3509 | JECFA no. 657; the 2000 evaluation of no safety concern at current intake as a flavouring agent |
| EU flavourings table | https://ec.europa.eu/food/food-feed-portal/screen/food-flavourings/search | Search the name "cinnamic": FL 08.022, CoE 22, JECFA 657 |

## F07 vanillic acid (CAS 121-34-6)

CSV row: status fema_flavour_only, no 21 CFR section, FEMA 3988, EU FL 08.043 (CoE 697), JECFA flavouring no. 959. The CSV also records an eCFR text search for "vanillic acid" with 0 results.

| Source | Page | Find |
|---|---|---|
| FDA inventory entry | https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=FoodSubstances&id=VANILLICACID | "CAS Reg. No. (or other ID)*: 121-34-6"; "Used for*† (Technical Effect): FLAVORING AGENT OR ADJUVANT"; "FEMA No.*: 3988"; "FEMA GRAS Publication No(s).*: 20"; "JECFA Flavor Number*: 959". The page has no "Food additive and GRAS regulations" line at all, which is what the status rests on |
| eCFR 21 CFR 172.515 | https://www.ecfr.gov/api/versioner/v1/full/2026-12-01/title-21.xml?part=172&section=172.515 | Vanillic acid is absent from the paragraph (b) list. The only vanillin-related entry is "Vanillin acetate; acetyl vanillin" |
| eCFR text search | https://www.ecfr.gov/api/search/v1/results?query=%22vanillic%20acid%22&per_page=10&hierarchy%5Btitle%5D=21 | "total_count":0 |
| JECFA database | https://apps.who.int/food-additives-contaminants-jecfa-database/Home/Chemical/2840 | JECFA no. 959, FEMA 3988; the 2001 evaluation of no safety concern at current intake as a flavouring agent |
| EU flavourings table | https://ec.europa.eu/food/food-feed-portal/screen/food-flavourings/search | Search the name "vanillic": FL 08.043, CoE 697, JECFA 959 |

## Z05 lactic acid (CAS 50-21-5)

CSV row: status gras_regulation, regulation 21 CFR 184.1061, FEMA 2611, EU E 270 and FL 08.004, JECFA 930 with ADI not limited. The CSV note flags that 50-21-5 is not among the CAS numbers in 184.1061.

| Source | Page | Find |
|---|---|---|
| FDA inventory entry | https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=FoodSubstances&id=LACTICACID | "CAS Reg. No. (or other ID)*: 50-21-5"; "Food additive and GRAS regulations (21 CFR Parts 170-186)*" listing 172.814, 178.1010 and 184.1061; "Food labeling and standards regulations (21 CFR Parts 100-169)" listing 133.123, 133.124, 133.129, 133.169, 133.173, 133.178 and 133.179; "FEMA No.*: 2611"; "FEMA GRAS Publication No(s).*: (3, 25)"; "JECFA Flavor Number*: 930"; "Select Committee on GRAS Substances (SCOGS): See report SCOGS no. 116" |
| eCFR 21 CFR 184.1061 | https://www.ecfr.gov/api/versioner/v1/full/2026-12-01/title-21.xml?part=184&section=184.1061 | Paragraph (a) names three CAS numbers (dl 598-82-3, l 79-33-4, d 10326-41-7) and not 50-21-5; paragraph (c)(2) excludes infant foods and infant formulas; good manufacturing practice; the citation 49 FR 35367, Sept. 7, 1984 |
| JECFA database | https://apps.who.int/food-additives-contaminants-jecfa-database/Home/Chemical/3367 | INS 270, JECFA 930, COE 4, FEMA 2611; "ADI NOT LIMITED" (1973); the 2001 evaluation of no safety concern as a flavouring agent |
| EU tables | https://ec.europa.eu/food/food-feed-portal/screen/food-additives/search and https://ec.europa.eu/food/food-feed-portal/screen/food-flavourings/search | Additives: lactic acid E 270. Flavourings: FL 08.004, JECFA 930 |

## Z03 citric acid (CAS 77-92-9)

CSV row: status gras_regulation, regulation 21 CFR 184.1033, FEMA 2306, EU E 330, JECFA 218 with ADI not limited.

| Source | Page | Find |
|---|---|---|
| FDA inventory entry | https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=FoodSubstances&id=CITRICACID | "CAS Reg. No. (or other ID)*: 77-92-9"; "Color additive regulations (21 CFR Parts 73, 74, 81, 82)*^: 73.85"; "Food additive and GRAS regulations (21 CFR Parts 170-186)*" listing 172.755, 172.861, 173.160, 173.165, 173.280, 178.1010 and 184.1033; the "Food labeling and standards regulations" line with 19 sections (131.111 to 169.150); "FEMA No.*: 2306"; "FEMA GRAS Publication No(s).*: (3, 25)"; "JECFA Flavor Number*: 218"; "SCOGS no. 84" |
| eCFR 21 CFR 184.1033 | https://www.ecfr.gov/api/versioner/v1/full/2026-12-01/title-21.xml?part=184&section=184.1033 | Paragraph (a) gives CAS 77-92-9; paragraph (c) sets no limitation other than good manufacturing practice; the citation 59 FR 63895, Dec. 12, 1994 |
| JECFA database | https://apps.who.int/food-additives-contaminants-jecfa-database/Home/Chemical/3594 | JECFA 218, INS 330; "ADI NOT LIMITED" (1973, group) |
| EU additives table | https://ec.europa.eu/food/food-feed-portal/screen/food-additives/search | Citric acid E 330. It is absent from the flavourings table |

## X01 gallic acid (CAS 149-91-7), added by hand

CSV row: status not_in_fda_inventory, evidence tier eu_listed_only, EU FL 08.080 (CoE 10170), x_row_decision exclude. All four pages below were read on 2026-12-15.

| Source | Page | Find |
|---|---|---|
| EU flavourings detail page | https://ec.europa.eu/food/food-feed-portal/screen/food-flavourings/search/details/POL-FFL-IMPORT-4300 | "Fl No" 08.080; Council of Europe number 10170; CAS 0000149-91-7; purity at least 95%; all categories of flavoured foods under Regulation (EU) No 872/2012; individual restrictions none; the JECFA number is blank |
| FDA inventory, search by CAS | https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=FoodSubstances&sort=Sortterm&order=ASC&startrow=1&type=basic&search=149-91-7 | 0 records |
| FDA inventory, search by name | https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=FoodSubstances&sort=Sortterm&order=ASC&startrow=1&type=basic&search=gallic | 3 records: dodecyl gallate (1166-52-5), octyl gallate (1034-01-1), propyl gallate (121-79-9). Gallic acid is not among them |
| FDA GRAS notice inventory | https://www.hfpappexternal.fda.gov/scripts/fdcc/index.cfm?set=GRASNotices&sort=GRN_No&order=DESC&startrow=1&type=basic&search=gallic | 0 records |
