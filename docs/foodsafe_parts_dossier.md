# Food-safe parts dossier

This dossier covers the 53 parts in `library/foodsafe_parts.csv` and supports D3 (tasks T25 and T26). The original 49 parts are joined by catechin, ellagic acid, phytic acid and resveratrol, added on 2026-12-15 as X14 to X17 with provisional IDs, so "all 49 parts" in the done-when now means 53. `library/foodsafe_parts_status.csv` has one row per part with its status, evidence tier, the regulation or notice behind it, the use and limit where one exists, EU and JECFA or EFSA identifiers, source links and the dates read. This version replaces the 2026-12-14 dossier. Placing the parts file in the repo (T04) is Anish's step.

The repo inventory (`library/substances_added.csv`, list dated 7/28/2026, downloaded 10/6/2026) is a lookup and makes no legal determination.

## What changed since 2026-12-14

- All 36 parts that have an FDA inventory entry now have a live read. 14 were read on 2026-12-14 and the other 22 on 2026-12-15. None disagreed with the repo copy.
- PubChem ran. Every CAS number resolved to one compound record, and 47 of the 49 original file structures match it on formula and connectivity. The two exceptions are drawn forms of the same substance (see the structure notes).
- Regulation (EU) 2018/1481, which removed octyl and dodecyl gallate from the EU additive list, was read in full on EUR-Lex.
- 21 CFR 184.1318 was opened for Z15. It covers glucono delta-lactone and does not list gluconic acid.
- The three open decisions were resolved as evidence tiers (see "Evidence tiers" below), and the X rows that waited on them are now plain "exclude".
- 32 eCFR links in the 2026-12-14 CSV used a short section number such as `section=1061`, which the eCFR API did not return text for when I tried it on 184.1318. The new CSV uses the full number, as in `section=184.1061`.

## How the sources were read

Each primary page was opened in a browser: FDA Substances Added to Food entries, eCFR sections (snapshot 2026-12-01), FDA GRAS notice inventory searches, the JECFA database, the EU Food and Feed Information Portal tables for flavourings and additives, and EUR-Lex for Regulation (EU) 2018/1481. Cloud cells cannot reach those hosts, so no script fetched them. PubChem was queried from a cloud cell by CAS number. The sci-core-read-many readers were not used, because readers cannot browse.

Evidence comes in three strengths. A live page read in the browser is the strongest, a row of the repo inventory is next, and a search-engine snippet is the weakest. Snippets now back only the EFSA gluconate re-evaluation items, the kojic acid cosmetics opinions, and the wording of the 2015 EFSA gallate opinions, which the EU regulation cites. The affected rows say so.

The `fda_inventory_link` column holds two kinds of link. For 12 parts it is the entry's own page. For 28 it is an FDA inventory search by the part's CAS number: 24 of those parts have an entry whose id I did not record, and X14 to X17 have no entry, so their search shows the 0 records I found. I did not click each of those 28 searches after building the file. The 13 rows from X01 to X13 have no link, since they have no inventory entry.

## Counts

| Status | Parts | Part IDs |
|---|---|---|
| gras_regulation | 15 | Z02, Z03, Z04, Z05, Z08, Z12, F03, F04, F06, F08, L01, L02, L03, L04, L09 |
| food_additive_regulation | 15 | Z06, Z07, Z10, Z11, F01, F02, F05, F09, F10, F11, F12, L05, L06, L07, L08 |
| fema_flavour_only | 3 | Z01, Z09, F07 |
| labeling_standard_only | 2 | Z13, Z14 |
| ambiguous | 1 | Z15 |
| not_in_fda_inventory | 17 | X01 to X17 |
| Total | 53 | |

| Evidence tier | Parts | Part IDs |
|---|---|---|
| fda_listed | 36 | every part that is not an X row |
| eu_listed_only | 1 | X01 |
| gras_notice_only | 3 | X10, X11, X16 |
| none | 13 | X02, X03, X04, X05, X06, X07, X08, X09, X12, X13, X14, X15, X17 |
| Total | 53 | |

Confidence in the CSV is high for 17 parts, medium for 35 and low for 1 (Z15).

## What each status allows you to write

No row carries an eligibility flag. Status and tier describe the sources, and eligibility is D1's rule.

gras_regulation (15 parts). A section of 21 CFR Part 182 or 184 lists the substance, so "listed as GRAS in 21 CFR" plus the section is accurate, with the use that the section names. The use is narrow for four of them. L-cysteine (Z08) is listed only as a dough strengthener in yeast-leavened baked goods, ethanol (L03) only as an antimicrobial on pizza crusts before baking, and glutamic acid (L09) only as a salt substitute. For benzoic acid (F06), section 184.1021 says FDA has not determined whether other conditions of use would be GRAS. Any sentence about those four carries the use.

food_additive_regulation (15 parts). Part 172 or 173 regulates the substance as a food additive, and "GRAS" is wrong for these. The amino acids under 172.320 (Z07, F10, F11, F12, L06, L07, L08) are listed for nutrient use only, in a food with a significant protein source and up to a stated percentage of total protein. Glycine also has 172.812.

fema_flavour_only (3 parts: Z01, Z09, F07). The inventory has an entry with a FEMA number, and no section of 21 CFR lists the substance for direct food use. For Z09 the only CFR references are food-contact sections. FEMA numbers come from an industry expert panel, and the inventory page describes them as a reference to that panel's assessments. A FEMA number alone does not support "GRAS" wording in this project. "Individually listed in the FDA inventory" is accurate and goes no further.

labeling_standard_only (2 parts: Z13, Z14). Octyl and dodecyl gallate are in the inventory, and the only 21 CFR reference is 166.110, the margarine standard of identity, which names them as optional preservatives at 0.02 percent alone or combined with other antioxidants. No direct-addition or GRAS section lists them. "Individually listed in the FDA inventory" holds, and nothing stronger does.

ambiguous (1 part: Z15). D-gluconic acid has an inventory entry whose technical effect is nutrient supplement, with no regulation, FEMA number or JECFA flavour number. Of the six eCFR sections that surface for "gluconic acid", I opened 184.1318 (glucono delta-lactone) and it does not list the acid. The other five cover gluconate salts and calcium lactobionate and were not opened. The FDA GRAS notice inventory returns 0 records for "gluconic". I cannot say on what basis FDA listed the acid, so the row stays ambiguous.

not_in_fda_inventory (17 parts: X01 to X17). No inventory entry. Three of them (X10, X11, X16) are the subject of a GRAS notice that ended with an FDA no-questions letter. X07 and X17 have notices that ceased at the notifier's request, and X14 has two such notices plus one no-questions letter for a derivative. A notice is neither an inventory listing nor a regulation, so those rows say "subject of GRAS notice GRN n" and give the outcome of FDA's letter.

## Evidence tiers

The `evidence_tier` column sorts the 53 parts by the strongest source behind each one.

fda_listed (36 parts) are individually listed in the FDA Substances Added to Food inventory. The tier includes Z13 and Z14, which are listed through a standard of identity only, the three FEMA-only parts, and Z15, whose basis is ambiguous.

eu_listed_only (X01) has no FDA listing and is individually listed in the EU Union list of flavourings. It counts as evidence and does not count as an FDA listing. Any design wording that leans on gallic acid has to name the EU list.

gras_notice_only (X10, X11, X16) has no inventory entry and has a GRAS notice with an FDA no-questions letter. That is weaker than a 21 CFR listing, because the letter answers one notifier's intended use. The CSV row gives the foods and levels.

none (13 parts) has neither an inventory entry nor a no-questions letter for the substance itself. X14 is in this tier because its one no-questions letter covers a derivative.

Every X row is marked "exclude" and none enters the default design set. Whether D1 counts eu_listed_only or gras_notice_only as "listed" is Anish's rule, and nothing in these files makes the call.

## Wording for joined molecules

For a designed molecule built by joining parts, the only wording is "built from components individually listed, expected to hydrolyse to listed components". "GRAS" is reserved for a part whose own regulation says so. "Individually listed in the FDA inventory" is reserved for parts with an inventory entry. Safety statements cover the parts and never the joined molecule.

## Gallic acid and the gallate esters

Gallic acid (X01, CAS 149-91-7) has no FDA listing that I could find. I re-read the FDA side live on 2026-12-15. The inventory returns 0 records for the CAS number, and the name "gallic" matches only dodecyl gallate (1166-52-5), octyl gallate (1034-01-1) and propyl gallate (121-79-9). The FDA GRAS notice inventory returns 0 records for "gallic". An eCFR text search for "gallic acid" returns only 21 CFR 184.1660 (propyl gallate) and 184.1097 (tannic acid, whose text mentions gallic acid as a product), and neither lists gallic acid as a substance. JECFA has no evaluation: CAS 149-91-7 returns no data, and a name search for "gallic" returns only the propyl, dodecyl, isoamyl and octyl esters.

The EU position differs. Gallic acid is individually listed in the Union list of flavourings under Implementing Regulation (EU) No 872/2012 as FL 08.080 (Council of Europe number 10170), for all categories of flavoured foods, with no individual restriction and a purity of at least 95 percent. I read that on the portal's detail page on 2026-12-14 and again on 2026-12-15, with no change.

Every gallate ester hydrolyses to gallic acid, so "expected to hydrolyse to listed components" holds for a gallate design only if gallic acid counts as listed. Under a rule that counts FDA listings alone (inventory, GRAS notice, Part 172, 182 or 184), it does not. Under a rule that also counts the EU flavouring list, it does, and the EU entry authorises a flavouring substance, which is narrower than a general food additive listing. X01 carries the tier eu_listed_only so that D1 can apply either rule without a new lookup. X01 stays excluded as a standalone part under both.

The three gallate parts are individually listed in the FDA inventory. Propyl gallate (Z12) is listed as GRAS as an antioxidant in 21 CFR 184.1660 (total antioxidants up to 0.02 percent of fat or oil content), with a JECFA ADI of 0 to 1.4 mg/kg bw and an EFSA ADI of 0.5 mg/kg bw per day. The EFSA page for E 310 shows "Amended: 30 October 2024" with no reason, and the opinion PDF would not extract, so the reason for the amendment is unread. Octyl and dodecyl gallate (Z13, Z14) are listed only through the margarine standard of identity, and JECFA allocated no ADI to either in 1996. Regulation (EU) 2018/1481 (OJ L 251, 5.10.2018) deleted E 311 and E 312 from the EU additive annexes, allowed marketing until 25 April 2019, and in its recitals cites the 2015 EFSA opinions on dodecyl and octyl gallate and treats the group ADI as no longer valid. I read the regulation in full and did not open the EFSA opinions.

The eCFR snapshot used here (2026-12-01) is older than the 14 December 2026 effective date of 91 FR 65040, a rule on salt substitutes that lists 166.110 as revising paragraph (b)(2). The gallates sit in (b)(5). The page text I captured does not mention gallate, and I did not capture the amendatory text, so I cannot rule out a change to the preservative paragraph.

## Decisions for the missing parts

All 17 X rows are excluded, and none was marked eligible. The brief for this deliverable named 17 missing parts, and the parts file now has 17 X rows.

### X01 gallic acid

Excluded as a standalone part, tier eu_listed_only. The sources and the two rules that decide how a gallate design may cite it are in the section above.

### X02 methyl gallate

Excluded, tier none. No inventory entry (repo copy by CAS 99-24-1 and by name), no GRAS notice, no eCFR text hit, nothing at JECFA by name or by CAS (both typed into the database on 2026-12-14), and no entry in the EU additive or flavouring lists. It is a gallate ester, so the gallic acid question above applies to it as well.

### X03 kojic acid

Excluded, tier none. No inventory entry, 0 GRAS notice records, 0 eCFR results, nothing at JECFA, and no EU additive or flavouring entry. The sheet's note about restrictions concerns EU and UK cosmetics, a separate regime. Search snippets show an EU SCCS opinion (SCCS/1637/21, published 13 June 2022) that discusses potential endocrine-disrupting properties and a UK SAG-CS opinion on kojic acid in cosmetic products. I did not read either or the regulation text, so no limit is stated.

### X04 caffeic acid and X05 ferulic acid

Both are excluded, tier none. Neither has an inventory entry, a GRAS notice, an eCFR hit, a JECFA entry or an EU additive or flavouring entry. The name filter "caffe" in the EU flavouring table returned only caffeine, and "ferul" returned nothing.

### X06 p-coumaric acid

Excluded, tier none. The repo inventory holds only O-TRANS-COUMARIC ACID (CAS 614-60-8), which confirms the sheet's note that only the ortho isomer is listed. The CAS numbers for p-coumaric acid (501-98-4) and its trans form (7400-08-0) have no hits. There is no GRAS notice, eCFR hit, JECFA entry or EU entry for coumaric acid. I did not open the live inventory page for the ortho isomer.

### X07 D-glucosamine hydrochloride

Excluded, tier none. No inventory entry. GRAS notice GRN 150 (Cargill, glucosamine hydrochloride from Aspergillus niger chitin, intended for certain beverages at 0.75 g per 8 ounce serving) was filed on 2004-04-09 and closed on 2004-09-09, and FDA ceased to evaluate it at the notifier's request, so no FDA letter says it has no questions. The only eCFR hit for "glucosamine" is a drug-compounding section. The file's SMILES is the ring form of the free base (C6H13NO5, 179.17) with no HCl, while PubChem's record for the CAS number is the open-chain hydrochloride (C6H14ClNO5).

### X08 N-acetylglucosamine

Excluded, tier none. No inventory entry and no GRAS notice (the "glucosamine" search returned only GRN 150, the hydrochloride). The only eCFR hit is 21 CFR 216.23, which names N-acetyl-D-glucosamine for topical use only among bulk drug substances for compounding. Nothing at JECFA or in the EU lists. The file draws the pyranose ring and PubChem's record is the open-chain form, with the same formula (C8H15NO6).

### X09 N-acetyl-L-cysteine

Excluded, tier none. No inventory entry, no GRAS notice, no eCFR hit, nothing at JECFA or in the EU lists. Drugs@FDA lists 35 applications under acetylcysteine (18 prescription, 16 discontinued, 1 tentative approval; dataset dated 2026-12-14), for example NDA021539. A drug approval says nothing about food status, so it sits in a note and stays out of the status.

### X10 quercetin

Excluded, tier gras_notice_only. There is no inventory entry. GRAS notice GRN 341 (Quercegen Pharma, filed 2010-05-26, closed 2010-11-22) ended with FDA stating it has no questions, with the remark that some uses may require a color additive listing. Its intended use is as an ingredient in beverages and beverage bases, grain products and pastas, processed fruits and fruit juices, and soft candies at up to 500 mg per serving. JECFA's quercetin and quercitron entry (colour, 1977) allocated no ADI, and its specification was withdrawn in 1984. The two eCFR hits are drug sections.

### X11 hydroxytyrosol

Excluded, tier gras_notice_only. There is no inventory entry. Three GRAS notices ended with FDA stating it has no questions: GRN 600 (Seprox Biotech, closed 2016-05-13), GRN 876 (Nova Mentis, closed 2020-01-21) and GRN 1182 (Hangzhou Viablife, closed 2025-02-12). GRN 600 covers antioxidant and antimicrobial uses at 5.0 mg per serving, GRN 876 an antioxidant use at 5 to 10 mg per serving, and GRN 1182 an antioxidant use at 5 mg per serving; the CSV row lists the foods. GRN 837 and 1138 were closed at the notifier's request. GRN 726 (an olive fruit phenolic preparation) and GRN 978 (hydrolyzed aqueous olive pulp extract) are different substances. There is nothing at JECFA, in eCFR or in the EU lists.

### X12 monolaurin

Excluded, tier none. The inventory has no monolaurin or glyceryl laurate entry. It does have MONO- AND DIGLYCERIDES (CAS 67254-73-3) as a group entry, and the EU additive table has E 471 for mono- and diglycerides of fatty acids, also a group entry. Whether either covers monolaurin is not decided here. There is no GRAS notice, no eCFR hit under either name, and no JECFA entry (a name search for "laurate" returned 20 results, none glyceryl monolaurate).

### X13 glycolic acid

Excluded, tier none. No inventory entry, no GRAS notice, and no EU entry. The one eCFR hit is 21 CFR 74.3206, poly(glycolic acid) sutures, a color additive section for medical devices. JECFA lists three phenyl derivatives under "glycolic" and no glycolic acid.

### X14 catechin

Excluded, tier none. Added on 2026-12-15 (CAS 154-23-4). The live inventory name search "catechin" returned 0 records, and the repo copy had no hit for CAS 154-23-4, 7295-85-4 or 18829-70-4 or for the name. The FDA GRAS notice inventory returns three records. GRN 772 (palmitoylated green tea catechins, closed 2018-12-13) ended with no questions but covers a derivative. GRN 259 (catechins from green tea extract, closed 2009-08-21) and GRN 225 (closed 2007-11-26) were both closed at the notifier's request. An eCFR text search returns 0 results. JECFA has no entry by name or CAS number, and the EU flavouring and additive tables have no catechin entry.

### X15 ellagic acid

Excluded, tier none. Added on 2026-12-15 (CAS 476-66-4). There is no inventory entry (live name search and repo copy by CAS and name), no GRAS notice, no eCFR hit, no JECFA entry, and no entry in the EU flavouring or additive tables.

### X16 phytic acid

Excluded, tier gras_notice_only. Added on 2026-12-15 (CAS 83-86-3). The live inventory name and CAS searches return 0 records. The repo copy lists CALCIUM PHYTATE (7776-28-5), which is the calcium salt and a different substance, and I did not open that entry. GRAS notice GRN 381 (Tsuno Food Industrial, Japan; filed 2011-06-01, closed 2012-06-04) ended with FDA stating it has no questions. Its intended use is as an antioxidant, chelating and antimicrobial agent in beverages and beverage bases, milk products, and processed vegetables and vegetable juices at 0.2 percent, and in dietary supplement capsules at 8.0 percent. An eCFR text search for "phytic acid" returns 0 results. A search for "phytate" returns 582.6219 (calcium phytate, a Part 582 animal feed section) and 184.1370 (inositol), and neither lists phytic acid. JECFA has no entry, the EU additive table has nothing under the name "phyt" or E 391, and the EU flavouring filter "phyt" returns only phytol, isophytol and phytyl acetate.

### X17 resveratrol

Excluded, tier none. Added on 2026-12-15 (CAS 501-36-0). There is no inventory entry (live name search and repo copy by CAS and name). GRAS notice GRN 224 (trans-resveratrol in bottled water at up to 10 mg/L; ATLA Holdings; filed 2007-05-22, closed 2007-08-01) ceased at the notifier's request, so no FDA letter says it has no questions. An eCFR text search returns 0 results. JECFA has no entry, and the EU flavouring and additive tables have none.

## Checks on the sheet's notes

Octyl and dodecyl gallate have no individual ADI while propyl gallate has one. Confirmed. JECFA allocated propyl gallate 0 to 1.4 mg/kg bw (1993, maintained 1996), and its entries for octyl and dodecyl gallate read "NO ADI ALLOCATED". EFSA gives propyl gallate (E 310) 0.5 mg/kg bw per day. For the 2015 EFSA opinions on E 311 and E 312, I have the search-snippet wording that the toxicological data were insufficient, plus the regulation's recitals, which treat the group ADI as no longer valid.

Salicylic acid carries restrictions. Partly supported. The live inventory entry shows flavouring use and food-contact references (175.105, 175.300, 177.2600) and no section for direct food use, and 172.515 does not name it. JECFA's 1961 preservative entry says "NO ADI ALLOCATED" and "Unsuitable as a food additive", while its 2001 flavouring entry (JECFA 958) found no safety concern at current intake. The EU flavouring list shows no individual restriction. I found no numeric limit anywhere.

Kojic acid carries restrictions. The sheet's note is about cosmetics, and I found no food restriction or food listing (see X03).

Only the ortho isomer of coumaric acid is in the inventory. Confirmed on the repo copy (see X06).

## Mismatches and structure notes

- Lactic acid (Z05): the file's CAS is 50-21-5. Section 184.1061 names three other CAS numbers (dl 598-82-3, l 79-33-4, d 10326-41-7), although the inventory entry matched on 50-21-5.
- L-alanine (L07): JECFA entry 1437 is DL-alanine, and I found no separate L-alanine entry.
- L-tyrosine (F11): the EU flavouring table spells it "L-Thyrosine" (FL 17.022).
- Sorbic acid (F08): the EU flavouring table lists it as (E,E)-hexa-2,4-dienoic acid (FL 08.085).
- Lauric acid (F09): E 570 is a group entry for fatty acids and is not specific to lauric acid.
- L-tryptophan (F12): the inventory lists it under 172.320 as a nutrient supplement, and I found no FEMA number, JECFA entry or EU flavouring entry.
- Gluconic acid (Z15) and pyruvic acid (Z06): the JECFA pages carry no CAS number, so a CAS search misses them. The gluconic acid page also has no evaluation text.

The structure check ran on 2026-12-15. Each of the 53 CAS numbers resolved to exactly one PubChem compound record (the record number is in the `pubchem_cid` column, with its SMILES and a one-line comparison). I compared the file SMILES with PubChem's on molecular formula and on connectivity with stereochemistry removed, using RDKit. For the 49 original parts:

- 26 match with nothing further to note.
- 12 match but leave stereocentres unassigned where PubChem's record is stereo-defined (Z02, Z04, Z07, Z08, Z15, F10, F11, F12, L07, L08, L09, X09).
- 6 match but leave double bond geometry unspecified where PubChem gives it (F05, F08, L05, X04, X05, X06).
- 3 match with an unspecified stereocentre on both sides (Z05, L02, X12). PubChem's record for lactic acid at 50-21-5 carries no stereochemistry either, so the file cannot say which enantiomer or the racemate.
- 2 differ in drawn form only, and the substances agree. D-glucosamine HCl (X07) is the open-chain hydrochloride in PubChem and the ring form of the free base in the file. N-acetylglucosamine (X08) is open-chain in PubChem and a pyranose ring in the file.

The four added parts take their SMILES from PubChem: catechin (CID 9064, the (2R,3S) record), ellagic acid (CID 5281855), phytic acid (CID 890, no stereochemistry in the record) and resveratrol (CID 445154, the E isomer). I recomputed each formula from that SMILES with RDKit and it equals PubChem's. The comparison tests the file against one outside record, and a stereo-unspecified file SMILES does not say which isomer a supplier would deliver.

## Decisions for Anish

1. The EU flavouring listing is recorded as evidence and not as eligibility (X01, eu_listed_only). Open: whether D1 counts that tier as "listed" for the hydrolysis wording.
2. GRAS notices with a no-questions letter are recorded as a weaker tier (X10, X11, X16, gras_notice_only). Open: whether D1 counts that tier.
3. The four added parts have provisional IDs X14 to X17, in alphabetical order. Renumber them if the parts file has a different plan.
4. Z15 (gluconic acid) stays ambiguous until someone finds the basis for its inventory entry. Whether to treat it as usable meanwhile is D1's call.
5. A spot-check by me does not test my own reading. Pick two or three of the six parts on the spot-check sheet and compare them with the pages yourself.

Two companion files go with this dossier: `docs/foodsafe_parts_spotcheck.md` (five parts drawn at random plus X01, with the page and field to check) and `docs/foodsafe_parts_unsourced.md` (what could not be sourced or checked).
