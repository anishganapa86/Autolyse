# Parts that could not be sourced or checked

Updated 2026-12-15 and covering all 53 parts. It replaces the 2026-12-14 list. The list is grouped by what is missing, and nothing in it was filled in from memory.

## Parts with a gap in their own sources

- Z15 D-gluconic acid: the inventory entry gives nutrient supplement as its technical effect and names no regulation. I opened 21 CFR 184.1318 (glucono delta-lactone), which does not list the acid, and did not open the other five sections that surface for "gluconic acid" (184.1199, 184.1308, 184.1452, 184.1260, 172.720). The GRAS notice search returns 0 records. The JECFA INS 574 page has no CAS number and no evaluation text. The status is ambiguous.
- F12 L-tryptophan: the inventory entry (172.320) has no FEMA number and no JECFA flavour number. JECFA's name search found nothing, and the EU flavouring list has no entry.
- L07 L-alanine: JECFA has only a DL-alanine entry (1437).
- Z12 propyl gallate: the EFSA E 310 page shows "Amended: 30 October 2024" with no reason, and the opinion PDF would not extract. I recorded the ADI the page shows. The reason for the amendment is unread.
- Z13 octyl gallate and Z14 dodecyl gallate: I read Regulation (EU) 2018/1481 in full. The 2015 EFSA opinions themselves were not opened, and their conclusion on toxicological data is known from search snippets. I did not capture the amendatory text of 91 FR 65040, so I cannot say whether it changes the margarine preservative paragraph of 166.110. The page text I captured does not mention gallate.
- Z09 salicylic acid: the food-contact sections 175.105, 175.300 and 177.2600 were not opened. The Drugs@FDA check covered only the exact ingredient phrase SALICYLIC ACID, which leaves out OTC monograph products.
- X03 kojic acid: the SCCS and SAG-CS opinions and the EU cosmetics regulation text were not read.
- X06 p-coumaric acid: the live inventory page for the ortho isomer was not read.
- X09 N-acetyl-L-cysteine: Drugs@FDA label text was not queried.
- X12 monolaurin: whether the MONO- AND DIGLYCERIDES group entry in the inventory, or E 471 in the EU, covers monolaurin is open.
- X14 to X17: the repo inventory copy is not in the cloud workspace, so the statement that it has no entry for these four rests on the 2026-12-14 lookup. The live inventory searches on 2026-12-15 returned 0 records for catechin, ellagic acid, phytic acid and resveratrol. I did not open the CALCIUM PHYTATE entry in the repo copy.

## Checks that did not run for any part

- eCFR sections named in the status rows but not opened: 172.755, 172.861, 173.160, 173.165, 173.280, 172.814, 172.340, 172.560, 172.580, 172.808, 172.810, 172.822, 172.811, 172.872, 172.210, 173.340, 181.23, 182.90, 178.1010, 73.85, the food-contact sections (175.105, 175.300, 177.1390, 177.2260, 177.2600, 177.2800) and the standards-of-identity sections (133.123 and its neighbours, 163.110 to 163.112, 135.110, 169.175, 169.180 to 169.182, and the others the inventory entries list). Section 184.1097 (tannic acid) was seen only as a search excerpt. Sections 172.515, 184.1033, 184.1061 and 184.1318 were opened on 2026-12-15.
- EU detail pages: I read the portal's list views for every part and opened a detail page only for gallic acid (X01) and salicylic acid (Z09). The texts of Regulation (EC) 1333/2008 and Implementing Regulation (EU) 872/2012 were not opened.
- EFSA gluconate re-evaluation (E 574 to E 579) and the July 2026 FAF plenary papers: search snippets only.
- The 28 `fda_inventory_link` values that are CAS searches were not clicked one by one after the CSV was built.

## Checks that ran since 2026-12-14

- PubChem comparison for all 53 parts, with the results in the dossier and in the `pubchem_*` columns.
- Live FDA inventory entries for the 22 in-inventory parts that had rested on the repo copy. None disagreed.
- Regulation (EU) 2018/1481 in full.

## Limits of the searches

An eCFR text search was run for every X row and for protocatechuic and vanillic acid. A text search finds the name I typed, so a regulation that lists a substance under a synonym would not show. The GRAS notice searches are word-substring matches on notice titles. The EU portal's CAS filter is a substring match, so a hit needs its displayed CAS checked.
