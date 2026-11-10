import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors
RDLogger.DisableLog("rdApp.*")

OUT = "results/library_safe.sdf"
NCONF = 30

LIB = [
    ("gallic_acid", "OC(=O)c1cc(O)c(O)c(O)c1", "polyphenol", "food/supplement"),
    ("propyl_gallate", "CCCOC(=O)c1cc(O)c(O)c(O)c1", "polyphenol", "food additive E310"),
    ("methyl_gallate", "COC(=O)c1cc(O)c(O)c(O)c1", "polyphenol", "plant extract"),
    ("quercetin", "O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", "flavonoid", "supplement"),
    ("myricetin", "O=c1c(O)c(-c2cc(O)c(O)c(O)c2)oc2cc(O)cc(O)c12", "flavonoid", "supplement"),
    ("luteolin", "O=c1cc(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12", "flavonoid", "supplement"),
    ("catechin", "O[C@H]1Cc2c(O)cc(O)cc2O[C@@H]1c1ccc(O)c(O)c1", "flavanol", "green tea"),
    ("epicatechin", "O[C@@H]1Cc2c(O)cc(O)cc2O[C@@H]1c1ccc(O)c(O)c1", "flavanol", "green tea"),
    ("caffeic_acid", "OC(=O)/C=C/c1ccc(O)c(O)c1", "phenolic acid", "coffee"),
    ("chlorogenic_acid",
     "O[C@@H]1C[C@](O)(C[C@@H](OC(=O)/C=C/c2ccc(O)c(O)c2)[C@@H]1O)C(O)=O",
     "phenolic acid", "coffee"),
    ("ferulic_acid", "COc1cc(/C=C/C(O)=O)ccc1O", "phenolic acid", "bran"),
    ("ellagic_acid", "Oc1cc2c(c(O)c1O)-c1c(O)c(O)cc3c1OC2=O.O3", "polyphenol", "pomegranate"),
    ("curcumin", "COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O",
     "curcuminoid", "turmeric"),
    ("resveratrol", "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1", "stilbene", "supplement"),
    ("carvacrol", "Cc1ccc(C(C)C)cc1O", "terpenoid phenol", "oregano oil"),
    ("thymol", "Cc1ccc(C(C)C)c(O)c1", "terpenoid phenol", "thyme oil"),
    ("eugenol", "C=CCc1ccc(O)c(OC)c1", "phenylpropanoid", "clove oil"),
    ("vanillin", "COc1cc(C=O)ccc1O", "phenolic aldehyde", "food flavour"),
    ("cinnamaldehyde", "O=C/C=C/c1ccccc1", "phenylpropanoid", "cinnamon"),
    ("citric_acid", "OC(=O)CC(O)(CC(O)=O)C(O)=O", "chelator", "food additive E330"),
    ("malic_acid", "OC(=O)C[C@H](O)C(O)=O", "chelator", "food additive E296"),
    ("tartaric_acid", "OC(=O)[C@H](O)[C@@H](O)C(O)=O", "chelator", "food additive E334"),
    ("edta", "OC(=O)CN(CC(O)=O)CCN(CC(O)=O)CC(O)=O", "chelator", "food additive E385"),
    ("kojic_acid", "OCC1=CC(=O)C(O)=CO1", "chelator", "cosmetic/food"),
    ("maltol", "Cc1occc(=O)c1O", "chelator", "food additive E636"),
    ("ethyl_maltol", "CCc1occc(=O)c1O", "chelator", "food additive E637"),
    ("n_acetylcysteine", "CC(=O)N[C@@H](CS)C(O)=O", "thiol", "OTC supplement"),
    ("lipoic_acid", "OC(=O)CCCC[C@@H]1CCSS1", "thiol/disulfide", "supplement"),
    ("captopril", "C[C@@H](CS)C(=O)N1CCC[C@H]1C(O)=O", "thiol", "generic drug"),
    ("acetohydroxamic_acid", "CC(=O)NO", "hydroxamate", "generic drug Lithostat"),
    ("salicylhydroxamic_acid", "ONC(=O)c1ccccc1O", "hydroxamate", "lab reagent"),
    ("glcnac", "CC(=O)N[C@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O", "sugar", "supplement"),
    ("glucosamine", "N[C@H]1[C@@H](O)O[C@H](CO)[C@@H](O)[C@@H]1O", "sugar", "supplement"),
    ("murnac", "C[C@@H](O[C@H]1[C@H](O)[C@@H](CO)O[C@@H](O)[C@@H]1NC(C)=O)C(O)=O",
     "sugar", "Sigma A3007"),
    ("d_tyrosine", "N[C@H](Cc1ccc(O)cc1)C(O)=O", "D-amino acid", "biofilm dispersal"),
    ("xylitol", "OC[C@@H](O)[C@@H](O)[C@H](O)CO", "polyol", "food additive"),
    ("farnesol", "CC(C)=CCC/C(C)=C/CC/C(C)=C/CO", "terpenoid", "biofilm signal"),
    ("baicalein", "O=c1cc(-c2ccccc2)oc2cc(O)c(O)c(O)c12", "flavonoid", "supplement"),
]

w = Chem.SDWriter(OUT)
n, bad = 0, []
print("%-26s %8s %6s %6s  %-18s %s" % ("name", "MW", "HBD", "rotB", "class", "source"))
for name, smi, cls, src in LIB:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        bad.append(name)
        continue
    mh = Chem.AddHs(m)
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=NCONF, randomSeed=0xcafe,
                                           useRandomCoords=True))
    if not cids:
        bad.append(name)
        continue
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(mh, maxIters=1000)
        best = min(range(len(cids)), key=lambda i: res[i][1])
    except Exception:
        best = 0
    out = Chem.Mol(mh, confId=cids[best])
    out.SetProp("_Name", name)
    out.SetProp("cls", cls)
    out.SetProp("source", src)
    w.write(out, confId=cids[best])
    n += 1
    print("%-26s %8.1f %6d %6d  %-18s %s" % (
        name, Descriptors.MolWt(m), Descriptors.NumHDonors(m),
        Descriptors.NumRotatableBonds(m), cls, src))
w.close()
print("")
print("wrote %s (%d molecules)" % (OUT, n))
if bad:
    print("failed: %s" % ", ".join(bad))
