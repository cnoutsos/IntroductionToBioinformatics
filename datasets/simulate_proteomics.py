#!/usr/bin/env python3
"""Generate the SIMULATED teaching data sets for Chapter 16 (Proteomics and Metabolomics).

All intensities are synthetic. Protein accessions and gene names are real human
UniProtKB/Swiss-Prot entries; metabolite formulas and KEGG compound IDs are real,
and m/z values are computed from exact elemental masses (plus a small simulated
ppm error).

Writes (to the current directory):
  proteomics_lfq.csv        label-free (MaxLFQ-style) intensities, 200 proteins x 6 samples
                            (ctrl_1..3 = 37 C control, heat_1..3 = heat shock); 0 = not detected
  metabolite_features.csv   26 LC-MS features (positive mode): m/z, retention time and
                            peak areas in 4 well-watered (wet_) and 4 drought (dry_) leaf extracts
  metabolite_reference.csv  26 reference metabolites: name, molecular formula, KEGG ID

Usage:  cd book/data && python3 ../new/simulate_proteomics.py
"""
import re
import numpy as np
import pandas as pd

rng = np.random.default_rng(16)

# ------------------------------------------------------------------ proteomics
# Proteins with simulated changes (log2 fold change heat / control).
# HSPA1A and HSPA1B have identical protein sequences, so (as in MaxQuant output)
# they form a single protein group with both accessions.
changed = [
    ("P0DMV8;P0DMV9", "HSPA1A;HSPA1B", 3.0), ("P50454", "SERPINH1", 2.8), ("P17066", "HSPA6", None),
    ("P25685", "DNAJB1", 2.5), ("Q92598", "HSPH1", 2.0), ("P04792", "HSPB1", 1.8),
    ("P07900", "HSP90AA1", 1.2), ("O95817", "BAG3", 2.2), ("P31689", "DNAJA1", 1.3),
    ("O95757", "HSPA4L", 1.6), ("P02511", "CRYAB", 1.9), ("Q9UHD1", "CHORDC1", 1.4),
    ("O00567", "NOP56", -1.5), ("P22087", "FBL", -1.3), ("P19338", "NCL", -1.2),
]
# Constitutive chaperones (unchanged) and background proteins (unchanged).
unchanged = [("P11142", "HSPA8"), ("P08238", "HSP90AB1"),
    ("Q6PD74", "AAGAB"),
    ("Q8WTS1", "ABHD5"),
    ("Q9BWD1", "ACAT2"),
    ("P53396", "ACLY"),
    ("Q86TX2", "ACOT1"),
    ("P55263", "ADK"),
    ("Q96MI9", "AGBL1"),
    ("Q8NEM8", "AGBL3"),
    ("Q8NDL9", "AGBL5"),
    ("O43865", "AHCYL1"),
    ("O95433", "AHSA1"),
    ("Q9GZX7", "AICDA"),
    ("Q12904", "AIMP1"),
    ("Q13155", "AIMP2"),
    ("Q96M32", "AK7"),
    ("Q96MA6", "AK8"),
    ("Q12802", "AKAP13"),
    ("C9JRZ8", "AKR1B15"),
    ("O75891", "ALDH1L1"),
    ("P49419", "ALDH7A1"),
    ("P18054", "ALOX12"),
    ("O75143", "ATG13"),
    ("O00244", "ATOX1"),
    ("Q14032", "BAAT"),
    ("P46379", "BAG6"),
    ("Q9BZR8", "BCL2L14"),
    ("Q9HAY6", "BCO1"),
    ("Q93088", "BHMT"),
    ("P78537", "BLOC1S1"),
    ("P53004", "BLVRA"),
    ("Q9Y2F9", "BTBD3"),
    ("Q8N1Q1", "CA13"),
    ("Q8WUQ7", "CACTIN"),
    ("Q14444", "CAPRIN1"),
    ("Q8N884", "CGAS"),
    ("Q7LBR1", "CHMP1B"),
    ("P12277", "CKB"),
    ("Q96DG6", "CMBL"),
    ("Q9UP83", "COG5"),
    ("A4D126", "CRPPA"),
    ("P14920", "DAO"),
    ("P59103", "DAOA"),
    ("P14868", "DARS1"),
    ("Q9H773", "DCTPP1"),
    ("Q5TDH0", "DDI2"),
    ("Q99489", "DDO"),
    ("Q9NR30", "DDX21"),
    ("Q8IV53", "DENND1C"),
    ("Q5VZ89", "DENND4C"),
    ("Q9H6R0", "DHX33"),
    ("Q9NR28", "DIABLO"),
    ("Q08495", "DMTN"),
    ("Q86TI2", "DPP9"),
    ("Q16555", "DPYSL2"),
    ("Q9UNI6", "DUSP12"),
    ("Q14156", "EFR3A"),
    ("Q13144", "EIF2B5"),
    ("P20042", "EIF2S2"),
    ("P41091", "EIF2S3"),
    ("Q9H790", "EXO5"),
    ("Q6PIJ6", "FBXO38"),
    ("P05230", "FGF1"),
    ("Q13642", "FHL1"),
    ("Q02790", "FKBP4"),
    ("Q8NFF5", "FLAD1"),
    ("Q5VW36", "FOCAD"),
    ("Q9BZ67", "FRMD8"),
    ("P11413", "G6PD"),
    ("O76003", "GLRX3"),
    ("P15104", "GLUL"),
    ("P49915", "GMPS"),
    ("P0CG30", "GSTT2B"),
    ("P46952", "HAAO"),
    ("Q5GLZ8", "HERC4"),
    ("Q8IVU3", "HERC6"),
    ("Q53FT3", "HIKESHI"),
    ("P19367", "HK1"),
    ("P52789", "HK2"),
    ("P08397", "HMBS"),
    ("Q969F9", "HPS3"),
    ("Q9UPZ3", "HPS5"),
    ("O60921", "HUS1"),
    ("Q9BYI3", "HYCC1"),
    ("P41252", "IARS1"),
    ("P01584", "IL1B"),
    ("Q9Y4H2", "IRS2"),
    ("Q8TAC2", "JOSD2"),
    ("Q15046", "KARS1"),
    ("Q53GT1", "KLHL22"),
    ("Q16773", "KYAT1"),
    ("P06239", "LCK"),
    ("Q05469", "LIPE"),
    ("Q92539", "LPIN2"),
    ("Q5VWZ2", "LYPLAL1"),
    ("Q6DHV7", "MAPDA"),
    ("A4D2B0", "MBLAC1"),
    ("P40925", "MDH1"),
    ("Q8N3J2", "METTL4"),
    ("O60291", "MGRN1"),
    ("Q504T8", "MIDN"),
    ("Q13615", "MTMR3"),
    ("O75113", "N4BP1"),
    ("Q9ULW6", "NAP1L2"),
    ("Q6XQN6", "NAPRT"),
    ("P14598", "NCF1"),
    ("Q9Y3R4", "NEU2"),
    ("Q16236", "NFE2L2"),
    ("Q9Y697", "NFS1"),
    ("Q9UMS0", "NFU1"),
    ("Q9NPG2", "NGB"),
    ("Q9BYT8", "NLN"),
    ("Q9C000", "NLRP1"),
    ("P59044", "NLRP6"),
    ("P35228", "NOS2"),
    ("O95848", "NUDT14"),
    ("Q149M9", "NWD1"),
    ("Q9BZF2", "OSBPL7"),
    ("P09874", "PARP1"),
    ("P22061", "PCMT1"),
    ("Q9UKL6", "PCTP"),
    ("P49585", "PCYT1A"),
    ("P20941", "PDC"),
    ("O14737", "PDCD5"),
    ("Q14432", "PDE3A"),
    ("Q13946", "PDE7A"),
    ("P52945", "PDX1"),
    ("O00764", "PDXK"),
    ("P50542", "PEX5"),
    ("Q9BXM7", "PINK1"),
    ("O14986", "PIP5K1B"),
    ("Q15126", "PMVK"),
    ("O15160", "POLR1C"),
    ("Q6PFW1", "PPIP5K1"),
    ("O43314", "PPIP5K2"),
    ("Q6UWB4", "PRSS55"),
    ("Q9ULZ3", "PYCARD"),
    ("Q8WU10", "PYROXD1"),
    ("P47897", "QARS1"),
    ("Q96PU8", "QKI"),
    ("P61224", "RAP1B"),
    ("P52306", "RAP1GDS1"),
    ("P54136", "RARS1"),
    ("A6NK89", "RASSF10"),
    ("P49758", "RGS6"),
    ("Q4ADV7", "RIC1"),
    ("Q969K3", "RNF34"),
    ("P61353", "RPL27"),
    ("P49207", "RPL34"),
    ("Q02878", "RPL6"),
    ("P62854", "RPS26"),
    ("P62273", "RPS29"),
    ("Q8N2Y8", "RUSC2"),
    ("Q13228", "SELENBP1"),
    ("Q01105", "SET"),
    ("Q9NVD3", "SETD4"),
    ("Q9Y694", "SLC22A7"),
    ("Q8IYM2", "SLFN12"),
    ("Q86US8", "SMG6"),
    ("P62308", "SNRPG"),
    ("Q96JI7", "SPG11"),
    ("Q96A44", "SPSB4"),
    ("Q15468", "STIL"),
    ("Q9NZ72", "STMN3"),
    ("P49888", "SULT1E1"),
    ("O00204", "SULT2B1"),
    ("Q9P0N9", "TBC1D7"),
    ("Q9BQ70", "TCF25"),
    ("P19532", "TFE3"),
    ("Q9H8H3", "TMT1A"),
    ("Q6UX53", "TMT1B"),
    ("Q9HCM9", "TRIM39"),
    ("Q8IZ69", "TRMT2A"),
    ("Q8WWH5", "TRUB1"),
    ("P49815", "TSC2"),
    ("Q9NUQ3", "TXLNG"),
    ("Q7Z7E8", "UBE2Q1"),
    ("O75385", "ULK1"),
    ("Q99536", "VAT1"),
    ("P55072", "VCP"),
    ("Q7Z739", "YTHDF3"),
    ("Q9HCC9", "ZFYVE28"),
    ("Q86UK7", "ZNF598"),
    ("Q9P2E3", "ZNFX1")
]
abundant = {"HSPA8": 33.0, "HSP90AB1": 32.5, "HSP90AA1": 31.5, "NCL": 31.0,
            "HSPB1": 30.0, "FBL": 29.0, "HSPD1": 31.0}

rows = [(a, g, fc) for a, g, fc in changed] + [(a, g, 0.0) for a, g in unchanged]
samples = [f"ctrl_{i}" for i in (1, 2, 3)] + [f"heat_{i}" for i in (1, 2, 3)]
offset = rng.normal(0, 0.25, 6)                      # sample loading differences
mat = np.empty((len(rows), 6))
for k, (acc, gene, fc) in enumerate(rows):
    mu = abundant.get(gene, rng.normal(25.5, 2.3))
    if gene == "HSPA6":                              # strictly heat-inducible: absent in controls
        means = np.r_[np.full(3, 19.0), np.full(3, 25.5)]
    else:
        means = np.r_[np.full(3, mu), np.full(3, mu + fc)]
    mat[k] = means + offset + rng.normal(0, 0.25, 6)
# Missing values: mostly "missing not at random" (low intensity), plus 1% at random
p_miss = 1 / (1 + np.exp((mat - 21.5) / 0.6))
miss = (rng.random(mat.shape) < p_miss) | (rng.random(mat.shape) < 0.01)
inten = np.round(2 ** mat).astype(np.int64)
inten[miss] = 0
prot = pd.DataFrame(inten, columns=samples)
prot.insert(0, "gene", [g for _, g, _ in rows])
prot.insert(0, "protein_id", [a for a, _, _ in rows])
prot = prot.sample(frac=1, random_state=3).reset_index(drop=True)   # shuffle rows
prot.to_csv("proteomics_lfq.csv", index=False)

# ---------------------------------------------------------------- metabolomics
MONO = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956,
        "S": 31.97207100, "P": 30.97376163}
PROTON = 1.007276467
ADDUCT = {"[M+H]+": PROTON, "[M+Na]+": 22.98922070}   # Na+ = Na atom - electron

def formula_mass(f):
    return sum(MONO[el] * (int(n) if n else 1) for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f))

ref = pd.DataFrame([
    ("D-Glucose", "C6H12O6", "C00031"), ("D-Fructose", "C6H12O6", "C00095"),
    ("Sucrose", "C12H22O11", "C00089"), ("Trehalose", "C12H22O11", "C01083"),
    ("Raffinose", "C18H32O16", "C00492"), ("Citrate", "C6H8O7", "C00158"),
    ("L-Malate", "C4H6O5", "C00149"), ("L-Lactate", "C3H6O3", "C00186"),
    ("L-Glutamate", "C5H9NO4", "C00025"), ("L-Glutamine", "C5H10N2O3", "C00064"),
    ("L-Proline", "C5H9NO2", "C00148"), ("GABA", "C4H9NO2", "C00334"),
    ("L-Phenylalanine", "C9H11NO2", "C00079"), ("L-Tryptophan", "C11H12N2O2", "C00078"),
    ("Caffeine", "C8H10N4O2", "C07481"), ("Theobromine", "C7H8N4O2", "C07480"),
    ("L-Theanine", "C7H14N2O3", "C01047"), ("Epicatechin", "C15H14O6", "C09727"),
    ("Epigallocatechin gallate", "C22H18O11", "C09731"),
    ("Chlorogenic acid", "C16H18O9", "C00852"), ("Quercetin", "C15H10O7", "C00389"),
    ("Kaempferol", "C15H10O6", "C05903"), ("Rutin", "C27H30O16", "C05625"),
    ("Abscisic acid", "C15H20O4", "C06082"), ("Jasmonic acid", "C12H18O3", "C08491"),
    ("Salicylic acid", "C7H6O3", "C00805"),
], columns=["name", "formula", "kegg_id"])
ref.to_csv("metabolite_reference.csv", index=False)
fmass = dict(zip(ref.name, ref.formula.map(formula_mass)))

# (true identity or None, adduct or neutral mass, RT in min, log2 drought effect)
feats = [
    ("L-Proline", "[M+H]+", 1.21, 3.2), ("GABA", "[M+H]+", 1.08, 1.1),
    ("L-Glutamate", "[M+H]+", 1.30, 0.0), ("L-Glutamine", "[M+H]+", 1.18, -0.4),
    ("L-Phenylalanine", "[M+H]+", 3.52, 0.6), ("L-Tryptophan", "[M+H]+", 5.07, 0.2),
    ("D-Glucose", "[M+Na]+", 1.02, 1.0), ("Sucrose", "[M+Na]+", 1.41, 1.3),
    ("Raffinose", "[M+Na]+", 1.62, 2.6), ("Caffeine", "[M+H]+", 6.04, 0.0),
    ("Theobromine", "[M+H]+", 4.33, -0.2), ("L-Theanine", "[M+H]+", 1.47, -0.8),
    ("Epicatechin", "[M+H]+", 4.81, -0.5), ("Epigallocatechin gallate", "[M+H]+", 4.62, -0.6),
    ("Chlorogenic acid", "[M+H]+", 4.18, 0.3), ("Rutin", "[M+H]+", 5.61, 0.4),
    ("Quercetin", "[M+H]+", 7.93, 0.5), ("Kaempferol", "[M+H]+", 8.41, 0.2),
    ("Abscisic acid", "[M+H]+", 8.22, 2.4), ("Jasmonic acid", "[M+H]+", 9.03, 0.9),
    ("L-Proline", "[M+Na]+", 1.21, 3.2),          # sodium adduct of the proline peak
    (None, 413.26623, 12.85, 0.0),                # plasticizer contaminant ion
    (None, 301.14103, 6.77, 0.1), (None, 455.20212, 7.35, -1.0),
    (None, 219.17436, 10.12, 0.0), (None, 365.10544, 3.96, 1.5),
]
mz, rt, delta = [], [], []
for name, add, t, d in feats:
    if name is None:
        mz.append(add)
    else:
        exact = fmass[name] + ADDUCT[add]
        mz.append(exact * (1 + rng.normal(0, 1.5) * 1e-6))   # ~1.5 ppm mass error
    rt.append(t); delta.append(d)
msamples = [f"wet_{i}" for i in range(1, 5)] + [f"dry_{i}" for i in range(1, 5)]
base = rng.normal(21, 2, len(feats))
base[20] = base[0] - 2.5                              # Na adduct weaker than [M+H]+
moff = rng.normal(0, 0.2, 8)
logi = (base[:, None] + np.r_[np.zeros(4), np.ones(4)][None, :] * np.array(delta)[:, None]
        + moff[None, :] + rng.normal(0, 0.35, (len(feats), 8)))
logi[20] = logi[0] - 2.5 + rng.normal(0, 0.1, 8)     # adduct tracks its parent ion
area = np.round(2 ** logi).astype(np.int64)
met = pd.DataFrame(area, columns=msamples)
met.insert(0, "rt_min", rt)
met.insert(0, "mz", np.round(mz, 5))
met.insert(0, "feature_id", [f"F{i:02d}" for i in range(1, len(feats) + 1)])
met.to_csv("metabolite_features.csv", index=False)
print(prot.shape, int((prot.iloc[:, 2:] == 0).sum().sum()), "missing;", met.shape, ref.shape)
