# Generated from: Stockholm_(ProjectAstraea)(VSCODE_PC).ipynb
# Converted at: 2026-12-10T19:24:36.826Z
# Next step (optional): refactor into modules & generate tests with RunCell
# Quick start: pip install runcell

# ============================================
# STEP 1) PFAS + MATERIALS PROJECT STARTER
# Robust install/import version
# Keeps the same purpose and outputs
# ============================================

print("Step 1 cell started...")

# -----------------------------
# 0) Robust package install
# -----------------------------
import sys
import subprocess
import warnings
warnings.filterwarnings("ignore")

print("Installing/upgrading packages...")
subprocess.check_call([
    sys.executable, "-m", "pip", "install", "--upgrade",
    "pip",
    "setuptools",
    "wheel"
])

subprocess.check_call([
    sys.executable, "-m", "pip", "install", "--upgrade",
    "mp-api",
    "pandas",
    "requests"
])
print("Package install finished.")

# -----------------------------
# 1) Imports
# -----------------------------
import os
import re
import time
import math
import requests
import pandas as pd
from pathlib import Path
from urllib.parse import quote
from IPython.display import display
from mp_api.client import MPRester

# =========================
# 2) SETTINGS
# =========================
MP_API_KEY = "eXfFibZ8SogXyOQwG1IT5BPXk0EjJ3q2"
if MP_API_KEY == "PASTE_YOUR_MP_API_KEY_HERE":
    raise ValueError("Please paste your Materials Project API key into MP_API_KEY before running.")

BASE_DIR = Path(".").resolve()
DATA_RAW = BASE_DIR / "data" / "raw"
DATA_PROCESSED = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"

for folder in [DATA_RAW, DATA_PROCESSED, RESULTS_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

# =========================
# 3) PFAS TARGETS  (BIG 10)
# =========================
PFAS_TARGETS = [
    {"label": "PFOA",  "query_names": ["Perfluorooctanoic acid", "PFOA"]},
    {"label": "PFOS",  "query_names": ["Perfluorooctanesulfonic acid", "PFOS"]},
    {"label": "PFNA",  "query_names": ["Perfluorononanoic acid", "PFNA"]},
    {"label": "PFDA",  "query_names": ["Perfluorodecanoic acid", "PFDA"]},
    {"label": "PFHxA", "query_names": ["Perfluorohexanoic acid", "PFHxA"]},
    {"label": "PFHpA", "query_names": ["Perfluoroheptanoic acid", "PFHpA"]},
    {"label": "PFPeA", "query_names": ["Perfluoropentanoic acid", "PFPeA"]},
    {"label": "PFBS",  "query_names": ["Perfluorobutanesulfonic acid", "PFBS"]},
    {"label": "PFHxS", "query_names": ["Perfluorohexanesulfonic acid", "PFHxS"]},
    {"label": "GenX",  "query_names": ["Hexafluoropropylene oxide dimer acid", "GenX"]},
]

CANDIDATE_CHEMSYS = [
    "In-O",
    "Ti-O",
    "Zn-O",
    "Sn-O",
    "Ga-O",
    "Al-O"
]

# =========================
# 4) PUBCHEM HELPERS
# =========================
session = requests.Session()
session.headers.update({"User-Agent": "PFAS-project-starter/1.0"})

def pubchem_get_cid(name: str):
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{quote(name)}/cids/JSON"
    r = session.get(url, timeout=30)
    if r.status_code != 200:
        return None
    data = r.json()
    return data.get("IdentifierList", {}).get("CID", [None])[0]

def pubchem_get_properties(name: str):
    props = "MolecularFormula,MolecularWeight,CanonicalSMILES,IUPACName"
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{quote(name)}/property/{props}/JSON"
    r = session.get(url, timeout=30)
    if r.status_code != 200:
        return None
    data = r.json()
    props_list = data.get("PropertyTable", {}).get("Properties", [])
    return props_list[0] if props_list else None

def get_pubchem_record(query_names, label):
    last_error = None
    for q in query_names:
        try:
            cid = pubchem_get_cid(q)
            props = pubchem_get_properties(q)
            if props is not None:
                return {
                    "label": label,
                    "matched_query": q,
                    "cid": cid,
                    "molecular_formula": props.get("MolecularFormula"),
                    "molecular_weight": props.get("MolecularWeight"),
                    "canonical_smiles": props.get("CanonicalSMILES"),
                    "iupac_name": props.get("IUPACName"),
                }
        except Exception as e:
            last_error = e
            time.sleep(0.5)
    raise RuntimeError(f"PubChem lookup failed for {label}. Last error: {last_error}")

def count_element_in_formula(formula: str, element: str) -> int:
    if not formula or not isinstance(formula, str):
        return 0
    m = re.search(rf"{element}(\d*)", formula)
    if not m:
        return 0
    return int(m.group(1)) if m.group(1) else 1

def classify_pfas(label: str, iupac_name: str, formula: str):
    name = f"{label} {iupac_name or ''}".lower()
    if "sulfon" in name:
        pfas_class = "sulfonate"
    elif "acid" in name:
        pfas_class = "carboxylate_or_acid"
    else:
        pfas_class = "other"
    fluorine_count = count_element_in_formula(formula, "F")
    carbon_count = count_element_in_formula(formula, "C")
    long_chain = carbon_count >= 6
    return pfas_class, fluorine_count, carbon_count, long_chain

# =========================
# 5) MATERIALS PROJECT HELPERS
# =========================
def docs_to_dataframe(docs, chemsys):
    rows = []
    for d in docs:
        rows.append({
            "source_chemsys": chemsys,
            "material_id": str(getattr(d, "material_id", "")),
            "formula": getattr(d, "formula_pretty", None),
            "band_gap": getattr(d, "band_gap", None),
            "energy_above_hull": getattr(d, "energy_above_hull", None),
            "density": getattr(d, "density", None),
            "is_stable": getattr(d, "is_stable", None),
            "nsites": getattr(d, "nsites", None),
        })
    return pd.DataFrame(rows)

def fetch_candidate_materials(api_key, chemsys_list):
    all_frames = []
    with MPRester(api_key) as mpr:
        for chemsys in chemsys_list:
            try:
                docs = mpr.materials.summary.search(
                    chemsys=chemsys,
                    fields=[
                        "material_id",
                        "formula_pretty",
                        "band_gap",
                        "energy_above_hull",
                        "density",
                        "is_stable",
                        "nsites"
                    ]
                )
                df = docs_to_dataframe(docs, chemsys)
                all_frames.append(df)
                print(f"Fetched {len(df):>3} materials from {chemsys}")
            except Exception as e:
                print(f"Failed on {chemsys}: {e}")
            time.sleep(0.2)

    if not all_frames:
        raise RuntimeError("No Materials Project data was retrieved.")
    out = pd.concat(all_frames, ignore_index=True)
    out = out.drop_duplicates(subset=["material_id"]).reset_index(drop=True)
    return out

# =========================
# 6) BASELINE FEATURES + SCORE
# =========================
def parse_formula_elements(formula: str):
    if not isinstance(formula, str):
        return []
    return re.findall(r"[A-Z][a-z]?", formula)

def baseline_material_score(row):
    score = 0.0

    e_hull = row.get("energy_above_hull", None)
    if pd.notna(e_hull):
        if e_hull == 0:
            score += 3.0
        elif e_hull <= 0.05:
            score += 2.0
        elif e_hull <= 0.10:
            score += 1.0

    band_gap = row.get("band_gap", None)
    if pd.notna(band_gap):
        if 1.0 <= band_gap <= 4.0:
            score += 2.0
        elif 0.3 <= band_gap < 1.0 or 4.0 < band_gap <= 5.0:
            score += 1.0

    formula = row.get("formula", "") or ""
    elems = set(parse_formula_elements(formula))
    preferred = {"In", "Ti", "Zn", "Ga", "Sn", "Al"}
    score += 0.5 * len(elems.intersection(preferred))

    nsites = row.get("nsites", None)
    if pd.notna(nsites):
        if nsites <= 20:
            score += 1.0
        elif nsites <= 60:
            score += 0.5

    return round(score, 3)

# =========================
# 7) GET PFAS DATA
# =========================
pfas_rows = []
for item in PFAS_TARGETS:
    try:
        rec = get_pubchem_record(item["query_names"], item["label"])
        pfas_class, f_count, c_count, long_chain = classify_pfas(
            label=rec["label"],
            iupac_name=rec["iupac_name"],
            formula=rec["molecular_formula"]
        )
        rec["pfas_class"] = pfas_class
        rec["fluorine_count"] = f_count
        rec["carbon_count"] = c_count
        rec["is_long_chain"] = long_chain
        pfas_rows.append(rec)
        print(f"PFAS OK: {item['label']} -> {rec['matched_query']}")
    except Exception as e:
        print(f"PFAS FAILED: {item['label']} -> {e}")

pfas_df = pd.DataFrame(pfas_rows)

if pfas_df.empty:
    raise RuntimeError("No PFAS records were retrieved from PubChem.")

# =========================
# 8) GET MATERIAL DATA
# =========================
materials_df = fetch_candidate_materials(MP_API_KEY, CANDIDATE_CHEMSYS)

if materials_df.empty:
    raise RuntimeError("No candidate materials were retrieved from Materials Project.")

materials_df["baseline_score"] = materials_df.apply(baseline_material_score, axis=1)
materials_ranked_df = materials_df.sort_values(
    by=["baseline_score", "is_stable", "band_gap"],
    ascending=[False, False, True]
).reset_index(drop=True)

# =========================
# 9) SAVE OUTPUTS
# =========================
pfas_path = DATA_PROCESSED / "pfas_targets.csv"
materials_path = DATA_PROCESSED / "candidate_materials.csv"
ranked_path = RESULTS_DIR / "top_materials_initial_rank.csv"

pfas_df.to_csv(pfas_path, index=False)
materials_df.to_csv(materials_path, index=False)
materials_ranked_df.to_csv(ranked_path, index=False)

# =========================
# 10) SHOW RESULTS
# =========================
print("\nSaved files:")
print(f" - {pfas_path}")
print(f" - {materials_path}")
print(f" - {ranked_path}")

print("\nPFAS table:")
display(pfas_df)

print("\nTop ranked candidate materials:")
display(materials_ranked_df.head(15))

# ============================================
# 2) FEATURE ENGINEERING + BETTER SCREENING
# ============================================
# This cell reads the CSVs from the first run,
# adds interpretable screening features,
# creates a better ranking score,
# saves new outputs,
# and makes simple plots.

import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ----------------------------
# File paths
# ----------------------------
BASE_DIR = Path(".")
DATA_PROCESSED = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"

pfas_path = DATA_PROCESSED / "pfas_targets.csv"
materials_path = DATA_PROCESSED / "candidate_materials.csv"

if not pfas_path.exists():
    raise FileNotFoundError(f"Missing file: {pfas_path}")
if not materials_path.exists():
    raise FileNotFoundError(f"Missing file: {materials_path}")

pfas_df = pd.read_csv(pfas_path)
materials_df = pd.read_csv(materials_path)

print("Loaded PFAS rows:", len(pfas_df))
print("Loaded material rows:", len(materials_df))

# ----------------------------
# Helpers
# ----------------------------
def parse_formula_tokens(formula: str):
    """Return list of (element, count) tuples from a formula like TiO2 or Ga2O3."""
    if not isinstance(formula, str) or not formula.strip():
        return []
    tokens = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    out = []
    for el, n in tokens:
        out.append((el, int(n) if n else 1))
    return out

def formula_to_dict(formula: str):
    d = {}
    for el, n in parse_formula_tokens(formula):
        d[el] = d.get(el, 0) + n
    return d

def has_only_oxygen_anion(formula: str):
    comp = formula_to_dict(formula)
    return "O" in comp and len(comp) >= 2

def oxygen_fraction(formula: str):
    comp = formula_to_dict(formula)
    total = sum(comp.values())
    if total == 0:
        return np.nan
    return comp.get("O", 0) / total

def metal_elements(formula: str):
    comp = formula_to_dict(formula)
    return [el for el in comp.keys() if el != "O"]

def n_unique_elements(formula: str):
    return len(formula_to_dict(formula))

def identify_host_family(formula: str):
    metals = metal_elements(formula)
    if len(metals) == 1:
        m = metals[0]
        mapping = {
            "Ti": "titania_family",
            "Zn": "zinc_oxide_family",
            "Ga": "gallium_oxide_family",
            "In": "indium_oxide_family",
            "Sn": "tin_oxide_family",
            "Al": "alumina_family",
        }
        return mapping.get(m, f"{m.lower()}_oxide_family")
    elif len(metals) > 1:
        return "mixed_metal_oxide"
    return "unknown"

def bandgap_capture_score(bg):
    """
    Rough heuristic:
    - A moderate band gap is appealing for photocatalysis / semiconductor behavior.
    - This is only a first-pass screening heuristic, not proof of activity.
    """
    if pd.isna(bg):
        return 0.0
    if 1.5 <= bg <= 3.5:
        return 3.0
    if 1.0 <= bg < 1.5 or 3.5 < bg <= 4.5:
        return 2.0
    if 0.3 <= bg < 1.0 or 4.5 < bg <= 5.5:
        return 1.0
    return 0.0

def stability_score(e_hull, is_stable):
    if pd.notna(is_stable) and bool(is_stable):
        return 4.0
    if pd.isna(e_hull):
        return 0.0
    if e_hull == 0:
        return 4.0
    if e_hull <= 0.02:
        return 3.0
    if e_hull <= 0.05:
        return 2.0
    if e_hull <= 0.10:
        return 1.0
    return 0.0

def simplicity_score(nsites, n_elems):
    score = 0.0
    if pd.notna(nsites):
        if nsites <= 12:
            score += 2.5
        elif nsites <= 24:
            score += 2.0
        elif nsites <= 48:
            score += 1.0
    if pd.notna(n_elems):
        if n_elems <= 2:
            score += 1.5
        elif n_elems == 3:
            score += 1.0
    return score

def chemistry_bonus(formula):
    """
    Small family bonuses based on the current project idea.
    These are NOT final scientific truths; they just make the screening
    line up with the stated target families.
    """
    fam = identify_host_family(formula)
    if fam == "titania_family":
        return 1.5
    if fam == "gallium_oxide_family":
        return 1.3
    if fam == "zinc_oxide_family":
        return 1.2
    if fam == "tin_oxide_family":
        return 1.0
    if fam == "indium_oxide_family":
        return 1.0
    if fam == "alumina_family":
        return 0.8
    if fam == "mixed_metal_oxide":
        return 0.7
    return 0.0

# ----------------------------
# Add engineered features
# ----------------------------
materials = materials_df.copy()

materials["is_oxide"] = materials["formula"].apply(has_only_oxygen_anion)
materials["oxygen_fraction"] = materials["formula"].apply(oxygen_fraction)
materials["n_unique_elements"] = materials["formula"].apply(n_unique_elements)
materials["host_family"] = materials["formula"].apply(identify_host_family)
materials["primary_metal"] = materials["formula"].apply(
    lambda x: metal_elements(x)[0] if len(metal_elements(x)) >= 1 else None
)

# Component scores
materials["score_stability"] = materials.apply(
    lambda r: stability_score(r.get("energy_above_hull", np.nan), r.get("is_stable", np.nan)),
    axis=1
)
materials["score_bandgap"] = materials["band_gap"].apply(bandgap_capture_score)
materials["score_simplicity"] = materials.apply(
    lambda r: simplicity_score(r.get("nsites", np.nan), r.get("n_unique_elements", np.nan)),
    axis=1
)
materials["score_chemistry_bonus"] = materials["formula"].apply(chemistry_bonus)

# Final stage-2 score
materials["screen_score_v2"] = (
    materials["score_stability"]
    + materials["score_bandgap"]
    + materials["score_simplicity"]
    + materials["score_chemistry_bonus"]
)

# Tie-break helpers
materials["sort_is_stable"] = materials["is_stable"].fillna(False).astype(int)
materials["sort_band_gap_distance"] = (materials["band_gap"] - 2.5).abs()

materials_ranked_v2 = materials.sort_values(
    by=["screen_score_v2", "sort_is_stable", "score_stability", "score_bandgap", "sort_band_gap_distance"],
    ascending=[False, False, False, False, True]
).reset_index(drop=True)

# ----------------------------
# Make a short candidate shortlist
# ----------------------------
top_n = 20
shortlist = materials_ranked_v2.head(top_n).copy()

# Suggest example dopants for later testing
dopant_map = {
    "Ti": ["Zn", "Ga", "Cu"],
    "Zn": ["Ga", "Al", "Cu"],
    "Ga": ["Zn", "In", "Cu"],
    "In": ["Ga", "Zn", "Sn"],
    "Sn": ["Ga", "Zn", "Cu"],
    "Al": ["Ga", "Zn", "Ti"],
}
shortlist["suggested_dopants"] = shortlist["primary_metal"].map(dopant_map).apply(
    lambda x: ", ".join(x) if isinstance(x, list) else "Zn, Ga, Cu"
)

# ----------------------------
# Save outputs
# ----------------------------
featured_path = RESULTS_DIR / "candidate_materials_featured.csv"
ranked_v2_path = RESULTS_DIR / "top_materials_ranked_v2.csv"
shortlist_path = RESULTS_DIR / "top20_material_shortlist_with_dopants.csv"

materials.to_csv(featured_path, index=False)
materials_ranked_v2.to_csv(ranked_v2_path, index=False)
shortlist.to_csv(shortlist_path, index=False)

print("\nSaved:")
print(" -", featured_path)
print(" -", ranked_v2_path)
print(" -", shortlist_path)

# ----------------------------
# Show top table
# ----------------------------
cols_to_show = [
    "material_id",
    "formula",
    "host_family",
    "band_gap",
    "energy_above_hull",
    "is_stable",
    "nsites",
    "score_stability",
    "score_bandgap",
    "score_simplicity",
    "score_chemistry_bonus",
    "screen_score_v2",
    "suggested_dopants",
]
display(shortlist[cols_to_show])

# ----------------------------
# Plot 1: Top materials by score
# ----------------------------
plot_df = shortlist.copy().sort_values("screen_score_v2", ascending=True)

plt.figure(figsize=(10, 7))
plt.barh(plot_df["formula"] + " (" + plot_df["material_id"] + ")", plot_df["screen_score_v2"])
plt.xlabel("Stage-2 screening score")
plt.ylabel("Candidate material")
plt.title("Top PFAS host-surface candidates")
plt.tight_layout()
plt.show()

# ----------------------------
# Plot 2: Band gap vs stability
# ----------------------------
plot_df2 = materials_ranked_v2.head(30).copy()

plt.figure(figsize=(9, 6))
plt.scatter(
    plot_df2["band_gap"],
    plot_df2["energy_above_hull"].fillna(0),
)
for _, row in plot_df2.iterrows():
    plt.text(
        row["band_gap"] if pd.notna(row["band_gap"]) else 0,
        row["energy_above_hull"] if pd.notna(row["energy_above_hull"]) else 0,
        row["formula"],
        fontsize=8
    )

plt.xlabel("Band gap (eV)")
plt.ylabel("Energy above hull")
plt.title("Top candidates: photocatalytic window vs thermodynamic stability")
plt.tight_layout()
plt.show()

# ----------------------------
# Plot 3: Family counts in the top 20
# ----------------------------
family_counts = shortlist["host_family"].value_counts().sort_values()

plt.figure(figsize=(8, 5))
plt.barh(family_counts.index, family_counts.values)
plt.xlabel("Count in top 20")
plt.ylabel("Host family")
plt.title("Which oxide families dominate the shortlist?")
plt.tight_layout()
plt.show()

# ----------------------------
# Optional: print a simple summary
# ----------------------------
print("\nTop 10 formulas from screen_score_v2:")
print(shortlist[["formula", "material_id", "screen_score_v2", "suggested_dopants"]].head(10).to_string(index=False))

# ============================================
# STEP 3) FETCH HOST STRUCTURES + BUILD DOPED VARIANTS
# QUIETER LOCAL/JUPYTER VERSION
# Fixes CIF write failure and avoids noisy pip warnings
# ============================================

print("Step 3 cell started...")

# -----------------------------
# PACKAGE CHECK / INSTALL
# -----------------------------
import sys
import subprocess
import importlib.util
import warnings
warnings.filterwarnings("ignore")

def ensure_package(import_name, install_spec):
    if importlib.util.find_spec(import_name) is None:
        print(f"Installing missing package: {install_spec}")
        subprocess.check_call([
            sys.executable, "-m", "pip", "install", install_spec
        ])
    else:
        print(f"Package already available: {import_name}")

# Only install if missing, to avoid repeated resolver warnings
ensure_package("pandas", "pandas")
ensure_package("requests", "requests==2.32.4")
ensure_package("mp_api", "mp-api==0.46.0")
ensure_package("pymatgen", "pymatgen")
ensure_package("ase", "ase==3.28.0")

print("Package check/install finished.")

# -----------------------------
# IMPORTS
# -----------------------------
import re
import pandas as pd
from pathlib import Path
from IPython.display import display
from mp_api.client import MPRester
from pymatgen.io.cif import CifWriter

# -----------------------------
# SETTINGS
# -----------------------------
MP_API_KEY = "eXfFibZ8SogXyOQwG1IT5BPXk0EjJ3q2"
if MP_API_KEY == "PASTE_YOUR_MP_API_KEY_HERE":
    raise ValueError("Paste the Materials Project API key into MP_API_KEY.")

BASE_DIR = Path(".").resolve()
RESULTS_DIR = BASE_DIR / "results"
DATA_PROCESSED = BASE_DIR / "data" / "processed"

STRUCT_DIR = RESULTS_DIR / "structures"
HOST_DIR = STRUCT_DIR / "hosts"
DOPED_DIR = STRUCT_DIR / "doped"

for folder in [STRUCT_DIR, HOST_DIR, DOPED_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

shortlist_path = RESULTS_DIR / "top20_material_shortlist_with_dopants.csv"
ranked_v2_path = RESULTS_DIR / "top_materials_ranked_v2.csv"
candidate_path = DATA_PROCESSED / "candidate_materials.csv"

# -----------------------------
# HELPERS
# -----------------------------
def parse_formula_tokens(formula: str):
    if not isinstance(formula, str):
        return []
    return re.findall(r"([A-Z][a-z]?)(\d*)", formula)

def formula_to_dict(formula: str):
    d = {}
    for el, n in parse_formula_tokens(formula):
        d[el] = d.get(el, 0) + (int(n) if n else 1)
    return d

def metal_elements(formula: str):
    comp = formula_to_dict(formula)
    return [el for el in comp.keys() if el != "O"]

def identify_host_family(formula: str):
    metals = metal_elements(formula)
    if len(metals) == 1:
        m = metals[0]
        mapping = {
            "Ti": "titania_family",
            "Zn": "zinc_oxide_family",
            "Ga": "gallium_oxide_family",
            "In": "indium_oxide_family",
            "Sn": "tin_oxide_family",
            "Al": "alumina_family",
        }
        return mapping.get(m, f"{m.lower()}_oxide_family")
    elif len(metals) > 1:
        return "mixed_metal_oxide"
    return "unknown"

def choose_host_element(formula: str):
    tokens = parse_formula_tokens(str(formula))
    elements = [el for el, _ in tokens if el != "O"]
    return elements[0] if elements else None

def parse_dopants(text):
    if pd.isna(text):
        return ["Zn", "Ga", "Cu"]
    return [x.strip() for x in str(text).split(",") if x.strip()]

def build_single_substitution_variants(structure, host_element, dopants, max_variants=3):
    variants = []
    host_indices = [i for i, site in enumerate(structure) if site.specie.symbol == host_element]
    if not host_indices:
        return variants
    target_index = host_indices[0]
    for dop in dopants[:max_variants]:
        try:
            s = structure.copy()
            s.replace(target_index, dop)
            variants.append((dop, s, target_index))
        except Exception as e:
            print(f"Could not make doped variant {host_element}->{dop}: {e}")
    return variants

def quick_score(row):
    score = 0.0

    e_hull = row.get("energy_above_hull", None)
    if pd.notna(e_hull):
        if e_hull == 0:
            score += 3.0
        elif e_hull <= 0.05:
            score += 2.0
        elif e_hull <= 0.10:
            score += 1.0

    band_gap = row.get("band_gap", None)
    if pd.notna(band_gap):
        if 1.0 <= band_gap <= 4.0:
            score += 2.0
        elif 0.3 <= band_gap < 1.0 or 4.0 < band_gap <= 5.0:
            score += 1.0

    formula = str(row.get("formula", ""))
    elems = set([el for el, _ in parse_formula_tokens(formula)])
    preferred = {"In", "Ti", "Zn", "Ga", "Sn", "Al"}
    score += 0.5 * len(elems.intersection(preferred))

    nsites = row.get("nsites", None)
    if pd.notna(nsites):
        if nsites <= 20:
            score += 1.0
        elif nsites <= 60:
            score += 0.5

    return round(score, 3)

def write_cif_safely(structure, filepath):
    filepath = Path(filepath)
    filepath.parent.mkdir(parents=True, exist_ok=True)

    cif_text = str(CifWriter(structure))
    with open(filepath, "wt", encoding="utf-8") as f:
        f.write(cif_text)

# -----------------------------
# LOAD INPUT TABLE
# -----------------------------
if shortlist_path.exists():
    ranked_df = pd.read_csv(shortlist_path)
    print("Loaded:", shortlist_path)

elif ranked_v2_path.exists():
    ranked_df = pd.read_csv(ranked_v2_path)
    print("Loaded:", ranked_v2_path)

elif candidate_path.exists():
    ranked_df = pd.read_csv(candidate_path)
    print("Loaded:", candidate_path)

    if "formula" not in ranked_df.columns or "material_id" not in ranked_df.columns:
        raise ValueError("candidate_materials.csv is missing required columns.")

    if "screen_score_v2" not in ranked_df.columns:
        if "baseline_score" in ranked_df.columns:
            ranked_df["screen_score_v2"] = ranked_df["baseline_score"]
        else:
            ranked_df["screen_score_v2"] = ranked_df.apply(quick_score, axis=1)

    if "host_family" not in ranked_df.columns:
        ranked_df["host_family"] = ranked_df["formula"].apply(identify_host_family)

    if "primary_metal" not in ranked_df.columns:
        ranked_df["primary_metal"] = ranked_df["formula"].apply(
            lambda x: metal_elements(x)[0] if len(metal_elements(x)) >= 1 else None
        )

    dopant_map = {
        "Ti": ["Zn", "Ga", "Cu"],
        "Zn": ["Ga", "Al", "Cu"],
        "Ga": ["Zn", "In", "Cu"],
        "In": ["Ga", "Zn", "Sn"],
        "Sn": ["Ga", "Zn", "Cu"],
        "Al": ["Ga", "Zn", "Ti"],
    }

    ranked_df["suggested_dopants"] = ranked_df["primary_metal"].map(dopant_map).apply(
        lambda x: ", ".join(x) if isinstance(x, list) else "Zn, Ga, Cu"
    )

    ranked_df = ranked_df.sort_values("screen_score_v2", ascending=False).reset_index(drop=True)

else:
    raise FileNotFoundError(
        "Could not find top20_material_shortlist_with_dopants.csv, "
        "top_materials_ranked_v2.csv, or candidate_materials.csv"
    )

TOP_N = 5
ranked_df = ranked_df.head(TOP_N).copy()

# -----------------------------
# BUILD HOST + DOPED STRUCTURES
# -----------------------------
host_records = []
doped_records = []

with MPRester(MP_API_KEY) as mpr:
    for _, row in ranked_df.iterrows():
        material_id = str(row["material_id"])
        formula = str(row["formula"])
        host_family = row["host_family"] if "host_family" in row else None
        suggested_dopants = parse_dopants(row["suggested_dopants"] if "suggested_dopants" in row else None)

        print(f"\nFetching structure for {formula} ({material_id})")

        try:
            structure = mpr.get_structure_by_material_id(material_id)

            try:
                structure = structure.to_conventional()
            except Exception:
                pass

            safe_formula = re.sub(r"[^A-Za-z0-9._-]+", "_", formula)

            host_filename = HOST_DIR / f"{material_id}_{safe_formula}_host.cif"
            write_cif_safely(structure, host_filename)

            host_element = choose_host_element(formula)

            host_records.append({
                "material_id": material_id,
                "formula": formula,
                "host_family": host_family,
                "host_element_for_substitution": host_element,
                "host_cif_path": str(host_filename),
                "n_sites": len(structure),
                "suggested_dopants": ", ".join(suggested_dopants)
            })

            if host_element is None:
                print(f"Skipping doping for {formula}: no host element identified.")
                continue

            variants = build_single_substitution_variants(
                structure=structure,
                host_element=host_element,
                dopants=suggested_dopants,
                max_variants=3
            )

            for dopant, doped_structure, replaced_index in variants:
                doped_formula = doped_structure.composition.reduced_formula
                doped_filename = DOPED_DIR / f"{material_id}_{safe_formula}_{host_element}_to_{dopant}.cif"
                write_cif_safely(doped_structure, doped_filename)

                doped_records.append({
                    "parent_material_id": material_id,
                    "parent_formula": formula,
                    "host_family": host_family,
                    "host_element": host_element,
                    "dopant": dopant,
                    "replaced_site_index": replaced_index,
                    "doped_formula": doped_formula,
                    "doped_cif_path": str(doped_filename),
                    "parent_screen_score_v2": row["screen_score_v2"] if "screen_score_v2" in row else None
                })

                print(f"Saved doped variant: {host_element}->{dopant}")

        except Exception as e:
            print(f"Failed on {material_id} ({formula}): {e}")

# -----------------------------
# SAVE METADATA TABLES
# -----------------------------
host_df = pd.DataFrame(host_records)
doped_df = pd.DataFrame(doped_records)

host_meta_path = STRUCT_DIR / "host_structure_metadata.csv"
doped_meta_path = STRUCT_DIR / "doped_structure_metadata.csv"

host_df.to_csv(host_meta_path, index=False)
doped_df.to_csv(doped_meta_path, index=False)

print("\nSaved:")
print(" -", host_meta_path)
print(" -", doped_meta_path)

print("\nHost structures:")
display(host_df)

print("\nDoped variants:")
display(doped_df)

# ============================================
# STEP 4) FEATURIZE HOST + DOPED STRUCTURES
# COMPATIBILITY-FIXED LOCAL/JUPYTER VERSION
# Same purpose, fixed pymatgen/matminer stack
# ============================================

print("Step 4 cell started...")

# ----------------------------
# PACKAGE CHECK / INSTALL
# ----------------------------
import sys
import subprocess
import importlib.util
import importlib.metadata as importlib_metadata
import warnings
warnings.filterwarnings("ignore")

def version_of(pkg_name):
    try:
        return importlib_metadata.version(pkg_name)
    except Exception:
        return None

def install_exact(spec):
    print(f"Installing: {spec}")
    subprocess.check_call([sys.executable, "-m", "pip", "install", spec])

# Pin to a matminer-compatible pymatgen that still has cn_opt_params.yaml
target_specs = {
    "pymatgen": "pymatgen==2024.11.13",
    "matminer": "matminer==0.10.0",
    "scikit-learn": "scikit-learn==1.8.0",
    "matplotlib": "matplotlib==3.10.8",
    "pandas": "pandas==2.3.3",
    "numpy": "numpy"
}

# Install only if missing or wrong version
if version_of("pymatgen") != "2024.11.13":
    install_exact(target_specs["pymatgen"])

if version_of("matminer") != "0.10.0":
    install_exact(target_specs["matminer"])

if version_of("scikit-learn") != "1.8.0":
    install_exact(target_specs["scikit-learn"])

if version_of("matplotlib") != "3.10.8":
    install_exact(target_specs["matplotlib"])

if version_of("pandas") != "2.3.3":
    install_exact(target_specs["pandas"])

if importlib.util.find_spec("numpy") is None:
    install_exact(target_specs["numpy"])

print("Package check/install finished.")

# ----------------------------
# IMPORTS
# ----------------------------
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from pandas.errors import EmptyDataError
from IPython.display import display

from pymatgen.core import Structure
from matminer.featurizers.site import CrystalNNFingerprint
from matminer.featurizers.structure import (
    SiteStatsFingerprint,
    DensityFeatures,
    GlobalSymmetryFeatures,
)
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.metrics.pairwise import euclidean_distances

print("Using pymatgen:", version_of("pymatgen"))
print("Using matminer:", version_of("matminer"))

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".").resolve()
RESULTS_DIR = BASE_DIR / "results"
STRUCT_DIR = RESULTS_DIR / "structures"

host_meta_path = STRUCT_DIR / "host_structure_metadata.csv"
doped_meta_path = STRUCT_DIR / "doped_structure_metadata.csv"

if not host_meta_path.exists():
    raise FileNotFoundError(f"Missing file: {host_meta_path}")
if not doped_meta_path.exists():
    raise FileNotFoundError(f"Missing file: {doped_meta_path}")

# ----------------------------
# SAFE CSV LOADER
# ----------------------------
def safe_read_csv(path: Path, label: str) -> pd.DataFrame:
    path = Path(path)

    if not path.exists():
        print(f"[MISSING] {label}: {path}")
        return pd.DataFrame()

    size_bytes = path.stat().st_size
    if size_bytes == 0:
        print(f"[EMPTY FILE] {label}: {path} (0 bytes)")
        return pd.DataFrame()

    try:
        df = pd.read_csv(path)
    except EmptyDataError:
        print(f"[EMPTY CSV] {label}: {path} (no parseable columns)")
        return pd.DataFrame()
    except Exception as e:
        raise RuntimeError(f"Failed reading {label} at {path}: {e}")

    if not df.empty:
        df = df.dropna(how="all").reset_index(drop=True)

    if df.empty:
        print(f"[NO USABLE ROWS] {label}: {path}")
    else:
        print(f"[OK] {label}: {len(df)} rows, {len(df.columns)} columns")

    return df

host_df = safe_read_csv(host_meta_path, "host metadata")
doped_df = safe_read_csv(doped_meta_path, "doped metadata")

if host_df.empty and doped_df.empty:
    raise RuntimeError(
        "Both host_structure_metadata.csv and doped_structure_metadata.csv are empty or unreadable. "
        "This step cannot featurize structures until the earlier structure-generation step writes usable metadata."
    )

# ----------------------------
# BUILD ONE STRUCTURE TABLE
# ----------------------------
host_use = host_df.copy()
if not host_use.empty:
    host_use["candidate_type"] = "host"
    host_use["formula_label"] = host_use["formula"] if "formula" in host_use.columns else np.nan
    host_use["cif_path"] = host_use["host_cif_path"] if "host_cif_path" in host_use.columns else np.nan

doped_use = doped_df.copy()
if not doped_use.empty:
    doped_use["candidate_type"] = "doped"
    doped_use["formula_label"] = doped_use["doped_formula"] if "doped_formula" in doped_use.columns else np.nan
    doped_use["cif_path"] = doped_use["doped_cif_path"] if "doped_cif_path" in doped_use.columns else np.nan

common_cols = [
    "candidate_type",
    "formula_label",
    "cif_path",
]

extra_host_cols = [
    "material_id",
    "formula",
    "host_family",
    "host_element_for_substitution",
    "suggested_dopants",
]

extra_doped_cols = [
    "parent_material_id",
    "parent_formula",
    "host_family",
    "host_element",
    "dopant",
    "doped_formula",
    "parent_screen_score_v2",
]

for col in common_cols + extra_host_cols:
    if col not in host_use.columns:
        host_use[col] = np.nan

for col in common_cols + extra_doped_cols:
    if col not in doped_use.columns:
        doped_use[col] = np.nan

frames = []
if not host_use.empty:
    frames.append(host_use[common_cols + extra_host_cols].copy())
if not doped_use.empty:
    frames.append(doped_use[common_cols + extra_doped_cols].copy())

structure_df = pd.concat(frames, ignore_index=True, sort=False)

structure_df["cif_path"] = structure_df["cif_path"].astype(str).str.strip()
structure_df = structure_df[
    structure_df["cif_path"].notna()
    & (structure_df["cif_path"] != "")
    & (structure_df["cif_path"].str.lower() != "nan")
].reset_index(drop=True)

if structure_df.empty:
    raise RuntimeError("Metadata tables loaded, but there are no usable CIF paths to featurize.")

print("\nStructure summary")
print("Host structures loaded :", len(host_use))
print("Doped structures loaded:", len(doped_use))
print("Total usable rows      :", len(structure_df))

# ----------------------------
# FEATURIZERS
# ----------------------------
cnn = CrystalNNFingerprint.from_preset(
    "ops",
    distance_cutoffs=None,
    x_diff_weight=0
)

site_stats = SiteStatsFingerprint(
    cnn,
    stats=("mean", "std_dev", "minimum", "maximum")
)

density_feat = DensityFeatures()
symm_feat = GlobalSymmetryFeatures()

site_labels = [f"sitefp_{x}" for x in site_stats.feature_labels()]
density_labels = [f"density_{x}" for x in density_feat.feature_labels()]
symm_labels = [f"symm_{x}" for x in symm_feat.feature_labels()]

# ----------------------------
# FEATURIZE
# ----------------------------
feature_rows = []
failed_rows = []

for i, row in structure_df.iterrows():
    cif_path = str(row["cif_path"]).strip()

    try:
        cif_obj = Path(cif_path)
        if not cif_obj.exists():
            raise FileNotFoundError(f"CIF not found: {cif_obj}")

        structure = Structure.from_file(cif_obj)

        site_vals = site_stats.featurize(structure)
        density_vals = density_feat.featurize(structure)
        symm_vals = symm_feat.featurize(structure)

        out = row.to_dict()

        for k, v in zip(site_labels, site_vals):
            out[k] = v
        for k, v in zip(density_labels, density_vals):
            out[k] = v
        for k, v in zip(symm_labels, symm_vals):
            out[k] = v

        out["n_sites_loaded"] = len(structure)
        out["formula_loaded"] = structure.composition.reduced_formula

        feature_rows.append(out)

    except Exception as e:
        failed_rows.append({
            "row_index": i,
            "cif_path": cif_path,
            "formula_label": row.get("formula_label", None),
            "candidate_type": row.get("candidate_type", None),
            "error": str(e)
        })
        print(f"Failed on {cif_path}: {e}")

features_df = pd.DataFrame(feature_rows)
failed_df = pd.DataFrame(failed_rows)

if features_df.empty:
    raise RuntimeError(
        "No structure features were created. "
        "Check structure_feature_failures.csv and verify the CIF paths in the metadata."
    )

print("\nFeature table shape:", features_df.shape)
print("Failed rows:", len(failed_df))

# ----------------------------
# SAVE RAW FEATURE TABLE
# ----------------------------
feature_table_path = STRUCT_DIR / "structure_feature_table.csv"
failed_table_path = STRUCT_DIR / "structure_feature_failures.csv"

features_df.to_csv(feature_table_path, index=False)
failed_df.to_csv(failed_table_path, index=False)

print("\nSaved:")
print(" -", feature_table_path)
print(" -", failed_table_path)

# ----------------------------
# PREP NUMERIC MATRIX
# ----------------------------
meta_cols = [
    c for c in features_df.columns
    if not (
        c.startswith("sitefp_")
        or c.startswith("density_")
        or c.startswith("symm_")
    )
]

feature_cols = [c for c in features_df.columns if c not in meta_cols]

if len(feature_cols) == 0:
    raise RuntimeError("No numeric feature columns were created from the featurizers.")

X = features_df[feature_cols].copy()
for col in X.columns:
    X[col] = pd.to_numeric(X[col], errors="coerce")

imputer = SimpleImputer(strategy="median")
scaler = StandardScaler()

X_imp = imputer.fit_transform(X)
X_scaled = scaler.fit_transform(X_imp)

# ----------------------------
# PCA
# ----------------------------
n_components = 2 if X_scaled.shape[1] >= 2 and X_scaled.shape[0] >= 2 else 1
pca = PCA(n_components=n_components, random_state=42)
X_pca = pca.fit_transform(X_scaled)

plot_df = features_df.copy()
plot_df["PC1"] = X_pca[:, 0]
plot_df["PC2"] = X_pca[:, 1] if X_pca.shape[1] > 1 else 0.0

pca_table_path = STRUCT_DIR / "structure_feature_pca.csv"
plot_df.to_csv(pca_table_path, index=False)

print(" -", pca_table_path)

# ----------------------------
# SHOW TABLE
# ----------------------------
show_cols = [c for c in [
    "candidate_type",
    "formula_label",
    "formula_loaded",
    "material_id",
    "parent_material_id",
    "host_family",
    "dopant",
    "n_sites_loaded",
    "PC1",
    "PC2",
] if c in plot_df.columns]

display(plot_df[show_cols].head(20))

# ----------------------------
# PLOT PCA
# ----------------------------
plt.figure(figsize=(9, 7))

host_mask = plot_df["candidate_type"] == "host"
doped_mask = plot_df["candidate_type"] == "doped"

if host_mask.any():
    plt.scatter(
        plot_df.loc[host_mask, "PC1"],
        plot_df.loc[host_mask, "PC2"],
        label="host",
        alpha=0.8
    )

if doped_mask.any():
    plt.scatter(
        plot_df.loc[doped_mask, "PC1"],
        plot_df.loc[doped_mask, "PC2"],
        label="doped",
        alpha=0.8
    )

for _, r in plot_df.iterrows():
    label = str(r.get("formula_label", "structure"))
    plt.text(r["PC1"], r["PC2"], label, fontsize=8)

pc1_var = pca.explained_variance_ratio_[0] * 100 if len(pca.explained_variance_ratio_) > 0 else 0
pc2_var = pca.explained_variance_ratio_[1] * 100 if len(pca.explained_variance_ratio_) > 1 else 0

plt.xlabel(f"PC1 ({pc1_var:.1f}% var)")
plt.ylabel(f"PC2 ({pc2_var:.1f}% var)")
plt.title("Structure fingerprint PCA")
plt.legend()
plt.tight_layout()
plt.show()

# ----------------------------
# SIMPLE SIMILARITY TABLE
# ----------------------------
host_plot = plot_df[plot_df["candidate_type"] == "host"].reset_index(drop=True)
doped_plot = plot_df[plot_df["candidate_type"] == "doped"].reset_index(drop=True)

if len(host_plot) > 0 and len(doped_plot) > 0:
    host_X = host_plot[["PC1", "PC2"]].values
    doped_X = doped_plot[["PC1", "PC2"]].values
    dist = euclidean_distances(doped_X, host_X)

    nearest_rows = []
    for i in range(dist.shape[0]):
        j = np.argmin(dist[i])
        nearest_rows.append({
            "doped_formula": doped_plot.loc[i, "formula_label"],
            "dopant": doped_plot.loc[i, "dopant"] if "dopant" in doped_plot.columns else None,
            "nearest_host_formula": host_plot.loc[j, "formula_label"],
            "pca_distance_to_nearest_host": dist[i, j]
        })

    nearest_df = pd.DataFrame(nearest_rows).sort_values("pca_distance_to_nearest_host")
    nearest_path = STRUCT_DIR / "doped_to_host_pca_similarity.csv"
    nearest_df.to_csv(nearest_path, index=False)

    print(" -", nearest_path)
    display(nearest_df.head(20))
else:
    print("\nSkipped nearest-host similarity table because both host and doped rows were not available.")

# ============================================
# 5) BUILD PFAS–MATERIAL PAIR SCREENING TABLE
# ============================================

!pip -q install pandas numpy scikit-learn matplotlib

import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".")
DATA_PROCESSED = BASE_DIR / "data" / "processed"
RESULTS_DIR = BASE_DIR / "results"
STRUCT_DIR = RESULTS_DIR / "structures"

pfas_path = DATA_PROCESSED / "pfas_targets.csv"
shortlist_path = RESULTS_DIR / "top20_material_shortlist_with_dopants.csv"
shortlist_fallback_path = RESULTS_DIR / "top_materials_ranked_v2.csv"
structure_feature_path = STRUCT_DIR / "structure_feature_table.csv"

if not pfas_path.exists():
    raise FileNotFoundError(f"Missing file: {pfas_path}")

if shortlist_path.exists():
    shortlist_df = pd.read_csv(shortlist_path)
elif shortlist_fallback_path.exists():
    shortlist_df = pd.read_csv(shortlist_fallback_path)
else:
    raise FileNotFoundError("Missing shortlist file in results/")

if not structure_feature_path.exists():
    raise FileNotFoundError(f"Missing file: {structure_feature_path}")

pfas_df = pd.read_csv(pfas_path)
structure_df = pd.read_csv(structure_feature_path)

print("PFAS rows:", len(pfas_df))
print("Shortlist rows:", len(shortlist_df))
print("Structure feature rows:", len(structure_df))

# ----------------------------
# HELPERS
# ----------------------------
def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.zeros(len(series)), index=series.index, dtype=float)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smax == smin:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    return (s - smin) / (smax - smin)

def inverse_minmax_scale(series):
    return 1.0 - minmax_scale(series)

def first_present_column(df, patterns):
    cols = list(df.columns)
    norm_map = {c: re.sub(r"\s+", " ", c.strip().lower()) for c in cols}
    for pat in patterns:
        pat_norm = pat.strip().lower()
        for c in cols:
            if pat_norm in norm_map[c]:
                return c
    return None

def safe_fillna_text(series, fill="unknown"):
    return series.fillna(fill).astype(str)

def parse_formula_tokens(formula):
    if not isinstance(formula, str):
        return []
    return re.findall(r"([A-Z][a-z]?)(\d*)", formula)

def formula_to_dict(formula):
    d = {}
    for el, n in parse_formula_tokens(formula):
        d[el] = d.get(el, 0) + (int(n) if n else 1)
    return d

def get_parent_material_id(row):
    if pd.notna(row.get("parent_material_id", np.nan)):
        return str(row["parent_material_id"])
    if pd.notna(row.get("material_id", np.nan)):
        return str(row["material_id"])
    return None

def get_candidate_label(row):
    ct = str(row.get("candidate_type", "unknown"))
    formula = str(row.get("formula_label", row.get("formula_loaded", "unknown")))
    dopant = row.get("dopant", None)
    if ct == "doped" and pd.notna(dopant):
        return f"{formula} [{dopant}-doped]"
    return formula

def host_family_bonus(host_family):
    fam = str(host_family).lower()
    mapping = {
        "titania_family": 1.00,
        "gallium_oxide_family": 0.95,
        "zinc_oxide_family": 0.92,
        "tin_oxide_family": 0.88,
        "indium_oxide_family": 0.85,
        "alumina_family": 0.75,
        "mixed_metal_oxide": 0.82,
    }
    return mapping.get(fam, 0.70)

def dopant_bonus(dopant):
    if pd.isna(dopant):
        return 0.20
    d = str(dopant).strip()
    mapping = {
        "Ga": 1.00,
        "Zn": 0.95,
        "Cu": 0.90,
        "In": 0.86,
        "Sn": 0.84,
        "Ti": 0.82,
        "Al": 0.80,
    }
    return mapping.get(d, 0.75)

def pfas_class_bonus(pfas_class):
    c = str(pfas_class).lower()
    if "sulfon" in c:
        return 1.00
    if "carbox" in c or "acid" in c:
        return 0.90
    return 0.80

# ----------------------------
# PREP MATERIAL / STRUCTURE TABLE
# ----------------------------
materials = structure_df.copy()

materials["parent_material_id"] = materials.apply(get_parent_material_id, axis=1)
materials["candidate_label"] = materials.apply(get_candidate_label, axis=1)
materials["candidate_type"] = safe_fillna_text(materials["candidate_type"])
materials["host_family"] = safe_fillna_text(materials.get("host_family", pd.Series(index=materials.index, dtype=object)))
materials["dopant"] = materials.get("dopant", pd.Series(index=materials.index, dtype=object))
materials["formula_loaded"] = safe_fillna_text(materials.get("formula_loaded", pd.Series(index=materials.index, dtype=object)))
materials["formula_label"] = safe_fillna_text(materials.get("formula_label", pd.Series(index=materials.index, dtype=object)))

shortlist = shortlist_df.copy()
shortlist["material_id"] = shortlist["material_id"].astype(str)

merge_cols = [c for c in [
    "material_id",
    "formula",
    "host_family",
    "band_gap",
    "energy_above_hull",
    "is_stable",
    "nsites",
    "screen_score_v2",
    "score_stability",
    "score_bandgap",
    "score_simplicity",
    "score_chemistry_bonus",
] if c in shortlist.columns]

materials = materials.merge(
    shortlist[merge_cols].drop_duplicates(subset=["material_id"]),
    left_on="parent_material_id",
    right_on="material_id",
    how="left",
    suffixes=("", "_short")
)

# ----------------------------
# STRUCTURE FINGERPRINT SCORE
# ----------------------------
feature_cols = [
    c for c in materials.columns
    if c.startswith("sitefp_") or c.startswith("density_") or c.startswith("symm_")
]

X = materials[feature_cols].copy()
for col in X.columns:
    X[col] = pd.to_numeric(X[col], errors="coerce")

imputer = SimpleImputer(strategy="median")
scaler = StandardScaler()

X_imp = imputer.fit_transform(X)
X_scaled = scaler.fit_transform(X_imp)

n_comp = min(5, X_scaled.shape[1], max(2, X_scaled.shape[0] - 1))
pca = PCA(n_components=n_comp, random_state=42)
X_pca = pca.fit_transform(X_scaled)

pca_cols = [f"PC{i+1}" for i in range(X_pca.shape[1])]
pca_df = pd.DataFrame(X_pca, columns=pca_cols, index=materials.index)
materials = pd.concat([materials, pca_df], axis=1)

host_mask = materials["candidate_type"].str.lower().eq("host")
if host_mask.sum() == 0:
    host_mask = pd.Series(np.ones(len(materials), dtype=bool), index=materials.index)

host_centroid = materials.loc[host_mask, pca_cols].mean().values.reshape(1, -1)
dists = np.sqrt(((materials[pca_cols].values - host_centroid) ** 2).sum(axis=1))
materials["distance_to_host_centroid"] = dists
materials["structure_fingerprint_score"] = inverse_minmax_scale(materials["distance_to_host_centroid"])

# ----------------------------
# MATERIAL SUB-SCORES
# ----------------------------
materials["base_material_score_norm"] = minmax_scale(
    materials.get("screen_score_v2", materials.get("parent_screen_score_v2", pd.Series(index=materials.index, dtype=float)))
)

band_gap_col = "band_gap" if "band_gap" in materials.columns else None
e_hull_col = "energy_above_hull" if "energy_above_hull" in materials.columns else None
nsites_col = "nsites" if "nsites" in materials.columns else "n_sites_loaded"

materials["band_gap_score_norm"] = minmax_scale(materials[band_gap_col]) if band_gap_col else 0.5
materials["stability_score_norm"] = inverse_minmax_scale(materials[e_hull_col]) if e_hull_col else 0.5
materials["site_count_score_norm"] = inverse_minmax_scale(materials[nsites_col]) if nsites_col in materials.columns else 0.5
materials["host_family_bonus_norm"] = materials["host_family"].apply(host_family_bonus)
materials["dopant_bonus_norm"] = materials["dopant"].apply(dopant_bonus)
materials["is_doped_flag"] = materials["candidate_type"].str.lower().eq("doped").astype(float)

materials["material_capture_strength"] = (
    0.35 * materials["base_material_score_norm"]
    + 0.20 * materials["stability_score_norm"]
    + 0.15 * materials["band_gap_score_norm"]
    + 0.15 * materials["structure_fingerprint_score"]
    + 0.15 * materials["host_family_bonus_norm"]
)

materials["material_destruction_strength"] = (
    0.25 * materials["base_material_score_norm"]
    + 0.15 * materials["stability_score_norm"]
    + 0.20 * materials["band_gap_score_norm"]
    + 0.15 * materials["structure_fingerprint_score"]
    + 0.15 * materials["dopant_bonus_norm"]
    + 0.10 * materials["is_doped_flag"]
)

# ----------------------------
# PFAS SUB-SCORES
# ----------------------------
pfas = pfas_df.copy()

needed_cols = [
    "label",
    "pfas_class",
    "fluorine_count",
    "carbon_count",
    "is_long_chain",
    "molecular_weight",
]
for c in needed_cols:
    if c not in pfas.columns:
        pfas[c] = np.nan

pfas["label"] = safe_fillna_text(pfas["label"])
pfas["pfas_class"] = safe_fillna_text(pfas["pfas_class"])
pfas["fluorine_count"] = pd.to_numeric(pfas["fluorine_count"], errors="coerce")
pfas["carbon_count"] = pd.to_numeric(pfas["carbon_count"], errors="coerce")
pfas["molecular_weight"] = pd.to_numeric(pfas["molecular_weight"], errors="coerce")
pfas["is_long_chain"] = pfas["is_long_chain"].astype(str).str.lower().isin(["true", "1", "yes"])

pfas["fluorine_score_norm"] = minmax_scale(pfas["fluorine_count"])
pfas["carbon_score_norm"] = minmax_scale(pfas["carbon_count"])
pfas["mw_score_norm"] = minmax_scale(pfas["molecular_weight"])
pfas["long_chain_flag"] = pfas["is_long_chain"].astype(float)
pfas["pfas_class_bonus_norm"] = pfas["pfas_class"].apply(pfas_class_bonus)

pfas["pfas_capture_challenge"] = (
    0.50 * (1.0 - pfas["carbon_score_norm"])
    + 0.30 * (1.0 - pfas["mw_score_norm"])
    + 0.20 * (1.0 - pfas["long_chain_flag"])
)

pfas["pfas_destruction_challenge"] = (
    0.55 * pfas["fluorine_score_norm"]
    + 0.25 * pfas["pfas_class_bonus_norm"]
    + 0.20 * (1.0 - pfas["long_chain_flag"])
)

# ----------------------------
# CROSS JOIN: PFAS × MATERIALS
# ----------------------------
pfas["__join_key"] = 1
materials["__join_key"] = 1

pair_df = pfas.merge(materials, on="__join_key", how="inner").drop(columns="__join_key")

# ----------------------------
# PAIRWISE MATCH TERMS
# ----------------------------
pair_df["capture_fit_bonus"] = np.where(
    pair_df["long_chain_flag"] == 1.0,
    0.10 + 0.15 * (1.0 - pair_df["is_doped_flag"]),
    0.10 + 0.15 * pair_df["is_doped_flag"]
)

pair_df["destruction_fit_bonus"] = (
    0.10 * pair_df["is_doped_flag"]
    + 0.10 * pair_df["dopant_bonus_norm"]
    + 0.05 * pair_df["band_gap_score_norm"]
)

pair_df["capture_score_raw"] = (
    0.60 * pair_df["material_capture_strength"]
    + 0.20 * pair_df["capture_fit_bonus"]
    + 0.10 * pair_df["pfas_class_bonus_norm"]
    - 0.30 * pair_df["pfas_capture_challenge"]
)

pair_df["destruction_score_raw"] = (
    0.55 * pair_df["material_destruction_strength"]
    + 0.20 * pair_df["destruction_fit_bonus"]
    + 0.10 * pair_df["structure_fingerprint_score"]
    - 0.30 * pair_df["pfas_destruction_challenge"]
)

pair_df["capture_score"] = np.clip(10 * pair_df["capture_score_raw"], 0, 10)
pair_df["destruction_score"] = np.clip(10 * pair_df["destruction_score_raw"], 0, 10)
pair_df["total_pair_score"] = np.clip(
    0.50 * pair_df["capture_score"] + 0.50 * pair_df["destruction_score"],
    0,
    10
)

# ----------------------------
# RANKS
# ----------------------------
pair_df = pair_df.sort_values(
    by=["label", "total_pair_score", "capture_score", "destruction_score"],
    ascending=[True, False, False, False]
).reset_index(drop=True)

pair_df["rank_within_pfas"] = pair_df.groupby("label")["total_pair_score"].rank(method="first", ascending=False)
pair_df["overall_rank"] = pair_df["total_pair_score"].rank(method="first", ascending=False)

# ----------------------------
# SAVE OUTPUTS
# ----------------------------
pair_path = RESULTS_DIR / "pfas_material_pair_rankings.csv"
top_per_pfas_path = RESULTS_DIR / "pfas_top10_material_pairs_per_pfas.csv"
overall_top_path = RESULTS_DIR / "pfas_overall_top_material_pairs.csv"

pair_df.to_csv(pair_path, index=False)

top_per_pfas = (
    pair_df.sort_values(["label", "total_pair_score"], ascending=[True, False])
    .groupby("label", as_index=False)
    .head(10)
    .copy()
)
top_per_pfas.to_csv(top_per_pfas_path, index=False)

overall_top = pair_df.sort_values("total_pair_score", ascending=False).head(30).copy()
overall_top.to_csv(overall_top_path, index=False)

print("\nSaved:")
print(" -", pair_path)
print(" -", top_per_pfas_path)
print(" -", overall_top_path)

# ----------------------------
# DISPLAY TABLES
# ----------------------------
show_cols = [
    "overall_rank",
    "label",
    "rank_within_pfas",
    "candidate_label",
    "candidate_type",
    "dopant",
    "parent_material_id",
    "host_family",
    "capture_score",
    "destruction_score",
    "total_pair_score",
]

print("\nOverall top PFAS–material pairs:")
display(overall_top[show_cols])

print("\nTop 5 pairs for each PFAS:")
display(
    top_per_pfas.groupby("label", as_index=False).head(5)[show_cols]
)

# ----------------------------
# PLOT 1: TOP 15 OVERALL
# ----------------------------
plot_top = overall_top.head(15).copy()
plot_top["pair_label"] = plot_top["label"] + " | " + plot_top["candidate_label"]

plt.figure(figsize=(11, 7))
plt.barh(plot_top["pair_label"][::-1], plot_top["total_pair_score"][::-1])
plt.xlabel("Total pair score")
plt.ylabel("PFAS | candidate")
plt.title("Top 15 PFAS–material pair scores")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 2: BEST SCORE BY PFAS
# ----------------------------
best_by_pfas = (
    pair_df.sort_values(["label", "total_pair_score"], ascending=[True, False])
    .groupby("label", as_index=False)
    .head(1)
    .copy()
)

plt.figure(figsize=(8, 5))
plt.bar(best_by_pfas["label"], best_by_pfas["total_pair_score"])
plt.xlabel("PFAS target")
plt.ylabel("Best total pair score")
plt.title("Best candidate score for each PFAS")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 3: HOST VS DOPED
# ----------------------------
type_summary = pair_df.groupby("candidate_type")["total_pair_score"].mean().reset_index()

plt.figure(figsize=(6, 4))
plt.bar(type_summary["candidate_type"], type_summary["total_pair_score"])
plt.xlabel("Candidate type")
plt.ylabel("Mean total pair score")
plt.title("Average score: host vs doped")
plt.tight_layout()
plt.show()

# ============================================
# 6) COMPETING-ION SELECTIVITY MODEL
# ============================================

!pip -q install pandas numpy matplotlib

import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

pair_path = RESULTS_DIR / "pfas_material_pair_rankings.csv"

if not pair_path.exists():
    raise FileNotFoundError(f"Missing file: {pair_path}")

pair_df = pd.read_csv(pair_path)
print("Pair rows loaded:", len(pair_df))

# ----------------------------
# HELPERS
# ----------------------------
def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.zeros(len(series)), index=series.index, dtype=float)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smax == smin:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    return (s - smin) / (smax - smin)

def inverse_minmax_scale(series):
    return 1.0 - minmax_scale(series)

def safe_col(df, name, default=0.5):
    if name in df.columns:
        return pd.to_numeric(df[name], errors="coerce")
    return pd.Series(np.ones(len(df)) * default, index=df.index, dtype=float)

def safe_text_col(df, name, default="unknown"):
    if name in df.columns:
        return df[name].fillna(default).astype(str)
    return pd.Series([default] * len(df), index=df.index, dtype=object)

def host_family_anion_modifier(host_family):
    fam = str(host_family).lower()
    mapping = {
        "titania_family": 1.00,
        "gallium_oxide_family": 0.96,
        "zinc_oxide_family": 0.90,
        "tin_oxide_family": 0.88,
        "indium_oxide_family": 0.86,
        "alumina_family": 0.82,
        "mixed_metal_oxide": 0.92,
    }
    return mapping.get(fam, 0.80)

def host_family_cation_modifier(host_family):
    fam = str(host_family).lower()
    mapping = {
        "titania_family": 0.86,
        "gallium_oxide_family": 0.88,
        "zinc_oxide_family": 0.96,
        "tin_oxide_family": 0.91,
        "indium_oxide_family": 0.85,
        "alumina_family": 0.94,
        "mixed_metal_oxide": 0.93,
    }
    return mapping.get(fam, 0.88)

def dopant_anion_modifier(dopant):
    if pd.isna(dopant):
        return 0.92
    d = str(dopant).strip()
    mapping = {
        "Ga": 1.00,
        "Zn": 0.96,
        "Cu": 0.98,
        "In": 0.92,
        "Sn": 0.90,
        "Ti": 0.91,
        "Al": 0.88,
    }
    return mapping.get(d, 0.90)

def dopant_cation_modifier(dopant):
    if pd.isna(dopant):
        return 0.92
    d = str(dopant).strip()
    mapping = {
        "Ga": 0.90,
        "Zn": 1.00,
        "Cu": 0.97,
        "In": 0.90,
        "Sn": 0.94,
        "Ti": 0.90,
        "Al": 0.98,
    }
    return mapping.get(d, 0.92)

def ion_type_multiplier(ion_class):
    mapping = {
        "halide": 0.65,
        "monovalent_cation": 0.60,
        "oxyanion": 1.00,
        "divalent_cation": 0.92,
    }
    return mapping.get(ion_class, 0.80)

# ----------------------------
# MATERIAL-LEVEL TABLE
# ----------------------------
material_cols = [
    "candidate_label",
    "candidate_type",
    "dopant",
    "parent_material_id",
    "host_family",
    "material_capture_strength",
    "material_destruction_strength",
    "structure_fingerprint_score",
    "band_gap_score_norm",
    "stability_score_norm",
    "site_count_score_norm",
    "base_material_score_norm",
    "is_doped_flag",
    "total_pair_score",
]

present_cols = [c for c in material_cols if c in pair_df.columns]
materials = pair_df[present_cols].drop_duplicates(subset=["candidate_label"]).copy()

materials["candidate_label"] = safe_text_col(materials, "candidate_label")
materials["candidate_type"] = safe_text_col(materials, "candidate_type")
materials["host_family"] = safe_text_col(materials, "host_family")
materials["dopant"] = materials["dopant"] if "dopant" in materials.columns else pd.Series(np.nan, index=materials.index)

materials["material_capture_strength"] = safe_col(materials, "material_capture_strength", 0.5)
materials["material_destruction_strength"] = safe_col(materials, "material_destruction_strength", 0.5)
materials["structure_fingerprint_score"] = safe_col(materials, "structure_fingerprint_score", 0.5)
materials["band_gap_score_norm"] = safe_col(materials, "band_gap_score_norm", 0.5)
materials["stability_score_norm"] = safe_col(materials, "stability_score_norm", 0.5)
materials["site_count_score_norm"] = safe_col(materials, "site_count_score_norm", 0.5)
materials["base_material_score_norm"] = safe_col(materials, "base_material_score_norm", 0.5)
materials["is_doped_flag"] = safe_col(materials, "is_doped_flag", 0.0)

materials["anion_binding_tendency"] = (
    0.32 * materials["material_capture_strength"]
    + 0.18 * materials["structure_fingerprint_score"]
    + 0.14 * materials["stability_score_norm"]
    + 0.12 * materials["base_material_score_norm"]
    + 0.12 * materials["is_doped_flag"]
    + 0.12 * materials["band_gap_score_norm"]
)

materials["cation_binding_tendency"] = (
    0.24 * materials["material_capture_strength"]
    + 0.20 * materials["material_destruction_strength"]
    + 0.16 * materials["structure_fingerprint_score"]
    + 0.16 * materials["stability_score_norm"]
    + 0.12 * materials["is_doped_flag"]
    + 0.12 * materials["site_count_score_norm"]
)

# ----------------------------
# REALISTIC WATER INTERFERENTS
# ----------------------------
ion_rows = [
    {
        "ion_name": "chloride",
        "ion_symbol": "Cl-",
        "ion_charge": -1,
        "ion_class": "halide",
        "relative_abundance_weight": 0.90,
        "charge_density_factor": 0.30,
        "screening_factor": 0.40,
    },
    {
        "ion_name": "sodium",
        "ion_symbol": "Na+",
        "ion_charge": 1,
        "ion_class": "monovalent_cation",
        "relative_abundance_weight": 0.90,
        "charge_density_factor": 0.35,
        "screening_factor": 0.35,
    },
    {
        "ion_name": "sulfate",
        "ion_symbol": "SO4^2-",
        "ion_charge": -2,
        "ion_class": "oxyanion",
        "relative_abundance_weight": 0.70,
        "charge_density_factor": 0.95,
        "screening_factor": 0.95,
    },
    {
        "ion_name": "carbonate",
        "ion_symbol": "CO3^2-",
        "ion_charge": -2,
        "ion_class": "oxyanion",
        "relative_abundance_weight": 0.60,
        "charge_density_factor": 0.90,
        "screening_factor": 0.90,
    },
    {
        "ion_name": "calcium",
        "ion_symbol": "Ca2+",
        "ion_charge": 2,
        "ion_class": "divalent_cation",
        "relative_abundance_weight": 0.65,
        "charge_density_factor": 0.85,
        "screening_factor": 0.88,
    },
    {
        "ion_name": "magnesium",
        "ion_symbol": "Mg2+",
        "ion_charge": 2,
        "ion_class": "divalent_cation",
        "relative_abundance_weight": 0.65,
        "charge_density_factor": 0.92,
        "screening_factor": 0.90,
    },
]
ions = pd.DataFrame(ion_rows)

# ----------------------------
# MATERIAL × ION TABLE
# ----------------------------
materials["__join_key"] = 1
ions["__join_key"] = 1

competing_df = materials.merge(ions, on="__join_key", how="inner").drop(columns="__join_key")

competing_df["host_family_anion_modifier"] = competing_df["host_family"].apply(host_family_anion_modifier)
competing_df["host_family_cation_modifier"] = competing_df["host_family"].apply(host_family_cation_modifier)
competing_df["dopant_anion_modifier"] = competing_df["dopant"].apply(dopant_anion_modifier)
competing_df["dopant_cation_modifier"] = competing_df["dopant"].apply(dopant_cation_modifier)
competing_df["ion_type_multiplier"] = competing_df["ion_class"].apply(ion_type_multiplier)

competing_df["anion_affinity_score"] = (
    competing_df["anion_binding_tendency"]
    * competing_df["host_family_anion_modifier"]
    * competing_df["dopant_anion_modifier"]
    * competing_df["ion_type_multiplier"]
    * (0.45 + 0.35 * competing_df["charge_density_factor"] + 0.20 * competing_df["screening_factor"])
)

competing_df["cation_affinity_score"] = (
    competing_df["cation_binding_tendency"]
    * competing_df["host_family_cation_modifier"]
    * competing_df["dopant_cation_modifier"]
    * competing_df["ion_type_multiplier"]
    * (0.45 + 0.35 * competing_df["charge_density_factor"] + 0.20 * competing_df["screening_factor"])
)

competing_df["ion_affinity_score"] = np.where(
    competing_df["ion_charge"] < 0,
    competing_df["anion_affinity_score"],
    competing_df["cation_affinity_score"]
)

competing_df["weighted_competition_component"] = (
    competing_df["ion_affinity_score"]
    * competing_df["relative_abundance_weight"]
)

competing_df["is_anion"] = (competing_df["ion_charge"] < 0).astype(int)
competing_df["is_cation"] = (competing_df["ion_charge"] > 0).astype(int)

# ----------------------------
# AGGREGATE MATERIAL PENALTIES
# ----------------------------
material_penalty = competing_df.groupby("candidate_label", as_index=False).agg(
    parent_material_id=("parent_material_id", "first"),
    candidate_type=("candidate_type", "first"),
    dopant=("dopant", "first"),
    host_family=("host_family", "first"),
    total_competition_raw=("weighted_competition_component", "sum"),
    anion_competition_raw=("weighted_competition_component", lambda s: s[competing_df.loc[s.index, "is_anion"] == 1].sum()),
    cation_competition_raw=("weighted_competition_component", lambda s: s[competing_df.loc[s.index, "is_cation"] == 1].sum()),
    mean_ion_affinity=("ion_affinity_score", "mean"),
)

material_penalty["competition_penalty_norm"] = minmax_scale(material_penalty["total_competition_raw"])
material_penalty["anion_competition_penalty_norm"] = minmax_scale(material_penalty["anion_competition_raw"])
material_penalty["cation_competition_penalty_norm"] = minmax_scale(material_penalty["cation_competition_raw"])
material_penalty["selectivity_resilience_score"] = 1.0 - material_penalty["competition_penalty_norm"]

competing_df = competing_df.merge(
    material_penalty[[
        "candidate_label",
        "competition_penalty_norm",
        "anion_competition_penalty_norm",
        "cation_competition_penalty_norm",
        "selectivity_resilience_score",
    ]],
    on="candidate_label",
    how="left"
)

# ----------------------------
# SAVE COMPETING-ION TABLE
# ----------------------------
competing_ion_table_path = RESULTS_DIR / "competing_ion_table.csv"
competing_df.to_csv(competing_ion_table_path, index=False)

print("\nSaved:")
print(" -", competing_ion_table_path)

# ----------------------------
# MERGE PENALTIES BACK TO PFAS PAIRS
# ----------------------------
pair_selective = pair_df.copy()

pair_selective = pair_selective.merge(
    material_penalty[[
        "candidate_label",
        "competition_penalty_norm",
        "anion_competition_penalty_norm",
        "cation_competition_penalty_norm",
        "selectivity_resilience_score",
    ]],
    on="candidate_label",
    how="left"
)

pair_selective["competition_penalty_norm"] = pair_selective["competition_penalty_norm"].fillna(0.5)
pair_selective["anion_competition_penalty_norm"] = pair_selective["anion_competition_penalty_norm"].fillna(0.5)
pair_selective["cation_competition_penalty_norm"] = pair_selective["cation_competition_penalty_norm"].fillna(0.5)
pair_selective["selectivity_resilience_score"] = pair_selective["selectivity_resilience_score"].fillna(0.5)

# ----------------------------
# PFAS SENSITIVITY TO INTERFERENTS
# ----------------------------
if "carbon_score_norm" not in pair_selective.columns:
    if "carbon_count" in pair_selective.columns:
        pair_selective["carbon_score_norm"] = minmax_scale(pair_selective["carbon_count"])
    else:
        pair_selective["carbon_score_norm"] = 0.5

if "mw_score_norm" not in pair_selective.columns:
    if "molecular_weight" in pair_selective.columns:
        pair_selective["mw_score_norm"] = minmax_scale(pair_selective["molecular_weight"])
    else:
        pair_selective["mw_score_norm"] = 0.5

if "long_chain_flag" not in pair_selective.columns:
    if "is_long_chain" in pair_selective.columns:
        pair_selective["long_chain_flag"] = pair_selective["is_long_chain"].astype(str).str.lower().isin(["true", "1", "yes"]).astype(float)
    else:
        pair_selective["long_chain_flag"] = 0.5

pair_selective["pfas_selectivity_sensitivity"] = (
    0.45 * (1.0 - pair_selective["carbon_score_norm"])
    + 0.35 * (1.0 - pair_selective["long_chain_flag"])
    + 0.20 * (1.0 - pair_selective["mw_score_norm"])
)

# ----------------------------
# SELECTIVITY PENALTIES
# ----------------------------
pair_selective["capture_selectivity_penalty"] = np.clip(
    4.0 * (
        0.70 * pair_selective["anion_competition_penalty_norm"]
        + 0.30 * pair_selective["cation_competition_penalty_norm"]
    ) * (
        0.70 + 0.30 * pair_selective["pfas_selectivity_sensitivity"]
    ),
    0,
    5
)

pair_selective["destruction_selectivity_penalty"] = np.clip(
    2.5 * (
        0.45 * pair_selective["anion_competition_penalty_norm"]
        + 0.55 * pair_selective["cation_competition_penalty_norm"]
    ) * (
        0.80 + 0.20 * pair_selective.get("is_doped_flag", 0.0)
    ),
    0,
    3.5
)

pair_selective["capture_score_with_selectivity"] = np.clip(
    pair_selective["capture_score"] - pair_selective["capture_selectivity_penalty"],
    0,
    10
)

pair_selective["destruction_score_with_selectivity"] = np.clip(
    pair_selective["destruction_score"] - pair_selective["destruction_selectivity_penalty"],
    0,
    10
)

pair_selective["total_pair_score_with_selectivity"] = np.clip(
    0.55 * pair_selective["capture_score_with_selectivity"]
    + 0.45 * pair_selective["destruction_score_with_selectivity"],
    0,
    10
)

pair_selective["score_drop_from_selectivity"] = (
    pair_selective["total_pair_score_with_selectivity"] - pair_selective["total_pair_score"]
)

pair_selective = pair_selective.sort_values(
    by=["label", "total_pair_score_with_selectivity", "capture_score_with_selectivity", "destruction_score_with_selectivity"],
    ascending=[True, False, False, False]
).reset_index(drop=True)

pair_selective["rank_within_pfas_selective"] = (
    pair_selective.groupby("label")["total_pair_score_with_selectivity"]
    .rank(method="first", ascending=False)
)

pair_selective["overall_rank_selective"] = (
    pair_selective["total_pair_score_with_selectivity"]
    .rank(method="first", ascending=False)
)

# ----------------------------
# SAVE SELECTIVITY-ADJUSTED RANKINGS
# ----------------------------
selective_path = RESULTS_DIR / "pfas_material_pair_rankings_with_selectivity.csv"
pair_selective.to_csv(selective_path, index=False)

print(" -", selective_path)

# ----------------------------
# DISPLAY TABLES
# ----------------------------
material_show_cols = [
    "candidate_label",
    "candidate_type",
    "dopant",
    "host_family",
    "competition_penalty_norm",
    "anion_competition_penalty_norm",
    "cation_competition_penalty_norm",
    "selectivity_resilience_score",
]

print("\nMaterial competition summary:")
display(
    material_penalty.sort_values("competition_penalty_norm")[material_show_cols]
)

pair_show_cols = [
    "overall_rank_selective",
    "label",
    "rank_within_pfas_selective",
    "candidate_label",
    "candidate_type",
    "dopant",
    "capture_score",
    "capture_score_with_selectivity",
    "destruction_score",
    "destruction_score_with_selectivity",
    "total_pair_score",
    "total_pair_score_with_selectivity",
    "score_drop_from_selectivity",
]

print("\nTop selective PFAS-material pairs:")
display(
    pair_selective.sort_values("total_pair_score_with_selectivity", ascending=False).head(30)[pair_show_cols]
)

# ----------------------------
# PLOTS
# ----------------------------
top_material_penalty = material_penalty.sort_values("competition_penalty_norm", ascending=True).copy()

plt.figure(figsize=(10, 6))
plt.barh(top_material_penalty["candidate_label"], top_material_penalty["competition_penalty_norm"])
plt.xlabel("Competition penalty")
plt.ylabel("Candidate")
plt.title("Competition penalty under realistic water interferents")
plt.tight_layout()
plt.show()

top_pairs = pair_selective.sort_values("total_pair_score_with_selectivity", ascending=False).head(15).copy()
top_pairs["pair_label"] = top_pairs["label"] + " | " + top_pairs["candidate_label"]

plt.figure(figsize=(11, 7))
plt.barh(top_pairs["pair_label"][::-1], top_pairs["total_pair_score_with_selectivity"][::-1])
plt.xlabel("Total pair score with selectivity")
plt.ylabel("PFAS | candidate")
plt.title("Top PFAS-material pairs after selectivity penalties")
plt.tight_layout()
plt.show()

best_before = (
    pair_selective.sort_values(["label", "total_pair_score"], ascending=[True, False])
    .groupby("label", as_index=False)
    .head(1)
    .copy()
)

best_after = (
    pair_selective.sort_values(["label", "total_pair_score_with_selectivity"], ascending=[True, False])
    .groupby("label", as_index=False)
    .head(1)
    .copy()
)

compare_best = best_before[["label", "candidate_label", "total_pair_score"]].rename(
    columns={
        "candidate_label": "best_candidate_before",
        "total_pair_score": "best_score_before",
    }
).merge(
    best_after[["label", "candidate_label", "total_pair_score_with_selectivity"]].rename(
        columns={
            "candidate_label": "best_candidate_after",
            "total_pair_score_with_selectivity": "best_score_after",
        }
    ),
    on="label",
    how="inner"
)

print("\nBest candidate before vs after selectivity:")
display(compare_best)

# ============================================
# 7) CONCENTRATE-AND-DESTROY COMBINED REACTOR SCORE
# ============================================

!pip -q install pandas numpy matplotlib

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

selective_path = RESULTS_DIR / "pfas_material_pair_rankings_with_selectivity.csv"

if not selective_path.exists():
    raise FileNotFoundError(f"Missing file: {selective_path}")

df = pd.read_csv(selective_path)
print("Rows loaded:", len(df))

# ----------------------------
# HELPERS
# ----------------------------
def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.zeros(len(series)), index=series.index, dtype=float)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smax == smin:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    return (s - smin) / (smax - smin)

def safe_num(df, col, default=0.5):
    if col in df.columns:
        return pd.to_numeric(df[col], errors="coerce").fillna(default)
    return pd.Series(np.ones(len(df)) * default, index=df.index, dtype=float)

def safe_text(df, col, default="unknown"):
    if col in df.columns:
        return df[col].fillna(default).astype(str)
    return pd.Series([default] * len(df), index=df.index, dtype=object)

def dopant_bonus(dopant):
    if pd.isna(dopant):
        return 0.20
    d = str(dopant).strip()
    mapping = {
        "Ga": 1.00,
        "Zn": 0.95,
        "Cu": 0.90,
        "In": 0.86,
        "Sn": 0.84,
        "Ti": 0.82,
        "Al": 0.80,
    }
    return mapping.get(d, 0.75)

# ----------------------------
# CORE COLUMNS
# ----------------------------
df["label"] = safe_text(df, "label")
df["candidate_label"] = safe_text(df, "candidate_label")
df["candidate_type"] = safe_text(df, "candidate_type")
df["host_family"] = safe_text(df, "host_family")
df["dopant"] = df["dopant"] if "dopant" in df.columns else pd.Series(np.nan, index=df.index)

df["capture_score_with_selectivity"] = safe_num(df, "capture_score_with_selectivity", 0.0)
df["destruction_score_with_selectivity"] = safe_num(df, "destruction_score_with_selectivity", 0.0)

df["material_capture_strength"] = safe_num(df, "material_capture_strength", 0.5)
df["material_destruction_strength"] = safe_num(df, "material_destruction_strength", 0.5)
df["selectivity_resilience_score"] = safe_num(df, "selectivity_resilience_score", 0.5)
df["structure_fingerprint_score"] = safe_num(df, "structure_fingerprint_score", 0.5)
df["band_gap_score_norm"] = safe_num(df, "band_gap_score_norm", 0.5)
df["stability_score_norm"] = safe_num(df, "stability_score_norm", 0.5)
df["base_material_score_norm"] = safe_num(df, "base_material_score_norm", 0.5)
df["is_doped_flag"] = safe_num(df, "is_doped_flag", 0.0)
df["competition_penalty_norm"] = safe_num(df, "competition_penalty_norm", 0.5)

if "dopant_bonus_norm" in df.columns:
    df["dopant_bonus_norm"] = safe_num(df, "dopant_bonus_norm", 0.5)
else:
    df["dopant_bonus_norm"] = df["dopant"].apply(dopant_bonus)

# ----------------------------
# NET SCORE
# ----------------------------
df["net_score_0to1"] = (
    0.52 * (df["capture_score_with_selectivity"] / 10.0)
    + 0.18 * df["selectivity_resilience_score"]
    + 0.12 * df["material_capture_strength"]
    + 0.10 * df["stability_score_norm"]
    + 0.08 * df["base_material_score_norm"]
)

df["net_score"] = np.clip(10 * df["net_score_0to1"], 0, 10)

# ----------------------------
# BLADE SCORE
# ----------------------------
df["blade_score_0to1"] = (
    0.44 * (df["destruction_score_with_selectivity"] / 10.0)
    + 0.18 * df["material_destruction_strength"]
    + 0.14 * df["dopant_bonus_norm"]
    + 0.10 * df["band_gap_score_norm"]
    + 0.08 * df["structure_fingerprint_score"]
    + 0.06 * df["is_doped_flag"]
)

df["blade_score"] = np.clip(10 * df["blade_score_0to1"], 0, 10)

# ----------------------------
# BALANCE AND REACTOR SCORE
# ----------------------------
df["net_blade_gap"] = (df["net_score"] - df["blade_score"]).abs()
df["balance_score"] = np.clip(10 * (1 - df["net_blade_gap"] / 10.0), 0, 10)

df["operation_ares_reactor_score"] = np.clip(
    0.45 * df["net_score"]
    + 0.45 * df["blade_score"]
    + 0.10 * df["balance_score"],
    0,
    10
)

# ----------------------------
# REACTOR PROFILE LABELS
# ----------------------------
conditions = [
    (df["net_score"] >= 7.0) & (df["blade_score"] >= 7.0),
    (df["net_score"] - df["blade_score"] >= 1.5),
    (df["blade_score"] - df["net_score"] >= 1.5),
]
choices = [
    "balanced_strong",
    "net_dominant",
    "blade_dominant",
]
df["reactor_profile"] = np.select(conditions, choices, default="balanced_moderate")

# ----------------------------
# RANKING
# ----------------------------
df = df.sort_values(
    by=["label", "operation_ares_reactor_score", "net_score", "blade_score"],
    ascending=[True, False, False, False]
).reset_index(drop=True)

df["rank_within_pfas_reactor"] = (
    df.groupby("label")["operation_ares_reactor_score"]
    .rank(method="first", ascending=False)
)

df["overall_rank_reactor"] = (
    df["operation_ares_reactor_score"]
    .rank(method="first", ascending=False)
)

# ----------------------------
# SAVE OUTPUT
# ----------------------------
final_path = RESULTS_DIR / "operation_ares_final_rankings.csv"
df.to_csv(final_path, index=False)

print("\nSaved:")
print(" -", final_path)

# ----------------------------
# DISPLAY TABLES
# ----------------------------
show_cols = [
    "overall_rank_reactor",
    "label",
    "rank_within_pfas_reactor",
    "candidate_label",
    "candidate_type",
    "dopant",
    "reactor_profile",
    "net_score",
    "blade_score",
    "balance_score",
    "operation_ares_reactor_score",
]

print("\nTop reactor rankings:")
display(df.sort_values("operation_ares_reactor_score", ascending=False).head(30)[show_cols])

best_per_pfas = (
    df.sort_values(["label", "operation_ares_reactor_score"], ascending=[True, False])
    .groupby("label", as_index=False)
    .head(5)
    .copy()
)

print("\nTop 5 reactor candidates per PFAS:")
display(best_per_pfas[show_cols])

# ----------------------------
# PLOTS
# ----------------------------
top15 = df.sort_values("operation_ares_reactor_score", ascending=False).head(15).copy()
top15["pair_label"] = top15["label"] + " | " + top15["candidate_label"]

plt.figure(figsize=(11, 7))
plt.barh(top15["pair_label"][::-1], top15["operation_ares_reactor_score"][::-1])
plt.xlabel("Operation ARES reactor score")
plt.ylabel("PFAS | candidate")
plt.title("Top 15 concentrate-and-destroy reactor candidates")
plt.tight_layout()
plt.show()

plot_df = df.sort_values("operation_ares_reactor_score", ascending=False).head(40).copy()

plt.figure(figsize=(8, 6))
for profile in ["balanced_strong", "net_dominant", "blade_dominant", "balanced_moderate"]:
    sub = plot_df[plot_df["reactor_profile"] == profile]
    if len(sub) > 0:
        plt.scatter(sub["net_score"], sub["blade_score"], label=profile, alpha=0.8)

for _, r in plot_df.iterrows():
    plt.text(r["net_score"], r["blade_score"], r["candidate_label"], fontsize=8)

plt.xlabel("Net score")
plt.ylabel("Blade score")
plt.title("Net vs Blade comparison")
plt.legend()
plt.tight_layout()
plt.show()

profile_counts = (
    df.sort_values("operation_ares_reactor_score", ascending=False)
    .head(30)["reactor_profile"]
    .value_counts()
    .sort_values()
)

plt.figure(figsize=(7, 4))
plt.barh(profile_counts.index, profile_counts.values)
plt.xlabel("Count in top 30")
plt.ylabel("Reactor profile")
plt.title("Top 30 reactor profile mix")
plt.tight_layout()
plt.show()

# ============================================
# 7) DOPANT COMPARISON NOTEBOOK
# ============================================

!pip -q install pandas numpy matplotlib

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

selective_path = RESULTS_DIR / "pfas_material_pair_rankings_with_selectivity.csv"
pair_path = RESULTS_DIR / "pfas_material_pair_rankings.csv"

if not selective_path.exists():
    raise FileNotFoundError(f"Missing file: {selective_path}")

df = pd.read_csv(selective_path)

if pair_path.exists():
    raw_df = pd.read_csv(pair_path)
else:
    raw_df = None

print("Rows loaded:", len(df))

# ----------------------------
# HELPERS
# ----------------------------
def safe_text_col(frame, col, default="unknown"):
    if col in frame.columns:
        return frame[col].fillna(default).astype(str)
    return pd.Series([default] * len(frame), index=frame.index, dtype=object)

def safe_num_col(frame, col, default=np.nan):
    if col in frame.columns:
        return pd.to_numeric(frame[col], errors="coerce")
    return pd.Series([default] * len(frame), index=frame.index, dtype=float)

def best_score_col(frame):
    for c in [
        "total_pair_score_with_selectivity",
        "total_pair_score",
    ]:
        if c in frame.columns:
            return c
    raise ValueError("No usable total score column found.")

score_col = best_score_col(df)
capture_col = "capture_score_with_selectivity" if "capture_score_with_selectivity" in df.columns else "capture_score"
destruction_col = "destruction_score_with_selectivity" if "destruction_score_with_selectivity" in df.columns else "destruction_score"

df["label"] = safe_text_col(df, "label")
df["candidate_label"] = safe_text_col(df, "candidate_label")
df["candidate_type"] = safe_text_col(df, "candidate_type")
df["host_family"] = safe_text_col(df, "host_family")
df["dopant"] = df["dopant"] if "dopant" in df.columns else pd.Series([np.nan] * len(df), index=df.index)

if "parent_material_id" not in df.columns:
    raise ValueError("parent_material_id column is required for dopant comparison.")

df["parent_material_id"] = safe_text_col(df, "parent_material_id")

# ----------------------------
# HOST BASELINE TABLE
# ----------------------------
host_df = df[df["candidate_type"].str.lower() == "host"].copy()
doped_df = df[df["candidate_type"].str.lower() == "doped"].copy()

if host_df.empty:
    raise ValueError("No host rows found in the ranking table.")
if doped_df.empty:
    raise ValueError("No doped rows found in the ranking table.")

host_base = (
    host_df.sort_values(["label", "parent_material_id", score_col], ascending=[True, True, False])
    .drop_duplicates(subset=["label", "parent_material_id"])
    [[
        "label",
        "parent_material_id",
        "candidate_label",
        score_col,
        capture_col,
        destruction_col,
        "host_family",
    ]]
    .rename(columns={
        "candidate_label": "host_candidate_label",
        score_col: "host_total_score",
        capture_col: "host_capture_score",
        destruction_col: "host_destruction_score",
        "host_family": "host_family_base",
    })
    .copy()
)

# ----------------------------
# DOPED TABLE WITH HOST COMPARISON
# ----------------------------
doped_compare = doped_df.merge(
    host_base,
    on=["label", "parent_material_id"],
    how="left"
)

# restore one clean host_family column
if "host_family" not in doped_compare.columns:
    if "host_family_base" in doped_compare.columns:
        doped_compare["host_family"] = doped_compare["host_family_base"]
    else:
        doped_compare["host_family"] = "unknown"

doped_compare["host_family"] = doped_compare["host_family"].fillna(
    doped_compare.get("host_family_base", pd.Series(index=doped_compare.index, dtype=object))
).fillna("unknown")

doped_compare["score_lift_vs_host"] = doped_compare[score_col] - doped_compare["host_total_score"]
doped_compare["capture_lift_vs_host"] = doped_compare[capture_col] - doped_compare["host_capture_score"]
doped_compare["destruction_lift_vs_host"] = doped_compare[destruction_col] - doped_compare["host_destruction_score"]

# ----------------------------
# SUMMARY BY HOST + DOPANT
# ----------------------------
host_dopant_summary = (
    doped_compare.groupby(
        ["parent_material_id", "host_candidate_label", "host_family", "dopant"],
        as_index=False
    )
    .agg(
        mean_total_score=(score_col, "mean"),
        mean_capture_score=(capture_col, "mean"),
        mean_destruction_score=(destruction_col, "mean"),
        mean_score_lift_vs_host=("score_lift_vs_host", "mean"),
        mean_capture_lift_vs_host=("capture_lift_vs_host", "mean"),
        mean_destruction_lift_vs_host=("destruction_lift_vs_host", "mean"),
        best_total_score=(score_col, "max"),
        best_score_lift_vs_host=("score_lift_vs_host", "max"),
        n_pfas=("label", "nunique"),
    )
    .sort_values(["parent_material_id", "mean_total_score"], ascending=[True, False])
    .reset_index(drop=True)
)

# ----------------------------
# BEST DOPANT PER MATERIAL
# ----------------------------
best_dopant_per_material = (
    host_dopant_summary.sort_values(
        ["parent_material_id", "mean_score_lift_vs_host", "mean_total_score", "best_total_score"],
        ascending=[True, False, False, False]
    )
    .drop_duplicates(subset=["parent_material_id"])
    .reset_index(drop=True)
)

# ----------------------------
# BEST HOST-DOPANT COMBINATION PER PFAS
# ----------------------------
best_host_dopant_per_pfas = (
    doped_compare.sort_values(["label", score_col], ascending=[True, False])
    .drop_duplicates(subset=["label"])
    [[
        "label",
        "candidate_label",
        "parent_material_id",
        "host_candidate_label",
        "dopant",
        "host_family",
        score_col,
        capture_col,
        destruction_col,
        "score_lift_vs_host",
        "capture_lift_vs_host",
        "destruction_lift_vs_host",
    ]]
    .rename(columns={
        score_col: "best_total_score",
        capture_col: "best_capture_score",
        destruction_col: "best_destruction_score",
    })
    .reset_index(drop=True)
)

# ----------------------------
# HOST VS DOPED PERFORMANCE
# ----------------------------
host_vs_doped = (
    df.groupby("candidate_type", as_index=False)
    .agg(
        mean_total_score=(score_col, "mean"),
        median_total_score=(score_col, "median"),
        mean_capture_score=(capture_col, "mean"),
        mean_destruction_score=(destruction_col, "mean"),
        n_rows=("candidate_label", "size"),
        n_unique_candidates=("candidate_label", "nunique"),
    )
    .sort_values("mean_total_score", ascending=False)
    .reset_index(drop=True)
)

# ----------------------------
# OPTIONAL: PFAS-SPECIFIC BEST DOPANT FOR EACH HOST
# ----------------------------
best_dopant_by_host_and_pfas = (
    doped_compare.sort_values(
        ["label", "parent_material_id", "score_lift_vs_host", score_col],
        ascending=[True, True, False, False]
    )
    .drop_duplicates(subset=["label", "parent_material_id"])
    [[
        "label",
        "parent_material_id",
        "host_candidate_label",
        "dopant",
        "candidate_label",
        score_col,
        "score_lift_vs_host",
    ]]
    .rename(columns={
        score_col: "best_total_score",
    })
    .reset_index(drop=True)
)

# ----------------------------
# SAVE OUTPUTS
# ----------------------------
host_dopant_summary_path = RESULTS_DIR / "dopant_comparison_summary.csv"
best_dopant_per_material_path = RESULTS_DIR / "best_dopant_per_material.csv"
best_host_dopant_per_pfas_path = RESULTS_DIR / "best_host_dopant_per_pfas.csv"
host_vs_doped_path = RESULTS_DIR / "host_vs_doped_performance.csv"
best_dopant_by_host_and_pfas_path = RESULTS_DIR / "best_dopant_by_host_and_pfas.csv"

host_dopant_summary.to_csv(host_dopant_summary_path, index=False)
best_dopant_per_material.to_csv(best_dopant_per_material_path, index=False)
best_host_dopant_per_pfas.to_csv(best_host_dopant_per_pfas_path, index=False)
host_vs_doped.to_csv(host_vs_doped_path, index=False)
best_dopant_by_host_and_pfas.to_csv(best_dopant_by_host_and_pfas_path, index=False)

print("\nSaved:")
print(" -", host_dopant_summary_path)
print(" -", best_dopant_per_material_path)
print(" -", best_host_dopant_per_pfas_path)
print(" -", host_vs_doped_path)
print(" -", best_dopant_by_host_and_pfas_path)

# ----------------------------
# DISPLAY TABLES
# ----------------------------
print("\nBest dopant per material:")
display(best_dopant_per_material)

print("\nBest host-dopant combination per PFAS:")
display(best_host_dopant_per_pfas)

print("\nHost vs doped performance:")
display(host_vs_doped)

# ----------------------------
# PLOT 1: BEST DOPANT BY HOST
# ----------------------------
plot1 = best_dopant_per_material.copy()
plot1["host_label"] = plot1["host_candidate_label"] + " | " + plot1["dopant"].astype(str)

plt.figure(figsize=(10, 6))
plt.barh(plot1["host_label"][::-1], plot1["mean_total_score"][::-1])
plt.xlabel("Mean total score")
plt.ylabel("Best dopant by host")
plt.title("Best dopant by host material")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 2: SCORE LIFT FROM DOPING
# ----------------------------
plot2 = best_dopant_per_material.copy().sort_values("mean_score_lift_vs_host", ascending=True)

plt.figure(figsize=(10, 6))
plt.barh(plot2["host_candidate_label"], plot2["mean_score_lift_vs_host"])
plt.xlabel("Mean score lift vs host")
plt.ylabel("Host material")
plt.title("Score lift from doping")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 3: HOST VS DOPED PERFORMANCE
# ----------------------------
plot3 = host_vs_doped.copy()

plt.figure(figsize=(6, 4))
plt.bar(plot3["candidate_type"], plot3["mean_total_score"])
plt.xlabel("Candidate type")
plt.ylabel("Mean total score")
plt.title("Host vs doped performance")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 4: BEST HOST-DOPANT COMBINATION PER PFAS
# ----------------------------
plot4 = best_host_dopant_per_pfas.copy()
plot4["pair_label"] = plot4["label"] + " | " + plot4["host_candidate_label"] + " + " + plot4["dopant"].astype(str)
plot4 = plot4.sort_values("best_total_score", ascending=True)

plt.figure(figsize=(11, 6))
plt.barh(plot4["pair_label"], plot4["best_total_score"])
plt.xlabel("Best total score")
plt.ylabel("PFAS | host + dopant")
plt.title("Best host-dopant combination for each PFAS")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 5: DOPANT EFFECT DISTRIBUTION
# ----------------------------
plot5 = (
    host_dopant_summary.groupby("dopant", as_index=False)
    .agg(
        mean_lift=("mean_score_lift_vs_host", "mean"),
        mean_score=("mean_total_score", "mean"),
        n_hosts=("parent_material_id", "nunique"),
    )
    .sort_values("mean_lift", ascending=False)
)

plt.figure(figsize=(7, 5))
plt.bar(plot5["dopant"].astype(str), plot5["mean_lift"])
plt.xlabel("Dopant")
plt.ylabel("Average score lift vs host")
plt.title("Average dopant effect across hosts")
plt.tight_layout()
plt.show()

# ----------------------------
# OPTIONAL: RAW-SCORE COMPARISON
# ----------------------------
if raw_df is not None:
    raw_df["label"] = safe_text_col(raw_df, "label")
    raw_df["candidate_label"] = safe_text_col(raw_df, "candidate_label")
    raw_df["candidate_type"] = safe_text_col(raw_df, "candidate_type")
    raw_df["parent_material_id"] = safe_text_col(raw_df, "parent_material_id")
    raw_df["dopant"] = raw_df["dopant"] if "dopant" in raw_df.columns else pd.Series([np.nan] * len(raw_df), index=raw_df.index)
    raw_score_col = "total_pair_score"

    raw_host = raw_df[raw_df["candidate_type"].str.lower() == "host"].copy()
    raw_doped = raw_df[raw_df["candidate_type"].str.lower() == "doped"].copy()

    if not raw_host.empty and not raw_doped.empty:
        raw_host_base = (
            raw_host.sort_values(["label", "parent_material_id", raw_score_col], ascending=[True, True, False])
            .drop_duplicates(subset=["label", "parent_material_id"])
            [["label", "parent_material_id", raw_score_col]]
            .rename(columns={raw_score_col: "raw_host_total_score"})
        )

        raw_comp = raw_doped.merge(raw_host_base, on=["label", "parent_material_id"], how="left")
        raw_comp["raw_score_lift_vs_host"] = raw_comp[raw_score_col] - raw_comp["raw_host_total_score"]

        raw_summary = (
            raw_comp.groupby(["parent_material_id", "dopant"], as_index=False)
            .agg(
                mean_raw_total_score=(raw_score_col, "mean"),
                mean_raw_score_lift_vs_host=("raw_score_lift_vs_host", "mean"),
            )
        )

        raw_summary_path = RESULTS_DIR / "dopant_comparison_raw_score_summary.csv"
        raw_summary.to_csv(raw_summary_path, index=False)
        print(" -", raw_summary_path)

# ============================================
# 9) SENSITIVITY ANALYSIS NOTEBOOK
# ============================================

!pip -q install pandas numpy matplotlib

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

input_path = RESULTS_DIR / "pfas_material_pair_rankings_with_selectivity.csv"

if not input_path.exists():
    raise FileNotFoundError(f"Missing file: {input_path}")

df = pd.read_csv(input_path)
print("Rows loaded:", len(df))

# ----------------------------
# HELPERS
# ----------------------------
def safe_text_col(frame, col, default="unknown"):
    if col in frame.columns:
        return frame[col].fillna(default).astype(str)
    return pd.Series([default] * len(frame), index=frame.index, dtype=object)

def safe_num_col(frame, col, default=np.nan):
    if col in frame.columns:
        return pd.to_numeric(frame[col], errors="coerce")
    return pd.Series([default] * len(frame), index=frame.index, dtype=float)

def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.zeros(len(series)), index=series.index, dtype=float)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smax == smin:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    return (s - smin) / (smax - smin)

# ----------------------------
# CORE COLUMNS
# ----------------------------
df["label"] = safe_text_col(df, "label")
df["candidate_label"] = safe_text_col(df, "candidate_label")
df["candidate_type"] = safe_text_col(df, "candidate_type")
df["host_family"] = safe_text_col(df, "host_family")
df["dopant"] = safe_text_col(df, "dopant", default="none")
df["parent_material_id"] = safe_text_col(df, "parent_material_id", default="no_parent")

df["pair_id"] = df["label"] + " | " + df["candidate_label"]
df["pair_id_full"] = (
    df["label"]
    + " | "
    + df["candidate_label"]
    + " | "
    + df["parent_material_id"]
    + " | "
    + df["dopant"]
)

capture_col = "capture_score_with_selectivity" if "capture_score_with_selectivity" in df.columns else "capture_score"
destruction_col = "destruction_score_with_selectivity" if "destruction_score_with_selectivity" in df.columns else "destruction_score"

df["capture_component"] = safe_num_col(df, capture_col, default=5.0) / 10.0
df["destruction_component"] = safe_num_col(df, destruction_col, default=5.0) / 10.0
df["stability_component"] = safe_num_col(df, "stability_score_norm", default=0.5)
df["band_gap_component"] = safe_num_col(df, "band_gap_score_norm", default=0.5)
df["selectivity_component"] = safe_num_col(df, "selectivity_resilience_score", default=0.5)
df["competition_component"] = safe_num_col(df, "competition_penalty_norm", default=0.5)

# ----------------------------
# SCENARIOS
# ----------------------------
scenario_weights = {
    "baseline": {
        "capture": 0.55,
        "destruction": 0.45,
        "stability": 0.10,
        "band_gap": 0.08,
        "selectivity": 0.12,
        "competition": 0.10,
    },
    "more_stability": {
        "capture": 0.42,
        "destruction": 0.33,
        "stability": 0.32,
        "band_gap": 0.06,
        "selectivity": 0.12,
        "competition": 0.10,
    },
    "more_destruction": {
        "capture": 0.28,
        "destruction": 0.68,
        "stability": 0.08,
        "band_gap": 0.05,
        "selectivity": 0.10,
        "competition": 0.08,
    },
    "more_interference_penalty": {
        "capture": 0.52,
        "destruction": 0.40,
        "stability": 0.10,
        "band_gap": 0.07,
        "selectivity": 0.12,
        "competition": 0.22,
    },
    "less_band_gap_weight": {
        "capture": 0.56,
        "destruction": 0.46,
        "stability": 0.12,
        "band_gap": 0.02,
        "selectivity": 0.14,
        "competition": 0.10,
    },
}

# ----------------------------
# BUILD LONG RESULTS TABLE
# ----------------------------
long_rows = []

for scenario_name, w in scenario_weights.items():
    pos_weight_sum = (
        w["capture"]
        + w["destruction"]
        + w["stability"]
        + w["band_gap"]
        + w["selectivity"]
    )

    scenario_df = df.copy()

    scenario_df["scenario_positive_score"] = (
        w["capture"] * scenario_df["capture_component"]
        + w["destruction"] * scenario_df["destruction_component"]
        + w["stability"] * scenario_df["stability_component"]
        + w["band_gap"] * scenario_df["band_gap_component"]
        + w["selectivity"] * scenario_df["selectivity_component"]
    ) / pos_weight_sum

    scenario_df["scenario_score_raw"] = (
        scenario_df["scenario_positive_score"]
        - w["competition"] * scenario_df["competition_component"]
    )

    scenario_df["scenario_score"] = np.clip(10.0 * scenario_df["scenario_score_raw"], 0, 10)

    scenario_df = scenario_df.sort_values(
        by=["label", "scenario_score"],
        ascending=[True, False]
    ).reset_index(drop=True)

    scenario_df["rank_within_pfas"] = (
        scenario_df.groupby("label")["scenario_score"]
        .rank(method="first", ascending=False)
    )

    scenario_df["overall_rank"] = scenario_df["scenario_score"].rank(method="first", ascending=False)

    scenario_df["scenario"] = scenario_name

    long_rows.append(
        scenario_df[[
            "scenario",
            "pair_id",
            "pair_id_full",
            "label",
            "candidate_label",
            "candidate_type",
            "host_family",
            "dopant",
            "parent_material_id",
            "scenario_score",
            "rank_within_pfas",
            "overall_rank",
            "capture_component",
            "destruction_component",
            "stability_component",
            "band_gap_component",
            "selectivity_component",
            "competition_component",
        ]]
    )

long_df = pd.concat(long_rows, ignore_index=True)

# ----------------------------
# COLLAPSE DUPLICATES BEFORE PIVOT
# ----------------------------
long_df_unique = (
    long_df.groupby(["pair_id_full", "scenario"], as_index=False)
    .agg(
        label=("label", "first"),
        candidate_label=("candidate_label", "first"),
        candidate_type=("candidate_type", "first"),
        host_family=("host_family", "first"),
        dopant=("dopant", "first"),
        parent_material_id=("parent_material_id", "first"),
        scenario_score=("scenario_score", "max"),
        rank_within_pfas=("rank_within_pfas", "min"),
        overall_rank=("overall_rank", "min"),
        capture_component=("capture_component", "mean"),
        destruction_component=("destruction_component", "mean"),
        stability_component=("stability_component", "mean"),
        band_gap_component=("band_gap_component", "mean"),
        selectivity_component=("selectivity_component", "mean"),
        competition_component=("competition_component", "mean"),
    )
)

# ----------------------------
# WIDE RESULTS TABLE
# ----------------------------
score_wide = long_df_unique.pivot_table(
    index="pair_id_full",
    columns="scenario",
    values="scenario_score",
    aggfunc="max"
)

overall_rank_wide = long_df_unique.pivot_table(
    index="pair_id_full",
    columns="scenario",
    values="overall_rank",
    aggfunc="min"
)

pfas_rank_wide = long_df_unique.pivot_table(
    index="pair_id_full",
    columns="scenario",
    values="rank_within_pfas",
    aggfunc="min"
)

meta = (
    long_df_unique[[
        "pair_id_full",
        "label",
        "candidate_label",
        "candidate_type",
        "host_family",
        "dopant",
        "parent_material_id",
    ]]
    .drop_duplicates(subset=["pair_id_full"])
    .set_index("pair_id_full")
)

results_wide = meta.copy()

for scenario_name in scenario_weights.keys():
    results_wide[f"{scenario_name}_score"] = score_wide.get(scenario_name)
    results_wide[f"{scenario_name}_overall_rank"] = overall_rank_wide.get(scenario_name)
    results_wide[f"{scenario_name}_rank_within_pfas"] = pfas_rank_wide.get(scenario_name)

results_wide["mean_overall_rank"] = overall_rank_wide.mean(axis=1)
results_wide["std_overall_rank"] = overall_rank_wide.std(axis=1)
results_wide["best_overall_rank"] = overall_rank_wide.min(axis=1)
results_wide["worst_overall_rank"] = overall_rank_wide.max(axis=1)
results_wide["rank_range"] = results_wide["worst_overall_rank"] - results_wide["best_overall_rank"]
results_wide["top10_count"] = (overall_rank_wide <= 10).sum(axis=1)
results_wide["top10_fraction"] = results_wide["top10_count"] / len(scenario_weights)
results_wide["top3_within_pfas_count"] = (pfas_rank_wide <= 3).sum(axis=1)
results_wide["top3_within_pfas_fraction"] = results_wide["top3_within_pfas_count"] / len(scenario_weights)

results_wide["rank_stability_score"] = (
    1.0
    - minmax_scale(results_wide["std_overall_rank"].fillna(results_wide["std_overall_rank"].median()))
)

results_wide = results_wide.sort_values(
    by=["baseline_overall_rank", "std_overall_rank", "top10_fraction"],
    ascending=[True, True, False]
).reset_index()

# ----------------------------
# SCENARIO SUMMARY
# ----------------------------
baseline_ranks = overall_rank_wide["baseline"]

scenario_summary_rows = []
for scenario_name in scenario_weights.keys():
    scenario_ranks = overall_rank_wide[scenario_name]
    spearman_corr = baseline_ranks.corr(scenario_ranks, method="spearman")

    baseline_top10 = set(overall_rank_wide.index[overall_rank_wide["baseline"] <= 10])
    scenario_top10 = set(overall_rank_wide.index[overall_rank_wide[scenario_name] <= 10])

    baseline_top20 = set(overall_rank_wide.index[overall_rank_wide["baseline"] <= 20])
    scenario_top20 = set(overall_rank_wide.index[overall_rank_wide[scenario_name] <= 20])

    scenario_summary_rows.append({
        "scenario": scenario_name,
        "spearman_vs_baseline": spearman_corr,
        "top10_overlap_with_baseline": len(baseline_top10.intersection(scenario_top10)),
        "top20_overlap_with_baseline": len(baseline_top20.intersection(scenario_top20)),
        "mean_score": score_wide[scenario_name].mean(),
        "std_score": score_wide[scenario_name].std(),
    })

scenario_summary = pd.DataFrame(scenario_summary_rows).sort_values(
    by=["scenario"]
).reset_index(drop=True)

# ----------------------------
# CANDIDATE ROBUSTNESS SUMMARY
# ----------------------------
candidate_summary = (
    long_df_unique.groupby(["scenario", "candidate_label"], as_index=False)
    .agg(
        mean_pair_score=("scenario_score", "mean"),
        best_pair_score=("scenario_score", "max"),
        mean_overall_rank=("overall_rank", "mean"),
        best_overall_rank=("overall_rank", "min"),
        n_pairs=("pair_id_full", "nunique"),
    )
)

candidate_robustness = (
    candidate_summary.groupby("candidate_label", as_index=False)
    .agg(
        mean_of_mean_pair_score=("mean_pair_score", "mean"),
        best_of_best_pair_score=("best_pair_score", "max"),
        mean_of_mean_rank=("mean_overall_rank", "mean"),
        best_rank_seen=("best_overall_rank", "min"),
        std_of_mean_rank=("mean_overall_rank", "std"),
    )
    .sort_values(["mean_of_mean_rank", "std_of_mean_rank"], ascending=[True, True])
    .reset_index(drop=True)
)

# ----------------------------
# SAVE OUTPUTS
# ----------------------------
results_path = RESULTS_DIR / "sensitivity_analysis_results.csv"
long_path = RESULTS_DIR / "sensitivity_analysis_long.csv"
summary_path = RESULTS_DIR / "sensitivity_analysis_scenario_summary.csv"
candidate_path = RESULTS_DIR / "sensitivity_analysis_candidate_robustness.csv"

results_wide.to_csv(results_path, index=False)
long_df_unique.to_csv(long_path, index=False)
scenario_summary.to_csv(summary_path, index=False)
candidate_robustness.to_csv(candidate_path, index=False)

print("\nSaved:")
print(" -", results_path)
print(" -", long_path)
print(" -", summary_path)
print(" -", candidate_path)

# ----------------------------
# DISPLAY TABLES
# ----------------------------
print("\nScenario summary:")
display(scenario_summary)

print("\nMost stable pair rankings:")
display(
    results_wide.sort_values(
        ["baseline_overall_rank", "std_overall_rank", "top10_fraction"],
        ascending=[True, True, False]
    ).head(20)
)

print("\nMost robust candidates across scenarios:")
display(candidate_robustness.head(20))

# ----------------------------
# PLOT 1: SPEARMAN RANK STABILITY
# ----------------------------
plot1 = scenario_summary.copy().sort_values("spearman_vs_baseline", ascending=True)

plt.figure(figsize=(8, 5))
plt.barh(plot1["scenario"], plot1["spearman_vs_baseline"])
plt.xlabel("Spearman correlation vs baseline")
plt.ylabel("Scenario")
plt.title("Rank stability by sensitivity scenario")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 2: TOP-10 OVERLAP WITH BASELINE
# ----------------------------
plot2 = scenario_summary.copy().sort_values("top10_overlap_with_baseline", ascending=True)

plt.figure(figsize=(8, 5))
plt.barh(plot2["scenario"], plot2["top10_overlap_with_baseline"])
plt.xlabel("Top-10 overlap count with baseline")
plt.ylabel("Scenario")
plt.title("Do the same top candidates stay near the top?")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 3: HEATMAP OF BASELINE TOP PAIRS ACROSS SCENARIOS
# ----------------------------
top_n_heatmap = 15
top_pairs = results_wide.sort_values("baseline_overall_rank").head(top_n_heatmap).copy()

heatmap_cols = [f"{s}_overall_rank" for s in scenario_weights.keys()]
heatmap_data = top_pairs[heatmap_cols].values

plt.figure(figsize=(11, 7))
im = plt.imshow(heatmap_data, aspect="auto")
plt.colorbar(im, label="Overall rank")
plt.xticks(
    ticks=np.arange(len(heatmap_cols)),
    labels=[c.replace("_overall_rank", "") for c in heatmap_cols],
    rotation=45,
    ha="right"
)
plt.yticks(
    ticks=np.arange(len(top_pairs)),
    labels=top_pairs["pair_id_full"]
)
plt.title("Rank heatmap for baseline top pairs across scenarios")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 4: TOP-10 FREQUENCY FOR BASELINE TOP PAIRS
# ----------------------------
plot4 = top_pairs.copy().sort_values("top10_fraction", ascending=True)

plt.figure(figsize=(10, 6))
plt.barh(plot4["pair_id_full"], plot4["top10_fraction"])
plt.xlabel("Fraction of scenarios in top 10")
plt.ylabel("PFAS | candidate")
plt.title("How often baseline top pairs stay in the top 10")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 5: CANDIDATE ROBUSTNESS
# ----------------------------
plot5 = candidate_robustness.head(15).copy().sort_values("mean_of_mean_rank", ascending=True)

plt.figure(figsize=(10, 6))
plt.barh(plot5["candidate_label"], plot5["mean_of_mean_rank"])
plt.xlabel("Mean scenario rank")
plt.ylabel("Candidate")
plt.title("Most robust candidates across sensitivity scenarios")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 6: RANK RANGE VS BASELINE RANK
# ----------------------------
plot6 = results_wide.sort_values("baseline_overall_rank").head(30).copy()

plt.figure(figsize=(8, 6))
plt.scatter(plot6["baseline_overall_rank"], plot6["rank_range"])
for _, row in plot6.iterrows():
    plt.text(row["baseline_overall_rank"], row["rank_range"], row["candidate_label"], fontsize=8)
plt.xlabel("Baseline overall rank")
plt.ylabel("Rank range across scenarios")
plt.title("Ranking robustness of top baseline pairs")
plt.tight_layout()
plt.show()

# ============================================
# 10) BASELINE ML MODEL NOTEBOOK
# ============================================
!pip -q install pandas numpy matplotlib scikit-learn joblib

import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import joblib

from sklearn.model_selection import train_test_split
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import Pipeline
from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score,
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier, GradientBoostingRegressor
from sklearn.linear_model import LogisticRegression

# Optional XGBoost
XGB_AVAILABLE = True
try:
    from xgboost import XGBRegressor
except Exception:
    XGB_AVAILABLE = False

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

final_path = RESULTS_DIR / "operation_ares_final_rankings.csv"
selective_path = RESULTS_DIR / "pfas_material_pair_rankings_with_selectivity.csv"

if final_path.exists():
    input_path = final_path
elif selective_path.exists():
    input_path = selective_path
else:
    raise FileNotFoundError(
        "Missing file: results/operation_ares_final_rankings.csv "
        "or results/pfas_material_pair_rankings_with_selectivity.csv"
    )

df = pd.read_csv(input_path)
print("Rows loaded:", len(df))
print("Using input file:", input_path)

# ----------------------------
# HELPERS
# ----------------------------
def safe_text_col(frame, col, default="unknown"):
    if col in frame.columns:
        return frame[col].fillna(default).astype(str)
    return pd.Series([default] * len(frame), index=frame.index, dtype=object)

def safe_num_col(frame, col, default=np.nan):
    if col in frame.columns:
        return pd.to_numeric(frame[col], errors="coerce")
    return pd.Series([default] * len(frame), index=frame.index, dtype=float)

def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.zeros(len(series)), index=series.index, dtype=float)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smax == smin:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    return (s - smin) / (smax - smin)

def choose_score_col(frame):
    for c in [
        "operation_ares_reactor_score",
        "total_pair_score_with_selectivity",
        "total_pair_score",
    ]:
        if c in frame.columns:
            return c
    raise ValueError("No usable score column found.")

def feature_importance_df(model, feature_names):
    if hasattr(model, "feature_importances_"):
        imp = model.feature_importances_
        return pd.DataFrame({
            "feature": feature_names,
            "importance": imp
        }).sort_values("importance", ascending=False).reset_index(drop=True)
    if hasattr(model, "coef_"):
        coef = np.ravel(model.coef_)
        return pd.DataFrame({
            "feature": feature_names,
            "importance": np.abs(coef),
            "signed_coefficient": coef
        }).sort_values("importance", ascending=False).reset_index(drop=True)
    return pd.DataFrame({"feature": feature_names, "importance": np.nan})

def top_k_overlap(actual_scores, predicted_scores, k=10):
    k = min(k, len(actual_scores))
    actual_top = set(pd.Series(actual_scores).sort_values(ascending=False).head(k).index)
    pred_top = set(pd.Series(predicted_scores).sort_values(ascending=False).head(k).index)
    return len(actual_top.intersection(pred_top))

# ----------------------------
# CORE COLUMNS
# ----------------------------
score_col = choose_score_col(df)

df["label"] = safe_text_col(df, "label")
df["candidate_label"] = safe_text_col(df, "candidate_label")
df["candidate_type"] = safe_text_col(df, "candidate_type")
df["host_family"] = safe_text_col(df, "host_family")
df["dopant"] = safe_text_col(df, "dopant", default="none")
df["parent_material_id"] = safe_text_col(df, "parent_material_id", default="no_parent")

print("Target score column:", score_col)

# ----------------------------
# BUILD TOP-CANDIDATE LABEL
# ----------------------------
# Prefer "top candidate within each PFAS"
df = df.copy()
df["rank_within_group_for_ml"] = (
    df.groupby("label")[score_col]
    .rank(method="first", ascending=False)
)
df["is_top_candidate"] = (df["rank_within_group_for_ml"] == 1).astype(int)

# ----------------------------
# SELECT FEATURES
# ----------------------------
candidate_feature_cols = [
    "candidate_type",
    "host_family",
    "dopant",
    "material_capture_strength",
    "material_destruction_strength",
    "structure_fingerprint_score",
    "band_gap_score_norm",
    "stability_score_norm",
    "base_material_score_norm",
    "site_count_score_norm",
    "dopant_bonus_norm",
    "competition_penalty_norm",
    "selectivity_resilience_score",
    "capture_score",
    "destruction_score",
    "capture_score_with_selectivity",
    "destruction_score_with_selectivity",
    "net_score",
    "blade_score",
    "balance_score",
    "capture_fit_bonus",
    "destruction_fit_bonus",
    "pfas_capture_challenge",
    "pfas_destruction_challenge",
    "pfas_selectivity_sensitivity",
    "fluorine_count",
    "carbon_count",
    "molecular_weight",
    "long_chain_flag",
    "pfas_class_bonus_norm",
    "carbon_score_norm",
    "mw_score_norm",
    "is_doped_flag",
]

feature_cols = [c for c in candidate_feature_cols if c in df.columns]

if len(feature_cols) == 0:
    raise ValueError("No usable feature columns found for ML.")

print("Feature count:", len(feature_cols))

X = df[feature_cols].copy()
y_reg = pd.to_numeric(df[score_col], errors="coerce")
y_clf = df["is_top_candidate"].astype(int)

# Drop missing target rows
keep_mask = y_reg.notna()
X = X.loc[keep_mask].reset_index(drop=True)
y_reg = y_reg.loc[keep_mask].reset_index(drop=True)
y_clf = y_clf.loc[keep_mask].reset_index(drop=True)
df_model = df.loc[keep_mask].reset_index(drop=True)

# ----------------------------
# NUMERIC / CATEGORICAL SPLIT
# ----------------------------
numeric_cols = [c for c in feature_cols if pd.api.types.is_numeric_dtype(X[c])]
categorical_cols = [c for c in feature_cols if c not in numeric_cols]

numeric_transformer = Pipeline(steps=[
    ("imputer", SimpleImputer(strategy="median")),
    ("scaler", StandardScaler()),
])

categorical_transformer = Pipeline(steps=[
    ("imputer", SimpleImputer(strategy="most_frequent")),
    ("onehot", __import__("sklearn").preprocessing.OneHotEncoder(handle_unknown="ignore")),
])

preprocessor = ColumnTransformer(
    transformers=[
        ("num", numeric_transformer, numeric_cols),
        ("cat", categorical_transformer, categorical_cols),
    ]
)

# ----------------------------
# TRAIN / TEST SPLIT
# ----------------------------
X_train_reg, X_test_reg, y_train_reg, y_test_reg, idx_train_reg, idx_test_reg = train_test_split(
    X, y_reg, df_model.index,
    test_size=0.25,
    random_state=42
)

X_train_clf, X_test_clf, y_train_clf, y_test_clf, idx_train_clf, idx_test_clf = train_test_split(
    X, y_clf, df_model.index,
    test_size=0.25,
    random_state=42,
    stratify=y_clf
)

# ----------------------------
# REGRESSION MODELS
# ----------------------------
regression_models = {
    "random_forest_regressor": RandomForestRegressor(
        n_estimators=300,
        max_depth=6,
        min_samples_leaf=2,
        random_state=42,
        n_jobs=-1
    ),
    "gradient_boosting_regressor": GradientBoostingRegressor(
        n_estimators=250,
        learning_rate=0.05,
        max_depth=3,
        random_state=42
    ),
}

if XGB_AVAILABLE:
    regression_models["xgboost_regressor"] = XGBRegressor(
        n_estimators=250,
        learning_rate=0.05,
        max_depth=4,
        subsample=0.9,
        colsample_bytree=0.9,
        random_state=42,
        objective="reg:squarederror"
    )

regression_results = []
regression_fitted = {}

for model_name, model in regression_models.items():
    pipe = Pipeline(steps=[
        ("preprocessor", preprocessor),
        ("model", model),
    ])
    pipe.fit(X_train_reg, y_train_reg)
    pred = pipe.predict(X_test_reg)

    regression_results.append({
        "task": "regression",
        "model": model_name,
        "target": score_col,
        "mae": mean_absolute_error(y_test_reg, pred),
        "rmse": mean_squared_error(y_test_reg, pred) ** 0.5,
        "r2": r2_score(y_test_reg, pred),
        "top10_overlap_vs_handbuilt": top_k_overlap(
            y_test_reg.reset_index(drop=True),
            pd.Series(pred),
            k=min(10, len(pred))
        ),
    })
    regression_fitted[model_name] = pipe

regression_summary = pd.DataFrame(regression_results).sort_values(
    ["r2", "top10_overlap_vs_handbuilt"],
    ascending=[False, False]
).reset_index(drop=True)

best_reg_model_name = regression_summary.iloc[0]["model"]
best_reg_pipe = regression_fitted[best_reg_model_name]

print("\nRegression summary:")
display(regression_summary)

# ----------------------------
# CLASSIFICATION MODELS
# ----------------------------
classification_models = {
    "logistic_regression": LogisticRegression(
        max_iter=5000,
        class_weight="balanced",
        random_state=42
    ),
    "random_forest_classifier": RandomForestClassifier(
        n_estimators=300,
        max_depth=6,
        min_samples_leaf=2,
        class_weight="balanced_subsample",
        random_state=42,
        n_jobs=-1
    ),
}

classification_results = []
classification_fitted = {}

for model_name, model in classification_models.items():
    pipe = Pipeline(steps=[
        ("preprocessor", preprocessor),
        ("model", model),
    ])
    pipe.fit(X_train_clf, y_train_clf)
    pred = pipe.predict(X_test_clf)

    if hasattr(pipe.named_steps["model"], "predict_proba"):
        prob = pipe.predict_proba(X_test_clf)[:, 1]
    else:
        prob = pred.astype(float)

    classification_results.append({
        "task": "classification",
        "model": model_name,
        "target": "is_top_candidate",
        "accuracy": accuracy_score(y_test_clf, pred),
        "balanced_accuracy": balanced_accuracy_score(y_test_clf, pred),
        "f1": f1_score(y_test_clf, pred),
        "precision": precision_score(y_test_clf, pred, zero_division=0),
        "recall": recall_score(y_test_clf, pred, zero_division=0),
        "auroc": roc_auc_score(y_test_clf, prob) if len(np.unique(y_test_clf)) > 1 else np.nan,
    })
    classification_fitted[model_name] = pipe

classification_summary = pd.DataFrame(classification_results).sort_values(
    ["auroc", "f1", "balanced_accuracy"],
    ascending=[False, False, False]
).reset_index(drop=True)

best_clf_model_name = classification_summary.iloc[0]["model"]
best_clf_pipe = classification_fitted[best_clf_model_name]

print("\nClassification summary:")
display(classification_summary)

# ----------------------------
# REFIT BEST MODELS ON FULL DATA
# ----------------------------
best_reg_pipe.fit(X, y_reg)
best_clf_pipe.fit(X, y_clf)

# ----------------------------
# PREDICTIONS ON FULL TABLE
# ----------------------------
prediction_df = df_model.copy()

prediction_df["ml_predicted_score"] = best_reg_pipe.predict(X)

if hasattr(best_clf_pipe.named_steps["model"], "predict_proba"):
    prediction_df["ml_top_candidate_probability"] = best_clf_pipe.predict_proba(X)[:, 1]
else:
    prediction_df["ml_top_candidate_probability"] = best_clf_pipe.predict(X).astype(float)

prediction_df["ml_top_candidate_pred"] = (
    prediction_df["ml_top_candidate_probability"] >= 0.50
).astype(int)

prediction_df["handbuilt_rank_within_pfas"] = (
    prediction_df.groupby("label")[score_col]
    .rank(method="first", ascending=False)
)

prediction_df["ml_rank_within_pfas_by_score"] = (
    prediction_df.groupby("label")["ml_predicted_score"]
    .rank(method="first", ascending=False)
)

prediction_df["score_error"] = prediction_df["ml_predicted_score"] - prediction_df[score_col]
prediction_df["abs_score_error"] = prediction_df["score_error"].abs()

# ----------------------------
# HAND-BUILT VS ML COMPARISON
# ----------------------------
comparison_rows = []

for label_value, sub in prediction_df.groupby("label"):
    hand_top = sub.sort_values(score_col, ascending=False).iloc[0]["candidate_label"]
    ml_top = sub.sort_values("ml_predicted_score", ascending=False).iloc[0]["candidate_label"]

    comparison_rows.append({
        "label": label_value,
        "handbuilt_top_candidate": hand_top,
        "ml_top_candidate": ml_top,
        "match": int(hand_top == ml_top),
    })

comparison_df = pd.DataFrame(comparison_rows)

ml_vs_handbuilt_summary = pd.DataFrame([{
    "input_file": str(input_path),
    "score_column_used": score_col,
    "best_regression_model": best_reg_model_name,
    "best_classification_model": best_clf_model_name,
    "regression_r2_full": r2_score(prediction_df[score_col], prediction_df["ml_predicted_score"]),
    "regression_mae_full": mean_absolute_error(prediction_df[score_col], prediction_df["ml_predicted_score"]),
    "classification_accuracy_full": accuracy_score(prediction_df["is_top_candidate"], prediction_df["ml_top_candidate_pred"]),
    "classification_balanced_accuracy_full": balanced_accuracy_score(prediction_df["is_top_candidate"], prediction_df["ml_top_candidate_pred"]),
    "per_pfas_top_match_rate": comparison_df["match"].mean(),
}])

# ----------------------------
# FEATURE IMPORTANCE
# ----------------------------
feature_names = best_reg_pipe.named_steps["preprocessor"].get_feature_names_out()

reg_model = best_reg_pipe.named_steps["model"]
clf_model = best_clf_pipe.named_steps["model"]

reg_importance = feature_importance_df(reg_model, feature_names)
clf_importance = feature_importance_df(clf_model, feature_names)

# ----------------------------
# SAVE OUTPUTS
# ----------------------------
model_summary_path = RESULTS_DIR / "step10_trained_model_summary.csv"
prediction_table_path = RESULTS_DIR / "step10_prediction_table.csv"
ml_vs_handbuilt_path = RESULTS_DIR / "step10_ml_vs_handbuilt_summary.csv"
per_pfas_compare_path = RESULTS_DIR / "step10_per_pfas_top_candidate_comparison.csv"
reg_importance_path = RESULTS_DIR / "step10_feature_importance_regression.csv"
clf_importance_path = RESULTS_DIR / "step10_feature_importance_classification.csv"
reg_model_path = RESULTS_DIR / "step10_best_regression_model.joblib"
clf_model_path = RESULTS_DIR / "step10_best_classification_model.joblib"

model_summary = pd.concat(
    [
        regression_summary.assign(section="regression"),
        classification_summary.assign(section="classification"),
    ],
    ignore_index=True
)

model_summary.to_csv(model_summary_path, index=False)
prediction_df.to_csv(prediction_table_path, index=False)
ml_vs_handbuilt_summary.to_csv(ml_vs_handbuilt_path, index=False)
comparison_df.to_csv(per_pfas_compare_path, index=False)
reg_importance.to_csv(reg_importance_path, index=False)
clf_importance.to_csv(clf_importance_path, index=False)

joblib.dump(best_reg_pipe, reg_model_path)
joblib.dump(best_clf_pipe, clf_model_path)

print("\nSaved:")
print(" -", model_summary_path)
print(" -", prediction_table_path)
print(" -", ml_vs_handbuilt_path)
print(" -", per_pfas_compare_path)
print(" -", reg_importance_path)
print(" -", clf_importance_path)
print(" -", reg_model_path)
print(" -", clf_model_path)

# ----------------------------
# DISPLAY TABLES
# ----------------------------
print("\nML vs hand-built summary:")
display(ml_vs_handbuilt_summary)

print("\nPer-PFAS top-candidate comparison:")
display(comparison_df)

print("\nTop regression feature importance:")
display(reg_importance.head(20))

print("\nTop classification feature importance:")
display(clf_importance.head(20))

show_cols = [
    "label",
    "candidate_label",
    score_col,
    "ml_predicted_score",
    "is_top_candidate",
    "ml_top_candidate_probability",
    "ml_top_candidate_pred",
    "handbuilt_rank_within_pfas",
    "ml_rank_within_pfas_by_score",
    "abs_score_error",
]
show_cols = [c for c in show_cols if c in prediction_df.columns]

print("\nPrediction table preview:")
display(
    prediction_df.sort_values(["label", "ml_predicted_score"], ascending=[True, False])[show_cols].head(30)
)

# ----------------------------
# PLOT 1: REGRESSION FEATURE IMPORTANCE
# ----------------------------
plot_reg = reg_importance.head(15).copy().sort_values("importance", ascending=True)

plt.figure(figsize=(10, 6))
plt.barh(plot_reg["feature"], plot_reg["importance"])
plt.xlabel("Importance")
plt.ylabel("Feature")
plt.title(f"Regression feature importance ({best_reg_model_name})")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 2: CLASSIFICATION FEATURE IMPORTANCE
# ----------------------------
plot_clf = clf_importance.head(15).copy().sort_values("importance", ascending=True)

plt.figure(figsize=(10, 6))
plt.barh(plot_clf["feature"], plot_clf["importance"])
plt.xlabel("Importance")
plt.ylabel("Feature")
plt.title(f"Classification feature importance ({best_clf_model_name})")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 3: HAND-BUILT VS ML SCORE
# ----------------------------
plt.figure(figsize=(7, 6))
plt.scatter(prediction_df[score_col], prediction_df["ml_predicted_score"], alpha=0.8)
plt.xlabel(f"Hand-built score ({score_col})")
plt.ylabel("ML predicted score")
plt.title("ML predicted score vs hand-built score")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 4: PER-PFAS TOP-CANDIDATE MATCH
# ----------------------------
plot_match = comparison_df.copy()
plot_match["match_label"] = plot_match["match"].map({1: "match", 0: "different"})
match_counts = plot_match["match_label"].value_counts()

plt.figure(figsize=(6, 4))
plt.bar(match_counts.index, match_counts.values)
plt.xlabel("ML vs hand-built top candidate")
plt.ylabel("Count of PFAS groups")
plt.title("How often the ML top candidate matches the hand-built top candidate")
plt.tight_layout()
plt.show()

# ============================================
# 11) CANDIDATE DOWN-SELECTION NOTEBOOK
# ============================================
# Goal:
# Pick the final top 3-5 candidates for presentation using:
#   - total score
#   - selectivity
#   - robustness
#   - dopant effect
#
# Main output:
#   results/final_top_candidates.csv
#
# Optional supporting outputs:
#   results/candidate_downselection_full_summary.csv
#   results/candidate_downselection_component_scores.csv

!pip -q install pandas numpy matplotlib

import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ----------------------------
# PATHS + SETTINGS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

N_FINAL = 5                    # choose 3, 4, or 5
N_FINAL = max(3, min(5, N_FINAL))

ENFORCE_FAMILY_DIVERSITY = True
MAX_PER_HOST_FAMILY = 2

# Weights for the final down-selection score
W_TOTAL = 0.40
W_SELECTIVITY = 0.25
W_ROBUSTNESS = 0.20
W_DOPANT = 0.15

# Candidate source files from earlier steps
PAIR_TABLE_CANDIDATES = [
    RESULTS_DIR / "operation_ares_final_rankings.csv",
    RESULTS_DIR / "pfas_material_pair_rankings_with_selectivity.csv",
]

DOPANT_SUMMARY_CANDIDATES = [
    RESULTS_DIR / "dopant_comparison_summary.csv",
]

ROBUSTNESS_CANDIDATES = [
    RESULTS_DIR / "sensitivity_analysis_candidate_robustness.csv",
    RESULTS_DIR / "sensitivity_analysis_results.csv",
]

# ----------------------------
# HELPERS
# ----------------------------
def choose_existing_path(paths):
    for p in paths:
        if p.exists():
            return p
    return None

def safe_text_col(frame, col, default="unknown"):
    if col in frame.columns:
        return frame[col].fillna(default).astype(str)
    return pd.Series([default] * len(frame), index=frame.index, dtype=object)

def safe_num_col(frame, col, default=np.nan):
    if col in frame.columns:
        return pd.to_numeric(frame[col], errors="coerce")
    return pd.Series([default] * len(frame), index=frame.index, dtype=float)

def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smin == smax:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    return (s - smin) / (smax - smin)

def inverse_minmax_scale(series):
    return 1.0 - minmax_scale(series)

def first_existing_col(frame, candidates):
    for c in candidates:
        if c in frame.columns:
            return c
    return None

def build_candidate_label(frame):
    if "candidate_label" in frame.columns:
        return safe_text_col(frame, "candidate_label")

    material_id = safe_text_col(frame, "material_id", default="")
    formula = safe_text_col(frame, "formula", default="")
    dopant = safe_text_col(frame, "dopant", default="none")

    label = formula.copy()
    label = np.where(
        (material_id != "") & (formula != ""),
        formula + " (" + material_id + ")",
        np.where(material_id != "", material_id, formula)
    )
    label = pd.Series(label, index=frame.index).astype(str)

    doped_mask = dopant.str.lower().isin(["none", "nan", "undoped", "host", ""])
    label = np.where(doped_mask, label, label + " | doped:" + dopant)
    return pd.Series(label, index=frame.index).astype(str)

def build_host_family(frame):
    if "host_family" in frame.columns:
        return safe_text_col(frame, "host_family")
    if "formula" in frame.columns:
        formula = safe_text_col(frame, "formula")
        fam = []
        for f in formula:
            f_low = str(f).lower()
            if "tio" in f_low:
                fam.append("titania_family")
            elif "ga" in f_low and "o" in f_low:
                fam.append("gallium_oxide_family")
            elif "zn" in f_low and "o" in f_low:
                fam.append("zinc_oxide_family")
            elif "sn" in f_low and "o" in f_low:
                fam.append("tin_oxide_family")
            elif "in" in f_low and "o" in f_low:
                fam.append("indium_oxide_family")
            elif "al" in f_low and "o" in f_low:
                fam.append("alumina_family")
            else:
                fam.append("unknown")
        return pd.Series(fam, index=frame.index, dtype=object)
    return pd.Series(["unknown"] * len(frame), index=frame.index, dtype=object)

def pick_top_with_diversity(frame, score_col, family_col, n_final=5, max_per_family=2):
    selected_rows = []
    family_counts = {}

    ordered = frame.sort_values(score_col, ascending=False).reset_index(drop=True)

    for _, row in ordered.iterrows():
        fam = row[family_col]
        if family_counts.get(fam, 0) >= max_per_family:
            continue
        selected_rows.append(row)
        family_counts[fam] = family_counts.get(fam, 0) + 1
        if len(selected_rows) >= n_final:
            break

    # fallback if diversity rule leaves too few
    if len(selected_rows) < n_final:
        already = set(pd.DataFrame(selected_rows)["candidate_label"]) if selected_rows else set()
        for _, row in ordered.iterrows():
            if row["candidate_label"] in already:
                continue
            selected_rows.append(row)
            if len(selected_rows) >= n_final:
                break

    return pd.DataFrame(selected_rows).reset_index(drop=True)

def make_reason(row):
    parts = []
    if row["total_score_component"] >= 0.75:
        parts.append("strong total reactor score")
    if row["selectivity_component"] >= 0.75:
        parts.append("good real-water selectivity")
    if row["robustness_component"] >= 0.75:
        parts.append("stable across sensitivity scenarios")
    if row["dopant_effect_component"] >= 0.75:
        parts.append("clear benefit from doping")
    if not parts:
        parts.append("balanced performance across the scoring dimensions")
    return "; ".join(parts)

# ----------------------------
# LOAD MAIN PAIR TABLE
# ----------------------------
pair_path = choose_existing_path(PAIR_TABLE_CANDIDATES)
if pair_path is None:
    raise FileNotFoundError(
        "Missing pair table. Expected one of:\n"
        " - results/operation_ares_final_rankings.csv\n"
        " - results/pfas_material_pair_rankings_with_selectivity.csv"
    )

pair_df = pd.read_csv(pair_path)
print("Loaded pair table:", pair_path)
print("Rows:", len(pair_df))

pair_df = pair_df.copy()
pair_df["candidate_label"] = build_candidate_label(pair_df)
pair_df["host_family"] = build_host_family(pair_df)
pair_df["dopant"] = safe_text_col(pair_df, "dopant", default="none")
pair_df["candidate_type"] = safe_text_col(pair_df, "candidate_type", default="candidate")
pair_df["material_id"] = safe_text_col(pair_df, "material_id", default="")
pair_df["parent_material_id"] = safe_text_col(pair_df, "parent_material_id", default="")
pair_df["formula"] = safe_text_col(pair_df, "formula", default="")
pair_df["label"] = safe_text_col(pair_df, "label", default="unknown_pfas")
pair_df["pair_id_full"] = safe_text_col(pair_df, "pair_id_full", default="")

# ----------------------------
# DETECT SCORE COLUMNS
# ----------------------------
total_score_col = first_existing_col(pair_df, [
    "operation_ares_reactor_score",
    "final_reactor_score",
    "total_pair_score_with_selectivity",
    "total_pair_score",
    "overall_score",
    "pair_score",
])

if total_score_col is None:
    raise ValueError("Could not find a usable total score column in the pair table.")

selectivity_col = first_existing_col(pair_df, [
    "selectivity_resilience_score",
    "capture_score_with_selectivity",
    "net_score",
    "competition_adjusted_capture_score",
    "competition_penalty_norm",
])

overall_rank_col = first_existing_col(pair_df, [
    "overall_rank",
    "baseline_overall_rank",
    "rank",
])

print("Total score column:", total_score_col)
print("Selectivity column:", selectivity_col)
print("Rank column:", overall_rank_col)

pair_df["total_score_used"] = safe_num_col(pair_df, total_score_col)

# Selectivity: if only penalty exists, convert so higher = better
if selectivity_col is None:
    pair_df["selectivity_used"] = pair_df["total_score_used"]
elif selectivity_col == "competition_penalty_norm":
    pair_df["selectivity_used"] = 1.0 - safe_num_col(pair_df, selectivity_col).fillna(0)
else:
    pair_df["selectivity_used"] = safe_num_col(pair_df, selectivity_col)

if overall_rank_col is None:
    pair_df["overall_rank_used"] = (
        pair_df["total_score_used"].rank(method="average", ascending=False)
    )
else:
    pair_df["overall_rank_used"] = safe_num_col(pair_df, overall_rank_col)

# ----------------------------
# BUILD PAIR-LEVEL SUMMARY INTO CANDIDATE-LEVEL TABLE
# ----------------------------
candidate_summary = (
    pair_df.groupby(
        ["candidate_label", "candidate_type", "host_family", "dopant", "material_id", "parent_material_id", "formula"],
        dropna=False,
        as_index=False
    )
    .agg(
        mean_total_score=("total_score_used", "mean"),
        best_total_score=("total_score_used", "max"),
        mean_selectivity=("selectivity_used", "mean"),
        best_selectivity=("selectivity_used", "max"),
        mean_overall_rank=("overall_rank_used", "mean"),
        best_overall_rank=("overall_rank_used", "min"),
        n_pairs=("candidate_label", "size"),
        n_unique_pfas=("label", "nunique"),
    )
)

# How often candidate is the best / top-3 within PFAS
pair_df["rank_within_pfas"] = (
    pair_df.groupby("label")["total_score_used"]
    .rank(method="first", ascending=False)
)

pfas_rank_summary = (
    pair_df.groupby("candidate_label", as_index=False)
    .agg(
        n_top1_within_pfas=("rank_within_pfas", lambda s: int((s == 1).sum())),
        n_top3_within_pfas=("rank_within_pfas", lambda s: int((s <= 3).sum())),
        frac_top1_within_pfas=("rank_within_pfas", lambda s: float((s == 1).mean())),
        frac_top3_within_pfas=("rank_within_pfas", lambda s: float((s <= 3).mean())),
    )
)

candidate_summary = candidate_summary.merge(
    pfas_rank_summary,
    on="candidate_label",
    how="left"
)

# ----------------------------
# LOAD / BUILD ROBUSTNESS SUMMARY
# ----------------------------
robust_path = choose_existing_path(ROBUSTNESS_CANDIDATES)
robust_summary = None

if robust_path is not None:
    robust_df = pd.read_csv(robust_path)
    print("Loaded robustness file:", robust_path)

    robust_df = robust_df.copy()
    robust_df["candidate_label"] = build_candidate_label(robust_df)

    if "mean_of_mean_rank" in robust_df.columns:
        # already candidate-level robustness from Step 9
        robust_summary = robust_df[[
            c for c in robust_df.columns
            if c in [
                "candidate_label",
                "mean_of_mean_pair_score",
                "best_of_best_pair_score",
                "mean_of_mean_rank",
                "best_rank_seen",
                "std_of_mean_rank",
            ]
        ]].copy()

    elif {"scenario", "candidate_label"}.issubset(set(robust_df.columns)):
        # long or semi-long format
        rank_col = first_existing_col(robust_df, ["overall_rank", "baseline_overall_rank", "rank"])
        score_col = first_existing_col(robust_df, ["scenario_score", "total_score_used", total_score_col])

        if rank_col is not None:
            robust_df["rank_used"] = safe_num_col(robust_df, rank_col)
        else:
            robust_df["rank_used"] = np.nan

        if score_col is not None:
            robust_df["score_used"] = safe_num_col(robust_df, score_col)
        else:
            robust_df["score_used"] = np.nan

        robust_summary = (
            robust_df.groupby("candidate_label", as_index=False)
            .agg(
                mean_of_mean_pair_score=("score_used", "mean"),
                best_of_best_pair_score=("score_used", "max"),
                mean_of_mean_rank=("rank_used", "mean"),
                best_rank_seen=("rank_used", "min"),
                std_of_mean_rank=("rank_used", "std"),
            )
        )

if robust_summary is None:
    print("No robustness file found or usable. Building fallback robustness from pair-table spread.")
    robust_summary = (
        pair_df.groupby("candidate_label", as_index=False)
        .agg(
            mean_of_mean_pair_score=("total_score_used", "mean"),
            best_of_best_pair_score=("total_score_used", "max"),
            mean_of_mean_rank=("overall_rank_used", "mean"),
            best_rank_seen=("overall_rank_used", "min"),
            std_of_mean_rank=("overall_rank_used", "std"),
        )
    )

candidate_summary = candidate_summary.merge(
    robust_summary,
    on="candidate_label",
    how="left"
)

# ----------------------------
# LOAD / BUILD DOPANT EFFECT SUMMARY
# ----------------------------
dopant_path = choose_existing_path(DOPANT_SUMMARY_CANDIDATES)
dopant_summary = None

if dopant_path is not None:
    dopant_df = pd.read_csv(dopant_path)
    print("Loaded dopant summary:", dopant_path)

    dopant_df = dopant_df.copy()
    dopant_df["candidate_label"] = build_candidate_label(dopant_df)

    score_lift_col = first_existing_col(dopant_df, [
        "score_lift_from_doping",
        "score_lift",
        "mean_score_lift",
        "best_score_lift",
        "doped_minus_host_score",
        "performance_gain",
        "score_gain",
    ])

    if score_lift_col is not None:
        dopant_summary = (
            dopant_df.groupby("candidate_label", as_index=False)
            .agg(
                dopant_effect_raw=(score_lift_col, "mean")
            )
        )

if dopant_summary is None:
    print("No direct dopant-lift column found. Building dopant effect from pair table.")

    # Try to derive from doped vs undoped candidates that share a parent material
    work = pair_df.copy()

    # Mark likely doped rows
    doped_mask = ~work["dopant"].str.lower().isin(["none", "nan", "undoped", "host", ""])
    work["is_doped"] = doped_mask.astype(int)

    # host_key: prefer parent_material_id if present, else material_id
    work["host_key"] = np.where(
        work["parent_material_id"].str.strip() != "",
        work["parent_material_id"],
        work["material_id"]
    )

    mean_by_candidate = (
        work.groupby(["candidate_label", "host_key", "is_doped"], as_index=False)
        .agg(candidate_mean_score=("total_score_used", "mean"))
    )

    host_baseline = (
        mean_by_candidate[mean_by_candidate["is_doped"] == 0]
        .groupby("host_key", as_index=False)
        .agg(host_mean_score=("candidate_mean_score", "mean"))
    )

    dopant_gain = mean_by_candidate.merge(host_baseline, on="host_key", how="left")
    dopant_gain["dopant_effect_raw"] = dopant_gain["candidate_mean_score"] - dopant_gain["host_mean_score"]

    dopant_summary = (
        dopant_gain.groupby("candidate_label", as_index=False)
        .agg(
            dopant_effect_raw=("dopant_effect_raw", "mean")
        )
    )

candidate_summary = candidate_summary.merge(
    dopant_summary,
    on="candidate_label",
    how="left"
)

# Neutral fallback for undoped / missing dopant effect
candidate_summary["dopant_effect_raw"] = candidate_summary["dopant_effect_raw"].fillna(0)

# ----------------------------
# COMPONENT SCORES
# ----------------------------
candidate_summary["total_score_component"] = (
    0.6 * minmax_scale(candidate_summary["mean_total_score"]) +
    0.4 * minmax_scale(candidate_summary["best_total_score"])
)

candidate_summary["selectivity_component"] = (
    0.6 * minmax_scale(candidate_summary["mean_selectivity"]) +
    0.4 * minmax_scale(candidate_summary["best_selectivity"])
)

candidate_summary["robustness_component"] = (
    0.40 * inverse_minmax_scale(candidate_summary["mean_of_mean_rank"]) +
    0.35 * inverse_minmax_scale(candidate_summary["std_of_mean_rank"].fillna(candidate_summary["std_of_mean_rank"].median())) +
    0.25 * minmax_scale(candidate_summary["frac_top3_within_pfas"].fillna(0))
)

candidate_summary["dopant_effect_component"] = minmax_scale(candidate_summary["dopant_effect_raw"])

candidate_summary["final_downselection_score"] = (
    W_TOTAL * candidate_summary["total_score_component"] +
    W_SELECTIVITY * candidate_summary["selectivity_component"] +
    W_ROBUSTNESS * candidate_summary["robustness_component"] +
    W_DOPANT * candidate_summary["dopant_effect_component"]
)

candidate_summary = candidate_summary.sort_values(
    ["final_downselection_score", "best_total_score", "mean_selectivity"],
    ascending=[False, False, False]
).reset_index(drop=True)

# ----------------------------
# SELECT FINAL TOP CANDIDATES
# ----------------------------
if ENFORCE_FAMILY_DIVERSITY:
    final_top = pick_top_with_diversity(
        frame=candidate_summary,
        score_col="final_downselection_score",
        family_col="host_family",
        n_final=N_FINAL,
        max_per_family=MAX_PER_HOST_FAMILY,
    )
else:
    final_top = candidate_summary.head(N_FINAL).copy()

final_top = final_top.reset_index(drop=True)
final_top["final_rank"] = np.arange(1, len(final_top) + 1)
final_top["selection_reason"] = final_top.apply(make_reason, axis=1)

# ----------------------------
# CLEAN PRESENTATION TABLE
# ----------------------------
presentation_cols = [
    "final_rank",
    "candidate_label",
    "candidate_type",
    "host_family",
    "dopant",
    "formula",
    "material_id",
    "n_unique_pfas",
    "best_total_score",
    "mean_total_score",
    "best_selectivity",
    "mean_selectivity",
    "mean_of_mean_rank",
    "std_of_mean_rank",
    "dopant_effect_raw",
    "final_downselection_score",
    "selection_reason",
]

presentation_cols = [c for c in presentation_cols if c in final_top.columns]
final_presentation = final_top[presentation_cols].copy()

round_cols = [
    "best_total_score",
    "mean_total_score",
    "best_selectivity",
    "mean_selectivity",
    "mean_of_mean_rank",
    "std_of_mean_rank",
    "dopant_effect_raw",
    "final_downselection_score",
]
for c in round_cols:
    if c in final_presentation.columns:
        final_presentation[c] = pd.to_numeric(final_presentation[c], errors="coerce").round(3)

# ----------------------------
# SAVE OUTPUTS
# ----------------------------
full_summary_path = RESULTS_DIR / "candidate_downselection_full_summary.csv"
component_path = RESULTS_DIR / "candidate_downselection_component_scores.csv"
final_path = RESULTS_DIR / "final_top_candidates.csv"

candidate_summary.to_csv(full_summary_path, index=False)

component_table = candidate_summary[[
    c for c in [
        "candidate_label",
        "candidate_type",
        "host_family",
        "dopant",
        "mean_total_score",
        "best_total_score",
        "mean_selectivity",
        "best_selectivity",
        "mean_of_mean_rank",
        "std_of_mean_rank",
        "dopant_effect_raw",
        "total_score_component",
        "selectivity_component",
        "robustness_component",
        "dopant_effect_component",
        "final_downselection_score",
    ] if c in candidate_summary.columns
]].copy()

component_table.to_csv(component_path, index=False)
final_presentation.to_csv(final_path, index=False)

print("\nSaved:")
print(" -", full_summary_path)
print(" -", component_path)
print(" -", final_path)

# ----------------------------
# DISPLAY TABLES
# ----------------------------
print("\nTop candidates before final diversity filter:")
display(candidate_summary.head(15))

print("\nFinal presentation table:")
display(final_presentation)

# ----------------------------
# PLOT 1: FINAL DOWN-SELECTION SCORE
# ----------------------------
plot1 = final_presentation.copy().sort_values("final_downselection_score", ascending=True)

plt.figure(figsize=(10, 6))
plt.barh(plot1["candidate_label"], plot1["final_downselection_score"])
plt.xlabel("Final down-selection score")
plt.ylabel("Candidate")
plt.title("Final top candidates")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 2: COMPONENT BREAKDOWN
# ----------------------------
plot2 = final_top.copy().sort_values("final_downselection_score", ascending=True)
ypos = np.arange(len(plot2))

plt.figure(figsize=(11, 6))
plt.barh(ypos - 0.30, plot2["total_score_component"], height=0.18, label="total score")
plt.barh(ypos - 0.10, plot2["selectivity_component"], height=0.18, label="selectivity")
plt.barh(ypos + 0.10, plot2["robustness_component"], height=0.18, label="robustness")
plt.barh(ypos + 0.30, plot2["dopant_effect_component"], height=0.18, label="dopant effect")
plt.yticks(ypos, plot2["candidate_label"])
plt.xlabel("Normalized component score")
plt.ylabel("Candidate")
plt.title("Why these candidates were selected")
plt.legend()
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 3: TOTAL SCORE VS SELECTIVITY
# ----------------------------
plot3 = candidate_summary.copy()

plt.figure(figsize=(8, 6))
plt.scatter(plot3["mean_total_score"], plot3["mean_selectivity"], alpha=0.75)
for _, row in final_top.iterrows():
    plt.text(
        row["mean_total_score"],
        row["mean_selectivity"],
        row["candidate_label"],
        fontsize=8
    )
plt.xlabel("Mean total score")
plt.ylabel("Mean selectivity score")
plt.title("Total score vs selectivity")
plt.tight_layout()
plt.show()

# ----------------------------
# SIMPLE TEXT SUMMARY
# ----------------------------
print("\nFinal selected candidates:")
print(final_presentation.to_string(index=False))

# ============================================
# 12) SURFACE SLAB GENERATION NOTEBOOK
# FIXED LOCAL/JUPYTER VERSION
# Purpose unchanged:
# - load shortlisted host/doped structures
# - generate surface slabs
# - save slab metadata + failures + summary
# - save slab CIF + XYZ files
#
# Main fix:
# - replace CIF writer path that triggers
#   "Implicit text/binary mode is not allowed"
#   with explicit text-mode writing
# ============================================

print("Step 12 cell started...")

# ---- minimal environment repair: only install if imports fail ----
try:
    from pymatgen.core import Structure
    from pymatgen.core.surface import generate_all_slabs
    from pymatgen.io.cif import CifWriter
except Exception:
    import sys, subprocess
    subprocess.check_call([
        sys.executable, "-m", "pip", "install", "-q",
        "pymatgen==2024.11.13", "spglib", "pandas", "numpy"
    ])
    from pymatgen.core import Structure
    from pymatgen.core.surface import generate_all_slabs
    from pymatgen.io.cif import CifWriter

import json
import re
import warnings
from collections import defaultdict
from pathlib import Path
from importlib.metadata import version as pkg_version

import numpy as np
import pandas as pd
from IPython.display import display

warnings.filterwarnings("ignore")

try:
    print("pymatgen version:", pkg_version("pymatgen"))
except Exception:
    pass

# --------------------------------------------------
# PATHS
# --------------------------------------------------
BASE_DIR = Path(".").resolve()
RESULTS_DIR = BASE_DIR / "results"
STRUCT_DIR = RESULTS_DIR / "structures"

HOST_META_PATH = STRUCT_DIR / "host_structure_metadata.csv"
DOPED_META_PATH = STRUCT_DIR / "doped_structure_metadata.csv"

FINAL_SHORTLIST_PATH = RESULTS_DIR / "final_top_candidates.csv"
SHORTLIST_DETAIL_PATH = RESULTS_DIR / "candidate_downselection_full_summary.csv"
LEGACY_SHORTLIST_PATH = RESULTS_DIR / "top20_material_shortlist_with_dopants.csv"

SURF_DIR = RESULTS_DIR / "surface_slabs"
SURF_CIF_DIR = SURF_DIR / "cif"
SURF_XYZ_DIR = SURF_DIR / "xyz"

SURF_META_PATH = SURF_DIR / "surface_slab_metadata.csv"
SURF_FAILURE_PATH = SURF_DIR / "surface_slab_failures.csv"
SURF_SUMMARY_PATH = SURF_DIR / "surface_slab_summary.csv"

for folder in [SURF_DIR, SURF_CIF_DIR, SURF_XYZ_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# SETTINGS
# --------------------------------------------------
MAX_MILLER_INDEX = 1
MIN_SLAB_SIZE_A = 10.0
MIN_VACUUM_SIZE_A = 18.0
CENTER_SLAB = True
IN_UNIT_PLANES = False

MAX_SLABS_PER_CANDIDATE = 4
TOP_LAYER_TOL_A = 1.20
BOTTOM_LAYER_TOL_A = 1.20
MAX_ACTIVE_SITE_INDICES = 12

SAVE_CIF = True
SAVE_XYZ = True

# --------------------------------------------------
# HELPERS
# --------------------------------------------------
def safe_text(x):
    if x is None:
        return ""
    if isinstance(x, float) and pd.isna(x):
        return ""
    return str(x)

def safe_text_col(df, col, default=""):
    if col not in df.columns:
        return pd.Series([default] * len(df), index=df.index, dtype=object)
    return df[col].fillna(default).astype(str)

def safe_num_col(df, col, default=np.nan):
    if col not in df.columns:
        return pd.Series([default] * len(df), index=df.index, dtype=float)
    return pd.to_numeric(df[col], errors="coerce")

def first_existing_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None

def sanitize_name(text):
    text = safe_text(text)
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_.")
    return text or "item"

def json_list(values):
    return json.dumps([int(v) for v in values])

def resolve_existing_path(path_like):
    p = Path(safe_text(path_like))
    if p.exists():
        return p.resolve()
    p2 = (BASE_DIR / safe_text(path_like)).resolve()
    if p2.exists():
        return p2
    return None

def load_shortlist_for_step12():
    if FINAL_SHORTLIST_PATH.exists() and SHORTLIST_DETAIL_PATH.exists():
        final_df = pd.read_csv(FINAL_SHORTLIST_PATH)
        detail_df = pd.read_csv(SHORTLIST_DETAIL_PATH)

        if "candidate_label" not in final_df.columns:
            raise ValueError(f"{FINAL_SHORTLIST_PATH} is missing 'candidate_label'")
        if "candidate_label" not in detail_df.columns:
            raise ValueError(f"{SHORTLIST_DETAIL_PATH} is missing 'candidate_label'")

        final_labels = set(final_df["candidate_label"].dropna().astype(str))
        shortlist_df = detail_df[
            detail_df["candidate_label"].astype(str).isin(final_labels)
        ].copy()

        if shortlist_df.empty:
            raise ValueError(
                "No overlap found between final_top_candidates.csv and "
                "candidate_downselection_full_summary.csv"
            )

        print(f"Loaded Step 11 shortlist: {len(shortlist_df)} rows")
        print(" - labels from:", FINAL_SHORTLIST_PATH)
        print(" - detailed metadata from:", SHORTLIST_DETAIL_PATH)
        return shortlist_df.reset_index(drop=True)

    if SHORTLIST_DETAIL_PATH.exists():
        shortlist_df = pd.read_csv(SHORTLIST_DETAIL_PATH).copy()
        score_col = first_existing_col(
            shortlist_df,
            ["final_downselection_score", "best_total_score", "mean_total_score"]
        )
        if score_col is not None:
            shortlist_df = shortlist_df.sort_values(score_col, ascending=False).head(5)
        print(f"Loaded fallback shortlist from detailed summary: {len(shortlist_df)} rows")
        return shortlist_df.reset_index(drop=True)

    if LEGACY_SHORTLIST_PATH.exists():
        shortlist_df = pd.read_csv(LEGACY_SHORTLIST_PATH).copy()
        print(f"Loaded legacy shortlist: {len(shortlist_df)} rows")
        return shortlist_df.reset_index(drop=True)

    print("No shortlist file found. Step 12 will use all available host/doped structures.")
    return pd.DataFrame()

def normalize_shortlist_for_step12(shortlist_df):
    if shortlist_df is None or shortlist_df.empty:
        return pd.DataFrame()

    out = shortlist_df.copy()

    for col, default in [
        ("candidate_label", ""),
        ("candidate_type", "host"),
        ("host_family", ""),
        ("dopant", ""),
        ("formula", ""),
        ("material_id", ""),
        ("parent_material_id", ""),
    ]:
        out[col] = safe_text_col(out, col, default=default).str.strip()

    score_col = first_existing_col(
        out,
        [
            "final_downselection_score",
            "screen_score_v2",
            "best_total_score",
            "mean_total_score",
            "rank_score",
        ]
    )
    if score_col is not None:
        out["rank_score"] = safe_num_col(out, score_col)
    else:
        out["rank_score"] = np.nan

    host_mask = out["candidate_type"].str.lower().eq("host")
    missing_parent = out["parent_material_id"].eq("")
    out.loc[host_mask & missing_parent, "parent_material_id"] = out.loc[
        host_mask & missing_parent, "material_id"
    ]

    if "candidate_type" not in shortlist_df.columns:
        doped_mask = ~out["dopant"].str.lower().isin(["", "none", "nan", "undoped", "host"])
        out.loc[doped_mask, "candidate_type"] = "doped"
        out.loc[~doped_mask, "candidate_type"] = "host"

    return out.reset_index(drop=True)

def build_surface_input_table(host_df, doped_df, shortlist_df=None):
    host_use = host_df.copy()
    host_use["candidate_type"] = "host"
    host_use["source_id"] = host_use["material_id"].astype(str)
    host_use["formula_label"] = host_use["formula"].astype(str)
    host_use["source_cif_path"] = host_use["host_cif_path"].astype(str)
    host_use["dopant"] = np.nan
    host_use["rank_score"] = np.nan

    doped_use = doped_df.copy()
    doped_use["candidate_type"] = "doped"
    doped_use["source_id"] = (
        doped_use["parent_material_id"].astype(str) + "__" + doped_use["dopant"].astype(str)
    )
    doped_use["formula_label"] = doped_use["doped_formula"].astype(str)
    doped_use["source_cif_path"] = doped_use["doped_cif_path"].astype(str)
    doped_use["rank_score"] = pd.to_numeric(
        doped_use.get("parent_screen_score_v2", np.nan), errors="coerce"
    )

    if shortlist_df is not None and not shortlist_df.empty:
        shortlist_tmp = normalize_shortlist_for_step12(shortlist_df)

        host_short = shortlist_tmp[
            shortlist_tmp["candidate_type"].str.lower().eq("host")
        ].copy()

        if not host_short.empty:
            host_ids = set(
                host_short["parent_material_id"]
                .replace("", np.nan)
                .dropna()
                .astype(str)
            )
            if host_ids:
                host_use = host_use[
                    host_use["material_id"].astype(str).isin(host_ids)
                ].copy()

            host_score_map = (
                host_short.drop_duplicates(subset=["parent_material_id"])
                .set_index("parent_material_id")["rank_score"]
                .to_dict()
            )
            host_use["rank_score"] = host_use["material_id"].astype(str).map(host_score_map)
        else:
            host_use = host_use.iloc[0:0].copy()

        doped_short = shortlist_tmp[
            shortlist_tmp["candidate_type"].str.lower().eq("doped")
        ].copy()

        if not doped_short.empty:
            doped_short["match_key"] = (
                doped_short["parent_material_id"].astype(str).str.strip()
                + "__"
                + doped_short["dopant"].astype(str).str.strip()
            )

            doped_use["match_key"] = (
                doped_use["parent_material_id"].astype(str).str.strip()
                + "__"
                + doped_use["dopant"].astype(str).str.strip()
            )

            keep_keys = set(
                doped_short["match_key"]
                .replace("", np.nan)
                .dropna()
                .astype(str)
            )

            if keep_keys:
                doped_use = doped_use[doped_use["match_key"].isin(keep_keys)].copy()

            doped_score_map = (
                doped_short.drop_duplicates(subset=["match_key"])
                .set_index("match_key")["rank_score"]
                .to_dict()
            )
            doped_use["rank_score"] = doped_use["match_key"].map(doped_score_map)

            if "match_key" in doped_use.columns:
                doped_use = doped_use.drop(columns=["match_key"])
        else:
            doped_use = doped_use.iloc[0:0].copy()

    host_cols = [
        "candidate_type",
        "source_id",
        "material_id",
        "formula",
        "formula_label",
        "host_family",
        "host_element_for_substitution",
        "suggested_dopants",
        "source_cif_path",
        "rank_score",
        "dopant",
    ]
    doped_cols = [
        "candidate_type",
        "source_id",
        "parent_material_id",
        "parent_formula",
        "formula_label",
        "host_family",
        "host_element",
        "dopant",
        "replaced_site_index",
        "source_cif_path",
        "rank_score",
    ]

    for col in host_cols:
        if col not in host_use.columns:
            host_use[col] = np.nan
    for col in doped_cols:
        if col not in doped_use.columns:
            doped_use[col] = np.nan

    host_use = host_use.rename(
        columns={
            "material_id": "parent_material_id",
            "formula": "parent_formula",
        }
    )
    host_use["replaced_site_index"] = np.nan
    host_use["host_element"] = host_use.get("host_element_for_substitution", np.nan)

    combined_cols = [
        "candidate_type",
        "source_id",
        "parent_material_id",
        "parent_formula",
        "formula_label",
        "host_family",
        "host_element",
        "dopant",
        "replaced_site_index",
        "source_cif_path",
        "rank_score",
        "suggested_dopants",
    ]

    for col in combined_cols:
        if col not in host_use.columns:
            host_use[col] = np.nan
        if col not in doped_use.columns:
            doped_use[col] = np.nan

    combined = pd.concat(
        [host_use[combined_cols], doped_use[combined_cols]],
        ignore_index=True
    )

    combined["rank_score"] = pd.to_numeric(combined["rank_score"], errors="coerce")
    combined = combined.sort_values(
        by=["candidate_type", "rank_score", "parent_formula", "dopant"],
        ascending=[True, False, True, True],
        na_position="last"
    ).reset_index(drop=True)

    return combined

def slab_sort_key(slab):
    miller = tuple(int(x) for x in slab.miller_index)
    shift = float(getattr(slab, "shift", 0.0))
    return (sum(abs(x) for x in miller), miller, round(shift, 6), len(slab))

def slab_signature(structure, miller):
    coords = np.array(structure.cart_coords, dtype=float)
    z_sorted = tuple(np.round(np.sort(coords[:, 2]), 3).tolist())
    syms = tuple([site.species_string for site in structure.sites])
    cell = tuple(np.round(np.array(structure.lattice.matrix).ravel(), 3).tolist())
    return (
        tuple(int(x) for x in miller),
        len(structure),
        z_sorted[:10],
        z_sorted[-10:],
        syms[:10],
        syms[-10:],
        cell
    )

def get_top_bottom_indices(structure, top_tol=1.2, bottom_tol=1.2):
    pos = np.array(structure.cart_coords, dtype=float)
    z = pos[:, 2]
    zmax = float(np.max(z))
    zmin = float(np.min(z))
    top_idx = [int(i) for i, zi in enumerate(z) if (zmax - zi) <= top_tol]
    bottom_idx = [int(i) for i, zi in enumerate(z) if (zi - zmin) <= bottom_tol]
    return top_idx, bottom_idx, zmax, zmin

def choose_active_site_indices(structure, top_idx, dopant_symbol="", max_sites=12):
    symbols = [site.species_string for site in structure.sites]
    dopant_symbol = safe_text(dopant_symbol).strip()

    top_non_oxygen = [i for i in top_idx if symbols[i] != "O"]
    top_dopant = [i for i in top_idx if dopant_symbol and symbols[i] == dopant_symbol]

    dopant_exposed_on_top = int(len(top_dopant) > 0)

    active = []
    if top_dopant:
        active.extend(top_dopant)

    if top_non_oxygen:
        for i in top_non_oxygen:
            if i not in active:
                active.append(i)

    if not active:
        active = list(top_idx)

    active = active[:max_sites]
    return active, top_dopant[:max_sites], dopant_exposed_on_top

def surface_area_a2(structure):
    cell = np.array(structure.lattice.matrix, dtype=float)
    a = cell[0]
    b = cell[1]
    return float(np.linalg.norm(np.cross(a, b)))

def write_xyz_from_structure(structure, xyz_path, comment="surface slab"):
    coords = np.array(structure.cart_coords, dtype=float)
    species = [site.species_string for site in structure.sites]
    with open(xyz_path, "w", encoding="utf-8") as f:
        f.write(f"{len(structure)}\n")
        f.write(f"{comment}\n")
        for sp, (x, y, z) in zip(species, coords):
            f.write(f"{sp} {x:.8f} {y:.8f} {z:.8f}\n")

def write_cif_safely(structure, cif_path):
    cif_path = Path(cif_path)
    cif_path.parent.mkdir(parents=True, exist_ok=True)
    cif_text = str(CifWriter(structure))
    with open(cif_path, "wt", encoding="utf-8") as f:
        f.write(cif_text)
    return str(cif_path.resolve())

def write_structure_files(structure, cif_path, xyz_path, comment="surface slab"):
    cif_saved = None
    xyz_saved = None

    if SAVE_CIF:
        cif_saved = write_cif_safely(structure, cif_path)

    if SAVE_XYZ:
        write_xyz_from_structure(structure, xyz_path, comment=comment)
        xyz_saved = str(Path(xyz_path).resolve())

    return cif_saved, xyz_saved

# --------------------------------------------------
# LOAD INPUT TABLES
# --------------------------------------------------
if not HOST_META_PATH.exists():
    raise FileNotFoundError(f"Missing file: {HOST_META_PATH}")
if not DOPED_META_PATH.exists():
    raise FileNotFoundError(f"Missing file: {DOPED_META_PATH}")

host_df = pd.read_csv(HOST_META_PATH)
doped_df = pd.read_csv(DOPED_META_PATH)
shortlist_df = load_shortlist_for_step12()

surface_input_df = build_surface_input_table(host_df, doped_df, shortlist_df)

print("\nSurface-input rows selected for slab generation:", len(surface_input_df))
display(surface_input_df.head(20))

if surface_input_df.empty:
    raise RuntimeError("No structures were selected for slab generation.")

# --------------------------------------------------
# MAIN SLAB GENERATION LOOP
# --------------------------------------------------
slab_rows = []
failure_rows = []

for row_i, row in surface_input_df.iterrows():
    source_cif_path_raw = safe_text(row.get("source_cif_path", "")).strip()
    source_cif_path = resolve_existing_path(source_cif_path_raw)

    if source_cif_path is None:
        failure_rows.append({
            "row_index": int(row_i),
            "stage": "load_source_cif",
            "candidate_type": row.get("candidate_type", None),
            "source_id": row.get("source_id", None),
            "parent_material_id": row.get("parent_material_id", None),
            "dopant": row.get("dopant", None),
            "error": f"Source CIF not found: {source_cif_path_raw}",
        })
        continue

    try:
        bulk_struct = Structure.from_file(str(source_cif_path))
    except Exception as e:
        failure_rows.append({
            "row_index": int(row_i),
            "stage": "read_structure",
            "candidate_type": row.get("candidate_type", None),
            "source_id": row.get("source_id", None),
            "parent_material_id": row.get("parent_material_id", None),
            "dopant": row.get("dopant", None),
            "error": f"Could not read structure: {type(e).__name__}: {e}",
        })
        continue

    try:
        slabs = generate_all_slabs(
            bulk_struct,
            max_index=MAX_MILLER_INDEX,
            min_slab_size=MIN_SLAB_SIZE_A,
            min_vacuum_size=MIN_VACUUM_SIZE_A,
            center_slab=CENTER_SLAB,
            in_unit_planes=IN_UNIT_PLANES,
        )
        slabs = sorted(slabs, key=slab_sort_key)
    except Exception as e:
        failure_rows.append({
            "row_index": int(row_i),
            "stage": "generate_slabs",
            "candidate_type": row.get("candidate_type", None),
            "source_id": row.get("source_id", None),
            "parent_material_id": row.get("parent_material_id", None),
            "dopant": row.get("dopant", None),
            "error": f"Slab generation failed: {type(e).__name__}: {e}",
        })
        continue

    if not slabs:
        failure_rows.append({
            "row_index": int(row_i),
            "stage": "generate_slabs",
            "candidate_type": row.get("candidate_type", None),
            "source_id": row.get("source_id", None),
            "parent_material_id": row.get("parent_material_id", None),
            "dopant": row.get("dopant", None),
            "error": "generate_all_slabs returned zero slabs",
        })
        continue

    term_counter = defaultdict(int)
    seen = set()
    kept = 0

    for slab in slabs:
        if MAX_SLABS_PER_CANDIDATE is not None and kept >= MAX_SLABS_PER_CANDIDATE:
            break

        try:
            miller = tuple(int(x) for x in slab.miller_index)
            struct = slab.copy()

            sig = slab_signature(struct, miller)
            if sig in seen:
                continue
            seen.add(sig)

            term_no = int(term_counter[miller])
            term_counter[miller] += 1

            top_idx, bottom_idx, zmax, zmin = get_top_bottom_indices(
                struct,
                top_tol=TOP_LAYER_TOL_A,
                bottom_tol=BOTTOM_LAYER_TOL_A,
            )

            active_idx, top_dopant_idx, dopant_exposed_on_top = choose_active_site_indices(
                structure=struct,
                top_idx=top_idx,
                dopant_symbol=row.get("dopant", ""),
                max_sites=MAX_ACTIVE_SITE_INDICES,
            )

            slab_id = sanitize_name(
                f"{safe_text(row.get('candidate_type', 'slab'))}_"
                f"{safe_text(row.get('source_id', row_i))}_"
                f"{miller[0]}_{miller[1]}_{miller[2]}_"
                f"term{term_no}"
            )

            cif_path = SURF_CIF_DIR / f"{slab_id}.cif"
            xyz_path = SURF_XYZ_DIR / f"{slab_id}.xyz"

            comment = (
                f"slab_id={slab_id}; source_id={safe_text(row.get('source_id', ''))}; "
                f"miller={miller}; term={term_no}"
            )

            cif_saved, xyz_saved = write_structure_files(
                structure=struct,
                cif_path=cif_path,
                xyz_path=xyz_path,
                comment=comment,
            )

            slab_rows.append({
                "slab_id": slab_id,
                "candidate_row_index": int(row_i),

                "candidate_type": row.get("candidate_type", None),
                "source_id": row.get("source_id", None),
                "parent_material_id": row.get("parent_material_id", None),
                "parent_formula": row.get("parent_formula", None),
                "formula_label": row.get("formula_label", None),
                "host_family": row.get("host_family", None),
                "host_element": row.get("host_element", None),
                "dopant": row.get("dopant", None),
                "replaced_site_index": row.get("replaced_site_index", None),
                "rank_score": row.get("rank_score", None),
                "suggested_dopants": row.get("suggested_dopants", None),

                "source_cif_path": str(source_cif_path),
                "miller_index": str(miller),
                "miller_h": int(miller[0]),
                "miller_k": int(miller[1]),
                "miller_l": int(miller[2]),
                "termination_number": int(term_no),

                "slab_n_atoms": int(len(struct)),
                "surface_area_A2": surface_area_a2(struct),
                "z_min_A": float(zmin),
                "z_max_A": float(zmax),
                "z_span_A": float(zmax - zmin),

                "n_top_surface_sites": int(len(top_idx)),
                "n_bottom_surface_sites": int(len(bottom_idx)),
                "n_active_sites": int(len(active_idx)),
                "n_top_dopant_sites": int(len(top_dopant_idx)),
                "dopant_exposed_on_top": int(dopant_exposed_on_top),

                "top_surface_site_indices": json_list(top_idx),
                "bottom_surface_site_indices": json_list(bottom_idx),
                "active_site_indices": json_list(active_idx),
                "top_dopant_site_indices": json_list(top_dopant_idx),

                "slab_cif_path": cif_saved,
                "slab_xyz_path": xyz_saved,
            })

            kept += 1

        except Exception as e:
            failure_rows.append({
                "row_index": int(row_i),
                "stage": "process_single_slab",
                "candidate_type": row.get("candidate_type", None),
                "source_id": row.get("source_id", None),
                "parent_material_id": row.get("parent_material_id", None),
                "dopant": row.get("dopant", None),
                "error": f"{type(e).__name__}: {e}",
            })

# --------------------------------------------------
# SAVE OUTPUTS
# --------------------------------------------------
slab_df = pd.DataFrame(slab_rows)
failure_df = pd.DataFrame(failure_rows)

failure_df.to_csv(SURF_FAILURE_PATH, index=False)

if slab_df.empty:
    print("\nStep 12 failure details:")
    if not failure_df.empty:
        display(failure_df.head(50))
        print("\nCounts by stage:")
        print(failure_df["stage"].value_counts(dropna=False))
        print("\nUnique errors:")
        for err in failure_df["error"].dropna().unique():
            print("-", err)
    raise RuntimeError(
        "No slabs were generated. Check the failure file:\n"
        f" - {SURF_FAILURE_PATH}"
    )

slab_df = slab_df.sort_values(
    ["candidate_type", "source_id", "miller_h", "miller_k", "miller_l", "termination_number"]
).reset_index(drop=True)

slab_df.to_csv(SURF_META_PATH, index=False)

summary_df = (
    slab_df.groupby(["candidate_type", "parent_formula", "dopant"], dropna=False)
    .agg(
        n_slabs=("slab_id", "size"),
        mean_surface_area_A2=("surface_area_A2", "mean"),
        n_exposed_dopant_slabs=("dopant_exposed_on_top", "sum"),
    )
    .reset_index()
    .sort_values(["candidate_type", "parent_formula", "dopant"])
)

summary_df.to_csv(SURF_SUMMARY_PATH, index=False)

# --------------------------------------------------
# DISPLAY
# --------------------------------------------------
print("\nSaved files:")
print(" -", SURF_META_PATH)
print(" -", SURF_FAILURE_PATH)
print(" -", SURF_SUMMARY_PATH)
print(" -", SURF_CIF_DIR)
print(" -", SURF_XYZ_DIR)

print("\nSlab counts by candidate:")
display(
    slab_df.groupby(["candidate_type", "source_id"], dropna=False)
    .size()
    .reset_index(name="n_slabs")
    .sort_values(["candidate_type", "source_id"])
)

print("\nSlab metadata preview:")
preview_cols = [
    "slab_id",
    "candidate_type",
    "source_id",
    "parent_formula",
    "formula_label",
    "dopant",
    "miller_index",
    "termination_number",
    "dopant_exposed_on_top",
    "slab_cif_path",
]
display(slab_df[preview_cols].head(30))

if len(failure_df) > 0:
    print("\nFailures:")
    display(failure_df.head(30))
else:
    print("\nNo failures recorded.")

# ============================================
# 13) PFAS MOLECULE LIBRARY + 3D GEOMETRY NOTEBOOK
# RDKit-free fallback using PubChem 3D records
# ============================================
# What this version does:
# - builds a "Big 10" PFAS target list
# - fetches PubChem IDs, names, formulae, MW, SMILES, synonyms
# - downloads PubChem SDF files
# - extracts 3D coordinates from PubChem JSON records when available
# - falls back to 2D coordinates with z=0.0 if needed
# - writes clean XYZ files
# - stores descriptor metadata for later adsorption-trend analysis
#
# Note:
# This environment could not install RDKit, so this script uses PubChem's
# own geometry records instead of local conformer generation/optimization.

!pip -q install requests pandas numpy

import json
import re
import time
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
import requests
from IPython.display import display

# --------------------------------------------------
# PATHS
# --------------------------------------------------
BASE_DIR = Path(".").resolve()
DATA_DIR = BASE_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
PROCESSED_DIR = DATA_DIR / "processed"
RESULTS_DIR = BASE_DIR / "results"

PFAS_DIR = RESULTS_DIR / "pfas_library"
SDF_DIR = PFAS_DIR / "sdf"
XYZ_DIR = PFAS_DIR / "xyz"
JSON_DIR = PFAS_DIR / "pubchem_json"

for folder in [RAW_DIR, PROCESSED_DIR, RESULTS_DIR, PFAS_DIR, SDF_DIR, XYZ_DIR, JSON_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# SETTINGS
# --------------------------------------------------
REQUEST_TIMEOUT = 30
SLEEP_BETWEEN_CALLS = 0.25
MAX_RETRIES = 3

# Editable Big-10 style PFAS list
PFAS_BIG10_TARGETS = [
    {"label": "PFOA",  "query_names": ["Perfluorooctanoic acid", "PFOA"]},
    {"label": "PFOS",  "query_names": ["Perfluorooctanesulfonic acid", "PFOS"]},
    {"label": "PFNA",  "query_names": ["Perfluorononanoic acid", "PFNA"]},
    {"label": "PFDA",  "query_names": ["Perfluorodecanoic acid", "PFDA"]},
    {"label": "PFHxA", "query_names": ["Perfluorohexanoic acid", "PFHxA"]},
    {"label": "PFHpA", "query_names": ["Perfluoroheptanoic acid", "PFHpA"]},
    {"label": "PFPeA", "query_names": ["Perfluoropentanoic acid", "PFPeA"]},
    {"label": "PFBS",  "query_names": ["Perfluorobutanesulfonic acid", "PFBS"]},
    {"label": "PFHxS", "query_names": ["Perfluorohexanesulfonic acid", "PFHxS"]},
    {"label": "GenX",  "query_names": ["Hexafluoropropylene oxide dimer acid", "GenX"]},
]

# --------------------------------------------------
# NETWORK SESSION
# --------------------------------------------------
session = requests.Session()
session.headers.update({"User-Agent": "pfas-big10-pubchem-builder/1.0"})

# --------------------------------------------------
# PERIODIC TABLE MAPPING
# --------------------------------------------------
ATOMIC_NUM_TO_SYMBOL = {
    1: "H",   5: "B",   6: "C",   7: "N",   8: "O",   9: "F",   11: "Na",
    12: "Mg", 13: "Al", 14: "Si", 15: "P",  16: "S",  17: "Cl", 19: "K",
    20: "Ca", 26: "Fe", 29: "Cu", 30: "Zn", 35: "Br", 53: "I"
}

# --------------------------------------------------
# HELPERS
# --------------------------------------------------
def safe_text(x):
    if x is None:
        return ""
    if isinstance(x, float) and pd.isna(x):
        return ""
    return str(x)

def sanitize_name(text):
    text = safe_text(text)
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_.")
    return text or "item"

def formula_count(formula: str, element: str) -> int:
    if not isinstance(formula, str) or not formula.strip():
        return 0
    total = 0
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        if el == element:
            total += int(n) if n else 1
    return total

def chain_length_tag_from_carbons(c_count: int) -> str:
    if c_count <= 4:
        return "C4_or_less"
    if c_count <= 7:
        return "C5_to_C7"
    return "C8_plus"

def infer_headgroup_type(label: str, iupac_name: str, smiles: str) -> str:
    text = f"{safe_text(label)} {safe_text(iupac_name)}".lower()
    s = safe_text(smiles)

    if "sulfonamide" in text:
        return "sulfonamide"
    if "sulfon" in text or "S(=O)(=O)" in s:
        return "sulfonate_or_sulfonic_acid"
    if "oxide dimer acid" in text or "ether" in text:
        if "C(=O)O" in s or "C(=O)[O-]" in s:
            return "ether_carboxylate_or_ether_acid"
    if "carbox" in text or " acid" in text or "C(=O)O" in s or "C(=O)[O-]" in s:
        return "carboxylate_or_carboxylic_acid"
    return "other"

def infer_charge_tags(headgroup_type: str):
    acidic = headgroup_type in {
        "sulfonate_or_sulfonic_acid",
        "carboxylate_or_carboxylic_acid",
        "ether_carboxylate_or_ether_acid",
    }
    expected_charge_pH7 = -1 if acidic else 0
    charge_tag = "likely_anionic_at_neutral_pH" if acidic else "neutral_or_context_dependent"
    return acidic, expected_charge_pH7, charge_tag

def request_with_retries(url, expect_json=False, timeout=REQUEST_TIMEOUT):
    last_error = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            r = session.get(url, timeout=timeout)
            if r.status_code == 200:
                return r.json() if expect_json else r.text
            last_error = RuntimeError(f"HTTP {r.status_code} for {url}")
        except Exception as e:
            last_error = e
        time.sleep(0.6 * attempt)
    raise RuntimeError(f"Request failed after retries: {last_error}")

# --------------------------------------------------
# PUBCHEM LOOKUPS
# --------------------------------------------------
def pubchem_get_cid(name: str):
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{quote(name)}/cids/JSON"
    data = request_with_retries(url, expect_json=True)
    cids = data.get("IdentifierList", {}).get("CID", [])
    return cids[0] if cids else None

def pubchem_get_properties_by_name(name: str):
    props = "MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES,IUPACName"
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{quote(name)}/property/{props}/JSON"
    )
    data = request_with_retries(url, expect_json=True)
    prop_list = data.get("PropertyTable", {}).get("Properties", [])
    return prop_list[0] if prop_list else None

def pubchem_get_synonyms_by_cid(cid):
    if cid is None:
        return []
    try:
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/synonyms/JSON"
        data = request_with_retries(url, expect_json=True)
        syns = data.get("InformationList", {}).get("Information", [])
        if not syns:
            return []
        return syns[0].get("Synonym", [])[:25]
    except Exception:
        return []

def pubchem_get_record_json(cid, record_type="3d"):
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
        f"{cid}/record/JSON?record_type={record_type}"
    )
    return request_with_retries(url, expect_json=True)

def pubchem_get_sdf_text(cid, record_type="3d"):
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
        f"{cid}/record/SDF?record_type={record_type}"
    )
    return request_with_retries(url, expect_json=False)

def get_pubchem_record(query_names, label):
    last_error = None

    for q in query_names:
        try:
            cid = pubchem_get_cid(q)
            props = pubchem_get_properties_by_name(q)

            if props is None:
                time.sleep(SLEEP_BETWEEN_CALLS)
                continue

            record = {
                "label": label,
                "matched_query": q,
                "cid": cid,
                "molecular_formula": props.get("MolecularFormula"),
                "molecular_weight_pubchem": props.get("MolecularWeight"),
                "canonical_smiles": props.get("CanonicalSMILES"),
                "isomeric_smiles": props.get("IsomericSMILES"),
                "iupac_name": props.get("IUPACName"),
                "pubchem_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}" if cid else None,
                "synonyms": pubchem_get_synonyms_by_cid(cid) if cid else [],
            }
            return record
        except Exception as e:
            last_error = e
            time.sleep(SLEEP_BETWEEN_CALLS)

    raise RuntimeError(f"PubChem lookup failed for {label}. Last error: {last_error}")

# --------------------------------------------------
# GEOMETRY PARSING
# --------------------------------------------------
def extract_pubchem_geometry(record_json):
    """
    Parse PubChem PUG REST compound record JSON and return atom symbols + coords.
    Prefers 3D if available; if only 2D coordinates are present, z is set to 0.0.
    """
    compounds = record_json.get("PC_Compounds", [])
    if not compounds:
        raise RuntimeError("No PC_Compounds block found in PubChem record JSON.")

    comp = compounds[0]
    atoms_block = comp.get("atoms", {})
    atom_numbers = atoms_block.get("element", [])
    atom_aids = atoms_block.get("aid", list(range(1, len(atom_numbers) + 1)))

    if not atom_numbers:
        raise RuntimeError("No atom elements found in PubChem record JSON.")

    aid_to_symbol = {}
    for aid, anum in zip(atom_aids, atom_numbers):
        aid_to_symbol[int(aid)] = ATOMIC_NUM_TO_SYMBOL.get(int(anum), f"Z{anum}")

    coords_list = comp.get("coords", [])
    if not coords_list:
        raise RuntimeError("No coordinate block found in PubChem record JSON.")

    best = None
    best_dim = -1

    for coord_block in coords_list:
        coord_aids = coord_block.get("aid", atom_aids)
        conformers = coord_block.get("conformers", [])
        for conf in conformers:
            xs = conf.get("x", [])
            ys = conf.get("y", [])
            zs = conf.get("z", [])
            if len(xs) != len(coord_aids) or len(ys) != len(coord_aids):
                continue

            if zs and len(zs) == len(coord_aids):
                dim = 3
                coords = [(float(x), float(y), float(z)) for x, y, z in zip(xs, ys, zs)]
            else:
                dim = 2
                coords = [(float(x), float(y), 0.0) for x, y in zip(xs, ys)]

            rows = []
            for aid, xyz in zip(coord_aids, coords):
                aid_int = int(aid)
                rows.append({
                    "aid": aid_int,
                    "symbol": aid_to_symbol.get(aid_int, "X"),
                    "x": xyz[0],
                    "y": xyz[1],
                    "z": xyz[2],
                })

            if dim > best_dim:
                best = rows
                best_dim = dim

    if best is None:
        raise RuntimeError("Could not parse coordinates from PubChem record JSON.")

    geom_df = pd.DataFrame(best).sort_values("aid").reset_index(drop=True)
    geometry_source = "pubchem_3d" if best_dim == 3 else "pubchem_2d_z0"
    return geom_df, geometry_source

def write_xyz_file(geom_df, xyz_path, comment=""):
    with open(xyz_path, "w", encoding="utf-8") as f:
        f.write(f"{len(geom_df)}\n")
        f.write(comment + "\n")
        for _, row in geom_df.iterrows():
            f.write(
                f"{row['symbol']:2s} "
                f"{float(row['x']): .8f} "
                f"{float(row['y']): .8f} "
                f"{float(row['z']): .8f}\n"
            )

def save_json(obj, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)

# --------------------------------------------------
# MAIN BUILD LOOP
# --------------------------------------------------
metadata_rows = []
failure_rows = []

for idx, item in enumerate(PFAS_BIG10_TARGETS, start=1):
    label = item["label"]
    query_names = item["query_names"]

    try:
        print(f"[{idx:02d}/{len(PFAS_BIG10_TARGETS):02d}] Fetching {label}...")

        rec = get_pubchem_record(query_names=query_names, label=label)
        cid = rec["cid"]

        if cid is None:
            raise RuntimeError(f"No CID found for {label}")

        # Save general record
        general_json_path = JSON_DIR / f"{idx:02d}_{sanitize_name(label)}_pubchem_record.json"
        save_json(rec, general_json_path)

        # Try 3D first, then 2D
        geometry_json = None
        sdf_text = None
        geometry_source = None

        try:
            geometry_json = pubchem_get_record_json(cid, record_type="3d")
            sdf_text = pubchem_get_sdf_text(cid, record_type="3d")
            geom_df, geometry_source = extract_pubchem_geometry(geometry_json)
        except Exception:
            geometry_json = pubchem_get_record_json(cid, record_type="2d")
            sdf_text = pubchem_get_sdf_text(cid, record_type="2d")
            geom_df, geometry_source = extract_pubchem_geometry(geometry_json)

        geometry_json_path = JSON_DIR / f"{idx:02d}_{sanitize_name(label)}_geometry_record.json"
        save_json(geometry_json, geometry_json_path)

        formula = rec.get("molecular_formula")
        iupac_name = rec.get("iupac_name")
        smiles = rec.get("isomeric_smiles") or rec.get("canonical_smiles")

        carbon_count = formula_count(formula, "C")
        fluorine_count = formula_count(formula, "F")
        oxygen_count = formula_count(formula, "O")
        sulfur_count = formula_count(formula, "S")
        hydrogen_count = formula_count(formula, "H")
        nitrogen_count = formula_count(formula, "N")

        headgroup_type = infer_headgroup_type(label, iupac_name, smiles)
        acidic_headgroup, expected_charge_pH7, charge_tag = infer_charge_tags(headgroup_type)

        chain_length_tag = chain_length_tag_from_carbons(carbon_count)
        is_perfluoro_rich = int(fluorine_count >= max(1, carbon_count * 2 - 1))
        n_atoms = int(len(geom_df))
        z_span = float(geom_df["z"].max() - geom_df["z"].min()) if len(geom_df) > 0 else np.nan
        has_true_3d = int(geometry_source == "pubchem_3d")

        prefix = f"{idx:02d}_{sanitize_name(label)}_cid{cid}"
        sdf_path = SDF_DIR / f"{prefix}.sdf"
        xyz_path = XYZ_DIR / f"{prefix}.xyz"
        atom_csv_path = PFAS_DIR / f"{prefix}_atom_coordinates.csv"

        with open(sdf_path, "w", encoding="utf-8") as f:
            f.write(sdf_text)

        geom_df.to_csv(atom_csv_path, index=False)

        xyz_comment = (
            f"{label} | CID={cid} | source={geometry_source} | "
            f"formula={safe_text(formula)} | headgroup={headgroup_type}"
        )
        write_xyz_file(geom_df, xyz_path, comment=xyz_comment)

        metadata_rows.append({
            "label": label,
            "matched_query": rec.get("matched_query"),
            "cid": cid,
            "pubchem_url": rec.get("pubchem_url"),
            "iupac_name": iupac_name,
            "canonical_smiles": rec.get("canonical_smiles"),
            "isomeric_smiles": rec.get("isomeric_smiles"),
            "molecular_formula": formula,
            "molecular_weight_pubchem": rec.get("molecular_weight_pubchem"),
            "synonyms_json": json.dumps(rec.get("synonyms", [])),

            "headgroup_type": headgroup_type,
            "acidic_headgroup": int(acidic_headgroup),
            "expected_charge_pH7": int(expected_charge_pH7),
            "charge_tag": charge_tag,

            "carbon_count": int(carbon_count),
            "fluorine_count": int(fluorine_count),
            "oxygen_count": int(oxygen_count),
            "sulfur_count": int(sulfur_count),
            "hydrogen_count": int(hydrogen_count),
            "nitrogen_count": int(nitrogen_count),
            "chain_length_tag": chain_length_tag,
            "is_perfluoro_rich": int(is_perfluoro_rich),

            "geometry_source": geometry_source,
            "has_true_3d_geometry": has_true_3d,
            "n_atoms": n_atoms,
            "z_span_A": z_span,

            "general_json_path": str(general_json_path),
            "geometry_json_path": str(geometry_json_path),
            "sdf_path": str(sdf_path),
            "xyz_path": str(xyz_path),
            "atom_coordinate_csv_path": str(atom_csv_path),
        })

        print(
            f"  OK -> {label}: CID {cid} | source={geometry_source} | "
            f"F={fluorine_count} | MW={rec.get('molecular_weight_pubchem')}"
        )

        time.sleep(SLEEP_BETWEEN_CALLS)

    except Exception as e:
        print(f"  FAILED -> {label}: {e}")
        failure_rows.append({
            "label": label,
            "query_names": "; ".join(query_names),
            "error": str(e),
        })

# --------------------------------------------------
# SAVE OUTPUTS
# --------------------------------------------------
metadata_df = pd.DataFrame(metadata_rows)
failure_df = pd.DataFrame(failure_rows)

metadata_path = PROCESSED_DIR / "pfas_big10_library_metadata.csv"
summary_path = PFAS_DIR / "pfas_big10_summary.csv"
failure_path = PFAS_DIR / "pfas_big10_failures.csv"

failure_df.to_csv(failure_path, index=False)

if metadata_df.empty:
    raise RuntimeError(f"No PFAS molecules were built. Check: {failure_path}")

metadata_df = metadata_df.sort_values(
    by=["fluorine_count", "carbon_count", "label"],
    ascending=[False, False, True]
).reset_index(drop=True)

metadata_df.to_csv(metadata_path, index=False)

summary_df = metadata_df[[
    "label",
    "cid",
    "headgroup_type",
    "chain_length_tag",
    "carbon_count",
    "fluorine_count",
    "molecular_weight_pubchem",
    "expected_charge_pH7",
    "charge_tag",
    "geometry_source",
    "has_true_3d_geometry",
    "sdf_path",
    "xyz_path",
]].copy()

summary_df.to_csv(summary_path, index=False)

# --------------------------------------------------
# DISPLAY
# --------------------------------------------------
print("\nSaved files:")
print(" -", metadata_path)
print(" -", summary_path)
print(" -", failure_path)
print(" -", SDF_DIR)
print(" -", XYZ_DIR)
print(" -", JSON_DIR)

print("\nPFAS library summary:")
display(summary_df)

print("\nHead-group counts:")
display(
    metadata_df["headgroup_type"]
    .value_counts(dropna=False)
    .reset_index()
    .rename(columns={"index": "headgroup_type", "headgroup_type": "count"})
)

print("\nChain-length counts:")
display(
    metadata_df["chain_length_tag"]
    .value_counts(dropna=False)
    .reset_index()
    .rename(columns={"index": "chain_length_tag", "chain_length_tag": "count"})
)

print("\nGeometry source counts:")
display(
    metadata_df["geometry_source"]
    .value_counts(dropna=False)
    .reset_index()
    .rename(columns={"index": "geometry_source", "geometry_source": "count"})
)

if len(failure_df) > 0:
    print("\nFailures:")
    display(failure_df)

# ============================================
# 14) SURFACE–PFAS ADSORBATE PLACEMENT NOTEBOOK
# ============================================
# Programmatically place each PFAS molecule onto each slab at multiple
# starting poses:
# - head_group_down
# - tail_down
# - flat
# - tilted
# - near_dopant_active_site
#
# Saves:
# - combined slab+PFAS XYZ files
# - combined slab+PFAS CIF files
# - placement metadata table
# - failure log
#
# Expected prior outputs:
# - results/surface_slabs/surface_slab_metadata.csv
# - data/processed/pfas_big10_library_metadata.csv

!pip -q install ase pandas numpy

import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from IPython.display import display

from ase import Atoms
from ase.io import read, write

# --------------------------------------------------
# PATHS
# --------------------------------------------------
BASE_DIR = Path(".").resolve()
RESULTS_DIR = BASE_DIR / "results"
DATA_DIR = BASE_DIR / "data"
PROCESSED_DIR = DATA_DIR / "processed"

SLAB_META_PATH = RESULTS_DIR / "surface_slabs" / "surface_slab_metadata.csv"
PFAS_META_PATH = PROCESSED_DIR / "pfas_big10_library_metadata.csv"

PLACEMENT_DIR = RESULTS_DIR / "surface_pfas_placements"
PLACEMENT_XYZ_DIR = PLACEMENT_DIR / "xyz"
PLACEMENT_CIF_DIR = PLACEMENT_DIR / "cif"

for folder in [PLACEMENT_DIR, PLACEMENT_XYZ_DIR, PLACEMENT_CIF_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# SETTINGS
# --------------------------------------------------
POSE_DISTANCES_A = {
    "head_group_down": 2.40,
    "tail_down": 2.60,
    "flat": 3.00,
    "tilted": 2.80,
    "near_dopant_active_site": 2.20,
}

POSE_LABELS = list(POSE_DISTANCES_A.keys())

MIN_ADSORBATE_SLAB_DISTANCE_A = 1.60
COLLISION_SHIFT_STEP_A = 0.25
MAX_COLLISION_SHIFT_STEPS = 40

# Keep these as None to run everything
MAX_SLABS = None
MAX_PFAS = None

# Optional filters
ONLY_DOPED_SLABS = False
ONLY_EXPOSED_DOPANT_SLABS = False

SAVE_CIF = True
SAVE_XYZ = True

# --------------------------------------------------
# HELPERS
# --------------------------------------------------
def safe_text(x):
    if x is None:
        return ""
    if isinstance(x, float) and pd.isna(x):
        return ""
    return str(x)

def sanitize_name(text):
    text = safe_text(text)
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_.")
    return text or "item"

def parse_json_list(value):
    if value is None:
        return []
    if isinstance(value, list):
        return value
    text = safe_text(value).strip()
    if not text:
        return []
    try:
        out = json.loads(text)
        if isinstance(out, list):
            return out
    except Exception:
        pass
    return []

def normalize(vec):
    vec = np.array(vec, dtype=float)
    n = np.linalg.norm(vec)
    if n < 1e-12:
        return vec
    return vec / n

def rotation_matrix_from_vectors(v_from, v_to):
    a = normalize(v_from)
    b = normalize(v_to)

    if np.linalg.norm(a) < 1e-12 or np.linalg.norm(b) < 1e-12:
        return np.eye(3)

    cross = np.cross(a, b)
    dot = np.clip(np.dot(a, b), -1.0, 1.0)

    if np.linalg.norm(cross) < 1e-12:
        if dot > 0.999999:
            return np.eye(3)
        # 180-degree rotation around any axis orthogonal to a
        trial = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(a, trial)) > 0.9:
            trial = np.array([0.0, 1.0, 0.0])
        axis = normalize(np.cross(a, trial))
        K = np.array([
            [0, -axis[2], axis[1]],
            [axis[2], 0, -axis[0]],
            [-axis[1], axis[0], 0]
        ])
        return np.eye(3) + 2.0 * (K @ K)

    K = np.array([
        [0, -cross[2], cross[1]],
        [cross[2], 0, -cross[0]],
        [-cross[1], cross[0], 0]
    ])

    s = np.linalg.norm(cross)
    R = np.eye(3) + K + (K @ K) * ((1 - dot) / (s ** 2))
    return R

def apply_rotation(coords, R, center):
    coords = np.asarray(coords, dtype=float)
    center = np.asarray(center, dtype=float)
    return (coords - center) @ R.T + center

def write_xyz_manual(symbols, coords, xyz_path, comment=""):
    coords = np.asarray(coords, dtype=float)
    with open(xyz_path, "w", encoding="utf-8") as f:
        f.write(f"{len(symbols)}\n")
        f.write(comment + "\n")
        for sym, (x, y, z) in zip(symbols, coords):
            f.write(f"{sym:2s} {x: .8f} {y: .8f} {z: .8f}\n")

def get_surface_basis_from_slab(slab_atoms):
    cell = np.array(slab_atoms.cell.array, dtype=float)
    a_vec = cell[0]
    b_vec = cell[1]

    x_dir = normalize(a_vec)
    z_dir = normalize(np.cross(a_vec, b_vec))
    if np.linalg.norm(z_dir) < 1e-12:
        z_dir = np.array([0.0, 0.0, 1.0])

    # make sure z points "up"
    if z_dir[2] < 0:
        z_dir = -z_dir

    y_dir = normalize(np.cross(z_dir, x_dir))
    if np.linalg.norm(y_dir) < 1e-12:
        y_dir = normalize(b_vec)
        if np.linalg.norm(y_dir) < 1e-12:
            y_dir = np.array([0.0, 1.0, 0.0])

    x_dir = normalize(np.cross(y_dir, z_dir))
    return x_dir, y_dir, z_dir

def choose_valid_indices(indices, n_atoms):
    out = []
    for idx in indices:
        try:
            i = int(idx)
            if 0 <= i < n_atoms:
                out.append(i)
        except Exception:
            pass
    return sorted(set(out))

def load_slab_atoms(cif_path):
    return read(str(cif_path))

def parse_sdf_v2000(sdf_path):
    """
    Minimal V2000 parser for atom symbols, coords, and bonds.
    Falls back elsewhere if parsing fails.
    """
    lines = Path(sdf_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    counts_idx = None

    for i, line in enumerate(lines[:20]):
        if "V2000" in line:
            counts_idx = i
            break

    if counts_idx is None:
        raise RuntimeError("Could not find V2000 counts line in SDF.")

    counts_line = lines[counts_idx]
    try:
        n_atoms = int(counts_line[0:3])
        n_bonds = int(counts_line[3:6])
    except Exception:
        parts = counts_line.split()
        n_atoms = int(parts[0])
        n_bonds = int(parts[1])

    atom_start = counts_idx + 1
    bond_start = atom_start + n_atoms

    symbols = []
    coords = []
    for line in lines[atom_start:bond_start]:
        try:
            x = float(line[0:10])
            y = float(line[10:20])
            z = float(line[20:30])
            sym = line[31:34].strip()
        except Exception:
            parts = line.split()
            x, y, z = map(float, parts[:3])
            sym = parts[3]
        symbols.append(sym)
        coords.append([x, y, z])

    bonds = []
    for line in lines[bond_start:bond_start + n_bonds]:
        try:
            i = int(line[0:3]) - 1
            j = int(line[3:6]) - 1
            order = int(line[6:9])
        except Exception:
            parts = line.split()
            i = int(parts[0]) - 1
            j = int(parts[1]) - 1
            order = int(parts[2])
        bonds.append((i, j, order))

    return symbols, np.array(coords, dtype=float), bonds

def load_pfas_geometry_and_topology(pfas_row):
    """
    Prefer SDF for both topology + coordinates.
    Fallback to XYZ if needed.
    """
    sdf_path = safe_text(pfas_row.get("sdf_path", ""))
    xyz_path = safe_text(pfas_row.get("xyz_path", ""))

    if sdf_path and Path(sdf_path).exists():
        try:
            symbols, coords, bonds = parse_sdf_v2000(sdf_path)
            return {
                "symbols": symbols,
                "coords": coords,
                "bonds": bonds,
                "source_format": "sdf",
            }
        except Exception:
            pass

    if xyz_path and Path(xyz_path).exists():
        atoms = read(str(xyz_path))
        return {
            "symbols": atoms.get_chemical_symbols(),
            "coords": np.array(atoms.get_positions(), dtype=float),
            "bonds": [],
            "source_format": "xyz",
        }

    raise FileNotFoundError(f"Could not load PFAS geometry from SDF/XYZ for {pfas_row.get('label', None)}")

def build_adjacency(n_atoms, bonds):
    adj = {i: set() for i in range(n_atoms)}
    bond_orders = {}
    for i, j, order in bonds:
        adj[i].add(j)
        adj[j].add(i)
        bond_orders[(min(i, j), max(i, j))] = order
    return adj, bond_orders

def find_headgroup_atoms(symbols, coords, bonds, headgroup_type):
    n = len(symbols)
    adj, _ = build_adjacency(n, bonds)

    # Sulfonate / sulfonic acid
    if headgroup_type == "sulfonate_or_sulfonic_acid":
        candidates = []
        for i, sym in enumerate(symbols):
            if sym != "S":
                continue
            o_neighbors = [j for j in adj.get(i, []) if symbols[j] == "O"]
            if len(o_neighbors) >= 2:
                score = len(o_neighbors)
                candidates.append((score, i, o_neighbors))
        if candidates:
            candidates.sort(reverse=True)
            _, s_idx, o_neighbors = candidates[0]
            return sorted(set([s_idx] + o_neighbors))

    # Carboxylate / carboxylic acid / ether-carboxylate
    if headgroup_type in {"carboxylate_or_carboxylic_acid", "ether_carboxylate_or_ether_acid"}:
        candidates = []
        for i, sym in enumerate(symbols):
            if sym != "C":
                continue
            o_neighbors = [j for j in adj.get(i, []) if symbols[j] == "O"]
            if len(o_neighbors) >= 2:
                candidates.append((len(o_neighbors), i, o_neighbors))
        if candidates:
            candidates.sort(reverse=True)
            _, c_idx, o_neighbors = candidates[0]
            return sorted(set([c_idx] + o_neighbors))

    # Fallback: hetero atoms first
    hetero = [i for i, s in enumerate(symbols) if s in {"O", "S", "N", "P"}]
    if hetero:
        return hetero

    # Fallback: first atom
    return [0]

def find_tail_reference_atom(symbols, coords, head_indices):
    head_centroid = coords[head_indices].mean(axis=0)

    # Prefer carbons not in headgroup
    candidate_indices = [i for i, s in enumerate(symbols) if s == "C" and i not in set(head_indices)]
    if not candidate_indices:
        candidate_indices = [i for i, s in enumerate(symbols) if s != "H" and i not in set(head_indices)]
    if not candidate_indices:
        candidate_indices = [i for i in range(len(symbols)) if i not in set(head_indices)]
    if not candidate_indices:
        return int(np.argmax(np.linalg.norm(coords - head_centroid, axis=1)))

    dists = [(i, float(np.linalg.norm(coords[i] - head_centroid))) for i in candidate_indices]
    dists.sort(key=lambda x: x[1], reverse=True)
    return int(dists[0][0])

def select_active_site_indices(row, slab_atoms):
    n_atoms = len(slab_atoms)

    active = choose_valid_indices(parse_json_list(row.get("active_site_indices", [])), n_atoms)
    top = choose_valid_indices(parse_json_list(row.get("top_surface_site_indices", [])), n_atoms)
    bottom = choose_valid_indices(parse_json_list(row.get("bottom_surface_site_indices", [])), n_atoms)

    if active:
        return active

    if top:
        return top

    # Fallback: topmost non-oxygen atoms
    z = slab_atoms.get_positions()[:, 2]
    zmax = float(np.max(z))
    fallback = [i for i, atom in enumerate(slab_atoms) if atom.symbol != "O" and (zmax - atom.position[2]) <= 1.2]
    if fallback:
        return fallback

    # Fallback: all topmost atoms
    return [i for i, atom in enumerate(slab_atoms) if (zmax - atom.position[2]) <= 1.2]

def select_anchor_atom_index(slab_atoms, active_indices, row, prefer_dopant=False):
    dopant = safe_text(row.get("dopant", "")).strip()
    positions = slab_atoms.get_positions()

    # Prefer exposed dopant atom if requested and present
    if prefer_dopant and dopant:
        dopant_hits = [i for i in active_indices if slab_atoms[i].symbol == dopant]
        if dopant_hits:
            dopant_hits = sorted(dopant_hits, key=lambda i: positions[i][2], reverse=True)
            return dopant_hits[0], "dopant_atom"

    # Otherwise use highest-z active atom
    if active_indices:
        idx = sorted(active_indices, key=lambda i: positions[i][2], reverse=True)[0]
        return idx, "active_atom"

    # Fallback: highest-z atom overall
    idx = int(np.argmax(positions[:, 2]))
    return idx, "topmost_atom"

def get_pose_target_vector(pose_label, x_dir, y_dir, z_dir):
    if pose_label == "head_group_down":
        return normalize(z_dir)
    if pose_label == "tail_down":
        return normalize(-z_dir)
    if pose_label == "flat":
        return normalize(x_dir)
    if pose_label == "tilted":
        return normalize(0.70 * x_dir + 0.71 * z_dir)
    if pose_label == "near_dopant_active_site":
        return normalize(0.20 * x_dir + 0.98 * z_dir)
    return normalize(z_dir)

def minimum_pair_distance(coords_a, coords_b):
    A = np.asarray(coords_a, dtype=float)
    B = np.asarray(coords_b, dtype=float)
    d = A[:, None, :] - B[None, :, :]
    dist = np.sqrt(np.sum(d * d, axis=2))
    return float(np.min(dist))

def shift_until_nonclashing(mol_coords, slab_coords, z_dir,
                            min_sep=MIN_ADSORBATE_SLAB_DISTANCE_A,
                            step=COLLISION_SHIFT_STEP_A,
                            max_steps=MAX_COLLISION_SHIFT_STEPS):
    coords = np.array(mol_coords, dtype=float)
    added_shift = 0.0

    current_min = minimum_pair_distance(coords, slab_coords)
    n = 0
    while current_min < min_sep and n < max_steps:
        coords = coords + normalize(z_dir) * step
        added_shift += step
        current_min = minimum_pair_distance(coords, slab_coords)
        n += 1

    return coords, added_shift, current_min

def combine_slab_and_adsorbate(slab_atoms, mol_symbols, mol_coords):
    ads = Atoms(
        symbols=mol_symbols,
        positions=np.array(mol_coords, dtype=float),
        cell=slab_atoms.cell,
        pbc=slab_atoms.pbc,
    )
    combined = slab_atoms.copy()
    combined += ads
    combined.set_cell(slab_atoms.cell)
    combined.set_pbc(slab_atoms.pbc)
    return combined

def place_adsorbate_pose(slab_atoms, row, mol_symbols, mol_coords, head_indices, tail_idx, pose_label):
    slab_coords = np.array(slab_atoms.get_positions(), dtype=float)
    x_dir, y_dir, z_dir = get_surface_basis_from_slab(slab_atoms)

    active_indices = select_active_site_indices(row, slab_atoms)

    prefer_dopant = (pose_label == "near_dopant_active_site")
    anchor_idx, anchor_kind = select_anchor_atom_index(
        slab_atoms=slab_atoms,
        active_indices=active_indices,
        row=row,
        prefer_dopant=prefer_dopant
    )

    anchor_xyz = slab_coords[anchor_idx].copy()
    start_distance = float(POSE_DISTANCES_A[pose_label])

    coords = np.array(mol_coords, dtype=float)
    head_indices = list(head_indices)
    head_centroid = coords[head_indices].mean(axis=0)
    tail_point = coords[tail_idx].copy()

    long_axis = tail_point - head_centroid
    if np.linalg.norm(long_axis) < 1e-8:
        long_axis = np.array([1.0, 0.0, 0.0])

    target_vec = get_pose_target_vector(pose_label, x_dir, y_dir, z_dir)

    if pose_label == "tail_down":
        ref_point = tail_point
    else:
        ref_point = head_centroid

    R = rotation_matrix_from_vectors(long_axis, target_vec)
    coords_rot = apply_rotation(coords, R, center=ref_point)

    head_centroid_rot = coords_rot[head_indices].mean(axis=0)
    tail_point_rot = coords_rot[tail_idx].copy()

    if pose_label == "tail_down":
        translation = anchor_xyz + normalize(z_dir) * start_distance - tail_point_rot
    else:
        translation = anchor_xyz + normalize(z_dir) * start_distance - head_centroid_rot

    coords_placed = coords_rot + translation

    # For flatter poses, ensure the lowest atom starts at least start_distance above the anchor z
    if pose_label in {"flat", "tilted"}:
        min_z = float(np.min(coords_placed[:, 2]))
        target_min_z = float(anchor_xyz[2] + start_distance)
        if min_z < target_min_z:
            coords_placed[:, 2] += (target_min_z - min_z)

    coords_final, added_shift, min_dist = shift_until_nonclashing(
        mol_coords=coords_placed,
        slab_coords=slab_coords,
        z_dir=z_dir,
        min_sep=MIN_ADSORBATE_SLAB_DISTANCE_A,
        step=COLLISION_SHIFT_STEP_A,
        max_steps=MAX_COLLISION_SHIFT_STEPS
    )

    head_centroid_final = coords_final[head_indices].mean(axis=0)

    if active_indices:
        active_positions = slab_coords[active_indices]
        diffs = active_positions - head_centroid_final[None, :]
        dists = np.sqrt(np.sum(diffs * diffs, axis=1))
        nearest_idx_local = int(np.argmin(dists))
        nearest_active_idx = int(active_indices[nearest_idx_local])
        nearest_active_dist = float(dists[nearest_idx_local])
    else:
        nearest_active_idx = int(anchor_idx)
        nearest_active_dist = float(np.linalg.norm(slab_coords[nearest_active_idx] - head_centroid_final))

    return {
        "coords_final": coords_final,
        "anchor_idx": int(anchor_idx),
        "anchor_kind": anchor_kind,
        "anchor_xyz": anchor_xyz,
        "nearest_active_idx": int(nearest_active_idx),
        "nearest_active_symbol": slab_atoms[nearest_active_idx].symbol,
        "nearest_active_xyz": slab_coords[nearest_active_idx].copy(),
        "nearest_active_dist_to_head_A": float(nearest_active_dist),
        "start_distance_input_A": float(start_distance),
        "collision_shift_added_A": float(added_shift),
        "min_adsorbate_slab_distance_A": float(min_dist),
        "active_indices_used": active_indices,
        "head_centroid_final": head_centroid_final,
    }

# --------------------------------------------------
# LOAD INPUT TABLES
# --------------------------------------------------
if not SLAB_META_PATH.exists():
    raise FileNotFoundError(f"Missing slab metadata file: {SLAB_META_PATH}")

if not PFAS_META_PATH.exists():
    raise FileNotFoundError(f"Missing PFAS metadata file: {PFAS_META_PATH}")

slab_df = pd.read_csv(SLAB_META_PATH)
pfas_df = pd.read_csv(PFAS_META_PATH)

# optional filters
if ONLY_DOPED_SLABS and "candidate_type" in slab_df.columns:
    slab_df = slab_df[slab_df["candidate_type"] == "doped"].copy()

if ONLY_EXPOSED_DOPANT_SLABS and "dopant_exposed_on_top" in slab_df.columns:
    slab_df = slab_df[pd.to_numeric(slab_df["dopant_exposed_on_top"], errors="coerce").fillna(0).astype(int) == 1].copy()

if MAX_SLABS is not None:
    slab_df = slab_df.head(MAX_SLABS).copy()

if MAX_PFAS is not None:
    pfas_df = pfas_df.head(MAX_PFAS).copy()

slab_df = slab_df.reset_index(drop=True)
pfas_df = pfas_df.reset_index(drop=True)

print("Slabs selected:", len(slab_df))
print("PFAS selected:", len(pfas_df))
print("Total planned placements:", len(slab_df) * len(pfas_df) * len(POSE_LABELS))

display_cols_slab = [c for c in [
    "candidate_type", "source_id", "parent_formula", "formula_label",
    "dopant", "miller_index", "termination_number", "slab_cif_path"
] if c in slab_df.columns]

display_cols_pfas = [c for c in [
    "label", "cid", "headgroup_type", "chain_length_tag", "geometry_source", "sdf_path", "xyz_path"
] if c in pfas_df.columns]

print("\nSlab preview:")
display(slab_df[display_cols_slab].head(10))

print("\nPFAS preview:")
display(pfas_df[display_cols_pfas].head(10))

# --------------------------------------------------
# MAIN LOOP
# --------------------------------------------------
placement_rows = []
failure_rows = []

for slab_i, slab_row in slab_df.iterrows():
    slab_cif_path = safe_text(slab_row.get("slab_cif_path", "")).strip()

    if not slab_cif_path or not Path(slab_cif_path).exists():
        failure_rows.append({
            "stage": "slab_load",
            "slab_index": slab_i,
            "pfas_index": None,
            "pose_label": None,
            "error": f"Missing slab CIF: {slab_cif_path}",
        })
        continue

    try:
        slab_atoms = load_slab_atoms(slab_cif_path)
    except Exception as e:
        failure_rows.append({
            "stage": "slab_load",
            "slab_index": slab_i,
            "pfas_index": None,
            "pose_label": None,
            "error": f"Could not read slab CIF: {e}",
        })
        continue

    slab_id = sanitize_name(
        f"{safe_text(slab_row.get('candidate_type', 'slab'))}_"
        f"{safe_text(slab_row.get('source_id', slab_i))}_"
        f"{safe_text(slab_row.get('miller_index', 'facet'))}_"
        f"term{safe_text(slab_row.get('termination_number', 0))}"
    )

    for pfas_i, pfas_row in pfas_df.iterrows():
        try:
            mol = load_pfas_geometry_and_topology(pfas_row)
            mol_symbols = list(mol["symbols"])
            mol_coords = np.array(mol["coords"], dtype=float)
            mol_bonds = list(mol["bonds"])
        except Exception as e:
            failure_rows.append({
                "stage": "pfas_load",
                "slab_index": slab_i,
                "pfas_index": pfas_i,
                "pose_label": None,
                "error": f"Could not load PFAS geometry: {e}",
            })
            continue

        pfas_label = safe_text(pfas_row.get("label", f"pfas_{pfas_i}"))
        pfas_cid = safe_text(pfas_row.get("cid", "NA"))
        pfas_id = sanitize_name(f"{pfas_label}_cid{pfas_cid}")

        try:
            head_indices = find_headgroup_atoms(
                symbols=mol_symbols,
                coords=mol_coords,
                bonds=mol_bonds,
                headgroup_type=safe_text(pfas_row.get("headgroup_type", "")),
            )
            tail_idx = find_tail_reference_atom(
                symbols=mol_symbols,
                coords=mol_coords,
                head_indices=head_indices,
            )
        except Exception as e:
            failure_rows.append({
                "stage": "pfas_head_tail_detection",
                "slab_index": slab_i,
                "pfas_index": pfas_i,
                "pose_label": None,
                "error": str(e),
            })
            continue

        for pose_label in POSE_LABELS:
            try:
                placed = place_adsorbate_pose(
                    slab_atoms=slab_atoms,
                    row=slab_row,
                    mol_symbols=mol_symbols,
                    mol_coords=mol_coords,
                    head_indices=head_indices,
                    tail_idx=tail_idx,
                    pose_label=pose_label,
                )

                coords_final = placed["coords_final"]
                combined = combine_slab_and_adsorbate(slab_atoms, mol_symbols, coords_final)

                placement_id = sanitize_name(f"{slab_id}__{pfas_id}__{pose_label}")
                xyz_path = PLACEMENT_XYZ_DIR / f"{placement_id}.xyz"
                cif_path = PLACEMENT_CIF_DIR / f"{placement_id}.cif"

                if SAVE_XYZ:
                    xyz_comment = (
                        f"placement_id={placement_id} | slab_id={slab_id} | pfas_id={pfas_id} | "
                        f"pose={pose_label} | anchor_idx={placed['anchor_idx']}"
                    )
                    write_xyz_manual(
                        symbols=combined.get_chemical_symbols(),
                        coords=combined.get_positions(),
                        xyz_path=xyz_path,
                        comment=xyz_comment
                    )

                cif_saved = None
                if SAVE_CIF:
                    try:
                        write(str(cif_path), combined)
                        cif_saved = str(cif_path)
                    except Exception:
                        cif_saved = None

                placement_rows.append({
                    "placement_id": placement_id,

                    "slab_row_index": int(slab_i),
                    "slab_id": slab_id,
                    "candidate_type": slab_row.get("candidate_type", None),
                    "source_id": slab_row.get("source_id", None),
                    "parent_material_id": slab_row.get("parent_material_id", None),
                    "parent_formula": slab_row.get("parent_formula", None),
                    "formula_label": slab_row.get("formula_label", None),
                    "dopant": slab_row.get("dopant", None),
                    "miller_index": slab_row.get("miller_index", None),
                    "termination_number": slab_row.get("termination_number", None),
                    "slab_cif_path": slab_cif_path,

                    "pfas_row_index": int(pfas_i),
                    "pfas_id": pfas_id,
                    "pfas_label": pfas_label,
                    "pfas_cid": pfas_row.get("cid", None),
                    "headgroup_type": pfas_row.get("headgroup_type", None),
                    "chain_length_tag": pfas_row.get("chain_length_tag", None),
                    "geometry_source": pfas_row.get("geometry_source", None),

                    "pose_label": pose_label,
                    "start_distance_input_A": placed["start_distance_input_A"],
                    "collision_shift_added_A": placed["collision_shift_added_A"],
                    "min_adsorbate_slab_distance_A": placed["min_adsorbate_slab_distance_A"],

                    "anchor_atom_index": placed["anchor_idx"],
                    "anchor_atom_symbol": slab_atoms[placed["anchor_idx"]].symbol,
                    "anchor_kind": placed["anchor_kind"],
                    "anchor_xyz_json": json.dumps(list(map(float, placed["anchor_xyz"]))),

                    "nearest_active_atom_index": placed["nearest_active_idx"],
                    "nearest_active_atom_symbol": placed["nearest_active_symbol"],
                    "nearest_active_xyz_json": json.dumps(list(map(float, placed["nearest_active_xyz"]))),
                    "nearest_active_dist_to_head_A": placed["nearest_active_dist_to_head_A"],

                    "headgroup_atom_indices_json": json.dumps([int(i) for i in head_indices]),
                    "tail_reference_atom_index": int(tail_idx),
                    "active_indices_used_json": json.dumps([int(i) for i in placed["active_indices_used"]]),
                    "head_centroid_final_xyz_json": json.dumps(list(map(float, placed["head_centroid_final"]))),

                    "combined_xyz_path": str(xyz_path) if SAVE_XYZ else None,
                    "combined_cif_path": cif_saved,
                })

            except Exception as e:
                failure_rows.append({
                    "stage": "placement",
                    "slab_index": int(slab_i),
                    "pfas_index": int(pfas_i),
                    "pose_label": pose_label,
                    "error": str(e),
                })

# --------------------------------------------------
# SAVE OUTPUTS
# --------------------------------------------------
placement_df = pd.DataFrame(placement_rows)
failure_df = pd.DataFrame(failure_rows)

placement_meta_path = PLACEMENT_DIR / "surface_pfas_placement_metadata.csv"
failure_path = PLACEMENT_DIR / "surface_pfas_placement_failures.csv"
summary_path = PLACEMENT_DIR / "surface_pfas_placement_summary.csv"

failure_df.to_csv(failure_path, index=False)

if placement_df.empty:
    raise RuntimeError(f"No placements were generated. Check: {failure_path}")

placement_df.to_csv(placement_meta_path, index=False)

summary_df = (
    placement_df.groupby(["pose_label", "pfas_label"], dropna=False)
    .agg(
        n_placements=("placement_id", "size"),
        mean_min_adsorbate_slab_distance_A=("min_adsorbate_slab_distance_A", "mean"),
        mean_nearest_active_dist_to_head_A=("nearest_active_dist_to_head_A", "mean"),
    )
    .reset_index()
    .sort_values(["pose_label", "pfas_label"])
)

summary_df.to_csv(summary_path, index=False)

# --------------------------------------------------
# DISPLAY
# --------------------------------------------------
print("\nSaved files:")
print(" -", placement_meta_path)
print(" -", failure_path)
print(" -", summary_path)
print(" -", PLACEMENT_XYZ_DIR)
print(" -", PLACEMENT_CIF_DIR)

print("\nPlacement count by pose:")
display(
    placement_df.groupby("pose_label")
    .size()
    .reset_index(name="n_placements")
)

print("\nPlacement summary preview:")
display(summary_df.head(20))

print("\nPlacement metadata preview:")
preview_cols = [
    "placement_id",
    "slab_id",
    "pfas_id",
    "pose_label",
    "start_distance_input_A",
    "collision_shift_added_A",
    "min_adsorbate_slab_distance_A",
    "nearest_active_atom_index",
    "nearest_active_atom_symbol",
    "combined_xyz_path",
]
display(placement_df[preview_cols].head(25))

if len(failure_df) > 0:
    print("\nFailures:")
    display(failure_df.head(25))

# ============================================
# 15) COMPETITOR ION / FOULING SELECTIVITY NOTEBOOK
# ============================================
# Goal:
# Add common water interferents (Na+, Cl-, OH-, sulfate, carbonate, etc.)
# and score whether each candidate captures PFAS more strongly than
# background salt / mineral junk.
#
# Main outputs:
# - results/competitor_species_library.csv
# - results/candidate_competitor_binding_table.csv
# - results/candidate_competitor_summary.csv
# - results/pfas_pair_selectivity_table.csv
#
# Notes:
# - This version is made to plug directly into the CURRENT workflow.
# - It starts from the PFAS-material pair ranking table.
# - Later, once I build explicit slab+adsorbate placement files, I can
#   replace the heuristic competitor-binding block with actual placement energies.

!pip -q install pandas numpy matplotlib

import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

PAIR_TABLE_CANDIDATES = [
    RESULTS_DIR / "pfas_material_pair_rankings.csv",
    RESULTS_DIR / "pfas_overall_top_material_pairs.csv",
    RESULTS_DIR / "operation_ares_final_rankings.csv",
]

# ----------------------------
# HELPERS
# ----------------------------
def choose_existing_path(paths):
    for p in paths:
        if p.exists():
            return p
    return None

def safe_text_col(frame, col, default="unknown"):
    if col in frame.columns:
        return frame[col].fillna(default).astype(str)
    return pd.Series([default] * len(frame), index=frame.index, dtype=object)

def safe_num_col(frame, col, default=np.nan):
    if col in frame.columns:
        return pd.to_numeric(frame[col], errors="coerce")
    return pd.Series([default] * len(frame), index=frame.index, dtype=float)

def first_existing_col(frame, candidates):
    for c in candidates:
        if c in frame.columns:
            return c
    return None

def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smin == smax:
        return pd.Series(np.ones(len(series)) * 0.5, index=series.index, dtype=float)
    return (s - smin) / (smax - smin)

def inverse_minmax_scale(series):
    return 1.0 - minmax_scale(series)

def build_candidate_label(frame):
    if "candidate_label" in frame.columns:
        return safe_text_col(frame, "candidate_label", default="candidate")
    formula = safe_text_col(frame, "formula", default="")
    material_id = safe_text_col(frame, "material_id", default="")
    dopant = safe_text_col(frame, "dopant", default="none")

    base = np.where(
        (formula != "") & (material_id != ""),
        formula + " (" + material_id + ")",
        np.where(formula != "", formula, material_id)
    )
    base = pd.Series(base, index=frame.index).astype(str)

    doped_mask = ~dopant.str.lower().isin(["none", "nan", "host", "undoped", ""])
    base = np.where(doped_mask, base + " [" + dopant + "-doped]", base)
    return pd.Series(base, index=frame.index).astype(str)

def build_host_family(frame):
    if "host_family" in frame.columns:
        return safe_text_col(frame, "host_family", default="unknown")
    formula = safe_text_col(frame, "formula", default="")
    out = []
    for f in formula:
        fl = str(f).lower()
        if "ti" in fl and "o" in fl:
            out.append("titania_family")
        elif "ga" in fl and "o" in fl:
            out.append("gallium_oxide_family")
        elif "zn" in fl and "o" in fl:
            out.append("zinc_oxide_family")
        elif "sn" in fl and "o" in fl:
            out.append("tin_oxide_family")
        elif "in" in fl and "o" in fl:
            out.append("indium_oxide_family")
        elif "al" in fl and "o" in fl:
            out.append("alumina_family")
        else:
            out.append("unknown")
    return pd.Series(out, index=frame.index, dtype=object)

def host_family_anion_modifier(host_family):
    fam = str(host_family).lower()
    mapping = {
        "titania_family": 1.00,
        "gallium_oxide_family": 0.96,
        "zinc_oxide_family": 0.91,
        "tin_oxide_family": 0.90,
        "indium_oxide_family": 0.94,
        "alumina_family": 0.86,
        "mixed_metal_oxide": 0.95,
    }
    return mapping.get(fam, 0.88)

def host_family_cation_modifier(host_family):
    fam = str(host_family).lower()
    mapping = {
        "titania_family": 0.88,
        "gallium_oxide_family": 0.90,
        "zinc_oxide_family": 0.97,
        "tin_oxide_family": 0.92,
        "indium_oxide_family": 0.89,
        "alumina_family": 0.96,
        "mixed_metal_oxide": 0.93,
    }
    return mapping.get(fam, 0.90)

def host_family_neutral_modifier(host_family):
    fam = str(host_family).lower()
    mapping = {
        "titania_family": 0.84,
        "gallium_oxide_family": 0.82,
        "zinc_oxide_family": 0.78,
        "tin_oxide_family": 0.80,
        "indium_oxide_family": 0.81,
        "alumina_family": 0.76,
        "mixed_metal_oxide": 0.82,
    }
    return mapping.get(fam, 0.80)

def dopant_anion_modifier(dopant):
    d = str(dopant).strip()
    if d.lower() in ["none", "nan", "host", "undoped", ""]:
        return 0.92
    mapping = {
        "Ga": 1.00,
        "Zn": 0.96,
        "Cu": 0.98,
        "In": 0.93,
        "Sn": 0.91,
        "Ti": 0.92,
        "Al": 0.89,
    }
    return mapping.get(d, 0.92)

def dopant_cation_modifier(dopant):
    d = str(dopant).strip()
    if d.lower() in ["none", "nan", "host", "undoped", ""]:
        return 0.92
    mapping = {
        "Ga": 0.91,
        "Zn": 1.00,
        "Cu": 0.98,
        "In": 0.91,
        "Sn": 0.95,
        "Ti": 0.91,
        "Al": 0.99,
    }
    return mapping.get(d, 0.93)

def dopant_neutral_modifier(dopant):
    d = str(dopant).strip()
    if d.lower() in ["none", "nan", "host", "undoped", ""]:
        return 0.85
    mapping = {
        "Ga": 0.90,
        "Zn": 0.84,
        "Cu": 0.88,
        "In": 0.86,
        "Sn": 0.83,
        "Ti": 0.82,
        "Al": 0.80,
    }
    return mapping.get(d, 0.85)

def species_class_multiplier(species_class):
    mapping = {
        "simple_cation": 0.62,
        "simple_anion": 0.68,
        "oxyanion": 1.00,
        "hydroxide": 0.88,
        "neutral_cluster": 0.55,
    }
    return mapping.get(species_class, 0.75)

# ----------------------------
# LOAD MAIN PAIR TABLE
# ----------------------------
pair_path = choose_existing_path(PAIR_TABLE_CANDIDATES)
if pair_path is None:
    raise FileNotFoundError(
        "Missing pair table. Expected one of:\n"
        " - results/pfas_material_pair_rankings.csv\n"
        " - results/pfas_overall_top_material_pairs.csv\n"
        " - results/operation_ares_final_rankings.csv"
    )

pair_df = pd.read_csv(pair_path)
print("Loaded pair table:", pair_path)
print("Rows:", len(pair_df))

pair_df = pair_df.copy()
pair_df["candidate_label"] = build_candidate_label(pair_df)
pair_df["host_family"] = build_host_family(pair_df)
pair_df["dopant"] = safe_text_col(pair_df, "dopant", default="none")
pair_df["candidate_type"] = safe_text_col(pair_df, "candidate_type", default="candidate")
pair_df["label"] = safe_text_col(pair_df, "label", default="unknown_pfas")
pair_df["parent_material_id"] = safe_text_col(pair_df, "parent_material_id", default="")
pair_df["material_id"] = safe_text_col(pair_df, "material_id", default="")

# Detect usable columns from earlier steps
capture_col = first_existing_col(pair_df, [
    "capture_score",
    "capture_score_with_selectivity",
    "net_score",
    "total_pair_score",
    "total_pair_score_with_selectivity",
    "operation_ares_reactor_score",
])
destruction_col = first_existing_col(pair_df, [
    "destruction_score",
    "destruction_score_with_selectivity",
    "blade_score",
    "total_pair_score",
    "total_pair_score_with_selectivity",
    "operation_ares_reactor_score",
])
total_score_col = first_existing_col(pair_df, [
    "total_pair_score",
    "total_pair_score_with_selectivity",
    "operation_ares_reactor_score",
    "net_score",
])

if capture_col is None:
    raise ValueError("Could not find a usable PFAS binding / capture score column.")
if total_score_col is None:
    raise ValueError("Could not find a usable total score column.")

pair_df["pfas_binding_score"] = safe_num_col(pair_df, capture_col)
pair_df["destruction_score_used"] = safe_num_col(pair_df, destruction_col, default=np.nan)
pair_df["total_score_used"] = safe_num_col(pair_df, total_score_col)

# Fill missing material-level descriptors as safely as possible
pair_df["material_capture_strength_used"] = safe_num_col(pair_df, "material_capture_strength", default=np.nan)
pair_df["material_destruction_strength_used"] = safe_num_col(pair_df, "material_destruction_strength", default=np.nan)
pair_df["structure_fingerprint_score_used"] = safe_num_col(pair_df, "structure_fingerprint_score", default=0.5)
pair_df["band_gap_score_norm_used"] = safe_num_col(pair_df, "band_gap_score_norm", default=0.5)
pair_df["stability_score_norm_used"] = safe_num_col(pair_df, "stability_score_norm", default=0.5)
pair_df["site_count_score_norm_used"] = safe_num_col(pair_df, "site_count_score_norm", default=0.5)
pair_df["base_material_score_norm_used"] = safe_num_col(pair_df, "base_material_score_norm", default=np.nan)
pair_df["is_doped_flag_used"] = safe_num_col(pair_df, "is_doped_flag", default=np.nan)

# Fallbacks if earlier columns are missing
if pair_df["material_capture_strength_used"].isna().all():
    pair_df["material_capture_strength_used"] = minmax_scale(pair_df["pfas_binding_score"])
else:
    pair_df["material_capture_strength_used"] = pair_df["material_capture_strength_used"].fillna(
        minmax_scale(pair_df["pfas_binding_score"])
    )

if pair_df["material_destruction_strength_used"].isna().all():
    pair_df["material_destruction_strength_used"] = minmax_scale(pair_df["destruction_score_used"].fillna(pair_df["total_score_used"]))
else:
    pair_df["material_destruction_strength_used"] = pair_df["material_destruction_strength_used"].fillna(
        minmax_scale(pair_df["destruction_score_used"].fillna(pair_df["total_score_used"]))
    )

if pair_df["base_material_score_norm_used"].isna().all():
    pair_df["base_material_score_norm_used"] = minmax_scale(pair_df["total_score_used"])
else:
    pair_df["base_material_score_norm_used"] = pair_df["base_material_score_norm_used"].fillna(
        minmax_scale(pair_df["total_score_used"])
    )

if pair_df["is_doped_flag_used"].isna().all():
    pair_df["is_doped_flag_used"] = (~pair_df["dopant"].str.lower().isin(["none", "nan", "host", "undoped", ""])).astype(float)
else:
    pair_df["is_doped_flag_used"] = pair_df["is_doped_flag_used"].fillna(
        (~pair_df["dopant"].str.lower().isin(["none", "nan", "host", "undoped", ""])).astype(float)
    )

# ----------------------------
# BUILD MATERIAL-LEVEL SUMMARY
# ----------------------------
material_summary = (
    pair_df.groupby(
        ["candidate_label", "candidate_type", "host_family", "dopant", "parent_material_id", "material_id"],
        as_index=False
    ).agg(
        mean_pfas_binding_score=("pfas_binding_score", "mean"),
        best_pfas_binding_score=("pfas_binding_score", "max"),
        mean_total_score=("total_score_used", "mean"),
        material_capture_strength=("material_capture_strength_used", "mean"),
        material_destruction_strength=("material_destruction_strength_used", "mean"),
        structure_fingerprint_score=("structure_fingerprint_score_used", "mean"),
        band_gap_score_norm=("band_gap_score_norm_used", "mean"),
        stability_score_norm=("stability_score_norm_used", "mean"),
        site_count_score_norm=("site_count_score_norm_used", "mean"),
        base_material_score_norm=("base_material_score_norm_used", "mean"),
        is_doped_flag=("is_doped_flag_used", "mean"),
    )
)

# Tendencies toward unwanted interferent binding
material_summary["anion_binding_tendency"] = (
    0.34 * material_summary["material_capture_strength"]
    + 0.18 * material_summary["structure_fingerprint_score"]
    + 0.16 * material_summary["stability_score_norm"]
    + 0.12 * material_summary["base_material_score_norm"]
    + 0.10 * material_summary["band_gap_score_norm"]
    + 0.10 * material_summary["is_doped_flag"]
)

material_summary["cation_binding_tendency"] = (
    0.25 * material_summary["material_capture_strength"]
    + 0.21 * material_summary["material_destruction_strength"]
    + 0.16 * material_summary["structure_fingerprint_score"]
    + 0.14 * material_summary["stability_score_norm"]
    + 0.12 * material_summary["site_count_score_norm"]
    + 0.12 * material_summary["is_doped_flag"]
)

material_summary["neutral_binding_tendency"] = (
    0.30 * material_summary["material_capture_strength"]
    + 0.22 * material_summary["structure_fingerprint_score"]
    + 0.18 * material_summary["stability_score_norm"]
    + 0.15 * material_summary["site_count_score_norm"]
    + 0.15 * material_summary["base_material_score_norm"]
)

# ----------------------------
# COMPETITOR / FOULING SPECIES LIBRARY
# ----------------------------
competitor_rows = [
    {
        "species_name": "sodium",
        "species_label": "Na+",
        "charge": +1,
        "charge_type": "cation",
        "species_class": "simple_cation",
        "relative_abundance_weight": 0.95,
        "charge_density_factor": 0.35,
        "hydration_penalty": 0.90,
        "screening_factor": 0.35,
        "fouling_factor": 0.35,
    },
    {
        "species_name": "chloride",
        "species_label": "Cl-",
        "charge": -1,
        "charge_type": "anion",
        "species_class": "simple_anion",
        "relative_abundance_weight": 0.95,
        "charge_density_factor": 0.30,
        "hydration_penalty": 0.75,
        "screening_factor": 0.40,
        "fouling_factor": 0.30,
    },
    {
        "species_name": "hydroxide",
        "species_label": "OH-",
        "charge": -1,
        "charge_type": "anion",
        "species_class": "hydroxide",
        "relative_abundance_weight": 0.70,
        "charge_density_factor": 0.65,
        "hydration_penalty": 0.80,
        "screening_factor": 0.60,
        "fouling_factor": 0.55,
    },
    {
        "species_name": "sulfate",
        "species_label": "SO4^2-",
        "charge": -2,
        "charge_type": "anion",
        "species_class": "oxyanion",
        "relative_abundance_weight": 0.78,
        "charge_density_factor": 0.96,
        "hydration_penalty": 0.92,
        "screening_factor": 0.94,
        "fouling_factor": 0.90,
    },
    {
        "species_name": "carbonate",
        "species_label": "CO3^2-",
        "charge": -2,
        "charge_type": "anion",
        "species_class": "oxyanion",
        "relative_abundance_weight": 0.68,
        "charge_density_factor": 0.90,
        "hydration_penalty": 0.86,
        "screening_factor": 0.88,
        "fouling_factor": 0.85,
    },
    {
        "species_name": "bicarbonate",
        "species_label": "HCO3-",
        "charge": -1,
        "charge_type": "anion",
        "species_class": "oxyanion",
        "relative_abundance_weight": 0.72,
        "charge_density_factor": 0.72,
        "hydration_penalty": 0.82,
        "screening_factor": 0.76,
        "fouling_factor": 0.70,
    },
    {
        "species_name": "calcium",
        "species_label": "Ca2+",
        "charge": +2,
        "charge_type": "cation",
        "species_class": "simple_cation",
        "relative_abundance_weight": 0.62,
        "charge_density_factor": 0.85,
        "hydration_penalty": 0.88,
        "screening_factor": 0.86,
        "fouling_factor": 0.82,
    },
    {
        "species_name": "magnesium",
        "species_label": "Mg2+",
        "charge": +2,
        "charge_type": "cation",
        "species_class": "simple_cation",
        "relative_abundance_weight": 0.62,
        "charge_density_factor": 0.92,
        "hydration_penalty": 0.93,
        "screening_factor": 0.88,
        "fouling_factor": 0.84,
    },
    {
        "species_name": "water_cluster",
        "species_label": "(H2O)4",
        "charge": 0,
        "charge_type": "neutral",
        "species_class": "neutral_cluster",
        "relative_abundance_weight": 1.00,
        "charge_density_factor": 0.10,
        "hydration_penalty": 0.20,
        "screening_factor": 0.25,
        "fouling_factor": 0.20,
    },
]

competitors_df = pd.DataFrame(competitor_rows)

# ----------------------------
# MATERIAL x COMPETITOR TABLE
# ----------------------------
material_summary["__join_key"] = 1
competitors_df["__join_key"] = 1
comp_df = material_summary.merge(competitors_df, on="__join_key", how="inner").drop(columns="__join_key")

comp_df["host_family_anion_modifier"] = comp_df["host_family"].apply(host_family_anion_modifier)
comp_df["host_family_cation_modifier"] = comp_df["host_family"].apply(host_family_cation_modifier)
comp_df["host_family_neutral_modifier"] = comp_df["host_family"].apply(host_family_neutral_modifier)

comp_df["dopant_anion_modifier"] = comp_df["dopant"].apply(dopant_anion_modifier)
comp_df["dopant_cation_modifier"] = comp_df["dopant"].apply(dopant_cation_modifier)
comp_df["dopant_neutral_modifier"] = comp_df["dopant"].apply(dopant_neutral_modifier)

comp_df["species_class_multiplier"] = comp_df["species_class"].apply(species_class_multiplier)

# accessibility gets smaller when hydration penalty is strong
comp_df["accessibility_factor"] = 1.0 - 0.45 * comp_df["hydration_penalty"]

# choose the correct material tendency for each competitor
comp_df["base_competitor_binding"] = np.select(
    [
        comp_df["charge_type"].eq("anion"),
        comp_df["charge_type"].eq("cation"),
        comp_df["charge_type"].eq("neutral"),
    ],
    [
        comp_df["anion_binding_tendency"],
        comp_df["cation_binding_tendency"],
        comp_df["neutral_binding_tendency"],
    ],
    default=0.5
)

comp_df["family_modifier"] = np.select(
    [
        comp_df["charge_type"].eq("anion"),
        comp_df["charge_type"].eq("cation"),
        comp_df["charge_type"].eq("neutral"),
    ],
    [
        comp_df["host_family_anion_modifier"],
        comp_df["host_family_cation_modifier"],
        comp_df["host_family_neutral_modifier"],
    ],
    default=0.90
)

comp_df["dopant_modifier"] = np.select(
    [
        comp_df["charge_type"].eq("anion"),
        comp_df["charge_type"].eq("cation"),
        comp_df["charge_type"].eq("neutral"),
    ],
    [
        comp_df["dopant_anion_modifier"],
        comp_df["dopant_cation_modifier"],
        comp_df["dopant_neutral_modifier"],
    ],
    default=0.90
)

comp_df["competitor_binding_raw"] = (
    comp_df["base_competitor_binding"]
    * comp_df["family_modifier"]
    * comp_df["dopant_modifier"]
    * comp_df["species_class_multiplier"]
    * comp_df["accessibility_factor"]
    * (
        0.42
        + 0.28 * comp_df["charge_density_factor"]
        + 0.18 * comp_df["screening_factor"]
        + 0.12 * comp_df["fouling_factor"]
    )
)

# abundance-weighted binding: how much this species matters in real water
comp_df["competitor_binding_weighted"] = (
    comp_df["competitor_binding_raw"]
    * comp_df["relative_abundance_weight"]
)

# scaled 0-10 version for direct subtraction against PFAS binding scores
comp_df["competitor_binding_score_0to10"] = 10.0 * minmax_scale(comp_df["competitor_binding_weighted"])

# ----------------------------
# AGGREGATE COMPETITOR PENALTIES PER MATERIAL
# ----------------------------
material_comp_summary = (
    comp_df.groupby(
        ["candidate_label", "candidate_type", "host_family", "dopant", "parent_material_id", "material_id"],
        as_index=False
    ).agg(
        mean_competitor_binding_raw=("competitor_binding_raw", "mean"),
        total_competitor_binding_weighted=("competitor_binding_weighted", "sum"),
        mean_competitor_binding_score_0to10=("competitor_binding_score_0to10", "mean"),
        salt_binding_score=("competitor_binding_score_0to10", lambda s: s[comp_df.loc[s.index, "species_class"].isin(["simple_cation", "simple_anion"])].mean()),
        foulant_binding_score=("competitor_binding_score_0to10", lambda s: s[comp_df.loc[s.index, "species_class"].isin(["oxyanion", "hydroxide", "neutral_cluster"])].mean()),
    )
)

material_comp_summary["salt_binding_score"] = material_comp_summary["salt_binding_score"].fillna(
    material_comp_summary["mean_competitor_binding_score_0to10"]
)
material_comp_summary["foulant_binding_score"] = material_comp_summary["foulant_binding_score"].fillna(
    material_comp_summary["mean_competitor_binding_score_0to10"]
)

material_comp_summary["competition_penalty_norm"] = minmax_scale(
    material_comp_summary["total_competitor_binding_weighted"]
)
material_comp_summary["selectivity_resilience_score"] = 1.0 - material_comp_summary["competition_penalty_norm"]

# ----------------------------
# MERGE BACK TO PFAS-PAIR TABLE
# ----------------------------
selectivity_df = pair_df.merge(
    material_comp_summary[
        [
            "candidate_label",
            "salt_binding_score",
            "foulant_binding_score",
            "mean_competitor_binding_score_0to10",
            "competition_penalty_norm",
            "selectivity_resilience_score",
        ]
    ],
    on="candidate_label",
    how="left"
)

# PFAS-specific sensitivity to background competition
# smaller / lighter PFAS are often harder to selectively keep over background ions
if "carbon_count" in selectivity_df.columns:
    selectivity_df["carbon_score_norm"] = minmax_scale(selectivity_df["carbon_count"])
else:
    selectivity_df["carbon_score_norm"] = 0.5

if "molecular_weight" in selectivity_df.columns:
    selectivity_df["mw_score_norm"] = minmax_scale(selectivity_df["molecular_weight"])
else:
    selectivity_df["mw_score_norm"] = 0.5

if "is_long_chain" in selectivity_df.columns:
    selectivity_df["long_chain_flag"] = (
        selectivity_df["is_long_chain"].astype(str).str.lower().isin(["true", "1", "yes"])
    ).astype(float)
else:
    selectivity_df["long_chain_flag"] = 0.5

selectivity_df["pfas_competition_sensitivity"] = (
    0.45 * (1.0 - selectivity_df["carbon_score_norm"])
    + 0.35 * (1.0 - selectivity_df["long_chain_flag"])
    + 0.20 * (1.0 - selectivity_df["mw_score_norm"])
)

# Final scores requested by the project step
selectivity_df["salt_binding_score_adjusted"] = (
    selectivity_df["salt_binding_score"]
    * (0.75 + 0.25 * selectivity_df["pfas_competition_sensitivity"])
)

selectivity_df["foulant_binding_score_adjusted"] = (
    selectivity_df["foulant_binding_score"]
    * (0.75 + 0.25 * selectivity_df["pfas_competition_sensitivity"])
)

selectivity_df["background_binding_score"] = (
    0.65 * selectivity_df["salt_binding_score_adjusted"]
    + 0.35 * selectivity_df["foulant_binding_score_adjusted"]
)

# This is the main quantity I asked for:
# PFAS_binding_score - salt/mineral-junk binding score
selectivity_df["selectivity_margin"] = (
    selectivity_df["pfas_binding_score"]
    - selectivity_df["background_binding_score"]
)

# Optional combined score that still keeps destruction in the picture
destruction_fallback = selectivity_df["destruction_score_used"].copy()
destruction_fallback = destruction_fallback.fillna(selectivity_df["total_score_used"] * 0.5)

selectivity_df["selective_capture_score"] = np.clip(selectivity_df["selectivity_margin"], 0, 10)
selectivity_df["selective_total_score"] = np.clip(
    0.65 * selectivity_df["selective_capture_score"]
    + 0.35 * destruction_fallback,
    0,
    10
)

# Ranking
selectivity_df = selectivity_df.sort_values(
    by=["label", "selective_total_score", "selectivity_margin", "pfas_binding_score"],
    ascending=[True, False, False, False]
).reset_index(drop=True)

selectivity_df["rank_within_pfas_selectivity"] = (
    selectivity_df.groupby("label")["selective_total_score"]
    .rank(method="first", ascending=False)
)
selectivity_df["overall_rank_selectivity"] = (
    selectivity_df["selective_total_score"]
    .rank(method="first", ascending=False)
)

# ----------------------------
# SAVE OUTPUTS
# ----------------------------
competitor_species_path = RESULTS_DIR / "competitor_species_library.csv"
competing_table_path = RESULTS_DIR / "candidate_competitor_binding_table.csv"
material_summary_path = RESULTS_DIR / "candidate_competitor_summary.csv"
pair_selectivity_path = RESULTS_DIR / "pfas_pair_selectivity_table.csv"

competitors_df.to_csv(competitor_species_path, index=False)
comp_df.to_csv(competing_table_path, index=False)
material_comp_summary.to_csv(material_summary_path, index=False)
selectivity_df.to_csv(pair_selectivity_path, index=False)

print("\nSaved:")
print(" -", competitor_species_path)
print(" -", competing_table_path)
print(" -", material_summary_path)
print(" -", pair_selectivity_path)

# ----------------------------
# DISPLAY TABLES
# ----------------------------
print("\nCompetitor species library:")
display(competitors_df)

print("\nCandidate-level competitor summary:")
display(
    material_comp_summary.sort_values("competition_penalty_norm", ascending=True)
)

show_cols = [
    "overall_rank_selectivity",
    "label",
    "rank_within_pfas_selectivity",
    "candidate_label",
    "candidate_type",
    "dopant",
    "pfas_binding_score",
    "salt_binding_score_adjusted",
    "foulant_binding_score_adjusted",
    "background_binding_score",
    "selectivity_margin",
    "selective_total_score",
]
show_cols = [c for c in show_cols if c in selectivity_df.columns]

print("\nTop PFAS-material pairs after competitor-ion / fouling selectivity:")
display(
    selectivity_df.sort_values("selective_total_score", ascending=False).head(30)[show_cols]
)

# ----------------------------
# PLOT 1: Candidate competition penalty
# ----------------------------
plot1 = material_comp_summary.sort_values("competition_penalty_norm", ascending=True).copy()
plt.figure(figsize=(10, 6))
plt.barh(plot1["candidate_label"], plot1["competition_penalty_norm"])
plt.xlabel("Competition penalty (lower is better)")
plt.ylabel("Candidate")
plt.title("Competition penalty from salt / mineral interferents")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 2: Top selective PFAS-material pairs
# ----------------------------
plot2 = selectivity_df.sort_values("selective_total_score", ascending=False).head(15).copy()
plot2["pair_label"] = plot2["label"] + " | " + plot2["candidate_label"]
plt.figure(figsize=(11, 7))
plt.barh(plot2["pair_label"][::-1], plot2["selective_total_score"][::-1])
plt.xlabel("Selective total score")
plt.ylabel("PFAS | candidate")
plt.title("Top PFAS-material pairs after salt / fouling selectivity")
plt.tight_layout()
plt.show()

# ----------------------------
# PLOT 3: Best candidate before vs after selectivity
# ----------------------------
best_before = (
    pair_df.sort_values(["label", "pfas_binding_score"], ascending=[True, False])
    .groupby("label", as_index=False)
    .head(1)
    [["label", "candidate_label", "pfas_binding_score"]]
    .rename(columns={
        "candidate_label": "best_candidate_before",
        "pfas_binding_score": "best_binding_before",
    })
)

best_after = (
    selectivity_df.sort_values(["label", "selective_total_score"], ascending=[True, False])
    .groupby("label", as_index=False)
    .head(1)
    [["label", "candidate_label", "selective_total_score"]]
    .rename(columns={
        "candidate_label": "best_candidate_after",
        "selective_total_score": "best_score_after",
    })
)

before_after = best_before.merge(best_after, on="label", how="inner")

print("\nBest candidate before vs after competitor-ion selectivity:")
display(before_after)

# ============================================
# STEP 16) GEOMETRY OPTIMIZATION / RELAXATION
# LOCAL VSCode / JUPYTER VERSION + RESUME MODE
# MAC/WINDOWS PATH FIX INCLUDED
# DIRECT LOCAL/GOOGLE-DRIVE-COMPATIBLE OUTPUT
# Manual ASE <-> pymatgen conversion
# Uses pymatgen Structure for CHGNet prediction
# Uses ASE Atoms for CHGNet relaxation
# ============================================

print("Step 16 cell started...")

# -------- Environment setup --------
import sys
import subprocess
import warnings
warnings.filterwarnings("ignore")

print("Installing/upgrading packages...")
subprocess.check_call([
    sys.executable, "-m", "pip", "install", "--upgrade",
    "chgnet==0.4.2",
    "numpy==1.26.4",
    "pandas==2.2.3",
    "ase==3.23.0",
    "pymatgen==2024.11.13",
    "torch",
    "h5py"
])
print("Package install finished.")

import importlib
importlib.invalidate_caches()

# -------- Imports --------
from pathlib import Path
import os
import re
import json
import shutil
import traceback
import platform
import importlib.metadata as importlib_metadata

import numpy as np
import pandas as pd
from IPython.display import display

from ase import Atoms
from ase.io.formats import read, write

from pymatgen.core import Structure, Lattice
from pymatgen.io.ase import AseAtomsAdaptor

import torch
from chgnet.model import CHGNet, StructOptimizer

try:
    import chgnet, ase
    print("chgnet version:", getattr(chgnet, "__version__", "unknown"))
    print("ase version:", getattr(ase, "__version__", "unknown"))
    try:
        print("pymatgen version:", importlib_metadata.version("pymatgen"))
    except Exception:
        print("pymatgen version:", "unknown")
except Exception:
    pass

# --------------------------------------------------
# LOCAL PROJECT ROOT / PATH FIX
# --------------------------------------------------
# Set this to the folder ABOVE results/ and data/.
# Based on the logs, the current project root is:
# /Users/ethan/Downloads
#
# If you later move everything into Google Drive, change this to that folder.
LOCAL_PROJECT_ROOT = r"C:\Users\Ethan\Downloads"

# Optional extra mirror-copy target at the very end.
FINAL_SYNC_COPY_DIR = None

# --------------------------------------------------
# RUNTIME ROOT
# --------------------------------------------------
BASE_DIR = Path(LOCAL_PROJECT_ROOT).expanduser().resolve()

if not BASE_DIR.exists():
    raise FileNotFoundError(
        "LOCAL_PROJECT_ROOT does not exist. Edit LOCAL_PROJECT_ROOT near the top "
        f"of this script. Current value: {BASE_DIR}"
    )

RESULTS_DIR = BASE_DIR / "results"
DATA_DIR = BASE_DIR / "data"
PROCESSED_DIR = DATA_DIR / "processed"

print("Using project root:", BASE_DIR)
print("results exists    :", RESULTS_DIR.exists())
print("data exists       :", DATA_DIR.exists())

def first_existing(*paths):
    for p in paths:
        if p is None:
            continue
        p = Path(p)
        if p.exists():
            return p
    return None

def find_anywhere(root, filename):
    root = Path(root)
    matches = list(root.rglob(filename))
    return matches[0] if matches else None

# --------------------------------------------------
# INPUT FILE PATHS
# --------------------------------------------------
STEP12_SLAB_META_PATH = first_existing(
    RESULTS_DIR / "surface_slabs" / "surface_slab_metadata.csv",
    BASE_DIR / "surface_slabs" / "surface_slab_metadata.csv",
    find_anywhere(BASE_DIR, "surface_slab_metadata.csv"),
)

STEP13_PFAS_META_PATH = first_existing(
    PROCESSED_DIR / "pfas_big10_library_metadata.csv",
    BASE_DIR / "data" / "processed" / "pfas_big10_library_metadata.csv",
    BASE_DIR / "pfas_big10_library_metadata.csv",
    find_anywhere(BASE_DIR, "pfas_big10_library_metadata.csv"),
)

STEP14_PLACEMENT_META_PATH = first_existing(
    RESULTS_DIR / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv",
    BASE_DIR / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv",
    find_anywhere(BASE_DIR, "surface_pfas_placement_metadata.csv"),
)

STEP10_TOP_CANDIDATES_PATH = first_existing(
    RESULTS_DIR / "final_top_candidates.csv",
    BASE_DIR / "final_top_candidates.csv",
    find_anywhere(BASE_DIR, "final_top_candidates.csv"),
)

STEP11_SHORTLIST_PATH = first_existing(
    RESULTS_DIR / "top20_material_shortlist_with_dopants.csv",
    BASE_DIR / "top20_material_shortlist_with_dopants.csv",
    find_anywhere(BASE_DIR, "top20_material_shortlist_with_dopants.csv"),
)

# --------------------------------------------------
# SETTINGS
# --------------------------------------------------
RESET_PREVIOUS_STEP16 = False
SKIP_ALREADY_DONE = True

# IMPORTANT:
# - A task now counts as "done" only if it previously finished with success=True AND converged=True.
# - Non-converged attempts are retried within this run and are NOT written to the main Step 16 output tables.
# - If you want to completely wipe old Step 16 CSVs/logs from the earlier buggy run, set
#   RESET_PREVIOUS_STEP16 = True for one cleanup rerun, then switch it back to False afterward.
ONLY_SKIP_IF_SUCCESS_AND_CONVERGED = True
WRITE_ONLY_CONVERGED_TO_MAIN_OUTPUTS = True

FAST_MODE = False
RELAX_COMBINED = True
RELAX_SLABS = True
RELAX_PFAS = True

MAX_TOP_SLABS = None
MAX_PFAS = None
MAX_COMBINED = None
REPRESENTATIVE_PFAS = None

ONE_POSE_PER_SLAB_PFAS = True
POSE_PRIORITY = [
    "near_dopant_active_site",
    "head_group_down",
    "tilted",
    "flat",
    "tail_down",
]

PRIMARY_FMAX = 0.08
PRIMARY_STEPS = 180
RETRY_FMAX = 0.12
RETRY_STEPS = 240
FINAL_RETRY_FMAX = 0.15
FINAL_RETRY_STEPS = 360

DESORBED_DISTANCE_CUTOFF_A = 4.50
WEAKLY_BOUND_DISTANCE_CUTOFF_A = 3.20
MOLECULE_VACUUM_PADDING_A = 12.0

MAX_ATOMS_COMBINED_FAST = 220
MAX_ATOMS_SLAB_FAST = 180
MAX_ATOMS_PFAS_FAST = 90

# Standard Step 16 output locations
STEP16_DIR = RESULTS_DIR / "step16_fast_relaxation"
STEP16_SYSTEM_LOG_DIR = STEP16_DIR / "system_logs"

COMBINED_RELAX_DIR = RESULTS_DIR / "surface_pfas_relaxations"
COMBINED_XYZ_DIR = COMBINED_RELAX_DIR / "xyz"
COMBINED_CIF_DIR = COMBINED_RELAX_DIR / "cif"

SLAB_RELAX_DIR = RESULTS_DIR / "surface_slab_relaxations"
SLAB_XYZ_DIR = SLAB_RELAX_DIR / "xyz"
SLAB_CIF_DIR = SLAB_RELAX_DIR / "cif"

PFAS_RELAX_DIR = RESULTS_DIR / "pfas_relaxations"
PFAS_XYZ_DIR = PFAS_RELAX_DIR / "xyz"

for folder in [
    STEP16_DIR, STEP16_SYSTEM_LOG_DIR,
    COMBINED_RELAX_DIR, COMBINED_XYZ_DIR, COMBINED_CIF_DIR,
    SLAB_RELAX_DIR, SLAB_XYZ_DIR, SLAB_CIF_DIR,
    PFAS_RELAX_DIR, PFAS_XYZ_DIR,
]:
    folder.mkdir(parents=True, exist_ok=True)

STATUS_CSV_PATH = STEP16_DIR / "step16_status_table.csv"
FAIL_CSV_PATH = STEP16_DIR / "step16_failures.csv"
CHECKPOINT_JSON_PATH = STEP16_DIR / "step16_checkpoint.json"

COMBINED_CSV_PATH = COMBINED_RELAX_DIR / "relaxed_surface_pfas_metadata.csv"
SLAB_CSV_PATH = SLAB_RELAX_DIR / "relaxed_slab_energies.csv"
PFAS_CSV_PATH = PFAS_RELAX_DIR / "pfas_relaxed_energies.csv"

# --------------------------------------------------
# HELPERS
# --------------------------------------------------
def safe_text(x, default=""):
    if x is None:
        return default
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    return str(x)

def sanitize_name(text):
    text = safe_text(text, default="item")
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_.")
    return text or "item"

def load_csv_if_exists(path):
    if path is None:
        return pd.DataFrame()
    path = Path(path)
    if path.exists():
        return pd.read_csv(path)
    return pd.DataFrame()

def series_is_true(s):
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "yes", "y"])

def write_csv_atomic(df, path):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    df.to_csv(tmp, index=False)
    tmp.replace(path)

def save_json_atomic(obj, path):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)
    tmp.replace(path)

def to_numpy(x):
    if hasattr(x, "detach"):
        x = x.detach()
    if hasattr(x, "cpu"):
        x = x.cpu()
    return np.array(x, dtype=float)

def to_float(x):
    arr = to_numpy(x)
    return float(arr.reshape(-1)[0])

def ensure_atoms_object(obj, context="structure"):
    if isinstance(obj, Atoms):
        return obj
    raise TypeError(f"{context} is not an ASE Atoms object. Got: {type(obj)}")

def write_xyz_manual(atoms, path, comment=""):
    syms = atoms.get_chemical_symbols()
    coords = atoms.get_positions()
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"{len(syms)}\n")
        f.write(comment + "\n")
        for s, (x, y, z) in zip(syms, coords):
            f.write(f"{s:2s} {x: .8f} {y: .8f} {z: .8f}\n")

def save_structure(atoms, xyz_path=None, cif_path=None, comment=""):
    if xyz_path is not None:
        write_xyz_manual(atoms, xyz_path, comment=comment)
    if cif_path is not None:
        try:
            write(str(cif_path), atoms)
        except Exception:
            pass

def detect_existing_path(*candidates):
    for c in candidates:
        if not c:
            continue

        s = str(c).strip()
        raw = Path(s)

        if raw.exists():
            return raw

        rel = BASE_DIR / s
        if rel.exists():
            return rel

        if s.startswith("/content/results/"):
            remap = BASE_DIR / "results" / s[len("/content/results/"):]
            if remap.exists():
                return remap

        if s.startswith("/content/data/"):
            remap = BASE_DIR / "data" / s[len("/content/data/"):]
            if remap.exists():
                return remap

        for prefix in ["./results/", "results/"]:
            if s.startswith(prefix):
                remap = BASE_DIR / "results" / s[len(prefix):]
                if remap.exists():
                    return remap

        for prefix in ["./data/", "data/"]:
            if s.startswith(prefix):
                remap = BASE_DIR / "data" / s[len(prefix):]
                if remap.exists():
                    return remap

        fallback = BASE_DIR / Path(s).name
        if fallback.exists():
            return fallback

    return None

def read_structure_any(path):
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix == ".traj":
        return read(str(path), index=-1, format="traj")
    if suffix in {".vasp", ".poscar"} or path.name.startswith("POSCAR"):
        return read(str(path), format="vasp")
    if suffix == ".cif":
        return read(str(path), format="cif")
    if suffix == ".xyz":
        return read(str(path), format="xyz")
    if suffix == ".sdf":
        return read(str(path), format="sdf")
    return read(str(path))

def prepare_molecule_box(atoms, padding=MOLECULE_VACUUM_PADDING_A):
    atoms = ensure_atoms_object(atoms, "molecule").copy()
    pos = atoms.get_positions()
    mins = pos.min(axis=0)
    maxs = pos.max(axis=0)
    span = np.maximum(maxs - mins, 1.0)
    cell = span + 2.0 * padding
    atoms.set_cell(np.diag(cell))
    atoms.set_pbc([False, False, False])
    atoms.center()
    return atoms

def make_pfas_id_from_row(row):
    label = safe_text(row.get("label", row.get("pfas_label", "pfas")), default="pfas")
    cid = safe_text(row.get("cid", row.get("pfas_cid", "NA")), default="NA")
    return sanitize_name(f"{label}_cid{cid}")

def ensure_pfas_id(df):
    if "pfas_id" not in df.columns:
        df = df.copy()
        df["pfas_id"] = df.apply(make_pfas_id_from_row, axis=1)
    return df

def make_slab_id_from_row(row):
    if safe_text(row.get("slab_id", "")):
        return sanitize_name(row.get("slab_id"))
    candidate_type = safe_text(row.get("candidate_type", "slab"), default="slab")
    source_id = safe_text(row.get("source_id", row.get("parent_material_id", "unknown")), default="unknown")
    miller = safe_text(row.get("miller_index", "facet"), default="facet")
    term = safe_text(row.get("termination_number", 0), default="0")
    return sanitize_name(f"{candidate_type}_{source_id}_{miller}_term{term}")

def ensure_slab_id(df):
    if "slab_id" not in df.columns:
        df = df.copy()
        df["slab_id"] = df.apply(make_slab_id_from_row, axis=1)
    return df

def pose_rank(label):
    try:
        return POSE_PRIORITY.index(safe_text(label))
    except ValueError:
        return len(POSE_PRIORITY)

def compute_max_force_from_forces(forces):
    forces = to_numpy(forces)
    norms = np.sqrt((forces ** 2).sum(axis=1))
    return float(np.max(norms))

def min_group_distance(atoms, idx_a, idx_b):
    if idx_a is None or idx_b is None or len(idx_a) == 0 or len(idx_b) == 0:
        return np.nan
    d = atoms.get_all_distances(mic=True)
    return float(np.min(d[np.ix_(idx_a, idx_b)]))

def group_com(atoms, idx):
    if idx is None or len(idx) == 0:
        return np.array([np.nan, np.nan, np.nan], dtype=float)
    return atoms[idx].get_center_of_mass()

def classify_adsorption_state(initial_atoms, final_atoms, ads_idx, slab_idx):
    if ads_idx is None or slab_idx is None or len(ads_idx) == 0 or len(slab_idx) == 0:
        return {
            "adsorption_state": "not_applicable",
            "adsorbate_stayed_adsorbed": np.nan,
            "initial_min_adsorbate_surface_distance_A": np.nan,
            "final_min_adsorbate_surface_distance_A": np.nan,
            "adsorbate_com_displacement_A": np.nan,
        }

    d0 = min_group_distance(initial_atoms, ads_idx, slab_idx)
    d1 = min_group_distance(final_atoms, ads_idx, slab_idx)
    com0 = group_com(initial_atoms, ads_idx)
    com1 = group_com(final_atoms, ads_idx)
    com_disp = float(np.linalg.norm(com1 - com0))

    if np.isnan(d1):
        state = "unknown"
        stayed = np.nan
    elif d1 > DESORBED_DISTANCE_CUTOFF_A:
        state = "popped_off"
        stayed = False
    elif d1 > WEAKLY_BOUND_DISTANCE_CUTOFF_A:
        state = "weakly_bound"
        stayed = True
    else:
        state = "adsorbed"
        stayed = True

    return {
        "adsorption_state": state,
        "adsorbate_stayed_adsorbed": stayed,
        "initial_min_adsorbate_surface_distance_A": d0,
        "final_min_adsorbate_surface_distance_A": d1,
        "adsorbate_com_displacement_A": com_disp,
    }

def infer_partition_for_combined(task, atoms):
    slab_ref = detect_existing_path(task.get("slab_reference_path", ""))
    if slab_ref is not None:
        try:
            slab_atoms = read_structure_any(slab_ref)
            n_slab = len(slab_atoms)
            if 0 < n_slab < len(atoms):
                slab_idx = list(range(n_slab))
                ads_idx = list(range(n_slab, len(atoms)))
                return slab_idx, ads_idx
        except Exception:
            pass

    src = task.get("source_row", {})
    for key in ["slab_atom_count", "n_slab_atoms"]:
        if key in src:
            try:
                n_slab = int(float(src[key]))
                if 0 < n_slab < len(atoms):
                    slab_idx = list(range(n_slab))
                    ads_idx = list(range(n_slab, len(atoms)))
                    return slab_idx, ads_idx
            except Exception:
                pass

    return None, None

def make_material_key_from_row(row):
    parts = [
        safe_text(row.get("material_id", row.get("parent_material_id", ""))),
        safe_text(row.get("formula", row.get("parent_formula", row.get("formula_label", "")))),
        safe_text(row.get("dopant", "")),
    ]
    return "|".join([p for p in parts if p]).lower()

def dedupe_tasks(tasks):
    seen = set()
    out = []
    for task in tasks:
        key = (task.get("task_type"), task.get("system_id"))
        if key not in seen:
            seen.add(key)
            out.append(task)
    return out

def write_task_log(task, payload):
    log_path = STEP16_SYSTEM_LOG_DIR / f"{sanitize_name(task['system_id'])}.json"
    payload = dict(payload)
    payload["system_id"] = task["system_id"]
    payload["task_type"] = task["task_type"]
    save_json_atomic(payload, log_path)
    return log_path

# --------------------------------------------------
# MANUAL ASE <-> pymatgen CONVERSION
# --------------------------------------------------
def ase_atoms_to_pmg_structure(atoms, is_molecule=False):
    atoms = ensure_atoms_object(atoms, "input atoms").copy()

    if is_molecule:
        atoms = prepare_molecule_box(atoms)

    cell = np.array(atoms.get_cell(), dtype=float)
    if cell.shape != (3, 3) or abs(np.linalg.det(cell)) < 1e-8:
        atoms = prepare_molecule_box(atoms)
        cell = np.array(atoms.get_cell(), dtype=float)

    species = list(atoms.get_chemical_symbols())
    coords = np.array(atoms.get_positions(), dtype=float)
    lattice = Lattice(cell)

    structure = Structure(
        lattice=lattice,
        species=species,
        coords=coords,
        coords_are_cartesian=True,
    )
    return structure, atoms

def pmg_structure_to_ase_atoms(structure):
    symbols = []
    for site in structure:
        specie = getattr(site, "specie", None)
        if specie is not None and hasattr(specie, "symbol"):
            symbols.append(specie.symbol)
        else:
            symbols.append(str(site.species_string))

    positions = np.array(structure.cart_coords, dtype=float)
    cell = np.array(structure.lattice.matrix, dtype=float)

    atoms = Atoms(
        symbols=symbols,
        positions=positions,
        cell=cell,
        pbc=[True, True, True],
    )
    return atoms

# --------------------------------------------------
# CHGNet / pymatgen compatibility patch
# --------------------------------------------------
def _safe_a2a_get_structure(atoms, cls=None, **cls_kwargs):
    atoms = ensure_atoms_object(atoms, "AseAtomsAdaptor input").copy()

    cell = np.array(atoms.get_cell(), dtype=float)
    is_bad_cell = (
        cell.shape != (3, 3)
        or not np.isfinite(cell).all()
        or abs(np.linalg.det(cell)) < 1e-8
    )
    is_molecule = (not np.any(atoms.get_pbc())) or is_bad_cell

    if is_molecule:
        atoms = prepare_molecule_box(atoms)
        cell = np.array(atoms.get_cell(), dtype=float)

    return Structure(
        lattice=Lattice(cell),
        species=list(atoms.get_chemical_symbols()),
        coords=np.array(atoms.get_positions(), dtype=float),
        coords_are_cartesian=True,
    )

AseAtomsAdaptor.get_structure = staticmethod(_safe_a2a_get_structure)
print("Applied CHGNet/pymatgen ASE conversion compatibility patch.")

# --------------------------------------------------
# VALIDATE REQUIRED INPUTS
# --------------------------------------------------
required_inputs = {
    "STEP12_SLAB_META_PATH": STEP12_SLAB_META_PATH,
    "STEP13_PFAS_META_PATH": STEP13_PFAS_META_PATH,
    "STEP14_PLACEMENT_META_PATH": STEP14_PLACEMENT_META_PATH,
}
for name, path in required_inputs.items():
    if path is None or not Path(path).exists():
        raise FileNotFoundError(f"Missing required input for Step 16: {name} -> {path}")

print("Step 12 slab metadata    :", STEP12_SLAB_META_PATH)
print("Step 13 PFAS metadata    :", STEP13_PFAS_META_PATH)
print("Step 14 placement meta   :", STEP14_PLACEMENT_META_PATH)
print("Optional Step 10 file    :", STEP10_TOP_CANDIDATES_PATH)
print("Optional Step 11 file    :", STEP11_SHORTLIST_PATH)
print("Writing outputs under    :", RESULTS_DIR)

# --------------------------------------------------
# RESET OLD OUTPUTS
# --------------------------------------------------
if RESET_PREVIOUS_STEP16:
    for p in [
        STATUS_CSV_PATH, FAIL_CSV_PATH, CHECKPOINT_JSON_PATH,
        COMBINED_CSV_PATH, SLAB_CSV_PATH, PFAS_CSV_PATH
    ]:
        if p.exists():
            p.unlink()

    if STEP16_SYSTEM_LOG_DIR.exists():
        shutil.rmtree(STEP16_SYSTEM_LOG_DIR)
    STEP16_SYSTEM_LOG_DIR.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# LOAD INPUTS
# --------------------------------------------------
placement_df = pd.read_csv(STEP14_PLACEMENT_META_PATH)
pfas_df = pd.read_csv(STEP13_PFAS_META_PATH)
slab_meta_df = load_csv_if_exists(STEP12_SLAB_META_PATH)
top_candidates_df = load_csv_if_exists(STEP10_TOP_CANDIDATES_PATH)
shortlist_df = load_csv_if_exists(STEP11_SHORTLIST_PATH)

placement_df = ensure_pfas_id(placement_df)
pfas_df = ensure_pfas_id(pfas_df)
placement_df = ensure_slab_id(placement_df)
if not slab_meta_df.empty:
    slab_meta_df = ensure_slab_id(slab_meta_df)

# --------------------------------------------------
# SELECTION LOGIC
# --------------------------------------------------
selected_material_keys = set()
for df in [top_candidates_df, shortlist_df]:
    if df.empty:
        continue
    for _, row in df.iterrows():
        selected_material_keys.add(make_material_key_from_row(row))

if selected_material_keys:
    placement_keys = placement_df.apply(make_material_key_from_row, axis=1)
    mask = placement_keys.isin(selected_material_keys)
    if mask.any():
        placement_df = placement_df.loc[mask].copy()

if REPRESENTATIVE_PFAS:
    reps = {x.upper() for x in REPRESENTATIVE_PFAS}
    pfas_label_col = "pfas_label" if "pfas_label" in placement_df.columns else "label"
    mask = placement_df[pfas_label_col].astype(str).str.upper().isin(reps)
    if mask.any():
        placement_df = placement_df.loc[mask].copy()
        pfas_df = pfas_df.loc[pfas_df["label"].astype(str).str.upper().isin(reps)].copy()

if ONE_POSE_PER_SLAB_PFAS and not placement_df.empty:
    work = placement_df.copy()
    pose_col = "pose_label" if "pose_label" in work.columns else "site"
    dist_col = "min_adsorbate_slab_distance_A" if "min_adsorbate_slab_distance_A" in work.columns else None
    work["pose_rank"] = work[pose_col].map(pose_rank).fillna(len(POSE_PRIORITY)).astype(int)
    if dist_col is not None and dist_col in work.columns:
        work["distance_rank"] = pd.to_numeric(work.get(dist_col), errors="coerce").fillna(999.0)
    else:
        work["distance_rank"] = 999.0
    work = work.sort_values(["slab_id", "pfas_id", "pose_rank", "distance_rank"])
    placement_df = work.groupby(["slab_id", "pfas_id"], as_index=False).head(1).copy()

if MAX_TOP_SLABS is not None and not placement_df.empty:
    keep_slab_ids = (
        placement_df.groupby("slab_id")
        .size()
        .sort_values(ascending=False)
        .head(int(MAX_TOP_SLABS))
        .index
    )
    placement_df = placement_df[placement_df["slab_id"].isin(keep_slab_ids)].copy()

if MAX_PFAS is not None and not placement_df.empty:
    keep_pf = (
        placement_df.groupby("pfas_id")
        .size()
        .sort_values(ascending=False)
        .head(int(MAX_PFAS))
        .index
    )
    placement_df = placement_df[placement_df["pfas_id"].isin(set(keep_pf))].copy()
    pfas_df = pfas_df[pfas_df["pfas_id"].isin(set(keep_pf))].copy()

if MAX_COMBINED is not None and len(placement_df) > int(MAX_COMBINED):
    placement_df = placement_df.head(int(MAX_COMBINED)).copy()

selected_slab_ids = set(placement_df["slab_id"]) if not placement_df.empty else set()
selected_pfas_ids = set(placement_df["pfas_id"]) if not placement_df.empty else set()

if not slab_meta_df.empty and selected_slab_ids:
    slab_input_df = slab_meta_df[slab_meta_df["slab_id"].isin(selected_slab_ids)].copy()
else:
    slab_cols = [c for c in [
        "slab_id", "candidate_type", "source_id", "parent_material_id", "parent_formula",
        "formula_label", "dopant", "miller_index", "termination_number", "slab_cif_path", "slab_xyz_path"
    ] if c in placement_df.columns]
    slab_input_df = placement_df[slab_cols].drop_duplicates().copy() if slab_cols else pd.DataFrame()

pfas_df = pfas_df[pfas_df["pfas_id"].isin(selected_pfas_ids)].copy() if selected_pfas_ids else pfas_df.head(0).copy()

print("\nPRE-QUEUE INPUT SUMMARY")
print("Combined systems available :", len(placement_df))
print("Unique slabs available     :", len(slab_input_df))
print("PFAS available             :", len(pfas_df))

# --------------------------------------------------
# BUILD TASKS
# --------------------------------------------------
def make_combined_tasks(df):
    tasks = []
    for _, row in df.iterrows():
        structure_path = detect_existing_path(row.get("combined_cif_path"), row.get("combined_xyz_path"))
        slab_path = detect_existing_path(row.get("slab_cif_path"), row.get("slab_xyz_path"))
        if structure_path is None:
            continue

        pfas_label_value = row.get("pfas_label", row.get("label", ""))

        tasks.append({
            "task_type": "combined",
            "system_id": sanitize_name(row.get("placement_id", f"{row.get('slab_id','slab')}__{row.get('pfas_id','pfas')}")),
            "placement_id": safe_text(row.get("placement_id")),
            "slab_id": safe_text(row.get("slab_id")),
            "pfas_id": safe_text(row.get("pfas_id")),
            "pfas_label": safe_text(pfas_label_value),
            "material_id": safe_text(row.get("parent_material_id", row.get("material_id"))),
            "formula": safe_text(row.get("parent_formula", row.get("formula_label", row.get("formula")))),
            "dopant": safe_text(row.get("dopant")),
            "site": safe_text(row.get("pose_label", row.get("site"))),
            "structure_path": str(structure_path),
            "slab_reference_path": str(slab_path) if slab_path is not None else "",
            "source_row": row.to_dict(),
        })
    return dedupe_tasks(tasks)

def make_slab_tasks(df):
    tasks = []
    for _, row in df.iterrows():
        structure_path = detect_existing_path(row.get("slab_cif_path"), row.get("slab_xyz_path"))
        if structure_path is None:
            continue
        tasks.append({
            "task_type": "slab",
            "system_id": sanitize_name(row.get("slab_id")),
            "placement_id": "",
            "slab_id": safe_text(row.get("slab_id")),
            "pfas_id": "",
            "pfas_label": "",
            "material_id": safe_text(row.get("parent_material_id", row.get("material_id"))),
            "formula": safe_text(row.get("parent_formula", row.get("formula_label", row.get("formula")))),
            "dopant": safe_text(row.get("dopant")),
            "site": safe_text(row.get("miller_index")),
            "structure_path": str(structure_path),
            "slab_reference_path": str(structure_path),
            "source_row": row.to_dict(),
        })
    return dedupe_tasks(tasks)

def make_pfas_tasks(df):
    tasks = []
    for _, row in df.iterrows():
        structure_path = detect_existing_path(row.get("xyz_path"), row.get("sdf_path"))
        if structure_path is None:
            continue
        tasks.append({
            "task_type": "pfas",
            "system_id": sanitize_name(row.get("pfas_id")),
            "placement_id": "",
            "slab_id": "",
            "pfas_id": safe_text(row.get("pfas_id")),
            "pfas_label": safe_text(row.get("label", row.get("pfas_label"))),
            "material_id": "",
            "formula": safe_text(row.get("molecular_formula", row.get("formula"))),
            "dopant": "",
            "site": safe_text(row.get("headgroup_type")),
            "structure_path": str(structure_path),
            "slab_reference_path": "",
            "source_row": row.to_dict(),
        })
    return dedupe_tasks(tasks)

combined_tasks = make_combined_tasks(placement_df) if RELAX_COMBINED else []
slab_tasks = make_slab_tasks(slab_input_df) if RELAX_SLABS else []
pfas_tasks = make_pfas_tasks(pfas_df) if RELAX_PFAS else []

def filter_large_tasks(tasks):
    out = []
    skipped = []
    for task in tasks:
        try:
            atoms = read_structure_any(task["structure_path"])
            n = len(atoms)
            task["n_atoms_initial"] = int(n)
            if FAST_MODE:
                if task["task_type"] == "combined" and n > MAX_ATOMS_COMBINED_FAST:
                    task["skip_reason"] = f"too_many_atoms_for_fast_mode ({n})"
                    skipped.append(task)
                    continue
                if task["task_type"] == "slab" and n > MAX_ATOMS_SLAB_FAST:
                    task["skip_reason"] = f"too_many_atoms_for_fast_mode ({n})"
                    skipped.append(task)
                    continue
                if task["task_type"] == "pfas" and n > MAX_ATOMS_PFAS_FAST:
                    task["skip_reason"] = f"too_many_atoms_for_fast_mode ({n})"
                    skipped.append(task)
                    continue
            out.append(task)
        except Exception as e:
            task["skip_reason"] = f"read_failed_before_queue: {e}"
            skipped.append(task)
    return dedupe_tasks(out), dedupe_tasks(skipped)

combined_tasks, skipped_combined = filter_large_tasks(combined_tasks)
slab_tasks, skipped_slabs = filter_large_tasks(slab_tasks)
pfas_tasks, skipped_pfas = filter_large_tasks(pfas_tasks)

all_tasks = combined_tasks + slab_tasks + pfas_tasks
all_skipped = skipped_combined + skipped_slabs + skipped_pfas

print("\nPOST-READ FULL QUEUE")
print("Combined readable :", len(combined_tasks))
print("Slabs readable    :", len(slab_tasks))
print("PFAS readable     :", len(pfas_tasks))
print("Skipped prequeue  :", len(all_skipped))
print("Total queued      :", len(all_tasks))

# --------------------------------------------------
# CHGNet BACKEND INIT
# --------------------------------------------------
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
print("\nInitializing CHGNet once for the full batch ...")

try:
    CHGNET_MODEL = CHGNet.load(use_device=DEVICE)
except TypeError:
    CHGNET_MODEL = CHGNet.load()

try:
    CHGNET_RELAXER = StructOptimizer(
        model=CHGNET_MODEL,
        optimizer_class="FIRE",
        use_device=DEVICE,
        on_isolated_atoms="warn",
    )
except TypeError:
    try:
        CHGNET_RELAXER = StructOptimizer(model=CHGNET_MODEL, use_device=DEVICE)
    except TypeError:
        CHGNET_RELAXER = StructOptimizer(model=CHGNET_MODEL)

RELAXER_ENGINE_NAME = "chgnet_structoptimizer"
print("Detected backend:", RELAXER_ENGINE_NAME, "on", DEVICE)

# --------------------------------------------------
# CHGNet PREDICTION / RELAXATION HELPERS
# --------------------------------------------------
def pred_get(pred, *keys):
    for k in keys:
        if isinstance(pred, dict) and k in pred:
            return pred[k]
    raise KeyError(
        f"None of keys {keys} found in prediction output "
        f"keys={list(pred.keys()) if isinstance(pred, dict) else type(pred)}"
    )

def ase_atoms_to_chgnet_structure(atoms, is_molecule=False):
    structure, prepared_atoms = ase_atoms_to_pmg_structure(atoms, is_molecule=is_molecule)
    return structure, prepared_atoms

def predict_total_energy_and_fmax(atoms, is_molecule=False):
    structure, prepared_atoms = ase_atoms_to_chgnet_structure(atoms, is_molecule=is_molecule)
    pred = CHGNET_MODEL.predict_structure(structure)

    energy_value = pred_get(pred, "e", "energy")
    forces_value = pred_get(pred, "f", "forces")

    energy_per_atom = to_float(energy_value)
    total_energy = energy_per_atom * len(structure)
    max_force = compute_max_force_from_forces(forces_value)

    return float(total_energy), float(max_force), structure, prepared_atoms

def extract_final_atoms_from_relax_result(result):
    if result is None:
        raise RuntimeError("Relaxation result is None")

    if isinstance(result, dict) and "final_atoms" in result:
        return ensure_atoms_object(result["final_atoms"], "final_atoms")

    if isinstance(result, dict) and "final_structure" in result:
        return pmg_structure_to_ase_atoms(result["final_structure"])

    traj = result.get("trajectory", None) if isinstance(result, dict) else None
    if traj is not None:
        if hasattr(traj, "atoms") and len(traj.atoms) > 0:
            return ensure_atoms_object(traj.atoms[-1], "trajectory.atoms[-1]")
        if hasattr(traj, "structures") and len(traj.structures) > 0:
            return pmg_structure_to_ase_atoms(traj.structures[-1])

    raise KeyError("Could not extract final relaxed atoms from CHGNet result")

def relax_with_structoptimizer(atoms, is_molecule=False, fmax=PRIMARY_FMAX, steps=PRIMARY_STEPS):
    atoms = ensure_atoms_object(atoms, "input atoms").copy()

    initial_energy, _, _, prepared_atoms = predict_total_energy_and_fmax(
        atoms, is_molecule=is_molecule
    )

    try:
        result = CHGNET_RELAXER.relax(
            prepared_atoms,
            fmax=float(fmax),
            steps=int(steps),
            relax_cell=False,
            verbose=False,
            assign_magmoms=False,
        )
    except TypeError:
        try:
            result = CHGNET_RELAXER.relax(
                prepared_atoms,
                fmax=float(fmax),
                steps=int(steps),
                relax_cell=False,
                verbose=False,
            )
        except TypeError:
            result = CHGNET_RELAXER.relax(
                prepared_atoms,
                fmax=float(fmax),
                steps=int(steps),
            )

    final_atoms = extract_final_atoms_from_relax_result(result)

    final_energy = np.nan
    traj = result.get("trajectory", None) if isinstance(result, dict) else None
    if traj is not None and hasattr(traj, "energies") and len(traj.energies) > 0:
        try:
            final_energy = float(traj.energies[-1])
        except Exception:
            final_energy = np.nan

    pred_final_energy, final_fmax, _, _ = predict_total_energy_and_fmax(
        final_atoms, is_molecule=is_molecule
    )
    if np.isnan(final_energy):
        final_energy = pred_final_energy

    converged = bool(final_fmax <= float(fmax) + 1e-8)

    return {
        "atoms": final_atoms,
        "initial_energy_eV": float(initial_energy),
        "final_energy_eV": float(final_energy),
        "final_fmax_eV_A": float(final_fmax),
        "converged": converged,
        "engine": "chgnet_structoptimizer",
    }

def build_attempt_plan(task):
    return [
        {"method": "structoptimizer", "fmax": PRIMARY_FMAX, "steps": PRIMARY_STEPS, "label": "primary"},
        {"method": "structoptimizer", "fmax": RETRY_FMAX, "steps": RETRY_STEPS, "label": "retry_looser"},
        {"method": "structoptimizer", "fmax": FINAL_RETRY_FMAX, "steps": FINAL_RETRY_STEPS, "label": "final_retry"},
    ]

def output_paths_for_task(task):
    sid = sanitize_name(task["system_id"])
    if task["task_type"] == "combined":
        return COMBINED_XYZ_DIR / f"{sid}.xyz", COMBINED_CIF_DIR / f"{sid}.cif"
    if task["task_type"] == "slab":
        return SLAB_XYZ_DIR / f"{sid}.xyz", SLAB_CIF_DIR / f"{sid}.cif"
    return PFAS_XYZ_DIR / f"{sid}.xyz", None

def select_input_atoms(task):
    atoms = read_structure_any(task["structure_path"])
    atoms = ensure_atoms_object(atoms, f"{task['system_id']} input atoms")
    return atoms

# --------------------------------------------------
# SMOKE TEST BEFORE FULL QUEUE
# --------------------------------------------------
print("\nRunning Step 16 smoke test before full queue ...")

def _get_smoke_test_task():
    if len(combined_tasks) > 0:
        return combined_tasks[0]
    if len(slab_tasks) > 0:
        return slab_tasks[0]
    if len(pfas_tasks) > 0:
        return pfas_tasks[0]
    return None

_smoke_task = _get_smoke_test_task()
if _smoke_task is None:
    raise RuntimeError("No readable tasks available for Step 16 smoke test.")

try:
    smoke_atoms = select_input_atoms(_smoke_task)
    smoke_is_molecule = (_smoke_task["task_type"] == "pfas")

    smoke_energy, smoke_fmax, smoke_struct, smoke_prepared_atoms = predict_total_energy_and_fmax(
        smoke_atoms, is_molecule=smoke_is_molecule
    )

    try:
        _ = CHGNET_RELAXER.relax(
            smoke_prepared_atoms,
            fmax=0.20,
            steps=2,
            relax_cell=False,
            verbose=False,
            assign_magmoms=False,
        )
    except TypeError:
        try:
            _ = CHGNET_RELAXER.relax(
                smoke_prepared_atoms,
                fmax=0.20,
                steps=2,
                relax_cell=False,
                verbose=False,
            )
        except TypeError:
            _ = CHGNET_RELAXER.relax(smoke_prepared_atoms, fmax=0.20, steps=2)

    print(
        f"Smoke test passed | task={_smoke_task['system_id']} | "
        f"E={smoke_energy:.6f} eV | max|F|={smoke_fmax:.6f} eV/A"
    )
except Exception as e:
    raise RuntimeError(f"Step 16 smoke test failed before queue execution: {e}")

# --------------------------------------------------
# OUTPUT / RESUME TABLES
# --------------------------------------------------
status_df = load_csv_if_exists(STATUS_CSV_PATH)
fail_df = load_csv_if_exists(FAIL_CSV_PATH)
combined_out_df = load_csv_if_exists(COMBINED_CSV_PATH)
slab_out_df = load_csv_if_exists(SLAB_CSV_PATH)
pfas_out_df = load_csv_if_exists(PFAS_CSV_PATH)

done_ids = set()
if SKIP_ALREADY_DONE and not status_df.empty and "system_id" in status_df.columns:
    ok_mask = series_is_true(status_df["success"])
    if ONLY_SKIP_IF_SUCCESS_AND_CONVERGED and "converged" in status_df.columns:
        ok_mask = ok_mask & series_is_true(status_df["converged"])
    done_ids = set(status_df.loc[ok_mask, "system_id"].astype(str))

def append_status(row):
    global status_df
    status_df = pd.concat([status_df, pd.DataFrame([row])], ignore_index=True)
    write_csv_atomic(status_df, STATUS_CSV_PATH)

def append_failure(row):
    global fail_df
    fail_df = pd.concat([fail_df, pd.DataFrame([row])], ignore_index=True)
    write_csv_atomic(fail_df, FAIL_CSV_PATH)

def append_energy_row(row, task_type):
    global combined_out_df, slab_out_df, pfas_out_df
    if task_type == "combined":
        combined_out_df = pd.concat([combined_out_df, pd.DataFrame([row])], ignore_index=True)
        write_csv_atomic(combined_out_df, COMBINED_CSV_PATH)
    elif task_type == "slab":
        slab_out_df = pd.concat([slab_out_df, pd.DataFrame([row])], ignore_index=True)
        write_csv_atomic(slab_out_df, SLAB_CSV_PATH)
    elif task_type == "pfas":
        pfas_out_df = pd.concat([pfas_out_df, pd.DataFrame([row])], ignore_index=True)
        write_csv_atomic(pfas_out_df, PFAS_CSV_PATH)

for task in all_skipped:
    row = {
        "system_id": task["system_id"],
        "task_type": task["task_type"],
        "material_id": task.get("material_id", ""),
        "pfas_name": task.get("pfas_label", ""),
        "site": task.get("site", ""),
        "dopant": task.get("dopant", ""),
        "success": False,
        "error_message": task["skip_reason"],
        "final_energy_eV": np.nan,
        "output_file_path": "",
        "calculator_backend": "",
        "calculator_device": DEVICE,
        "converged": False,
        "relaxation_attempt": "prequeue_skip",
    }
    append_status(row)
    append_failure(row)

# --------------------------------------------------
# MAIN RELAXATION LOOP
# --------------------------------------------------
def run_one_attempt(task, attempt):
    atoms0 = select_input_atoms(task)
    is_molecule = task["task_type"] == "pfas"

    if attempt["method"] == "structoptimizer":
        relax_out = relax_with_structoptimizer(
            atoms0,
            is_molecule=is_molecule,
            fmax=attempt["fmax"],
            steps=attempt["steps"],
        )
    else:
        raise ValueError(f"Unknown attempt method: {attempt['method']}")

    final_atoms = ensure_atoms_object(relax_out["atoms"], "final_atoms")

    slab_idx, ads_idx = (None, None)
    if task["task_type"] == "combined":
        slab_idx, ads_idx = infer_partition_for_combined(task, atoms0)

    ads_state = classify_adsorption_state(atoms0, final_atoms, ads_idx, slab_idx)
    xyz_out, cif_out = output_paths_for_task(task)

    result = {
        "task_type": task["task_type"],
        "system_id": task["system_id"],
        "placement_id": task["placement_id"],
        "slab_id": task["slab_id"],
        "pfas_id": task["pfas_id"],
        "pfas_label": task["pfas_label"],
        "material_id": task["material_id"],
        "formula": task["formula"],
        "dopant": task["dopant"],
        "site": task["site"],
        "structure_path": task["structure_path"],
        "relaxed_xyz_path": str(xyz_out),
        "relaxed_cif_path": str(cif_out) if cif_out is not None else "",
        "output_file_path": str(xyz_out),
        "calculator_backend": "chgnet",
        "calculator_device": DEVICE,
        "relax_engine": relax_out["engine"],
        "success": bool(relax_out["converged"]),
        "converged": bool(relax_out["converged"]),
        "initial_energy_eV": float(relax_out["initial_energy_eV"]),
        "final_energy_eV": float(relax_out["final_energy_eV"]),
        "energy_eV": float(relax_out["final_energy_eV"]),
        "energy_change_eV": float(relax_out["final_energy_eV"] - relax_out["initial_energy_eV"]),
        "final_fmax_eV_A": float(relax_out["final_fmax_eV_A"]),
        "n_atoms": int(len(final_atoms)),
        "adsorption_state": ads_state["adsorption_state"],
        "adsorbate_stayed_adsorbed": ads_state["adsorbate_stayed_adsorbed"],
        "initial_min_adsorbate_surface_distance_A": ads_state["initial_min_adsorbate_surface_distance_A"],
        "final_min_adsorbate_surface_distance_A": ads_state["final_min_adsorbate_surface_distance_A"],
        "adsorbate_com_displacement_A": ads_state["adsorbate_com_displacement_A"],
        "error_message": "",
        "relaxation_attempt": f"{attempt['method']}_fmax{attempt['fmax']}_steps{attempt['steps']}",
    }
    return result, final_atoms

def save_converged_result_files(result, final_atoms):
    comment = (
        f"system_id={result['system_id']} | task_type={result['task_type']} | "
        f"backend={result['relax_engine']} | converged={result['converged']}"
    )
    save_structure(
        final_atoms,
        xyz_path=Path(result["relaxed_xyz_path"]),
        cif_path=Path(result["relaxed_cif_path"]) if result["relaxed_cif_path"] else None,
        comment=comment,
    )

def make_energy_table_row(result):
    if result["task_type"] == "combined":
        return {
            "placement_id": result["placement_id"],
            "slab_id": result["slab_id"],
            "pfas_id": result["pfas_id"],
            "pfas_label": result["pfas_label"],
            "material_id": result["material_id"],
            "formula": result["formula"],
            "dopant": result["dopant"],
            "pose_label": result["site"],
            "input_structure_path": result["structure_path"],
            "relaxed_xyz_path": result["relaxed_xyz_path"],
            "relaxed_cif_path": result["relaxed_cif_path"],
            "energy_eV": result["energy_eV"],
            "final_energy_eV": result["final_energy_eV"],
            "initial_energy_eV": result["initial_energy_eV"],
            "final_fmax_eV_A": result["final_fmax_eV_A"],
            "converged": result["converged"],
            "adsorption_state": result["adsorption_state"],
            "adsorbate_stayed_adsorbed": result["adsorbate_stayed_adsorbed"],
            "final_min_adsorbate_surface_distance_A": result["final_min_adsorbate_surface_distance_A"],
            "calculator_backend": result["calculator_backend"],
            "relax_engine": result["relax_engine"],
        }
    if result["task_type"] == "slab":
        return {
            "slab_id": result["slab_id"],
            "material_id": result["material_id"],
            "formula": result["formula"],
            "dopant": result["dopant"],
            "input_structure_path": result["structure_path"],
            "relaxed_xyz_path": result["relaxed_xyz_path"],
            "relaxed_cif_path": result["relaxed_cif_path"],
            "energy_eV": result["energy_eV"],
            "final_energy_eV": result["final_energy_eV"],
            "initial_energy_eV": result["initial_energy_eV"],
            "final_fmax_eV_A": result["final_fmax_eV_A"],
            "converged": result["converged"],
            "calculator_backend": result["calculator_backend"],
            "relax_engine": result["relax_engine"],
        }
    return {
        "pfas_id": result["pfas_id"],
        "label": result["pfas_label"],
        "input_xyz_path": result["structure_path"],
        "relaxed_xyz_path": result["relaxed_xyz_path"],
        "energy_eV": result["energy_eV"],
        "final_energy_eV": result["final_energy_eV"],
        "initial_energy_eV": result["initial_energy_eV"],
        "final_fmax_eV_A": result["final_fmax_eV_A"],
        "converged": result["converged"],
        "calculator_backend": result["calculator_backend"],
        "relax_engine": result["relax_engine"],
    }

def process_task(task):
    if SKIP_ALREADY_DONE and task["system_id"] in done_ids:
        print(f"[SKIP] already done -> {task['system_id']}")
        return

    plan = build_attempt_plan(task)
    attempt_records = []
    last_error = None
    last_result = None

    for attempt in plan:
        try:
            result, final_atoms = run_one_attempt(task, attempt)
            last_result = result

            if not result["converged"]:
                err_text = (
                    f"non_converged: final_fmax={result['final_fmax_eV_A']:.6f} eV/A "
                    f"> target_fmax={attempt['fmax']:.6f} eV/A"
                )
                attempt_records.append({
                    "method": attempt["method"],
                    "label": attempt.get("label", ""),
                    "fmax": attempt["fmax"],
                    "steps": attempt["steps"],
                    "error_message": err_text,
                    "final_energy_eV": result["final_energy_eV"],
                    "final_fmax_eV_A": result["final_fmax_eV_A"],
                    "adsorption_state": result["adsorption_state"],
                })
                append_failure({
                    "system_id": task["system_id"],
                    "task_type": task["task_type"],
                    "material_id": task["material_id"],
                    "pfas_name": task["pfas_label"],
                    "site": task["site"],
                    "dopant": task["dopant"],
                    "attempt_backend": attempt["method"],
                    "attempt_label": attempt.get("label", ""),
                    "attempt_fmax": attempt["fmax"],
                    "attempt_steps": attempt["steps"],
                    "final_energy_eV": result["final_energy_eV"],
                    "final_fmax_eV_A": result["final_fmax_eV_A"],
                    "adsorption_state": result["adsorption_state"],
                    "error_message": err_text,
                })
                print(
                    f"[RETRY] {task['system_id']} did not converge on "
                    f"{attempt.get('label', attempt['method'])} | "
                    f"final_fmax={result['final_fmax_eV_A']:.4f} eV/A | "
                    f"target={attempt['fmax']:.4f} eV/A"
                )
                continue

            save_converged_result_files(result, final_atoms)

            log_path = write_task_log(task, {
                "success": True,
                "attempts": attempt_records + [attempt],
                "result": result,
            })

            status_row = {
                "system_id": result["system_id"],
                "task_type": result["task_type"],
                "material_id": result["material_id"],
                "pfas_name": result["pfas_label"],
                "site": result["site"],
                "dopant": result["dopant"],
                "success": True,
                "error_message": "",
                "final_energy_eV": result["final_energy_eV"],
                "output_file_path": result["output_file_path"],
                "calculator_backend": result["calculator_backend"],
                "calculator_device": result["calculator_device"],
                "converged": True,
                "relaxation_attempt": result["relaxation_attempt"],
                "adsorption_state": result["adsorption_state"],
                "adsorbate_stayed_adsorbed": result["adsorbate_stayed_adsorbed"],
                "final_fmax_eV_A": result["final_fmax_eV_A"],
                "system_log_path": str(log_path),
            }
            append_status(status_row)
            if WRITE_ONLY_CONVERGED_TO_MAIN_OUTPUTS:
                append_energy_row(make_energy_table_row(result), result["task_type"])

            msg = (
                f"[OK] {result['system_id']} | {result['task_type']} | "
                f"{result['relax_engine']} | converged=True | "
                f"E={result['final_energy_eV']:.4f} eV"
            )
            if result["task_type"] == "combined":
                msg += f" | state={result['adsorption_state']}"
            print(msg)
            return

        except Exception as e:
            last_error = e
            err_text = "".join(traceback.format_exception_only(type(e), e)).strip()
            attempt_records.append({
                "method": attempt["method"],
                "label": attempt.get("label", ""),
                "fmax": attempt["fmax"],
                "steps": attempt["steps"],
                "error_message": err_text,
            })
            append_failure({
                "system_id": task["system_id"],
                "task_type": task["task_type"],
                "material_id": task["material_id"],
                "pfas_name": task["pfas_label"],
                "site": task["site"],
                "dopant": task["dopant"],
                "attempt_backend": attempt["method"],
                "attempt_label": attempt.get("label", ""),
                "attempt_fmax": attempt["fmax"],
                "attempt_steps": attempt["steps"],
                "error_message": err_text,
            })
            print(f"[RETRY] {task['system_id']} failed on {attempt.get('label', attempt['method'])} -> {err_text}")

    if last_result is not None:
        final_error_text = (
            f"non_converged_after_all_attempts: last final_fmax="
            f"{last_result['final_fmax_eV_A']:.6f} eV/A"
        )
        final_energy = last_result["final_energy_eV"]
        final_fmax = last_result["final_fmax_eV_A"]
        final_adsorption_state = last_result["adsorption_state"]
        final_adsorbate_stayed = last_result["adsorbate_stayed_adsorbed"]
    else:
        final_error_text = safe_text(last_error)
        final_energy = np.nan
        final_fmax = np.nan
        final_adsorption_state = ""
        final_adsorbate_stayed = np.nan

    log_payload = {
        "success": False,
        "attempts": attempt_records,
        "final_error": final_error_text,
    }
    if last_result is not None:
        log_payload["last_result"] = last_result
    log_path = write_task_log(task, log_payload)

    append_status({
        "system_id": task["system_id"],
        "task_type": task["task_type"],
        "material_id": task["material_id"],
        "pfas_name": task["pfas_label"],
        "site": task["site"],
        "dopant": task["dopant"],
        "success": False,
        "error_message": final_error_text,
        "final_energy_eV": final_energy,
        "output_file_path": "",
        "calculator_backend": "chgnet",
        "calculator_device": DEVICE,
        "converged": False,
        "relaxation_attempt": "all_attempts_failed",
        "adsorption_state": final_adsorption_state,
        "adsorbate_stayed_adsorbed": final_adsorbate_stayed,
        "final_fmax_eV_A": final_fmax,
        "system_log_path": str(log_path),
    })
    print(f"[FAIL] {task['system_id']} -> {final_error_text}")

# --------------------------------------------------
# EXECUTE
# --------------------------------------------------
print("\nTotal queued tasks:", len(all_tasks))
for task in all_tasks:
    process_task(task)

# --------------------------------------------------
# FINAL CLEANUP / SUMMARY
# --------------------------------------------------
status_df = load_csv_if_exists(STATUS_CSV_PATH)
fail_df = load_csv_if_exists(FAIL_CSV_PATH)
combined_out_df = load_csv_if_exists(COMBINED_CSV_PATH)
slab_out_df = load_csv_if_exists(SLAB_CSV_PATH)
pfas_out_df = load_csv_if_exists(PFAS_CSV_PATH)

if not status_df.empty and "system_id" in status_df.columns:
    status_df = (
        status_df.drop_duplicates(subset=["system_id", "task_type"], keep="last")
        .sort_values(["task_type", "system_id"])
        .reset_index(drop=True)
    )
    write_csv_atomic(status_df, STATUS_CSV_PATH)

if not combined_out_df.empty:
    if "converged" in combined_out_df.columns:
        combined_out_df = combined_out_df.loc[series_is_true(combined_out_df["converged"])].copy()
    if "placement_id" in combined_out_df.columns:
        combined_out_df = combined_out_df.drop_duplicates(subset=["placement_id"], keep="last").reset_index(drop=True)
    write_csv_atomic(combined_out_df, COMBINED_CSV_PATH)

if not slab_out_df.empty:
    if "converged" in slab_out_df.columns:
        slab_out_df = slab_out_df.loc[series_is_true(slab_out_df["converged"])].copy()
    if "slab_id" in slab_out_df.columns:
        slab_out_df = slab_out_df.drop_duplicates(subset=["slab_id"], keep="last").reset_index(drop=True)
    write_csv_atomic(slab_out_df, SLAB_CSV_PATH)

if not pfas_out_df.empty:
    if "converged" in pfas_out_df.columns:
        pfas_out_df = pfas_out_df.loc[series_is_true(pfas_out_df["converged"])].copy()
    if "pfas_id" in pfas_out_df.columns:
        pfas_out_df = pfas_out_df.drop_duplicates(subset=["pfas_id"], keep="last").reset_index(drop=True)
    write_csv_atomic(pfas_out_df, PFAS_CSV_PATH)

ok_mask = series_is_true(status_df["success"]) if not status_df.empty else pd.Series(dtype=bool)

summary = {
    "n_total_status_rows": int(len(status_df)),
    "n_success": int(ok_mask.sum()) if not status_df.empty else 0,
    "n_fail": int((~ok_mask).sum()) if not status_df.empty else 0,
    "n_combined_energy_rows": int(len(combined_out_df)),
    "n_slab_energy_rows": int(len(slab_out_df)),
    "n_pfas_energy_rows": int(len(pfas_out_df)),
    "backend": RELAXER_ENGINE_NAME,
    "device": DEVICE,
    "output_root": str(RESULTS_DIR),
}
save_json_atomic(summary, CHECKPOINT_JSON_PATH)

def mirror_tree(src_dir, dst_dir):
    src_dir = Path(src_dir)
    dst_dir = Path(dst_dir)
    dst_dir.mkdir(parents=True, exist_ok=True)
    for item in src_dir.rglob("*"):
        rel = item.relative_to(src_dir)
        target = dst_dir / rel
        if item.is_dir():
            target.mkdir(parents=True, exist_ok=True)
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(item, target)

if FINAL_SYNC_COPY_DIR:
    final_sync_root = Path(FINAL_SYNC_COPY_DIR).expanduser().resolve()
    if final_sync_root != BASE_DIR:
        mirror_tree(RESULTS_DIR, final_sync_root / "results")
        if DATA_DIR.exists():
            mirror_tree(DATA_DIR, final_sync_root / "data")
        print("\nMirrored outputs to:", final_sync_root)

print("\nSaved files:")
print(" -", STATUS_CSV_PATH)
print(" -", FAIL_CSV_PATH)
print(" -", CHECKPOINT_JSON_PATH)
print(" -", COMBINED_CSV_PATH)
print(" -", SLAB_CSV_PATH)
print(" -", PFAS_CSV_PATH)

print("\nRun summary:")
print(summary)

if not status_df.empty:
    show_cols = [c for c in [
        "system_id", "task_type", "material_id", "pfas_name", "site", "dopant",
        "success", "converged", "final_energy_eV", "adsorption_state",
        "adsorbate_stayed_adsorbed", "calculator_backend", "relaxation_attempt",
        "output_file_path", "error_message"
    ] if c in status_df.columns]
    display(status_df[show_cols].head(50))

if not fail_df.empty:
    print("\nFirst failures / retries:")
    display(fail_df.head(20))

# ============================================
# STEP 17) ADSORPTION ENERGY CALCULATION NOTEBOOK
# ROBUST AUTO-DETECTION + TEMPLATE FALLBACK
# ============================================

!pip -q install pandas numpy

import re
from pathlib import Path
import numpy as np
import pandas as pd
from IPython.display import display

# --------------------------------------------------
# PATHS
# --------------------------------------------------
BASE_DIR = Path(".").resolve()
RESULTS_DIR = BASE_DIR / "results"
DATA_DIR = BASE_DIR / "data"
PROCESSED_DIR = DATA_DIR / "processed"

PLACEMENT_META_PATH = RESULTS_DIR / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv"

ADSORPTION_DIR = RESULTS_DIR / "adsorption_energy"
ADSORPTION_DIR.mkdir(parents=True, exist_ok=True)

TEMPLATE_DIR = ADSORPTION_DIR / "energy_input_templates"
TEMPLATE_DIR.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# OPTIONAL MANUAL FILE OVERRIDES
# --------------------------------------------------
# If you know the exact files, put them here as strings.
MANUAL_RELAXED_COMBINED_PATH = None
MANUAL_RELAXED_SLAB_PATH = None
MANUAL_RELAXED_PFAS_PATH = None

# --------------------------------------------------
# ENERGY SETTINGS
# --------------------------------------------------
# Conversion factor into eV
# already in eV -> 1.0
# kcal/mol     -> 0.0433641
# Hartree      -> 27.211386245988
INPUT_ENERGY_TO_EV = 1.0

# adsorption-window settings
TOO_WEAK_LIMIT_EV = -0.50
TOO_STICKY_LIMIT_EV = -3.00
TARGET_EADS_CENTER_EV = -1.50

# recursive search roots
SEARCH_ROOTS = [
    RESULTS_DIR,
    DATA_DIR,
    BASE_DIR,
]

# --------------------------------------------------
# COLUMN ALIASES
# --------------------------------------------------
ENERGY_ALIASES = [
    "energy_eV",
    "relaxed_energy_eV",
    "final_energy_eV",
    "total_energy_eV",
    "potential_energy_eV",
    "energy",
    "Energy",
    "final_energy",
]

PLACEMENT_ID_ALIASES = [
    "placement_id",
    "config_id",
    "configuration_id",
    "adsorption_id",
]

SLAB_ID_ALIASES = [
    "slab_id",
]

PFAS_ID_ALIASES = [
    "pfas_id",
]

PFAS_LABEL_ALIASES = [
    "pfas_label",
    "label",
]

PFAS_CID_ALIASES = [
    "pfas_cid",
    "cid",
]

SLAB_CIF_ALIASES = [
    "slab_cif_path",
]

CONVERGED_ALIASES = [
    "converged",
    "is_converged",
    "relaxation_converged",
    "success",
    "optimizer_success",
]

FMAX_ALIASES = [
    "final_fmax_eV_A",
    "fmax_eV_A",
    "max_force_eV_A",
    "final_max_force_eV_A",
    "final_force_max_eV_A",
]

# --------------------------------------------------
# HELPERS
# --------------------------------------------------
def safe_text(x):
    if x is None:
        return ""
    if isinstance(x, float) and pd.isna(x):
        return ""
    return str(x)

def sanitize_name(text):
    text = safe_text(text)
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_.")
    return text or "item"

def detect_column(df, aliases, required=False, label="column"):
    for c in aliases:
        if c in df.columns:
            return c
    if required:
        raise KeyError(f"Could not find required {label}. Looked for: {aliases}")
    return None

def normalize_bool_series(s):
    if s is None:
        return None
    if str(s.dtype) == "bool":
        return s.astype(int)

    txt = s.astype(str).str.strip().str.lower()
    true_vals = {"1", "true", "t", "yes", "y", "success", "converged"}
    false_vals = {"0", "false", "f", "no", "n", "fail", "failed", "not_converged"}

    out = pd.Series(np.nan, index=s.index, dtype=float)
    out.loc[txt.isin(true_vals)] = 1.0
    out.loc[txt.isin(false_vals)] = 0.0

    num = pd.to_numeric(s, errors="coerce")
    out.loc[num.notna()] = (num.loc[num.notna()] > 0).astype(float)

    return out.fillna(0).astype(int)

def make_slab_id_from_row(row):
    candidate_type = safe_text(row.get("candidate_type", "slab")) or "slab"
    source_piece = (
        safe_text(row.get("source_id", "")) or
        safe_text(row.get("parent_material_id", "")) or
        safe_text(row.get("slab_row_index", "")) or
        "unknown"
    )
    facet_piece = safe_text(row.get("miller_index", "facet")) or "facet"
    term_piece = safe_text(row.get("termination_number", 0)) or "0"
    return sanitize_name(f"{candidate_type}_{source_piece}_{facet_piece}_term{term_piece}")

def make_pfas_id_from_row(row):
    label = (
        safe_text(row.get("pfas_label", "")) or
        safe_text(row.get("label", "")) or
        "pfas"
    )
    cid = (
        safe_text(row.get("pfas_cid", "")) or
        safe_text(row.get("cid", "")) or
        "NA"
    )
    return sanitize_name(f"{label}_cid{cid}")

def classify_adsorption_regime(delta_eads):
    if pd.isna(delta_eads):
        return np.nan
    if delta_eads >= TOO_WEAK_LIMIT_EV:
        return "too_weak"
    if delta_eads <= TOO_STICKY_LIMIT_EV:
        return "too_sticky"
    return "balanced_window"

def build_balance_score(delta_eads):
    if pd.isna(delta_eads):
        return np.nan
    return -abs(float(delta_eads) - float(TARGET_EADS_CENTER_EV))

def pick_best_rows(df, id_col, energy_col, converged_col=None, fmax_col=None):
    tmp = df.copy()

    if converged_col is not None and converged_col in tmp.columns:
        tmp["_sort_converged"] = pd.to_numeric(tmp[converged_col], errors="coerce").fillna(0)
    else:
        tmp["_sort_converged"] = 0

    if fmax_col is not None and fmax_col in tmp.columns:
        tmp["_sort_fmax"] = pd.to_numeric(tmp[fmax_col], errors="coerce").fillna(np.inf)
    else:
        tmp["_sort_fmax"] = np.inf

    tmp["_sort_energy"] = pd.to_numeric(tmp[energy_col], errors="coerce")

    tmp = tmp.sort_values(
        by=["_sort_converged", "_sort_fmax", "_sort_energy"],
        ascending=[False, True, True],
        na_position="last"
    )

    tmp = tmp.drop_duplicates(subset=[id_col], keep="first").copy()
    tmp = tmp.drop(columns=["_sort_converged", "_sort_fmax", "_sort_energy"], errors="ignore")
    return tmp

def recursive_csv_search(search_roots):
    csvs = []
    seen = set()
    for root in search_roots:
        if root.exists():
            for p in root.rglob("*.csv"):
                if p.resolve() not in seen:
                    seen.add(p.resolve())
                    csvs.append(p.resolve())
    return sorted(csvs)

def try_read_csv(path, nrows=None):
    try:
        return pd.read_csv(path, nrows=nrows)
    except Exception:
        return None

def score_candidate_file(df, path_str):
    cols = set(df.columns)
    energy_col = detect_column(df, ENERGY_ALIASES, required=False)
    if energy_col is None:
        return {"combined": -999, "slab": -999, "pfas": -999}

    path_low = path_str.lower()
    combined_score = 0
    slab_score = 0
    pfas_score = 0

    # combined clues
    if any(c in cols for c in PLACEMENT_ID_ALIASES):
        combined_score += 8
    if "placement" in path_low or "surface_pfas" in path_low or "adsorb" in path_low:
        combined_score += 5

    # slab clues
    if "slab_id" in cols:
        slab_score += 8
    if any(c in cols for c in SLAB_CIF_ALIASES):
        slab_score += 5
    if "slab" in path_low and "pfas" not in path_low:
        slab_score += 5

    # pfas clues
    if "pfas_id" in cols:
        pfas_score += 8
    if any(c in cols for c in PFAS_LABEL_ALIASES):
        pfas_score += 4
    if any(c in cols for c in PFAS_CID_ALIASES):
        pfas_score += 4
    if "pfas" in path_low and "slab" not in path_low:
        pfas_score += 5

    # generic energy bonus
    combined_score += 2
    slab_score += 2
    pfas_score += 2

    return {"combined": combined_score, "slab": slab_score, "pfas": pfas_score}

def autodetect_energy_files(search_roots):
    csv_files = recursive_csv_search(search_roots)
    scored = []

    for p in csv_files:
        df = try_read_csv(p, nrows=20)
        if df is None or len(df.columns) == 0:
            continue

        scores = score_candidate_file(df, str(p))
        if max(scores.values()) < 0:
            continue

        scored.append({
            "path": str(p),
            "combined_score": scores["combined"],
            "slab_score": scores["slab"],
            "pfas_score": scores["pfas"],
            "columns": ", ".join(df.columns[:12]),
        })

    scored_df = pd.DataFrame(scored)

    if scored_df.empty:
        return None, None, None, pd.DataFrame()

    combined_path = None
    slab_path = None
    pfas_path = None

    combined_df = scored_df.sort_values(["combined_score", "path"], ascending=[False, True])
    slab_df = scored_df.sort_values(["slab_score", "path"], ascending=[False, True])
    pfas_df = scored_df.sort_values(["pfas_score", "path"], ascending=[False, True])

    if combined_df.iloc[0]["combined_score"] > 0:
        combined_path = combined_df.iloc[0]["path"]
    if slab_df.iloc[0]["slab_score"] > 0:
        slab_path = slab_df.iloc[0]["path"]
    if pfas_df.iloc[0]["pfas_score"] > 0:
        pfas_path = pfas_df.iloc[0]["path"]

    return combined_path, slab_path, pfas_path, scored_df

def write_templates_from_placement(placement_df):
    combined_template = TEMPLATE_DIR / "template_relaxed_surface_pfas_energies.csv"
    slab_template = TEMPLATE_DIR / "template_relaxed_slab_energies.csv"
    pfas_template = TEMPLATE_DIR / "template_relaxed_pfas_energies.csv"

    combined_cols = [c for c in [
        "placement_id", "slab_id", "pfas_id", "pfas_label", "pfas_cid",
        "parent_formula", "dopant", "miller_index", "pose_label"
    ] if c in placement_df.columns]

    slab_cols = [c for c in [
        "slab_id", "candidate_type", "source_id", "parent_material_id",
        "parent_formula", "formula_label", "dopant", "miller_index",
        "termination_number", "slab_cif_path"
    ] if c in placement_df.columns]

    pfas_cols = [c for c in [
        "pfas_id", "pfas_label", "pfas_cid", "headgroup_type", "chain_length_tag"
    ] if c in placement_df.columns]

    combined_template_df = (
        placement_df[combined_cols]
        .drop_duplicates()
        .copy()
    )
    combined_template_df["energy_eV"] = np.nan
    combined_template_df["converged"] = np.nan
    combined_template_df["final_fmax_eV_A"] = np.nan

    slab_template_df = (
        placement_df[slab_cols]
        .drop_duplicates()
        .copy()
    )
    slab_template_df["energy_eV"] = np.nan
    slab_template_df["converged"] = np.nan
    slab_template_df["final_fmax_eV_A"] = np.nan

    pfas_template_df = (
        placement_df[pfas_cols]
        .drop_duplicates()
        .copy()
    )
    pfas_template_df["energy_eV"] = np.nan
    pfas_template_df["converged"] = np.nan
    pfas_template_df["final_fmax_eV_A"] = np.nan

    combined_template_df.to_csv(combined_template, index=False)
    slab_template_df.to_csv(slab_template, index=False)
    pfas_template_df.to_csv(pfas_template, index=False)

    return combined_template, slab_template, pfas_template

# --------------------------------------------------
# LOAD STEP 14 PLACEMENT METADATA
# --------------------------------------------------
if not PLACEMENT_META_PATH.exists():
    raise FileNotFoundError(f"Missing Step 14 placement metadata: {PLACEMENT_META_PATH}")

placement_df = pd.read_csv(PLACEMENT_META_PATH)

if "placement_id" not in placement_df.columns:
    pid_col = detect_column(placement_df, PLACEMENT_ID_ALIASES, required=True, label="placement ID")
    placement_df = placement_df.rename(columns={pid_col: "placement_id"})

if "slab_id" not in placement_df.columns:
    placement_df["slab_id"] = placement_df.apply(make_slab_id_from_row, axis=1)

if "pfas_id" not in placement_df.columns:
    placement_df["pfas_id"] = placement_df.apply(make_pfas_id_from_row, axis=1)

print("Loaded Step 14 placement metadata:", len(placement_df))

# --------------------------------------------------
# FIND ENERGY FILES
# --------------------------------------------------
det_combined_path, det_slab_path, det_pfas_path, detected_table = autodetect_energy_files(SEARCH_ROOTS)

combined_path = MANUAL_RELAXED_COMBINED_PATH or det_combined_path
slab_path = MANUAL_RELAXED_SLAB_PATH or det_slab_path
pfas_path = MANUAL_RELAXED_PFAS_PATH or det_pfas_path

print("\nAuto-detected energy file candidates:")
if detected_table is not None and not detected_table.empty:
    display(
        detected_table.sort_values(
            ["combined_score", "slab_score", "pfas_score", "path"],
            ascending=[False, False, False, True]
        ).head(25)
    )
else:
    print("No candidate CSVs with energy-like columns were found.")

print("\nSelected files:")
print(" - combined:", combined_path)
print(" - slab    :", slab_path)
print(" - pfas    :", pfas_path)

# --------------------------------------------------
# TEMPLATE FALLBACK IF MISSING
# --------------------------------------------------
missing_types = []
if combined_path is None:
    missing_types.append("combined slab+PFAS energy file")
if slab_path is None:
    missing_types.append("slab-only energy file")
if pfas_path is None:
    missing_types.append("PFAS-only energy file")

if missing_types:
    combined_template, slab_template, pfas_template = write_templates_from_placement(placement_df)

    print("\nMissing required energy inputs:")
    for m in missing_types:
        print(" -", m)

    print("\nI created templates for you here:")
    print(" -", combined_template)
    print(" -", slab_template)
    print(" -", pfas_template)

    raise RuntimeError(
        "Energy files were not found yet. Fill the template CSVs with relaxed energies, "
        "then rerun Step 17."
    )

# --------------------------------------------------
# LOAD COMBINED ENERGIES
# --------------------------------------------------
combined_raw = pd.read_csv(combined_path)
combined_energy_col = detect_column(combined_raw, ENERGY_ALIASES, required=True, label="combined energy")
combined_pid_col = detect_column(combined_raw, PLACEMENT_ID_ALIASES, required=True, label="placement ID")
combined_conv_col = detect_column(combined_raw, CONVERGED_ALIASES, required=False)
combined_fmax_col = detect_column(combined_raw, FMAX_ALIASES, required=False)

combined_df = combined_raw.copy()
if combined_pid_col != "placement_id":
    combined_df = combined_df.rename(columns={combined_pid_col: "placement_id"})

combined_df["E_slab_pfas_eV"] = pd.to_numeric(combined_df[combined_energy_col], errors="coerce") * INPUT_ENERGY_TO_EV

if combined_conv_col is not None:
    combined_df["combined_converged_flag"] = normalize_bool_series(combined_df[combined_conv_col])
else:
    combined_df["combined_converged_flag"] = 0

if combined_fmax_col is not None:
    combined_df["combined_final_fmax_eV_A"] = pd.to_numeric(combined_df[combined_fmax_col], errors="coerce")
else:
    combined_df["combined_final_fmax_eV_A"] = np.nan

combined_df = pick_best_rows(
    combined_df,
    id_col="placement_id",
    energy_col="E_slab_pfas_eV",
    converged_col="combined_converged_flag",
    fmax_col="combined_final_fmax_eV_A",
)

merged = placement_df.merge(combined_df, on="placement_id", how="left", suffixes=("", "_combinedfile"))

# --------------------------------------------------
# LOAD SLAB ENERGIES
# --------------------------------------------------
slab_raw = pd.read_csv(slab_path)
slab_energy_col = detect_column(slab_raw, ENERGY_ALIASES, required=True, label="slab energy")
slab_id_col = detect_column(slab_raw, SLAB_ID_ALIASES, required=False)
slab_cif_col = detect_column(slab_raw, SLAB_CIF_ALIASES, required=False)
slab_conv_col = detect_column(slab_raw, CONVERGED_ALIASES, required=False)
slab_fmax_col = detect_column(slab_raw, FMAX_ALIASES, required=False)

slab_df = slab_raw.copy()
slab_df["E_slab_eV"] = pd.to_numeric(slab_df[slab_energy_col], errors="coerce") * INPUT_ENERGY_TO_EV

if slab_id_col is not None:
    if slab_id_col != "slab_id":
        slab_df = slab_df.rename(columns={slab_id_col: "slab_id"})
else:
    if slab_cif_col is not None and "slab_cif_path" in merged.columns:
        slab_lookup = merged[["slab_id", "slab_cif_path"]].dropna().drop_duplicates().copy()
        slab_df = slab_df.merge(slab_lookup, left_on=slab_cif_col, right_on="slab_cif_path", how="left")
    else:
        slab_df["slab_id"] = slab_df.apply(make_slab_id_from_row, axis=1)

if slab_conv_col is not None:
    slab_df["slab_converged_flag"] = normalize_bool_series(slab_df[slab_conv_col])
else:
    slab_df["slab_converged_flag"] = 0

if slab_fmax_col is not None:
    slab_df["slab_final_fmax_eV_A"] = pd.to_numeric(slab_df[slab_fmax_col], errors="coerce")
else:
    slab_df["slab_final_fmax_eV_A"] = np.nan

if "slab_id" not in slab_df.columns:
    raise KeyError("Could not standardize slab energies to a usable slab_id column.")

slab_df = pick_best_rows(
    slab_df,
    id_col="slab_id",
    energy_col="E_slab_eV",
    converged_col="slab_converged_flag",
    fmax_col="slab_final_fmax_eV_A",
)

keep_slab_cols = [c for c in ["slab_id", "E_slab_eV", "slab_converged_flag", "slab_final_fmax_eV_A"] if c in slab_df.columns]
merged = merged.merge(slab_df[keep_slab_cols], on="slab_id", how="left")

# --------------------------------------------------
# LOAD PFAS ENERGIES
# --------------------------------------------------
pfas_raw = pd.read_csv(pfas_path)
pfas_energy_col = detect_column(pfas_raw, ENERGY_ALIASES, required=True, label="PFAS energy")
pfas_id_col = detect_column(pfas_raw, PFAS_ID_ALIASES, required=False)
pfas_label_col = detect_column(pfas_raw, PFAS_LABEL_ALIASES, required=False)
pfas_cid_col = detect_column(pfas_raw, PFAS_CID_ALIASES, required=False)
pfas_conv_col = detect_column(pfas_raw, CONVERGED_ALIASES, required=False)
pfas_fmax_col = detect_column(pfas_raw, FMAX_ALIASES, required=False)

pfas_df = pfas_raw.copy()
pfas_df["E_pfas_eV"] = pd.to_numeric(pfas_df[pfas_energy_col], errors="coerce") * INPUT_ENERGY_TO_EV

if pfas_id_col is not None:
    if pfas_id_col != "pfas_id":
        pfas_df = pfas_df.rename(columns={pfas_id_col: "pfas_id"})
else:
    if pfas_label_col is not None and pfas_label_col != "pfas_label":
        pfas_df = pfas_df.rename(columns={pfas_label_col: "pfas_label"})
    if pfas_cid_col is not None and pfas_cid_col != "pfas_cid":
        pfas_df = pfas_df.rename(columns={pfas_cid_col: "pfas_cid"})
    pfas_df["pfas_id"] = pfas_df.apply(make_pfas_id_from_row, axis=1)

if pfas_conv_col is not None:
    pfas_df["pfas_converged_flag"] = normalize_bool_series(pfas_df[pfas_conv_col])
else:
    pfas_df["pfas_converged_flag"] = 0

if pfas_fmax_col is not None:
    pfas_df["pfas_final_fmax_eV_A"] = pd.to_numeric(pfas_df[pfas_fmax_col], errors="coerce")
else:
    pfas_df["pfas_final_fmax_eV_A"] = np.nan

pfas_df = pick_best_rows(
    pfas_df,
    id_col="pfas_id",
    energy_col="E_pfas_eV",
    converged_col="pfas_converged_flag",
    fmax_col="pfas_final_fmax_eV_A",
)

keep_pfas_cols = [c for c in ["pfas_id", "E_pfas_eV", "pfas_converged_flag", "pfas_final_fmax_eV_A"] if c in pfas_df.columns]
merged = merged.merge(pfas_df[keep_pfas_cols], on="pfas_id", how="left")

# --------------------------------------------------
# QUALITY CHECKS
# --------------------------------------------------
missing_combined = int(merged["E_slab_pfas_eV"].isna().sum())
missing_slab = int(merged["E_slab_eV"].isna().sum())
missing_pfas = int(merged["E_pfas_eV"].isna().sum())

print("\nMissing energy counts after merge:")
print(" - combined:", missing_combined)
print(" - slab    :", missing_slab)
print(" - pfas    :", missing_pfas)

# --------------------------------------------------
# COMPUTE ADSORPTION ENERGIES
# --------------------------------------------------
merged["delta_Eads_eV"] = merged["E_slab_pfas_eV"] - merged["E_slab_eV"] - merged["E_pfas_eV"]
merged["adsorption_regime"] = merged["delta_Eads_eV"].apply(classify_adsorption_regime)
merged["balance_score"] = merged["delta_Eads_eV"].apply(build_balance_score)
merged["balance_distance_from_target_eV"] = (merged["delta_Eads_eV"] - TARGET_EADS_CENTER_EV).abs()
merged["is_in_balanced_window"] = (merged["adsorption_regime"] == "balanced_window").astype(int)

# best pose per slab–PFAS pair
best_pose_df = (
    merged.sort_values(
        by=[
            "is_in_balanced_window",
            "balance_distance_from_target_eV",
            "delta_Eads_eV",
            "combined_converged_flag",
            "combined_final_fmax_eV_A",
        ],
        ascending=[False, True, True, False, True],
        na_position="last"
    )
    .drop_duplicates(subset=["slab_id", "pfas_id"], keep="first")
    .copy()
)

best_pose_df["best_pose_rank_balance"] = np.arange(1, len(best_pose_df) + 1)

# summary
group_cols = [c for c in [
    "candidate_type",
    "source_id",
    "parent_material_id",
    "parent_formula",
    "formula_label",
    "dopant",
    "miller_index",
    "pfas_label",
    "pfas_cid",
    "headgroup_type",
    "chain_length_tag",
] if c in best_pose_df.columns]

summary_df = (
    best_pose_df.groupby(group_cols, dropna=False)
    .agg(
        n_surface_variants=("placement_id", "size"),
        best_pose_label=("pose_label", "first"),
        mean_delta_Eads_eV=("delta_Eads_eV", "mean"),
        min_delta_Eads_eV=("delta_Eads_eV", "min"),
        max_delta_Eads_eV=("delta_Eads_eV", "max"),
        n_balanced_window=("is_in_balanced_window", "sum"),
        mean_balance_distance_from_target_eV=("balance_distance_from_target_eV", "mean"),
        best_balance_score=("balance_score", "max"),
    )
    .reset_index()
)

summary_df["candidate_balance_rank"] = (
    summary_df.sort_values(
        by=["n_balanced_window", "mean_balance_distance_from_target_eV", "mean_delta_Eads_eV"],
        ascending=[False, True, True],
        na_position="last"
    )
    .reset_index()
    .reset_index()
    .set_index("index")["level_0"]
    .add(1)
    .reindex(summary_df.index)
)

ranked_candidates_df = summary_df.sort_values(
    by=["candidate_balance_rank", "mean_delta_Eads_eV"],
    ascending=[True, True],
    na_position="last"
).copy()

# --------------------------------------------------
# SAVE OUTPUTS
# --------------------------------------------------
all_pose_path = ADSORPTION_DIR / "step17_adsorption_energy_all_poses.csv"
best_pose_path = ADSORPTION_DIR / "step17_adsorption_energy_best_pose_per_surface_pfas.csv"
summary_path = ADSORPTION_DIR / "step17_adsorption_energy_summary_by_host_dopant_facet_pfas.csv"
ranked_path = ADSORPTION_DIR / "step17_adsorption_energy_ranked_candidates.csv"

merged.to_csv(all_pose_path, index=False)
best_pose_df.to_csv(best_pose_path, index=False)
summary_df.to_csv(summary_path, index=False)
ranked_candidates_df.to_csv(ranked_path, index=False)

# --------------------------------------------------
# DISPLAY
# --------------------------------------------------
print("\nSaved output files:")
print(" -", all_pose_path)
print(" -", best_pose_path)
print(" -", summary_path)
print(" -", ranked_path)

print("\nAdsorption regime counts:")
display(
    merged["adsorption_regime"]
    .value_counts(dropna=False)
    .reset_index()
    .rename(columns={"index": "adsorption_regime", "adsorption_regime": "count"})
)

preview_cols_best = [c for c in [
    "placement_id",
    "slab_id",
    "pfas_id",
    "parent_formula",
    "dopant",
    "miller_index",
    "pfas_label",
    "pose_label",
    "E_slab_pfas_eV",
    "E_slab_eV",
    "E_pfas_eV",
    "delta_Eads_eV",
    "adsorption_regime",
    "balance_score",
] if c in best_pose_df.columns]

print("\nTop best-pose rows:")
display(
    best_pose_df.sort_values(
        by=["is_in_balanced_window", "balance_distance_from_target_eV", "delta_Eads_eV"],
        ascending=[False, True, True],
        na_position="last"
    )[preview_cols_best].head(25)
)

preview_cols_summary = [c for c in [
    "candidate_balance_rank",
    "parent_formula",
    "dopant",
    "miller_index",
    "pfas_label",
    "best_pose_label",
    "mean_delta_Eads_eV",
    "n_balanced_window",
    "mean_balance_distance_from_target_eV",
] if c in ranked_candidates_df.columns]

print("\nRanked candidate summary:")
display(ranked_candidates_df[preview_cols_summary].head(25))


# ============================================
# 18) C-F BOND ACTIVATION NOTEBOOK
# CLEAN CANDIDATE-LEVEL BLADE VERSION
# ============================================
# What changed relative to the older Step 18:
# - filters obviously bad / extreme rows more honestly
# - uses only the best C-F bond per system for the main summary
# - records baseline comparison:
#       original bond length
#       relaxed bond length
#       delta
# - creates weak / moderate / strong activation flags
# - writes one clean candidate-level summary table as the main Blade output
# - keeps compatibility columns for downstream Step 23 merging
#
# Main outputs:
# - results/step18_cf_bond_activation/cf_bond_activation_summary.csv
#   (main candidate-level Blade summary)
# - results/step18_cf_bond_activation/cf_bond_activation_candidate_summary.csv
#   (same content, explicit name)
# - results/step18_cf_bond_activation/cf_bond_activation_per_bond.csv
#   (QC / audit table, secondary)
# - results/step18_cf_bond_activation/cf_bond_activation_top_hits.csv
# - results/step18_cf_bond_activation/cf_bond_activation_failures.csv
# - results/step18_cf_bond_activation/cf_bond_activation_status.txt

import sys
import subprocess
import warnings
warnings.filterwarnings("ignore")

def _pip_install(packages):
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", *packages], check=False)

_pip_install(["ase", "pandas", "numpy", "matplotlib"])

import re
import ast
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from ase.io import read
from pandas.errors import EmptyDataError, ParserError

try:
    from IPython.display import display
except Exception:
    def display(x):
        print(x)

# ----------------------------
# SETTINGS
# ----------------------------
BASE_DIR = Path(".").resolve()
RESULTS_DIR = BASE_DIR / "results"

STEP18_DIR = RESULTS_DIR / "step18_cf_bond_activation"
STEP18_DIR.mkdir(parents=True, exist_ok=True)

STEP16_COMBINED_METADATA_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_relaxations" / "relaxed_surface_pfas_metadata.csv",
    RESULTS_DIR / "step16_geometry_relaxation" / "geometry_relaxation_summary.csv",
]

PLACEMENT_METADATA_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv",
    RESULTS_DIR / "step14_adsorbate_placements" / "adsorbate_placement_metadata.csv",
    RESULTS_DIR / "adsorbate_placements" / "adsorbate_placement_metadata.csv",
    RESULTS_DIR / "adsorbate_placements" / "pfas_surface_placement_metadata.csv",
    RESULTS_DIR / "surface_adsorbates" / "surface_adsorbate_metadata.csv",
    RESULTS_DIR / "placed_adsorbates" / "placement_metadata.csv",
    RESULTS_DIR / "slab_adsorbates" / "placement_metadata.csv",
]

STEP16_RELAXED_DIR_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_relaxations" / "cif",
    RESULTS_DIR / "surface_pfas_relaxations" / "xyz",
    RESULTS_DIR / "step16_geometry_relaxation" / "relaxed_structures",
]

# Honest / conservative QC filters
INITIAL_CF_MIN_A = 1.20
INITIAL_CF_MAX_A = 1.50
FINAL_CF_MIN_A = 1.15
FINAL_CF_MAX_A = 1.80
MAX_ABS_DELTA_A = 0.25

# Blade story thresholds
REFERENCE_CF_A = 1.34
WEAK_FINAL_CF_A = 1.37
MODERATE_FINAL_CF_A = 1.40
STRONG_FINAL_CF_A = 1.45

WEAK_DELTA_A = 0.015
MODERATE_DELTA_A = 0.030
STRONG_DELTA_A = 0.060

VALID_ADSORPTION_STATES = {"adsorbed", "weakly_bound", "surface_bound", "bound"}
MAX_SYSTEMS = None  # set to an int for quick testing if needed

# ----------------------------
# OUTPUT PATHS
# ----------------------------
PER_BOND_PATH = STEP18_DIR / "cf_bond_activation_per_bond.csv"
SUMMARY_PATH = STEP18_DIR / "cf_bond_activation_summary.csv"
CANDIDATE_SUMMARY_PATH = STEP18_DIR / "cf_bond_activation_candidate_summary.csv"
TOP_HITS_PATH = STEP18_DIR / "cf_bond_activation_top_hits.csv"
FAILURES_PATH = STEP18_DIR / "cf_bond_activation_failures.csv"
STATUS_PATH = STEP18_DIR / "cf_bond_activation_status.txt"

# ----------------------------
# HELPERS
# ----------------------------
def first_existing(paths):
    for p in paths:
        p = Path(p)
        if p.exists() and p.stat().st_size > 0:
            return p
    return None

def safe_text(x, default=""):
    if x is None:
        return default
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    return str(x)

def safe_bool(x):
    if isinstance(x, bool):
        return x
    s = str(x).strip().lower()
    if s in {"true", "1", "yes", "y"}:
        return True
    if s in {"false", "0", "no", "n"}:
        return False
    return np.nan

def safe_float(x, default=np.nan):
    try:
        return float(x)
    except Exception:
        return default

def sanitize_name(x):
    x = safe_text(x, default="unknown")
    x = re.sub(r"[^A-Za-z0-9_.-]+", "_", x)
    return x.strip("_") or "unknown"

def safe_read_csv(path):
    path = Path(path)
    if not path.exists():
        return pd.DataFrame()
    if path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except (EmptyDataError, ParserError):
        return pd.DataFrame()
    except Exception:
        return pd.DataFrame()

def first_existing_col(df, cols):
    for c in cols:
        if c in df.columns:
            return c
    return None

def save_empty_outputs(reason, failures_df=None):
    for p in [PER_BOND_PATH, SUMMARY_PATH, CANDIDATE_SUMMARY_PATH, TOP_HITS_PATH]:
        pd.DataFrame().to_csv(p, index=False)

    if failures_df is None:
        failures_df = pd.DataFrame([{"reason": reason}])
    failures_df.to_csv(FAILURES_PATH, index=False)

    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write(reason.strip() + "\n")

    print("\nStep 18 stopped without crashing.")
    print(reason)
    print("\nSaved:")
    print(" -", PER_BOND_PATH)
    print(" -", SUMMARY_PATH)
    print(" -", CANDIDATE_SUMMARY_PATH)
    print(" -", TOP_HITS_PATH)
    print(" -", FAILURES_PATH)
    print(" -", STATUS_PATH)

def resolve_existing_path(value):
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except Exception:
        pass
    s = str(value).strip()
    if not s:
        return None
    p = Path(s)
    if p.exists():
        return p.resolve()
    p2 = (BASE_DIR / s).resolve()
    if p2.exists():
        return p2
    return None

def read_structure_any(path):
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix == ".traj":
        return read(str(path), index=-1)
    if suffix == ".vasp" or path.name.startswith("POSCAR"):
        return read(str(path), format="vasp")
    return read(str(path))

def parse_index_field(value):
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except Exception:
        pass

    if isinstance(value, (list, tuple, np.ndarray)):
        out = []
        for v in value:
            try:
                out.append(int(v))
            except Exception:
                pass
        out = sorted(set(out))
        return out if out else None

    s = str(value).strip()
    if not s:
        return None

    try:
        parsed = ast.literal_eval(s)
        if isinstance(parsed, (list, tuple, np.ndarray)):
            out = []
            for v in parsed:
                try:
                    out.append(int(v))
                except Exception:
                    pass
            out = sorted(set(out))
            return out if out else None
    except Exception:
        pass

    out = []
    for tok in re.split(r"[\s,;|]+", s):
        tok = tok.strip()
        if not tok:
            continue
        try:
            out.append(int(tok))
        except Exception:
            pass

    out = sorted(set(out))
    return out if out else None

def minmax_scale(s):
    s = pd.to_numeric(s, errors="coerce")
    if len(s) == 0:
        return pd.Series(dtype=float)
    if s.notna().sum() == 0:
        return pd.Series(np.zeros(len(s)), index=s.index)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smin == smax:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    return (s - smin) / (smax - smin)

def get_distance(atoms, i, j):
    try:
        return float(atoms.get_distance(int(i), int(j), mic=True))
    except Exception:
        return float(atoms.get_distance(int(i), int(j)))

def min_distance_to_indices(atoms, atom_idx, other_indices):
    if other_indices is None or len(other_indices) == 0:
        return np.nan
    dists = []
    for j in other_indices:
        if int(j) == int(atom_idx):
            continue
        try:
            dists.append(get_distance(atoms, atom_idx, j))
        except Exception:
            pass
    return float(np.min(dists)) if dists else np.nan

def min_distance_to_symbol_subset(atoms, atom_idx, subset_indices, symbol):
    if subset_indices is None or len(subset_indices) == 0:
        return np.nan
    syms = atoms.get_chemical_symbols()
    idxs = [i for i in subset_indices if syms[i] == symbol and i != atom_idx]
    return min_distance_to_indices(atoms, atom_idx, idxs)

def make_pfas_id_from_row(row):
    label = safe_text(row.get("pfas_label", "")) or safe_text(row.get("pfas_name", "")) or safe_text(row.get("adsorbate_label", "")) or "pfas"
    cid = safe_text(row.get("pfas_cid", "")) or safe_text(row.get("cid", "")) or "NA"
    return sanitize_name(f"{label}_cid{cid}")

def standardize_metadata_columns(df):
    if df.empty:
        return df.copy()

    out = df.copy()

    if "placement_id" not in out.columns:
        pid_col = first_existing_col(out, ["config_id", "configuration_id", "adsorption_id", "placement_label"])
        if pid_col is not None:
            out = out.rename(columns={pid_col: "placement_id"})

    if "pose_label" not in out.columns:
        pose_col = first_existing_col(out, ["site", "placement_mode", "best_pose_label"])
        if pose_col is not None:
            out = out.rename(columns={pose_col: "pose_label"})

    if "pfas_label" not in out.columns:
        pfas_label_col = first_existing_col(out, ["pfas_name", "adsorbate_label", "label"])
        if pfas_label_col is not None:
            out = out.rename(columns={pfas_label_col: "pfas_label"})

    if "host_material_id" not in out.columns:
        mat_col = first_existing_col(out, ["parent_material_id", "material_id"])
        if mat_col is not None:
            out["host_material_id"] = out[mat_col].astype(str)

    if "host_formula" not in out.columns:
        form_col = first_existing_col(out, ["parent_formula", "formula"])
        if form_col is not None:
            out["host_formula"] = out[form_col].astype(str)

    if "pfas_id" not in out.columns and "pfas_label" in out.columns:
        out["pfas_id"] = out.apply(make_pfas_id_from_row, axis=1)

    if "candidate_label" not in out.columns:
        if "placement_id" in out.columns:
            out["candidate_label"] = out["placement_id"].astype(str)
        elif "system_id" in out.columns:
            out["candidate_label"] = out["system_id"].astype(str)
        else:
            out["candidate_label"] = [f"candidate_{i}" for i in range(len(out))]

    return out

def load_placement_metadata():
    meta_path = first_existing(PLACEMENT_METADATA_CANDIDATES)
    if meta_path is None:
        return pd.DataFrame(), None

    df = safe_read_csv(meta_path)
    if df.empty:
        return pd.DataFrame(), meta_path

    df = standardize_metadata_columns(df)

    path_cols = [
        "placed_structure_path",
        "combined_structure_path",
        "initial_structure_path",
        "structure_path",
        "cif_path",
        "xyz_path",
        "adsorbate_structure_path",
    ]

    resolved = []
    for _, row in df.iterrows():
        found = None
        rowd = row.to_dict()
        for c in path_cols:
            if c in rowd:
                found = resolve_existing_path(rowd[c])
                if found is not None:
                    break
        resolved.append(str(found) if found is not None else np.nan)

    df["resolved_structure_path"] = resolved
    return df, meta_path

def load_step16_combined_metadata():
    meta_path = first_existing(STEP16_COMBINED_METADATA_CANDIDATES)
    if meta_path is None:
        return pd.DataFrame(), None

    df = safe_read_csv(meta_path)
    if df.empty:
        return pd.DataFrame(), meta_path

    df = standardize_metadata_columns(df)
    df["step16_metadata_source_path"] = str(meta_path)

    lower_name = meta_path.name.lower()
    if "geometry_relaxation_summary" in lower_name:
        if "task_type" in df.columns:
            mask = df["task_type"].astype(str).str.lower().eq("combined")
            if mask.any():
                df = df[mask].copy()
        if "structure_kind" in df.columns:
            mask = df["structure_kind"].astype(str).str.contains("adsorb|combined|surface_pfas", case=False, na=False)
            if mask.any():
                df = df[mask].copy()

    return df, meta_path

def build_lookup_on_resolved_path(df):
    lookup = {}
    if df.empty or "resolved_structure_path" not in df.columns:
        return lookup
    for _, r in df.dropna(subset=["resolved_structure_path"]).iterrows():
        lookup[str(Path(r["resolved_structure_path"]).resolve())] = r.to_dict()
    return lookup

def infer_relaxed_path_from_row(rowd):
    for c in ["relaxed_cif_path", "relaxed_xyz_path", "output_file_path"]:
        if c in rowd:
            p = resolve_existing_path(rowd[c])
            if p is not None:
                return p

    system_id = sanitize_name(rowd.get("system_id", ""))
    if system_id:
        for folder in STEP16_RELAXED_DIR_CANDIDATES:
            folder = Path(folder)
            if not folder.exists():
                continue
            for ext in [".cif", ".xyz"]:
                p = folder / f"{system_id}_relaxed{ext}"
                if p.exists():
                    return p.resolve()

    return None

def infer_initial_path_from_row(rowd, placement_lookup=None):
    for c in ["input_structure_path", "structure_path", "placed_structure_path", "combined_structure_path", "initial_structure_path"]:
        if c in rowd:
            p = resolve_existing_path(rowd[c])
            if p is not None:
                return p

    if placement_lookup is not None:
        sys_id = sanitize_name(rowd.get("system_id", ""))
        placement_id = sanitize_name(rowd.get("placement_id", ""))
        candidate_label = sanitize_name(rowd.get("candidate_label", ""))
        for init_path, meta in placement_lookup.items():
            possible_keys = [
                sanitize_name(meta.get("placement_id", "")),
                sanitize_name(meta.get("system_id", "")),
                sanitize_name(meta.get("candidate_label", "")),
                sanitize_name(Path(init_path).stem),
            ]
            if sys_id and sys_id in possible_keys:
                p = Path(init_path)
                if p.exists():
                    return p.resolve()
            if placement_id and placement_id in possible_keys:
                p = Path(init_path)
                if p.exists():
                    return p.resolve()
            if candidate_label and candidate_label in possible_keys:
                p = Path(init_path)
                if p.exists():
                    return p.resolve()

    return None

def infer_adsorbate_indices(rowd, atoms, placement_lookup=None, initial_path=None):
    for col in [
        "adsorbate_atom_indices",
        "adsorbate_indices",
        "molecule_atom_indices",
        "pfas_atom_indices",
    ]:
        if col in rowd:
            idx = parse_index_field(rowd[col])
            if idx:
                idx = [i for i in idx if 0 <= i < len(atoms)]
                if idx:
                    return sorted(set(idx))

    if placement_lookup is not None and initial_path is not None:
        key = str(Path(initial_path).resolve())
        if key in placement_lookup:
            meta = placement_lookup[key]
            for col in [
                "adsorbate_atom_indices",
                "adsorbate_indices",
                "molecule_atom_indices",
                "pfas_atom_indices",
            ]:
                if col in meta:
                    idx = parse_index_field(meta[col])
                    if idx:
                        idx = [i for i in idx if 0 <= i < len(atoms)]
                        if idx:
                            return sorted(set(idx))

    for col in ["n_slab_atoms", "slab_atom_count"]:
        if col in rowd and pd.notna(rowd[col]):
            try:
                n_slab = int(float(rowd[col]))
                if 0 < n_slab < len(atoms):
                    return list(range(n_slab, len(atoms)))
            except Exception:
                pass

    for col in ["n_adsorbate_atoms", "adsorbate_n_atoms", "molecule_n_atoms"]:
        if col in rowd and pd.notna(rowd[col]):
            try:
                n_ads = int(float(rowd[col]))
                if 0 < n_ads < len(atoms):
                    return list(range(len(atoms) - n_ads, len(atoms)))
            except Exception:
                pass

    if len(atoms) >= 8:
        z = atoms.get_positions()[:, 2]
        z_cut = np.quantile(z, 0.82)
        idx = [i for i, zi in enumerate(z) if zi >= z_cut]
        if 1 <= len(idx) < len(atoms):
            return sorted(set(idx))

    return None

def infer_slab_indices(atoms, adsorbate_indices):
    if adsorbate_indices is None:
        return None
    ads_set = set(adsorbate_indices)
    slab = [i for i in range(len(atoms)) if i not in ads_set]
    return slab if slab else None

def detect_initial_cf_bonds(initial_atoms, adsorbate_indices):
    if adsorbate_indices is None or len(adsorbate_indices) == 0:
        return []

    syms = initial_atoms.get_chemical_symbols()
    ads_idx = sorted(set(int(i) for i in adsorbate_indices))

    carbons = [i for i in ads_idx if syms[i] == "C"]
    fluorines = [i for i in ads_idx if syms[i] == "F"]

    bonds = []
    for c_idx in carbons:
        for f_idx in fluorines:
            d = get_distance(initial_atoms, c_idx, f_idx)
            if INITIAL_CF_MIN_A <= d <= INITIAL_CF_MAX_A:
                bonds.append({
                    "c_atom_index": c_idx,
                    "f_atom_index": f_idx,
                    "initial_cf_bond_length_A": d,
                })

    if not bonds:
        return []

    bdf = pd.DataFrame(bonds)
    bdf = bdf.sort_values(["c_atom_index", "initial_cf_bond_length_A"], ascending=[True, True])
    bdf = bdf.groupby("c_atom_index", as_index=False).head(3).copy()
    bdf = bdf.sort_values(["f_atom_index", "initial_cf_bond_length_A"], ascending=[True, True])
    bdf = bdf.groupby("f_atom_index", as_index=False).head(1).copy()
    return bdf.to_dict("records")

def classify_activation(final_len, delta_len):
    if pd.isna(final_len) or pd.isna(delta_len):
        return "unknown"
    if final_len >= STRONG_FINAL_CF_A or delta_len >= STRONG_DELTA_A:
        return "strong_activation"
    if final_len >= MODERATE_FINAL_CF_A or delta_len >= MODERATE_DELTA_A:
        return "moderate_activation"
    if final_len >= WEAK_FINAL_CF_A or delta_len >= WEAK_DELTA_A:
        return "weak_activation"
    return "no_clear_activation"

def activation_severity(class_name):
    return {
        "strong_activation": 3,
        "moderate_activation": 2,
        "weak_activation": 1,
        "no_clear_activation": 0,
        "unknown": -1,
    }.get(class_name, -1)

def bond_qc_reason(initial_len, final_len, delta_len):
    reasons = []
    if pd.isna(initial_len) or pd.isna(final_len) or pd.isna(delta_len):
        reasons.append("missing_length")
    if pd.notna(initial_len) and not (INITIAL_CF_MIN_A <= initial_len <= INITIAL_CF_MAX_A):
        reasons.append("initial_out_of_range")
    if pd.notna(final_len) and not (FINAL_CF_MIN_A <= final_len <= FINAL_CF_MAX_A):
        reasons.append("final_out_of_range")
    if pd.notna(delta_len) and abs(delta_len) > MAX_ABS_DELTA_A:
        reasons.append("extreme_delta")
    return "|".join(reasons) if reasons else ""

def bond_keep_qc(initial_len, final_len, delta_len):
    return bond_qc_reason(initial_len, final_len, delta_len) == ""

def merge_with_placement(step16_df, placement_lookup):
    if step16_df.empty:
        return step16_df

    rows = []
    for _, row in step16_df.iterrows():
        rowd = row.to_dict()

        init_path = infer_initial_path_from_row(rowd, placement_lookup=placement_lookup)
        relaxed_path = infer_relaxed_path_from_row(rowd)

        merged = dict(rowd)
        if init_path is not None:
            merged["resolved_initial_path"] = str(init_path)
            key = str(Path(init_path).resolve())
            if key in placement_lookup:
                meta = placement_lookup[key]
                for k, v in meta.items():
                    if k not in merged or pd.isna(merged[k]) or str(merged[k]).strip() == "":
                        merged[k] = v

        if relaxed_path is not None:
            merged["resolved_relaxed_path"] = str(relaxed_path)

        if not merged.get("system_id"):
            merged["system_id"] = sanitize_name(
                rowd.get("placement_id", "")
                or rowd.get("candidate_label", "")
                or (Path(str(relaxed_path)).stem.replace("_relaxed", "") if relaxed_path is not None else "")
                or (Path(str(init_path)).stem if init_path is not None else "")
            )

        if not merged.get("candidate_label"):
            merged["candidate_label"] = merged.get("placement_id", merged.get("system_id", ""))

        if not merged.get("adsorbate_label") and merged.get("pfas_label"):
            merged["adsorbate_label"] = merged.get("pfas_label")
        if not merged.get("pfas_label") and merged.get("adsorbate_label"):
            merged["pfas_label"] = merged.get("adsorbate_label")

        rows.append(merged)

    out = pd.DataFrame(rows)
    out = standardize_metadata_columns(out)
    return out

# ----------------------------
# LOAD STEP 16 + PLACEMENT METADATA
# ----------------------------
step16, step16_path = load_step16_combined_metadata()
placement_meta, placement_path = load_placement_metadata()
placement_lookup = build_lookup_on_resolved_path(placement_meta)

if step16.empty:
    reason = (
        "No usable Step 16 combined-system metadata was found.\n"
        f"Tried: {[str(p) for p in STEP16_COMBINED_METADATA_CANDIDATES]}\n"
        "Run the current Step 16 fast relaxation cell first so it writes "
        "results/surface_pfas_relaxations/relaxed_surface_pfas_metadata.csv"
    )
    save_empty_outputs(reason)
else:
    candidate_df = merge_with_placement(step16, placement_lookup)

    keep_mask = (
        candidate_df.get("resolved_initial_path", pd.Series(index=candidate_df.index)).astype(str).str.len().gt(0)
        & candidate_df.get("resolved_relaxed_path", pd.Series(index=candidate_df.index)).astype(str).str.len().gt(0)
    )
    candidate_df = candidate_df[keep_mask].copy()

    if "adsorbate_label" in candidate_df.columns:
        mask = candidate_df["adsorbate_label"].astype(str).str.len().gt(0)
        if mask.any():
            candidate_df = candidate_df[mask].copy()

    if MAX_SYSTEMS is not None and not candidate_df.empty:
        candidate_df = candidate_df.head(int(MAX_SYSTEMS)).copy()

    if candidate_df.empty:
        reason = (
            "Step 18 found the Step 16 metadata file, but no usable slab+PFAS combined systems remained "
            "after reconstructing initial and relaxed paths."
        )
        save_empty_outputs(reason)
    else:
        print("Using Step 16 combined metadata:", step16_path)
        print("Using Step 14 placement metadata:", placement_path)
        print("Systems available for clean C-F activation analysis:", len(candidate_df))

        bond_rows = []
        candidate_rows = []
        fail_rows = []

        for idx, row in candidate_df.iterrows():
            rowd = row.to_dict()

            system_id = sanitize_name(rowd.get("system_id", f"system_{idx:04d}"))
            input_path = Path(str(rowd["resolved_initial_path"]))
            relaxed_path = Path(str(rowd["resolved_relaxed_path"]))

            adsorption_state = safe_text(rowd.get("adsorption_state", ""), default="")
            converged_bool = safe_bool(rowd.get("converged", np.nan))

            if pd.notna(converged_bool) and converged_bool is False:
                fail_rows.append({"system_id": system_id, "reason": "not_converged"})
                continue

            if adsorption_state.strip() and adsorption_state.strip().lower() not in VALID_ADSORPTION_STATES:
                fail_rows.append({"system_id": system_id, "reason": f"bad_adsorption_state:{adsorption_state}"})
                continue

            if not input_path.exists():
                fail_rows.append({"system_id": system_id, "reason": f"missing_initial:{input_path}"})
                continue

            if not relaxed_path.exists():
                fail_rows.append({"system_id": system_id, "reason": f"missing_relaxed:{relaxed_path}"})
                continue

            try:
                initial_atoms = read_structure_any(input_path)
                final_atoms = read_structure_any(relaxed_path)
            except Exception as e:
                fail_rows.append({"system_id": system_id, "reason": f"structure_read_failed:{e}"})
                continue

            if len(initial_atoms) != len(final_atoms):
                fail_rows.append({"system_id": system_id, "reason": "atom_count_mismatch"})
                continue

            adsorbate_indices = infer_adsorbate_indices(
                rowd,
                initial_atoms,
                placement_lookup=placement_lookup,
                initial_path=input_path,
            )
            slab_indices = infer_slab_indices(initial_atoms, adsorbate_indices)

            if adsorbate_indices is None or len(adsorbate_indices) == 0:
                fail_rows.append({"system_id": system_id, "reason": "no_adsorbate_indices"})
                continue

            initial_syms = initial_atoms.get_chemical_symbols()
            n_F_ads = sum(1 for i in adsorbate_indices if initial_syms[i] == "F")
            n_C_ads = sum(1 for i in adsorbate_indices if initial_syms[i] == "C")

            if n_F_ads == 0 or n_C_ads == 0:
                fail_rows.append({"system_id": system_id, "reason": f"non_pfas_like_adsorbate:C={n_C_ads},F={n_F_ads}"})
                continue

            cf_bonds = detect_initial_cf_bonds(initial_atoms, adsorbate_indices)
            if not cf_bonds:
                fail_rows.append({"system_id": system_id, "reason": "no_initial_cf_bonds_found"})
                continue

            dopant = safe_text(rowd.get("dopant", ""), default="")
            local_bond_rows = []

            for bond_num, bd in enumerate(cf_bonds, start=1):
                c_idx = int(bd["c_atom_index"])
                f_idx = int(bd["f_atom_index"])
                initial_len = safe_float(bd["initial_cf_bond_length_A"])
                final_len = get_distance(final_atoms, c_idx, f_idx)
                delta_len = final_len - initial_len if pd.notna(initial_len) and pd.notna(final_len) else np.nan

                qc_keep = bond_keep_qc(initial_len, final_len, delta_len)
                qc_reason = bond_qc_reason(initial_len, final_len, delta_len)

                init_c_to_surf = min_distance_to_indices(initial_atoms, c_idx, slab_indices)
                init_f_to_surf = min_distance_to_indices(initial_atoms, f_idx, slab_indices)
                final_c_to_surf = min_distance_to_indices(final_atoms, c_idx, slab_indices)
                final_f_to_surf = min_distance_to_indices(final_atoms, f_idx, slab_indices)

                init_c_to_dop = min_distance_to_symbol_subset(initial_atoms, c_idx, slab_indices, dopant) if dopant else np.nan
                init_f_to_dop = min_distance_to_symbol_subset(initial_atoms, f_idx, slab_indices, dopant) if dopant else np.nan
                final_c_to_dop = min_distance_to_symbol_subset(final_atoms, c_idx, slab_indices, dopant) if dopant else np.nan
                final_f_to_dop = min_distance_to_symbol_subset(final_atoms, f_idx, slab_indices, dopant) if dopant else np.nan

                activation_class = classify_activation(final_len, delta_len)

                bond_row = {
                    "system_id": system_id,
                    "candidate_label": rowd.get("candidate_label", rowd.get("placement_id", "")),
                    "placement_id": rowd.get("placement_id", ""),
                    "slab_id": rowd.get("slab_id", ""),
                    "pfas_id": rowd.get("pfas_id", ""),
                    "pfas_label": rowd.get("pfas_label", rowd.get("adsorbate_label", "")),
                    "adsorbate_label": rowd.get("adsorbate_label", rowd.get("pfas_label", "")),
                    "host_material_id": rowd.get("host_material_id", rowd.get("material_id", rowd.get("parent_material_id", ""))),
                    "host_formula": rowd.get("host_formula", rowd.get("formula", rowd.get("parent_formula", ""))),
                    "material_id": rowd.get("material_id", rowd.get("parent_material_id", "")),
                    "formula": rowd.get("formula", rowd.get("parent_formula", "")),
                    "dopant": dopant,
                    "facet": rowd.get("facet", rowd.get("miller_index", "")),
                    "pose_label": rowd.get("pose_label", ""),
                    "adsorption_state": adsorption_state,
                    "converged": rowd.get("converged", np.nan),
                    "bond_id_within_system": bond_num,
                    "c_atom_index": c_idx,
                    "f_atom_index": f_idx,
                    "original_cf_bond_length_A": initial_len,
                    "relaxed_cf_bond_length_A": final_len,
                    "delta_cf_bond_length_A": delta_len,
                    "reference_cf_offset_A": final_len - REFERENCE_CF_A if pd.notna(final_len) else np.nan,
                    "weak_activation_flag": bool(activation_class in {"weak_activation", "moderate_activation", "strong_activation"}),
                    "moderate_activation_flag": bool(activation_class in {"moderate_activation", "strong_activation"}),
                    "strong_activation_flag": bool(activation_class == "strong_activation"),
                    "activation_class": activation_class,
                    "meaningful_activation_flag": bool(activation_class in {"moderate_activation", "strong_activation"}),
                    "bond_qc_keep": bool(qc_keep),
                    "bond_qc_reason": qc_reason,
                    "initial_c_to_surface_A": init_c_to_surf,
                    "initial_f_to_surface_A": init_f_to_surf,
                    "final_c_to_surface_A": final_c_to_surf,
                    "final_f_to_surface_A": final_f_to_surf,
                    "initial_c_to_dopant_A": init_c_to_dop,
                    "initial_f_to_dopant_A": init_f_to_dop,
                    "final_c_to_dopant_A": final_c_to_dop,
                    "final_f_to_dopant_A": final_f_to_dop,
                    "input_structure_path": str(input_path),
                    "relaxed_structure_path": str(relaxed_path),
                }
                bond_rows.append(bond_row)
                local_bond_rows.append(bond_row)

            local_bond_df = pd.DataFrame(local_bond_rows)
            qc_bond_df = local_bond_df[local_bond_df["bond_qc_keep"] == True].copy()

            if qc_bond_df.empty:
                fail_rows.append({"system_id": system_id, "reason": "all_bonds_filtered_by_qc"})
                continue

            qc_bond_df["activation_severity"] = qc_bond_df["activation_class"].map(activation_severity).fillna(-1)
            qc_bond_df = qc_bond_df.sort_values(
                ["activation_severity", "relaxed_cf_bond_length_A", "delta_cf_bond_length_A"],
                ascending=[False, False, False]
            ).reset_index(drop=True)

            best = qc_bond_df.iloc[0].to_dict()

            # Candidate-level honest score for sorting
            severity_norm = best["activation_severity"] / 3.0 if best["activation_severity"] >= 0 else 0.0
            length_norm = min(1.0, max(0.0, (safe_float(best["relaxed_cf_bond_length_A"]) - REFERENCE_CF_A) / 0.16))
            delta_norm = min(1.0, max(0.0, safe_float(best["delta_cf_bond_length_A"]) / STRONG_DELTA_A))

            activation_score = 0.50 * severity_norm + 0.30 * length_norm + 0.20 * delta_norm

            candidate_rows.append({
                "system_id": system_id,
                "candidate_label": best.get("candidate_label", ""),
                "placement_id": best.get("placement_id", ""),
                "slab_id": best.get("slab_id", ""),
                "pfas_id": best.get("pfas_id", ""),
                "pfas_label": best.get("pfas_label", ""),
                "adsorbate_label": best.get("adsorbate_label", ""),
                "host_material_id": best.get("host_material_id", best.get("material_id", "")),
                "host_formula": best.get("host_formula", best.get("formula", "")),
                "material_id": best.get("material_id", ""),
                "formula": best.get("formula", ""),
                "dopant": dopant,
                "facet": best.get("facet", ""),
                "pose_label": best.get("pose_label", ""),
                "adsorption_state": adsorption_state,
                "converged": rowd.get("converged", np.nan),
                "n_detected_cf_bonds": int(len(local_bond_df)),
                "n_qc_kept_cf_bonds": int(len(qc_bond_df)),
                "best_bond_c_atom_index": best.get("c_atom_index", np.nan),
                "best_bond_f_atom_index": best.get("f_atom_index", np.nan),
                "original_cf_bond_length_A": best.get("original_cf_bond_length_A", np.nan),
                "relaxed_cf_bond_length_A": best.get("relaxed_cf_bond_length_A", np.nan),
                "delta_cf_bond_length_A": best.get("delta_cf_bond_length_A", np.nan),
                "weak_activation_flag": best.get("weak_activation_flag", False),
                "moderate_activation_flag": best.get("moderate_activation_flag", False),
                "strong_activation_flag": best.get("strong_activation_flag", False),
                "best_bond_activation_class": best.get("activation_class", ""),
                "best_bond_meaningful_activation_flag": best.get("meaningful_activation_flag", False),
                "meaningful_activation_flag": best.get("meaningful_activation_flag", False),
                "best_bond_initial_length_A": best.get("original_cf_bond_length_A", np.nan),
                "best_bond_final_length_A": best.get("relaxed_cf_bond_length_A", np.nan),
                "best_bond_delta_cf_bond_length_A": best.get("delta_cf_bond_length_A", np.nan),
                # compatibility columns expected downstream
                "max_delta_cf_bond_length_A": best.get("delta_cf_bond_length_A", np.nan),
                "max_final_cf_bond_length_A": best.get("relaxed_cf_bond_length_A", np.nan),
                "activation_score": activation_score,
                "input_structure_path": str(input_path),
                "relaxed_structure_path": str(relaxed_path),
            })

            print(
                f"[OK] {system_id} | PFAS={best.get('pfas_label', '')} | "
                f"orig={best.get('original_cf_bond_length_A', np.nan):.4f} Å | "
                f"relaxed={best.get('relaxed_cf_bond_length_A', np.nan):.4f} Å | "
                f"delta={best.get('delta_cf_bond_length_A', np.nan):.4f} Å | "
                f"class={best.get('activation_class', '')}"
            )

        bond_df = pd.DataFrame(bond_rows)
        candidate_summary_df = pd.DataFrame(candidate_rows)
        fail_df = pd.DataFrame(fail_rows)

        if candidate_summary_df.empty:
            reason = (
                "Step 18 ran, but no analyzable clean candidate-level C-F activation results were produced.\n"
                "This usually means the available Step 16 outputs were not usable slab+PFAS adsorbate systems, "
                "or all candidate rows were filtered by the honest QC rules."
            )
            save_empty_outputs(reason, failures_df=fail_df if not fail_df.empty else None)
        else:
            candidate_summary_df = candidate_summary_df.sort_values(
                ["activation_score", "relaxed_cf_bond_length_A", "delta_cf_bond_length_A"],
                ascending=[False, False, False]
            ).reset_index(drop=True)
            candidate_summary_df["activation_rank"] = np.arange(1, len(candidate_summary_df) + 1)

            top_hits_df = candidate_summary_df[
                (candidate_summary_df["moderate_activation_flag"] == True) |
                (candidate_summary_df["strong_activation_flag"] == True)
            ].copy()

            bond_df.to_csv(PER_BOND_PATH, index=False)
            candidate_summary_df.to_csv(SUMMARY_PATH, index=False)
            candidate_summary_df.to_csv(CANDIDATE_SUMMARY_PATH, index=False)
            top_hits_df.to_csv(TOP_HITS_PATH, index=False)
            fail_df.to_csv(FAILURES_PATH, index=False)

            with open(STATUS_PATH, "w", encoding="utf-8") as f:
                f.write("Step 18 completed successfully.\n")
                f.write(f"Step 16 combined metadata source: {step16_path}\n")
                f.write(f"Step 14 placement metadata source: {placement_path}\n")
                f.write(f"Candidate systems analyzed: {len(candidate_summary_df)}\n")
                f.write(f"Per-bond QC rows: {len(bond_df)}\n")
                f.write(f"Moderate/strong hits: {len(top_hits_df)}\n")
                f.write(f"Failures/skips: {len(fail_df)}\n")

            print("\nSaved:")
            print(" -", SUMMARY_PATH)
            print(" -", CANDIDATE_SUMMARY_PATH)
            print(" -", PER_BOND_PATH)
            print(" -", TOP_HITS_PATH)
            print(" -", FAILURES_PATH)
            print(" -", STATUS_PATH)

            print("\nTop candidate-level Blade systems:")
            display_cols = [
                "activation_rank",
                "system_id",
                "pfas_label",
                "candidate_label",
                "host_formula",
                "host_material_id",
                "dopant",
                "facet",
                "pose_label",
                "original_cf_bond_length_A",
                "relaxed_cf_bond_length_A",
                "delta_cf_bond_length_A",
                "weak_activation_flag",
                "moderate_activation_flag",
                "strong_activation_flag",
                "best_bond_activation_class",
                "best_bond_meaningful_activation_flag",
                "activation_score",
            ]
            display(candidate_summary_df[[c for c in display_cols if c in candidate_summary_df.columns]].head(30))

            if not top_hits_df.empty:
                print("\nModerate / strong activation hits:")
                display(top_hits_df[[c for c in display_cols if c in top_hits_df.columns]].head(20))
            else:
                print("\nNo systems reached the current moderate/strong activation threshold.")

            if not fail_df.empty:
                print("\nSome systems were skipped / filtered:")
                display(fail_df.head(20))

            # ----------------------------
            # PLOTS
            # ----------------------------
            try:
                plot_df = candidate_summary_df.head(15).copy().sort_values("delta_cf_bond_length_A", ascending=True)
                plt.figure(figsize=(10, 6))
                plt.barh(plot_df["system_id"], plot_df["delta_cf_bond_length_A"])
                plt.xlabel("Best-bond C-F stretch, delta A")
                plt.ylabel("System")
                plt.title("Top systems by best-bond C-F stretching")
                plt.tight_layout()
                plt.show()

                plt.figure(figsize=(8, 5))
                plt.hist(candidate_summary_df["delta_cf_bond_length_A"].dropna(), bins=25)
                plt.xlabel("Best-bond delta(C-F) A")
                plt.ylabel("Count")
                plt.title("Distribution of candidate-level C-F stretching")
                plt.tight_layout()
                plt.show()

                plt.figure(figsize=(8, 5))
                plt.scatter(
                    candidate_summary_df["relaxed_cf_bond_length_A"],
                    candidate_summary_df["delta_cf_bond_length_A"]
                )
                plt.axvline(MODERATE_FINAL_CF_A, linestyle="--")
                plt.axhline(MODERATE_DELTA_A, linestyle="--")
                plt.xlabel("Relaxed C-F bond length (A)")
                plt.ylabel("delta(C-F bond length) (A)")
                plt.title("Candidate-level Blade activation map")
                plt.tight_layout()
                plt.show()
            except Exception as e:
                print(f"[INFO] Plotting skipped: {e}")


# ============================================
# 19) DOPANT-SITE SWEEP NOTEBOOK
# ============================================
# Goal:
# Systematically test multiple dopant elements, multiple substitution sites,
# and several concentrations for the best host families.
#
# This version is built to match the metadata the earlier notebook actually saved:
# - results/structures/host_structure_metadata.csv
#   columns like: material_id, formula, host_family, host_element_for_substitution,
#   host_cif_path, n_sites, suggested_dopants
# - results/structures/doped_structure_metadata.csv
#   columns like: parent_material_id, parent_formula, host_family, host_element,
#   dopant, replaced_site_index, doped_formula, doped_cif_path
#
# Main outputs:
# - results/step19_dopant_site_sweep/step19_dopant_site_sweep_metadata.csv
# - results/step19_dopant_site_sweep/step19_dopant_site_sweep_ranked.csv
# - results/step19_dopant_site_sweep/step19_dopant_site_sweep_summary.csv
# - results/step19_dopant_site_sweep/step19_dopant_site_sweep_failures.csv
# - results/step19_dopant_site_sweep/step19_dopant_site_sweep_status.txt
# - results/step19_dopant_site_sweep/generated_structures/*.cif
# - results/step19_dopant_site_sweep/generated_structures/*.xyz
#
# Notes:
# - If slabs do not exist yet, this uses bulk hosts.
# - If Step 17 / Step 18 outputs do not exist yet, adsorption / C-F columns stay NaN.
# - This script does NOT crash if nothing is generated. It writes a status file + failures table.

import sys
import subprocess
import warnings
warnings.filterwarnings("ignore")

def _pip_install(packages):
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", *packages], check=False)

_pip_install(["pymatgen", "ase", "pandas", "numpy", "spglib"])

import re
import ast
import itertools
import numpy as np
import pandas as pd
from pathlib import Path

from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor
from ase.io import write as ase_write

try:
    from IPython.display import display
except Exception:
    def display(x):
        print(x)

# ----------------------------
# SETTINGS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

STEP19_DIR = RESULTS_DIR / "step19_dopant_site_sweep"
GEN_DIR = STEP19_DIR / "generated_structures"
STEP19_DIR.mkdir(parents=True, exist_ok=True)
GEN_DIR.mkdir(parents=True, exist_ok=True)

HOST_META_PATH = RESULTS_DIR / "structures" / "host_structure_metadata.csv"
DOPED_META_PATH = RESULTS_DIR / "structures" / "doped_structure_metadata.csv"

STEP17_CANDIDATES = [
    RESULTS_DIR / "step17_adsorption_energy" / "adsorption_energy_summary.csv",
    RESULTS_DIR / "step17_adsorption_energy_summary.csv",
    RESULTS_DIR / "adsorption_energy_summary.csv",
]

STEP18_CANDIDATES = [
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_summary.csv",
    RESULTS_DIR / "cf_bond_activation_summary.csv",
]

PAIR_TABLE_CANDIDATES = [
    RESULTS_DIR / "pfas_pair_selectivity_table.csv",
    RESULTS_DIR / "pfas_material_pair_rankings.csv",
    RESULTS_DIR / "pfas_overall_top_material_pairs.csv",
    RESULTS_DIR / "operation_ares_final_rankings.csv",
]

DEFAULT_DOPANTS = ["Ga", "Zn", "Cu", "In", "Sn", "Al", "Ti", "Fe", "Co", "Ni"]
SUBSTITUTION_COUNTS = [1, 2]
MAX_HOSTS = 10
MAX_SITE_CANDIDATES_PER_HOST = 10
MAX_COMBOS_PER_DOPANT_AND_COUNT = 20
WRITE_XYZ = True
WRITE_CIF = True

# For ranking candidate sites
TOP_Z_WEIGHT = 0.55
UNDERCOORD_WEIGHT = 0.45
NEIGHBOR_CUTOFF_A = 3.2
MIN_INTERSITE_DISTANCE_A = 2.0

ANION_SPECIES = {"O", "F", "Cl", "Br", "I", "S", "N", "P", "C", "H"}

# ----------------------------
# HELPERS
# ----------------------------
def safe_read_csv(path):
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except Exception:
        return pd.DataFrame()

def first_existing(paths):
    for p in paths:
        p = Path(p)
        if p.exists():
            return p
    return None

def safe_str(x, default=""):
    if pd.isna(x):
        return default
    return str(x)

def safe_float(x, default=np.nan):
    try:
        return float(x)
    except Exception:
        return default

def sanitize_name(x):
    x = safe_str(x, default="unknown")
    x = re.sub(r"[^A-Za-z0-9_.-]+", "_", x)
    return x.strip("_") or "unknown"

def first_existing_col(df, cols):
    for c in cols:
        if c in df.columns:
            return c
    return None

def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if len(s) == 0:
        return pd.Series(dtype=float)
    if s.notna().sum() == 0:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smin == smax:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    return (s - smin) / (smax - smin)

def parse_dopant_list(x):
    s = safe_str(x, "")
    if not s.strip():
        return []
    parts = re.split(r"[,;|/]+", s)
    out = [p.strip() for p in parts if p.strip()]
    out = [p for p in out if re.fullmatch(r"[A-Z][a-z]?", p)]
    return list(dict.fromkeys(out))

def structure_from_file(path):
    path = Path(path)
    return Structure.from_file(str(path))

def write_structure_files(structure, cif_path=None, xyz_path=None):
    cif_ok = False
    xyz_ok = False

    if cif_path is not None:
        try:
            structure.to(filename=str(cif_path))
            cif_ok = True
        except Exception:
            cif_ok = False

    if xyz_path is not None:
        try:
            atoms = AseAtomsAdaptor.get_atoms(structure)
            ase_write(str(xyz_path), atoms)
            xyz_ok = True
        except Exception:
            xyz_ok = False

    return cif_ok, xyz_ok

def get_pair_based_host_ranking():
    pair_path = first_existing(PAIR_TABLE_CANDIDATES)
    if pair_path is None:
        return pd.DataFrame()

    pair_df = safe_read_csv(pair_path)
    if pair_df.empty:
        return pd.DataFrame()

    score_col = first_existing_col(pair_df, [
        "selective_total_score",
        "total_pair_score",
        "total_pair_score_with_selectivity",
        "operation_ares_reactor_score",
        "pfas_binding_score",
    ])
    if score_col is None:
        return pd.DataFrame()

    material_col = first_existing_col(pair_df, ["parent_material_id", "material_id"])
    formula_col = first_existing_col(pair_df, ["parent_formula", "formula"])

    if material_col is None and formula_col is None:
        return pd.DataFrame()

    tmp = pair_df.copy()
    tmp["rank_material_id"] = tmp[material_col].astype(str) if material_col is not None else ""
    tmp["rank_formula"] = tmp[formula_col].astype(str) if formula_col is not None else ""

    out = (
        tmp.groupby(["rank_material_id", "rank_formula"], as_index=False)
           .agg(
               host_score=(score_col, "mean"),
               n_pairs=(score_col, "size")
           )
           .sort_values(["host_score", "n_pairs"], ascending=[False, False])
           .reset_index(drop=True)
    )
    return out

def get_host_table():
    host_df = safe_read_csv(HOST_META_PATH)
    if host_df.empty:
        return pd.DataFrame()

    host_df = host_df.copy()

    if "host_cif_path" not in host_df.columns:
        host_df["host_cif_path"] = ""

    host_df["resolved_structure_path"] = [
        str((Path(p) if Path(str(p)).exists() else (BASE_DIR / str(p))).resolve())
        if str(p).strip() and ((Path(str(p)).exists()) or ((BASE_DIR / str(p)).exists()))
        else ""
        for p in host_df["host_cif_path"]
    ]
    host_df = host_df[host_df["resolved_structure_path"].str.len() > 0].copy()

    if host_df.empty:
        return pd.DataFrame()

    if "material_id" not in host_df.columns:
        host_df["material_id"] = ""
    if "formula" not in host_df.columns:
        host_df["formula"] = ""
    if "host_family" not in host_df.columns:
        host_df["host_family"] = ""
    if "host_element_for_substitution" not in host_df.columns:
        host_df["host_element_for_substitution"] = ""
    if "suggested_dopants" not in host_df.columns:
        host_df["suggested_dopants"] = ""

    host_df["facet"] = "bulk"
    host_df["host_kind"] = "bulk"

    pair_rank = get_pair_based_host_ranking()
    if not pair_rank.empty:
        host_df = host_df.merge(
            pair_rank,
            left_on=["material_id", "formula"],
            right_on=["rank_material_id", "rank_formula"],
            how="left"
        )
        host_df = host_df.sort_values(["host_score"], ascending=[False], na_position="last").reset_index(drop=True)

    host_df = host_df.head(MAX_HOSTS).copy()
    return host_df

def get_neighbor_info(structure, idx, cutoff=NEIGHBOR_CUTOFF_A):
    site = structure[idx]
    try:
        neighbors = structure.get_neighbors(site, cutoff)
    except Exception:
        neighbors = []

    neighbor_symbols = [n.specie.symbol for n in neighbors]
    oxygen_neighbors = [n for n in neighbors if n.specie.symbol == "O"]

    return {
        "cutoff_coordination": len(neighbors),
        "oxygen_coordination": len(oxygen_neighbors),
        "mean_m_o_distance_A": np.mean([n.nn_distance for n in oxygen_neighbors]) if oxygen_neighbors else np.nan,
        "neighbor_symbols": ",".join(neighbor_symbols) if neighbor_symbols else "",
    }

def get_target_site_indices(structure, host_element):
    symbols = [site.specie.symbol for site in structure.sites]

    # Strong preference: only substitute the recorded host element
    if host_element and host_element.strip():
        idx = [i for i, s in enumerate(symbols) if s == host_element]
        if idx:
            return idx

    # Fallback: all non-anion cation-like sites
    idx = [i for i, s in enumerate(symbols) if s not in ANION_SPECIES]
    return idx

def rank_sites_for_substitution(structure, host_element):
    target_indices = get_target_site_indices(structure, host_element)
    if len(target_indices) == 0:
        return pd.DataFrame()

    zvals = np.array([structure[i].coords[2] for i in target_indices], dtype=float)
    if np.ptp(zvals) > 1e-12:
        z_norm = (zvals - zvals.min()) / (zvals.max() - zvals.min())
    else:
        z_norm = np.ones_like(zvals) * 0.5

    rows = []
    for idx, zn in zip(target_indices, z_norm):
        info = get_neighbor_info(structure, idx, cutoff=NEIGHBOR_CUTOFF_A)
        rows.append({
            "site_index": int(idx),
            "site_species_before": structure[idx].specie.symbol,
            "cutoff_coordination": info["cutoff_coordination"],
            "oxygen_coordination": info["oxygen_coordination"],
            "mean_m_o_distance_A": info["mean_m_o_distance_A"],
            "neighbor_symbols": info["neighbor_symbols"],
            "z_norm_top_surface": float(zn),
        })

    site_df = pd.DataFrame(rows)
    if site_df.empty:
        return site_df

    if site_df["oxygen_coordination"].notna().any():
        oc_norm = minmax_scale(site_df["oxygen_coordination"].fillna(site_df["oxygen_coordination"].median()))
        site_df["undercoord_score"] = 1.0 - oc_norm
    else:
        site_df["undercoord_score"] = 0.5

    site_df["site_priority_score"] = (
        TOP_Z_WEIGHT * site_df["z_norm_top_surface"].fillna(0.5) +
        UNDERCOORD_WEIGHT * site_df["undercoord_score"].fillna(0.5)
    )

    site_df = site_df.sort_values(
        ["site_priority_score", "z_norm_top_surface", "undercoord_score"],
        ascending=[False, False, False]
    ).reset_index(drop=True)

    return site_df.head(MAX_SITE_CANDIDATES_PER_HOST).copy()

def combo_distance_penalty(structure, combo):
    if len(combo) <= 1:
        return 0.0
    dists = []
    for i, j in itertools.combinations(combo, 2):
        try:
            d = float(structure.get_distance(i, j))
        except Exception:
            d = np.nan
        if pd.notna(d):
            dists.append(d)
    if not dists:
        return 0.0
    min_d = min(dists)
    if min_d >= MIN_INTERSITE_DISTANCE_A:
        return 0.0
    return MIN_INTERSITE_DISTANCE_A - min_d

def generate_site_combos(structure, site_df, n_sub):
    if site_df.empty or len(site_df) < n_sub:
        return []

    site_scores = dict(zip(site_df["site_index"], site_df["site_priority_score"]))
    site_indices = site_df["site_index"].tolist()

    combos = []
    for combo in itertools.combinations(site_indices, n_sub):
        mean_score = float(np.mean([site_scores[i] for i in combo]))
        penalty = combo_distance_penalty(structure, combo)
        combo_score = mean_score - 0.10 * penalty
        combos.append({
            "site_indices": tuple(int(x) for x in combo),
            "combo_priority_score": combo_score,
            "combo_distance_penalty": penalty,
        })

    combos = sorted(combos, key=lambda x: x["combo_priority_score"], reverse=True)
    return combos[:MAX_COMBOS_PER_DOPANT_AND_COUNT]

def min_interatomic_distance(structure):
    try:
        dmat = np.array(structure.distance_matrix, dtype=float)
        np.fill_diagonal(dmat, np.inf)
        return float(np.min(dmat))
    except Exception:
        return np.nan

def values_for_indices(site_df, site_indices, col):
    sub = site_df[site_df["site_index"].isin(site_indices)].copy()
    sub = sub.set_index("site_index").reindex(site_indices)
    return sub[col].tolist()

def mean_of_list(vals):
    vals = [v for v in vals if pd.notna(v)]
    return float(np.mean(vals)) if vals else np.nan

def merge_optional_step17_step18(metadata_df):
    metadata_df = metadata_df.copy()

    for col in [
        "relaxed_adsorption_energy_eV",
        "max_delta_cf_bond_length_A",
        "max_final_cf_bond_length_A",
        "best_bond_activation_class",
        "best_bond_meaningful_activation_flag",
    ]:
        if col not in metadata_df.columns:
            metadata_df[col] = np.nan

    step17_path = first_existing(STEP17_CANDIDATES)
    if step17_path is not None:
        step17_df = safe_read_csv(step17_path)
        if not step17_df.empty:
            ads_col = first_existing_col(step17_df, [
                "adsorption_energy_eV",
                "relaxed_adsorption_energy_eV",
                "delta_e_ads_eV",
                "final_adsorption_energy_eV",
            ])
            key_col = first_existing_col(step17_df, ["candidate_label", "system_id"])
            if ads_col is not None and key_col is not None:
                use = step17_df[[key_col, ads_col]].copy()
                use = use.rename(columns={key_col: "merge_key", ads_col: "relaxed_adsorption_energy_eV_step17"})
                metadata_df["merge_key"] = metadata_df["candidate_label"]
                metadata_df = metadata_df.merge(use, on="merge_key", how="left")
                metadata_df["relaxed_adsorption_energy_eV"] = metadata_df["relaxed_adsorption_energy_eV_step17"].combine_first(
                    metadata_df["relaxed_adsorption_energy_eV"]
                )
                metadata_df = metadata_df.drop(columns=["relaxed_adsorption_energy_eV_step17", "merge_key"])

    step18_path = first_existing(STEP18_CANDIDATES)
    if step18_path is not None:
        step18_df = safe_read_csv(step18_path)
        if not step18_df.empty:
            key_col = first_existing_col(step18_df, ["candidate_label", "system_id"])
            keep_cols = [c for c in [
                "max_delta_cf_bond_length_A",
                "max_final_cf_bond_length_A",
                "best_bond_activation_class",
                "best_bond_meaningful_activation_flag",
            ] if c in step18_df.columns]
            if key_col is not None and keep_cols:
                use = step18_df[[key_col] + keep_cols].copy().rename(columns={key_col: "merge_key"})
                metadata_df["merge_key"] = metadata_df["candidate_label"]
                metadata_df = metadata_df.merge(use, on="merge_key", how="left", suffixes=("", "_step18"))
                for c in keep_cols:
                    alt = f"{c}_step18"
                    if alt in metadata_df.columns:
                        metadata_df[c] = metadata_df[alt].combine_first(metadata_df[c])
                        metadata_df = metadata_df.drop(columns=[alt])
                metadata_df = metadata_df.drop(columns=["merge_key"])

    return metadata_df

# ----------------------------
# LOAD HOSTS
# ----------------------------
host_df = get_host_table()

if host_df.empty:
    reason = (
        f"No usable host structures were found.\n"
        f"Expected a non-empty file at: {HOST_META_PATH}\n"
        "with readable host_cif_path entries."
    )
    pd.DataFrame([{"reason": reason}]).to_csv(STEP19_DIR / "step19_dopant_site_sweep_failures.csv", index=False)
    with open(STEP19_DIR / "step19_dopant_site_sweep_status.txt", "w", encoding="utf-8") as f:
        f.write(reason + "\n")
    raise FileNotFoundError(reason)

print(f"Loaded {len(host_df)} host structures for Step 19.")
display_cols = [c for c in [
    "material_id", "formula", "host_family", "host_element_for_substitution",
    "suggested_dopants", "resolved_structure_path", "host_score"
] if c in host_df.columns]
display(host_df[display_cols].head(20))

# ----------------------------
# GENERATE SWEEP
# ----------------------------
metadata_rows = []
failure_rows = []

for _, row in host_df.iterrows():
    rowd = row.to_dict()

    host_material_id = safe_str(rowd.get("material_id", ""))
    host_formula = safe_str(rowd.get("formula", ""))
    host_family = safe_str(rowd.get("host_family", ""))
    host_element = safe_str(rowd.get("host_element_for_substitution", ""))
    facet = "bulk"
    host_kind = "bulk"

    host_path = Path(str(rowd["resolved_structure_path"]))

    try:
        host_structure = structure_from_file(host_path)
    except Exception as e:
        failure_rows.append({
            "host_material_id": host_material_id,
            "host_formula": host_formula,
            "reason": f"Could not read structure: {e}",
        })
        print(f"[FAIL] Could not read {host_formula}")
        continue

    site_df = rank_sites_for_substitution(host_structure, host_element=host_element)
    if site_df.empty:
        failure_rows.append({
            "host_material_id": host_material_id,
            "host_formula": host_formula,
            "reason": f"No substitution sites found for host element '{host_element}'.",
        })
        print(f"[SKIP] No substitution sites for {host_formula}")
        continue

    suggested = parse_dopant_list(rowd.get("suggested_dopants", ""))
    dopants = suggested if suggested else DEFAULT_DOPANTS

    total_replaceable_sites = len(get_target_site_indices(host_structure, host_element))

    for dopant in dopants:
        for n_sub in SUBSTITUTION_COUNTS:
            combos = generate_site_combos(host_structure, site_df, n_sub=n_sub)
            if not combos:
                failure_rows.append({
                    "host_material_id": host_material_id,
                    "host_formula": host_formula,
                    "dopant": dopant,
                    "substitution_count": n_sub,
                    "reason": "No valid site combinations generated.",
                })
                continue

            for combo_rank, combo in enumerate(combos, start=1):
                site_indices = list(combo["site_indices"])
                old_species = values_for_indices(site_df, site_indices, "site_species_before")

                if all(str(s) == dopant for s in old_species):
                    continue

                doped = host_structure.copy()
                try:
                    for site_idx in site_indices:
                        doped.replace(site_idx, dopant)
                except Exception as e:
                    failure_rows.append({
                        "host_material_id": host_material_id,
                        "host_formula": host_formula,
                        "dopant": dopant,
                        "site_indices": str(site_indices),
                        "reason": f"Replacement failed: {e}",
                    })
                    continue

                candidate_label = sanitize_name(
                    f"{host_material_id}_{host_formula}_{facet}_{dopant}_nsub{n_sub}_sites{'-'.join(map(str, site_indices))}"
                )

                cif_path = GEN_DIR / f"{candidate_label}.cif"
                xyz_path = GEN_DIR / f"{candidate_label}.xyz"

                cif_ok, xyz_ok = write_structure_files(
                    doped,
                    cif_path=cif_path if WRITE_CIF else None,
                    xyz_path=xyz_path if WRITE_XYZ else None
                )

                # keep the row if at least one structure file succeeded
                if not cif_ok and not xyz_ok:
                    failure_rows.append({
                        "host_material_id": host_material_id,
                        "host_formula": host_formula,
                        "dopant": dopant,
                        "site_indices": str(site_indices),
                        "reason": "Could not write CIF or XYZ output.",
                    })
                    continue

                coord_list = values_for_indices(site_df, site_indices, "cutoff_coordination")
                ocoord_list = values_for_indices(site_df, site_indices, "oxygen_coordination")
                mo_list = values_for_indices(site_df, site_indices, "mean_m_o_distance_A")
                z_list = values_for_indices(site_df, site_indices, "z_norm_top_surface")
                prio_list = values_for_indices(site_df, site_indices, "site_priority_score")
                nn_list = values_for_indices(site_df, site_indices, "neighbor_symbols")

                metadata_rows.append({
                    "system_id": candidate_label,
                    "candidate_label": candidate_label,
                    "host_kind": host_kind,
                    "host_material_id": host_material_id,
                    "host_formula": host_formula,
                    "host_family": host_family,
                    "facet": facet,
                    "host_element_for_substitution": host_element,
                    "dopant": dopant,
                    "substitution_count": n_sub,
                    "dopant_fraction_of_replaceable_sites": (n_sub / total_replaceable_sites) if total_replaceable_sites > 0 else np.nan,
                    "total_replaceable_sites": total_replaceable_sites,
                    "site_indices": str(site_indices),
                    "primary_site_index": site_indices[0] if site_indices else np.nan,
                    "site_species_before": str(old_species),
                    "avg_local_coordination": mean_of_list(coord_list),
                    "avg_oxygen_coordination": mean_of_list(ocoord_list),
                    "avg_mean_m_o_distance_A": mean_of_list(mo_list),
                    "avg_site_top_z_norm": mean_of_list(z_list),
                    "avg_site_priority_score": mean_of_list(prio_list),
                    "site_priority_score_list": str(prio_list),
                    "site_coordination_list": str(coord_list),
                    "site_oxygen_coordination_list": str(ocoord_list),
                    "site_mean_m_o_distance_A_list": str(mo_list),
                    "site_top_z_norm_list": str(z_list),
                    "site_neighbor_symbols_list": str(nn_list),
                    "combo_rank_within_dopant_count": combo_rank,
                    "combo_priority_score": combo["combo_priority_score"],
                    "combo_distance_penalty": combo["combo_distance_penalty"],
                    "min_interatomic_distance_A": min_interatomic_distance(doped),
                    "input_host_structure_path": str(host_path),
                    "doped_cif_path": str(cif_path) if cif_ok else "",
                    "doped_xyz_path": str(xyz_path) if xyz_ok else "",
                    "relaxed_adsorption_energy_eV": np.nan,
                    "max_delta_cf_bond_length_A": np.nan,
                    "max_final_cf_bond_length_A": np.nan,
                    "best_bond_activation_class": np.nan,
                    "best_bond_meaningful_activation_flag": np.nan,
                })

    print(f"[OK] Finished host: {host_formula} ({host_material_id})")

metadata_df = pd.DataFrame(metadata_rows)
failure_df = pd.DataFrame(failure_rows)

# ----------------------------
# SAFE STOP IF EMPTY
# ----------------------------
if metadata_df.empty:
    failure_path = STEP19_DIR / "step19_dopant_site_sweep_failures.csv"
    status_path = STEP19_DIR / "step19_dopant_site_sweep_status.txt"
    metadata_path = STEP19_DIR / "step19_dopant_site_sweep_metadata.csv"
    ranked_path = STEP19_DIR / "step19_dopant_site_sweep_ranked.csv"
    summary_path = STEP19_DIR / "step19_dopant_site_sweep_summary.csv"

    pd.DataFrame().to_csv(metadata_path, index=False)
    pd.DataFrame().to_csv(ranked_path, index=False)
    pd.DataFrame().to_csv(summary_path, index=False)
    failure_df.to_csv(failure_path, index=False)

    reason = (
        "No doped sweep structures were generated.\n"
        "Most likely causes:\n"
        "1) host structure paths were unreadable\n"
        "2) no substitution sites were found for host_element_for_substitution\n"
        "3) all output writes failed\n"
        "Check step19_dopant_site_sweep_failures.csv for per-host details."
    )
    with open(status_path, "w", encoding="utf-8") as f:
        f.write(reason + "\n")

    print(reason)
    print("\nSaved:")
    print(" -", metadata_path)
    print(" -", ranked_path)
    print(" -", summary_path)
    print(" -", failure_path)
    print(" -", status_path)

    if not failure_df.empty:
        print("\nFailures / skipped cases:")
        display(failure_df.head(30))
else:
    # ----------------------------
    # OPTIONAL MERGES
    # ----------------------------
    metadata_df = merge_optional_step17_step18(metadata_df)

    # ----------------------------
    # RANKING
    # ----------------------------
    metadata_df["site_quality_norm"] = minmax_scale(metadata_df["avg_site_priority_score"])
    metadata_df["combo_quality_norm"] = minmax_scale(metadata_df["combo_priority_score"])
    metadata_df["concentration_norm"] = minmax_scale(metadata_df["dopant_fraction_of_replaceable_sites"])

    if metadata_df["relaxed_adsorption_energy_eV"].notna().sum() > 0:
        ads = pd.to_numeric(metadata_df["relaxed_adsorption_energy_eV"], errors="coerce")
        metadata_df["adsorption_quality_norm"] = 1.0 - minmax_scale(ads)
    else:
        metadata_df["adsorption_quality_norm"] = 0.5

    if metadata_df["max_delta_cf_bond_length_A"].notna().sum() > 0:
        metadata_df["activation_quality_norm"] = minmax_scale(metadata_df["max_delta_cf_bond_length_A"])
    else:
        metadata_df["activation_quality_norm"] = 0.5

    metadata_df["sweep_priority_score"] = (
        0.35 * metadata_df["site_quality_norm"].fillna(0.5) +
        0.20 * metadata_df["combo_quality_norm"].fillna(0.5) +
        0.10 * metadata_df["concentration_norm"].fillna(0.5) +
        0.20 * metadata_df["adsorption_quality_norm"].fillna(0.5) +
        0.15 * metadata_df["activation_quality_norm"].fillna(0.5)
    )

    metadata_df["overall_sweep_rank"] = metadata_df["sweep_priority_score"].rank(method="first", ascending=False)

    summary_df = (
        metadata_df.groupby(
            ["host_formula", "host_material_id", "facet", "dopant", "substitution_count"],
            as_index=False
        )
        .agg(
            n_structures=("candidate_label", "size"),
            best_sweep_priority_score=("sweep_priority_score", "max"),
            mean_sweep_priority_score=("sweep_priority_score", "mean"),
            mean_avg_local_coordination=("avg_local_coordination", "mean"),
            mean_relaxed_adsorption_energy_eV=("relaxed_adsorption_energy_eV", "mean"),
            max_cf_activation_delta_A=("max_delta_cf_bond_length_A", "max"),
            max_final_cf_bond_length_A=("max_final_cf_bond_length_A", "max"),
        )
        .sort_values(
            ["best_sweep_priority_score", "max_cf_activation_delta_A"],
            ascending=[False, False]
        )
        .reset_index(drop=True)
    )

    # ----------------------------
    # SAVE
    # ----------------------------
    metadata_path = STEP19_DIR / "step19_dopant_site_sweep_metadata.csv"
    ranked_path = STEP19_DIR / "step19_dopant_site_sweep_ranked.csv"
    summary_path = STEP19_DIR / "step19_dopant_site_sweep_summary.csv"
    failures_path = STEP19_DIR / "step19_dopant_site_sweep_failures.csv"
    status_path = STEP19_DIR / "step19_dopant_site_sweep_status.txt"

    metadata_df.to_csv(metadata_path, index=False)
    metadata_df.sort_values(
        ["sweep_priority_score", "host_formula", "dopant"],
        ascending=[False, True, True]
    ).to_csv(ranked_path, index=False)
    summary_df.to_csv(summary_path, index=False)
    failure_df.to_csv(failures_path, index=False)

    with open(status_path, "w", encoding="utf-8") as f:
        f.write("Step 19 completed successfully.\n")

    print("\nSaved:")
    print(" -", metadata_path)
    print(" -", ranked_path)
    print(" -", summary_path)
    print(" -", failures_path)
    print(" -", status_path)

    print("\nTop generated dopant-site sweep candidates:")
    show_cols = [
        "overall_sweep_rank",
        "candidate_label",
        "host_formula",
        "host_material_id",
        "facet",
        "host_element_for_substitution",
        "dopant",
        "substitution_count",
        "primary_site_index",
        "avg_local_coordination",
        "avg_oxygen_coordination",
        "relaxed_adsorption_energy_eV",
        "max_delta_cf_bond_length_A",
        "max_final_cf_bond_length_A",
        "best_bond_activation_class",
        "best_bond_meaningful_activation_flag",
        "sweep_priority_score",
    ]
    show_cols = [c for c in show_cols if c in metadata_df.columns]
    display(
        metadata_df.sort_values("sweep_priority_score", ascending=False)[show_cols].head(30)
    )

    print("\nSummary by host / dopant / substitution count:")
    display(summary_df.head(30))

    if not failure_df.empty:
        print("\nFailures / skipped cases:")
        display(failure_df.head(20))

# ============================================
# STEP 20) DESCRIPTOR EXTRACTION NOTEBOOK
# SAFE PATH-HANDLING VERSION
# ============================================
# Builds a master descriptor table for each adsorbate-system pair.
#
# Main descriptor groups:
# - material / slab descriptors
# - dopant elemental descriptors
# - PFAS descriptors
# - geometry descriptors from placement / relaxation
# - adsorption descriptors from Step 17
# - C-F bond stretch descriptors from relaxed combined systems
#
# Default behavior:
# - uses Step 17 BEST-POSE results if available
# - falls back to Step 17 ALL-POSE results if needed
# - computes max C-F stretch from relaxed PFAS vs relaxed slab+PFAS structures
#
# This version fixes path issues when some path columns contain NaN floats.

!pip -q install ase pandas numpy pymatgen

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from IPython.display import display

from ase.io import read
from ase.neighborlist import neighbor_list, natural_cutoffs
from pymatgen.core.periodic_table import Element

# --------------------------------------------------
# PATHS
# --------------------------------------------------
BASE_DIR = Path(".").resolve()
RESULTS_DIR = BASE_DIR / "results"
DATA_DIR = BASE_DIR / "data"
PROCESSED_DIR = DATA_DIR / "processed"

SLAB_META_PATH = RESULTS_DIR / "surface_slabs" / "surface_slab_metadata.csv"
PFAS_META_PATH = PROCESSED_DIR / "pfas_big10_library_metadata.csv"
PLACEMENT_META_PATH = RESULTS_DIR / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv"

STEP17_BEST_PATH = RESULTS_DIR / "adsorption_energy" / "step17_adsorption_energy_best_pose_per_surface_pfas.csv"
STEP17_ALL_PATH = RESULTS_DIR / "adsorption_energy" / "step17_adsorption_energy_all_poses.csv"

COMBINED_RELAX_PATH = RESULTS_DIR / "surface_pfas_relaxations" / "relaxed_surface_pfas_metadata.csv"
PFAS_RELAX_PATH = RESULTS_DIR / "pfas_relaxations" / "pfas_relaxed_energies.csv"
SLAB_RELAX_PATH = RESULTS_DIR / "surface_slab_relaxations" / "relaxed_slab_energies.csv"

DESC_DIR = RESULTS_DIR / "descriptor_analysis"
DESC_DIR.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# SETTINGS
# --------------------------------------------------
USE_BEST_POSE_ONLY = True
MAX_ROWS = None

COORDINATION_CUTOFF_MULTIPLIER = 1.20
CF_STRETCH_WARNING_THRESHOLD_A = 0.10

# --------------------------------------------------
# HELPERS
# --------------------------------------------------
def safe_text(x):
    if x is None:
        return ""
    if isinstance(x, float) and pd.isna(x):
        return ""
    return str(x)

def sanitize_name(text):
    text = safe_text(text)
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text)
    text = re.sub(r"_+", "_", text).strip("_.")
    return text or "item"

def parse_json_list(value):
    if value is None:
        return []
    if isinstance(value, list):
        return value
    txt = safe_text(value).strip()
    if not txt:
        return []
    try:
        out = json.loads(txt)
        if isinstance(out, list):
            return out
    except Exception:
        pass
    return []

def is_valid_path_value(x):
    if x is None:
        return False
    if isinstance(x, float) and pd.isna(x):
        return False
    txt = str(x).strip()
    if not txt:
        return False
    if txt.lower() in {"nan", "none", "null"}:
        return False
    return True

_path_cache = {}

def detect_existing_path(*paths):
    for p in paths:
        if not is_valid_path_value(p):
            continue

        key = str(p)
        if key in _path_cache:
            return _path_cache[key]

        try:
            candidate = Path(str(p))
        except Exception:
            continue

        if candidate.exists():
            resolved = candidate.resolve()
            _path_cache[key] = resolved
            return resolved

        _path_cache[key] = None

    return None

def make_slab_id_from_row(row):
    candidate_type = safe_text(row.get("candidate_type", "slab")) or "slab"
    source_piece = (
        safe_text(row.get("source_id", "")) or
        safe_text(row.get("parent_material_id", "")) or
        safe_text(row.get("slab_row_index", "")) or
        "unknown"
    )
    facet_piece = safe_text(row.get("miller_index", "facet")) or "facet"
    term_piece = safe_text(row.get("termination_number", 0)) or "0"
    return sanitize_name(f"{candidate_type}_{source_piece}_{facet_piece}_term{term_piece}")

def make_pfas_id_from_row(row):
    label = (
        safe_text(row.get("pfas_label", "")) or
        safe_text(row.get("label", "")) or
        "pfas"
    )
    cid = (
        safe_text(row.get("pfas_cid", "")) or
        safe_text(row.get("cid", "")) or
        "NA"
    )
    return sanitize_name(f"{label}_cid{cid}")

def ensure_slab_id(df):
    if "slab_id" not in df.columns:
        df = df.copy()
        df["slab_id"] = df.apply(make_slab_id_from_row, axis=1)
    return df

def ensure_pfas_id(df):
    if "pfas_id" not in df.columns:
        df = df.copy()
        df["pfas_id"] = df.apply(make_pfas_id_from_row, axis=1)
    return df

def convert_unit_value(x):
    if x is None:
        return np.nan
    try:
        return float(x)
    except Exception:
        try:
            return float(str(x).split()[0])
        except Exception:
            return np.nan

def choose_oxidation_state_guess(symbol):
    try:
        el = Element(symbol)
        states = list(el.common_oxidation_states)
        if len(states) == 0:
            states = list(el.oxidation_states)
        if len(states) == 0:
            return np.nan
        positive = [s for s in states if s > 0]
        if positive:
            return int(sorted(positive, key=lambda x: (abs(x), x))[0])
        return int(states[0])
    except Exception:
        return np.nan

def get_element_descriptor_dict(symbol):
    symbol = safe_text(symbol).strip()
    if not symbol:
        return {
            "dopant_electronegativity": np.nan,
            "dopant_atomic_radius_A": np.nan,
            "dopant_atomic_mass": np.nan,
            "dopant_group": np.nan,
            "dopant_period": np.nan,
            "dopant_row": np.nan,
            "dopant_oxidation_state_guess": np.nan,
        }

    try:
        el = Element(symbol)
        return {
            "dopant_electronegativity": convert_unit_value(getattr(el, "X", np.nan)),
            "dopant_atomic_radius_A": convert_unit_value(getattr(el, "atomic_radius", np.nan)),
            "dopant_atomic_mass": convert_unit_value(getattr(el, "atomic_mass", np.nan)),
            "dopant_group": convert_unit_value(getattr(el, "group", np.nan)),
            "dopant_period": convert_unit_value(getattr(el, "row", np.nan)),
            "dopant_row": convert_unit_value(getattr(el, "row", np.nan)),
            "dopant_oxidation_state_guess": choose_oxidation_state_guess(symbol),
        }
    except Exception:
        return {
            "dopant_electronegativity": np.nan,
            "dopant_atomic_radius_A": np.nan,
            "dopant_atomic_mass": np.nan,
            "dopant_group": np.nan,
            "dopant_period": np.nan,
            "dopant_row": np.nan,
            "dopant_oxidation_state_guess": np.nan,
        }

def load_atoms(path):
    return read(str(path))

def parse_sdf_v2000(sdf_path):
    lines = Path(sdf_path).read_text(encoding="utf-8", errors="ignore").splitlines()
    counts_idx = None

    for i, line in enumerate(lines[:25]):
        if "V2000" in line:
            counts_idx = i
            break

    if counts_idx is None:
        raise RuntimeError(f"Could not find V2000 counts line in {sdf_path}")

    counts_line = lines[counts_idx]
    try:
        n_atoms = int(counts_line[0:3])
        n_bonds = int(counts_line[3:6])
    except Exception:
        parts = counts_line.split()
        n_atoms = int(parts[0])
        n_bonds = int(parts[1])

    atom_start = counts_idx + 1
    bond_start = atom_start + n_atoms

    symbols = []
    coords = []
    for line in lines[atom_start:bond_start]:
        try:
            x = float(line[0:10])
            y = float(line[10:20])
            z = float(line[20:30])
            sym = line[31:34].strip()
        except Exception:
            parts = line.split()
            x, y, z = map(float, parts[:3])
            sym = parts[3]
        symbols.append(sym)
        coords.append([x, y, z])

    bonds = []
    for line in lines[bond_start:bond_start + n_bonds]:
        try:
            i = int(line[0:3]) - 1
            j = int(line[3:6]) - 1
            order = int(line[6:9])
        except Exception:
            parts = line.split()
            i = int(parts[0]) - 1
            j = int(parts[1]) - 1
            order = int(parts[2])
        bonds.append((i, j, order))

    return symbols, np.array(coords, dtype=float), bonds

def get_cf_pairs_from_sdf(sdf_path):
    symbols, coords, bonds = parse_sdf_v2000(sdf_path)
    cf_pairs = []
    for i, j, order in bonds:
        pair = {symbols[i], symbols[j]}
        if pair == {"C", "F"}:
            cf_pairs.append((i, j))
    return symbols, coords, cf_pairs

def pair_length(coords, i, j):
    return float(np.linalg.norm(coords[i] - coords[j]))

# --------------------------------------------------
# LOAD TABLES
# --------------------------------------------------
if not SLAB_META_PATH.exists():
    raise FileNotFoundError(f"Missing slab metadata: {SLAB_META_PATH}")
if not PFAS_META_PATH.exists():
    raise FileNotFoundError(f"Missing PFAS metadata: {PFAS_META_PATH}")
if not PLACEMENT_META_PATH.exists():
    raise FileNotFoundError(f"Missing placement metadata: {PLACEMENT_META_PATH}")

slab_meta = pd.read_csv(SLAB_META_PATH)
pfas_meta = pd.read_csv(PFAS_META_PATH)
placement_meta = pd.read_csv(PLACEMENT_META_PATH)

slab_meta = ensure_slab_id(slab_meta)
pfas_meta = ensure_pfas_id(pfas_meta)
placement_meta = ensure_slab_id(placement_meta)
placement_meta = ensure_pfas_id(placement_meta)

if USE_BEST_POSE_ONLY and STEP17_BEST_PATH.exists():
    step17 = pd.read_csv(STEP17_BEST_PATH)
    step17_source = "best_pose"
elif STEP17_ALL_PATH.exists():
    step17 = pd.read_csv(STEP17_ALL_PATH)
    step17_source = "all_poses"
else:
    raise FileNotFoundError(
        "Could not find Step 17 adsorption results. Need one of:\n"
        f"- {STEP17_BEST_PATH}\n"
        f"- {STEP17_ALL_PATH}"
    )

step17 = ensure_slab_id(step17)
step17 = ensure_pfas_id(step17)

combined_relax = pd.read_csv(COMBINED_RELAX_PATH) if COMBINED_RELAX_PATH.exists() else pd.DataFrame()
pfas_relax = pd.read_csv(PFAS_RELAX_PATH) if PFAS_RELAX_PATH.exists() else pd.DataFrame()
slab_relax = pd.read_csv(SLAB_RELAX_PATH) if SLAB_RELAX_PATH.exists() else pd.DataFrame()

if not combined_relax.empty:
    combined_relax = ensure_slab_id(combined_relax)
    combined_relax = ensure_pfas_id(combined_relax)

if not pfas_relax.empty:
    pfas_relax = ensure_pfas_id(pfas_relax)

if not slab_relax.empty:
    slab_relax = ensure_slab_id(slab_relax)

# --------------------------------------------------
# MERGE MASTER TABLE
# --------------------------------------------------
master = step17.copy()

placement_keep = [c for c in placement_meta.columns if c not in master.columns or c in {"placement_id"}]
master = master.merge(
    placement_meta[placement_keep],
    on="placement_id",
    how="left",
    suffixes=("", "_placement")
)

slab_keep = [c for c in slab_meta.columns if c not in master.columns or c in {"slab_id"}]
master = master.merge(
    slab_meta[slab_keep],
    on="slab_id",
    how="left",
    suffixes=("", "_slabmeta")
)

pfas_keep = [c for c in pfas_meta.columns if c not in master.columns or c in {"pfas_id"}]
master = master.merge(
    pfas_meta[pfas_keep],
    on="pfas_id",
    how="left",
    suffixes=("", "_pfasmeta")
)

if not combined_relax.empty and "placement_id" in combined_relax.columns:
    cr_keep = []
    for c in [
        "placement_id", "relaxed_xyz_path", "relaxed_cif_path",
        "energy_eV", "final_energy_eV", "final_fmax_eV_A", "converged"
    ]:
        if c in combined_relax.columns:
            cr_keep.append(c)
    combined_relax_sub = combined_relax[cr_keep].copy().rename(columns={
        "energy_eV": "combined_relaxed_energy_eV_step16",
        "final_energy_eV": "combined_final_energy_eV_step16",
        "final_fmax_eV_A": "combined_final_fmax_eV_A_step16",
        "converged": "combined_converged_step16",
        "relaxed_xyz_path": "combined_relaxed_xyz_path_step16",
        "relaxed_cif_path": "combined_relaxed_cif_path_step16",
    })
    master = master.merge(combined_relax_sub, on="placement_id", how="left")

if not pfas_relax.empty and "pfas_id" in pfas_relax.columns:
    pr_keep = []
    for c in [
        "pfas_id", "relaxed_xyz_path", "energy_eV", "final_energy_eV",
        "final_fmax_eV_A", "converged"
    ]:
        if c in pfas_relax.columns:
            pr_keep.append(c)
    pfas_relax_sub = pfas_relax[pr_keep].copy().rename(columns={
        "relaxed_xyz_path": "pfas_relaxed_xyz_path_step16",
        "energy_eV": "pfas_relaxed_energy_eV_step16",
        "final_energy_eV": "pfas_final_energy_eV_step16",
        "final_fmax_eV_A": "pfas_final_fmax_eV_A_step16",
        "converged": "pfas_converged_step16",
    })
    master = master.merge(pfas_relax_sub, on="pfas_id", how="left")

if not slab_relax.empty and "slab_id" in slab_relax.columns:
    sr_keep = []
    for c in [
        "slab_id", "relaxed_xyz_path", "relaxed_cif_path", "energy_eV",
        "final_energy_eV", "final_fmax_eV_A", "converged"
    ]:
        if c in slab_relax.columns:
            sr_keep.append(c)
    slab_relax_sub = slab_relax[sr_keep].copy().rename(columns={
        "relaxed_xyz_path": "slab_relaxed_xyz_path_step16",
        "relaxed_cif_path": "slab_relaxed_cif_path_step16",
        "energy_eV": "slab_relaxed_energy_eV_step16",
        "final_energy_eV": "slab_final_energy_eV_step16",
        "final_fmax_eV_A": "slab_final_fmax_eV_A_step16",
        "converged": "slab_converged_step16",
    })
    master = master.merge(slab_relax_sub, on="slab_id", how="left")

if MAX_ROWS is not None:
    master = master.head(MAX_ROWS).copy()

print("Step 17 source used:", step17_source)
print("Rows in descriptor master input:", len(master))

# --------------------------------------------------
# PRECOMPUTE DOPANT ELEMENT FEATURES
# --------------------------------------------------
dopant_feature_rows = []
for dopant in sorted(master["dopant"].dropna().astype(str).unique()):
    feats = get_element_descriptor_dict(dopant)
    feats["dopant"] = dopant
    dopant_feature_rows.append(feats)

dopant_feat_df = pd.DataFrame(dopant_feature_rows)
if not dopant_feat_df.empty:
    master = master.merge(dopant_feat_df, on="dopant", how="left")

# --------------------------------------------------
# COORDINATION NUMBER CACHE
# --------------------------------------------------
slab_coord_cache = {}
slab_atomcount_cache = {}
slab_atoms_path_cache = {}

def get_slab_structure_path_for_row(row):
    candidates = [
        row.get("slab_relaxed_cif_path_step16", None),
        row.get("slab_relaxed_xyz_path_step16", None),
        row.get("slab_cif_path", None),
    ]
    return detect_existing_path(*candidates)

def precompute_slab_neighbor_info(slab_id, row):
    if slab_id in slab_coord_cache:
        return

    structure_path = get_slab_structure_path_for_row(row)
    if structure_path is None:
        slab_coord_cache[slab_id] = {}
        slab_atomcount_cache[slab_id] = np.nan
        slab_atoms_path_cache[slab_id] = None
        return

    try:
        atoms = load_atoms(structure_path)
        slab_atoms_path_cache[slab_id] = str(structure_path)
        slab_atomcount_cache[slab_id] = int(len(atoms))

        cutoffs = natural_cutoffs(atoms, mult=COORDINATION_CUTOFF_MULTIPLIER)
        i_list, j_list = neighbor_list("ij", atoms, cutoffs)

        coord_map = {}
        for i, j in zip(i_list, j_list):
            coord_map.setdefault(int(i), set()).add(int(j))
        slab_coord_cache[slab_id] = {k: len(v) for k, v in coord_map.items()}
    except Exception:
        slab_coord_cache[slab_id] = {}
        slab_atomcount_cache[slab_id] = np.nan
        slab_atoms_path_cache[slab_id] = None

slab_pre_cols = [c for c in ["slab_id", "slab_cif_path"] if c in master.columns]
slab_pre_cols += [c for c in master.columns if c.startswith("slab_relaxed_")]
slab_pre_df = master[slab_pre_cols].drop_duplicates(subset=["slab_id"])

for _, row in slab_pre_df.iterrows():
    precompute_slab_neighbor_info(row["slab_id"], row)

def get_coordination_number(slab_id, atom_index):
    if pd.isna(atom_index):
        return np.nan
    try:
        atom_index = int(atom_index)
    except Exception:
        return np.nan
    coord_map = slab_coord_cache.get(slab_id, {})
    return int(coord_map.get(atom_index, 0)) if coord_map else np.nan

# --------------------------------------------------
# PFAS C-F TOPOLOGY CACHE
# --------------------------------------------------
pfas_cf_cache = {}

def get_pfas_reference_info(row):
    pfas_id = row["pfas_id"]
    if pfas_id in pfas_cf_cache:
        return

    sdf_path = detect_existing_path(row.get("sdf_path", None))
    relaxed_xyz_path = detect_existing_path(
        row.get("pfas_relaxed_xyz_path_step16", None),
        row.get("xyz_path", None),
    )

    out = {
        "n_cf_bonds": np.nan,
        "cf_pairs": [],
        "iso_cf_lengths": [],
        "pfas_n_atoms": np.nan,
        "pfas_relaxed_xyz_path": str(relaxed_xyz_path) if relaxed_xyz_path else None,
        "cf_parse_ok": 0,
    }

    if sdf_path is not None:
        try:
            symbols, coords0, cf_pairs = get_cf_pairs_from_sdf(sdf_path)
            out["n_cf_bonds"] = int(len(cf_pairs))
            out["cf_pairs"] = cf_pairs
            out["pfas_n_atoms"] = int(len(symbols))
            out["cf_parse_ok"] = 1

            if relaxed_xyz_path is not None:
                try:
                    atoms = load_atoms(relaxed_xyz_path)
                    iso_coords = np.array(atoms.get_positions(), dtype=float)
                    out["pfas_n_atoms"] = int(len(atoms))
                    iso_lengths = []
                    for i, j in cf_pairs:
                        if i < len(iso_coords) and j < len(iso_coords):
                            iso_lengths.append(pair_length(iso_coords, i, j))
                        else:
                            iso_lengths.append(np.nan)
                    out["iso_cf_lengths"] = iso_lengths
                except Exception:
                    out["iso_cf_lengths"] = [np.nan] * len(cf_pairs)
            else:
                out["iso_cf_lengths"] = [np.nan] * len(cf_pairs)
        except Exception:
            pass

    pfas_cf_cache[pfas_id] = out

for _, row in master.drop_duplicates(subset=["pfas_id"]).iterrows():
    get_pfas_reference_info(row)

# --------------------------------------------------
# COMBINED RELAXED C-F STRETCH CACHE
# --------------------------------------------------
placement_cf_cache = {}

def get_combined_structure_path_for_row(row):
    candidates = [
        row.get("combined_relaxed_cif_path_step16", None),
        row.get("combined_relaxed_xyz_path_step16", None),
        row.get("combined_cif_path", None),
        row.get("combined_xyz_path", None),
    ]
    return detect_existing_path(*candidates)

def compute_cf_stretch_for_row(row):
    placement_id = row["placement_id"]
    if placement_id in placement_cf_cache:
        return placement_cf_cache[placement_id]

    pfas_id = row["pfas_id"]
    slab_id = row["slab_id"]

    cf_ref = pfas_cf_cache.get(pfas_id, {})
    cf_pairs = cf_ref.get("cf_pairs", [])
    iso_lengths = cf_ref.get("iso_cf_lengths", [])

    result = {
        "n_cf_bonds": cf_ref.get("n_cf_bonds", np.nan),
        "max_cf_stretch_A": np.nan,
        "mean_cf_stretch_A": np.nan,
        "max_relaxed_cf_length_A": np.nan,
        "cf_stretch_warning_flag": 0,
        "cf_longest_bond_pair_json": None,
        "cf_lengths_relaxed_json": None,
        "cf_stretches_json": None,
        "combined_structure_path_used": None,
    }

    if len(cf_pairs) == 0:
        placement_cf_cache[placement_id] = result
        return result

    combined_path = get_combined_structure_path_for_row(row)
    if combined_path is None:
        placement_cf_cache[placement_id] = result
        return result

    slab_n = slab_atomcount_cache.get(slab_id, np.nan)
    if pd.isna(slab_n):
        slab_struct_path = get_slab_structure_path_for_row(row)
        if slab_struct_path is not None:
            try:
                slab_n = len(load_atoms(slab_struct_path))
                slab_atomcount_cache[slab_id] = slab_n
            except Exception:
                slab_n = np.nan

    if pd.isna(slab_n):
        placement_cf_cache[placement_id] = result
        return result

    try:
        comb_atoms = load_atoms(combined_path)
        comb_coords = np.array(comb_atoms.get_positions(), dtype=float)
        slab_n = int(slab_n)

        relaxed_lengths = []
        stretches = []

        for k, (i, j) in enumerate(cf_pairs):
            ii = slab_n + int(i)
            jj = slab_n + int(j)

            if ii >= len(comb_coords) or jj >= len(comb_coords):
                relaxed_lengths.append(np.nan)
                stretches.append(np.nan)
                continue

            l_rel = pair_length(comb_coords, ii, jj)
            relaxed_lengths.append(l_rel)

            if k < len(iso_lengths) and not pd.isna(iso_lengths[k]):
                stretches.append(l_rel - iso_lengths[k])
            else:
                stretches.append(np.nan)

        if len(relaxed_lengths) > 0 and np.isfinite(np.nanmax(relaxed_lengths)):
            max_rel_idx = int(np.nanargmax(relaxed_lengths))
            longest_pair = cf_pairs[max_rel_idx]
            max_rel_len = float(np.nanmax(relaxed_lengths))
        else:
            longest_pair = None
            max_rel_len = np.nan

        if len(stretches) > 0 and np.isfinite(np.nanmax(stretches)):
            max_stretch = float(np.nanmax(stretches))
        else:
            max_stretch = np.nan

        mean_stretch = float(np.nanmean(stretches)) if np.any(pd.notna(pd.Series(stretches))) else np.nan

        result = {
            "n_cf_bonds": int(len(cf_pairs)),
            "max_cf_stretch_A": max_stretch,
            "mean_cf_stretch_A": mean_stretch,
            "max_relaxed_cf_length_A": max_rel_len,
            "cf_stretch_warning_flag": int(pd.notna(max_stretch) and max_stretch >= CF_STRETCH_WARNING_THRESHOLD_A),
            "cf_longest_bond_pair_json": json.dumps(list(longest_pair)) if longest_pair is not None else None,
            "cf_lengths_relaxed_json": json.dumps([None if pd.isna(x) else float(x) for x in relaxed_lengths]),
            "cf_stretches_json": json.dumps([None if pd.isna(x) else float(x) for x in stretches]),
            "combined_structure_path_used": str(combined_path),
        }

    except Exception:
        pass

    placement_cf_cache[placement_id] = result
    return result

# --------------------------------------------------
# BUILD ROW-LEVEL DESCRIPTORS
# --------------------------------------------------
descriptor_rows = []

for _, row in master.iterrows():
    slab_id = row["slab_id"]
    pfas_id = row["pfas_id"]
    placement_id = row["placement_id"]

    nearest_active_idx = row.get("nearest_active_atom_index", np.nan)
    anchor_idx = row.get("anchor_atom_index", np.nan)

    nearest_coord = get_coordination_number(slab_id, nearest_active_idx)
    anchor_coord = get_coordination_number(slab_id, anchor_idx)

    cf_info = compute_cf_stretch_for_row(row)

    descriptor_row = {
        "placement_id": placement_id,
        "slab_id": slab_id,
        "pfas_id": pfas_id,
        "descriptor_source_step17": step17_source,

        "candidate_type": row.get("candidate_type", None),
        "source_id": row.get("source_id", None),
        "parent_material_id": row.get("parent_material_id", None),
        "parent_formula": row.get("parent_formula", None),
        "formula_label": row.get("formula_label", None),
        "dopant": row.get("dopant", None),
        "miller_index": row.get("miller_index", None),
        "termination_number": row.get("termination_number", None),
        "termination_type": row.get("termination_type", None),

        "surface_area_A2": row.get("surface_area_A2", np.nan),
        "slab_thickness_A": row.get("slab_thickness_A", np.nan),
        "vacuum_A_est": row.get("vacuum_A_est", np.nan),
        "n_atomic_layers_est": row.get("n_atomic_layers_est", np.nan),
        "is_polar_est": row.get("is_polar_est", np.nan),
        "dopant_exposed_on_top": row.get("dopant_exposed_on_top", np.nan),

        "dopant_electronegativity": row.get("dopant_electronegativity", np.nan),
        "dopant_atomic_radius_A": row.get("dopant_atomic_radius_A", np.nan),
        "dopant_atomic_mass": row.get("dopant_atomic_mass", np.nan),
        "dopant_group": row.get("dopant_group", np.nan),
        "dopant_period": row.get("dopant_period", np.nan),
        "dopant_oxidation_state_guess": row.get("dopant_oxidation_state_guess", np.nan),

        "pfas_label": row.get("pfas_label", row.get("label", None)),
        "pfas_cid": row.get("pfas_cid", row.get("cid", None)),
        "headgroup_type": row.get("headgroup_type", None),
        "chain_length_tag": row.get("chain_length_tag", None),
        "carbon_count": row.get("carbon_count", np.nan),
        "fluorine_count": row.get("fluorine_count", np.nan),
        "oxygen_count": row.get("oxygen_count", np.nan),
        "sulfur_count": row.get("sulfur_count", np.nan),
        "hydrogen_count": row.get("hydrogen_count", np.nan),
        "nitrogen_count": row.get("nitrogen_count", np.nan),
        "molecular_weight_pubchem": row.get("molecular_weight_pubchem", np.nan),
        "expected_charge_pH7": row.get("expected_charge_pH7", np.nan),
        "charge_tag": row.get("charge_tag", None),
        "geometry_source": row.get("geometry_source", None),

        "pose_label": row.get("pose_label", None),
        "start_distance_input_A": row.get("start_distance_input_A", np.nan),
        "collision_shift_added_A": row.get("collision_shift_added_A", np.nan),
        "min_adsorbate_slab_distance_A": row.get("min_adsorbate_slab_distance_A", np.nan),
        "surface_head_distance_A": row.get("nearest_active_dist_to_head_A", np.nan),
        "anchor_atom_index": anchor_idx,
        "anchor_atom_symbol": row.get("anchor_atom_symbol", None),
        "anchor_kind": row.get("anchor_kind", None),
        "anchor_coordination_number": anchor_coord,
        "nearest_active_atom_index": nearest_active_idx,
        "nearest_active_atom_symbol": row.get("nearest_active_atom_symbol", None),
        "nearest_active_coordination_number": nearest_coord,

        "delta_Eads_eV": row.get("delta_Eads_eV", np.nan),
        "adsorption_regime": row.get("adsorption_regime", None),
        "balance_score": row.get("balance_score", np.nan),
        "balance_distance_from_target_eV": row.get("balance_distance_from_target_eV", np.nan),
        "is_in_balanced_window": row.get("is_in_balanced_window", np.nan),

        "n_cf_bonds": cf_info["n_cf_bonds"],
        "max_cf_stretch_A": cf_info["max_cf_stretch_A"],
        "mean_cf_stretch_A": cf_info["mean_cf_stretch_A"],
        "max_relaxed_cf_length_A": cf_info["max_relaxed_cf_length_A"],
        "cf_stretch_warning_flag": cf_info["cf_stretch_warning_flag"],
        "cf_longest_bond_pair_json": cf_info["cf_longest_bond_pair_json"],
        "cf_lengths_relaxed_json": cf_info["cf_lengths_relaxed_json"],
        "cf_stretches_json": cf_info["cf_stretches_json"],

        "combined_structure_path_used": cf_info["combined_structure_path_used"],
        "slab_structure_path_used": slab_atoms_path_cache.get(slab_id, None),
        "pfas_relaxed_xyz_path_step16": row.get("pfas_relaxed_xyz_path_step16", None),
        "combined_relaxed_cif_path_step16": row.get("combined_relaxed_cif_path_step16", None),
        "combined_relaxed_xyz_path_step16": row.get("combined_relaxed_xyz_path_step16", None),
    }

    descriptor_rows.append(descriptor_row)

descriptor_df = pd.DataFrame(descriptor_rows)

# --------------------------------------------------
# RANKING / SUMMARY TABLES
# --------------------------------------------------
descriptor_df["cf_activation_rank_desc"] = descriptor_df["max_cf_stretch_A"].rank(
    method="dense", ascending=False
)
descriptor_df["adsorption_balance_rank_asc"] = descriptor_df["balance_distance_from_target_eV"].rank(
    method="dense", ascending=True
)

descriptor_df["combined_descriptor_score"] = (
    -descriptor_df["balance_distance_from_target_eV"].fillna(np.inf).replace(np.inf, 9999)
    + descriptor_df["max_cf_stretch_A"].fillna(0.0)
)

ranked_df = descriptor_df.sort_values(
    by=["combined_descriptor_score", "max_cf_stretch_A", "delta_Eads_eV"],
    ascending=[False, False, True],
    na_position="last"
).copy()

summary_by_dopant = (
    descriptor_df.groupby(["dopant"], dropna=False)
    .agg(
        n_rows=("placement_id", "size"),
        mean_delta_Eads_eV=("delta_Eads_eV", "mean"),
        mean_surface_head_distance_A=("surface_head_distance_A", "mean"),
        mean_max_cf_stretch_A=("max_cf_stretch_A", "mean"),
        max_max_cf_stretch_A=("max_cf_stretch_A", "max"),
        frac_balanced_window=("is_in_balanced_window", "mean"),
    )
    .reset_index()
    .sort_values(["mean_max_cf_stretch_A", "frac_balanced_window"], ascending=[False, False])
)

summary_by_pfas = (
    descriptor_df.groupby(["pfas_label", "headgroup_type", "chain_length_tag"], dropna=False)
    .agg(
        n_rows=("placement_id", "size"),
        mean_delta_Eads_eV=("delta_Eads_eV", "mean"),
        mean_surface_head_distance_A=("surface_head_distance_A", "mean"),
        mean_max_cf_stretch_A=("max_cf_stretch_A", "mean"),
        max_max_cf_stretch_A=("max_cf_stretch_A", "max"),
        frac_balanced_window=("is_in_balanced_window", "mean"),
    )
    .reset_index()
    .sort_values(["mean_max_cf_stretch_A", "frac_balanced_window"], ascending=[False, False])
)

missingness_df = pd.DataFrame({
    "column": descriptor_df.columns,
    "missing_n": [int(descriptor_df[c].isna().sum()) for c in descriptor_df.columns],
    "missing_frac": [float(descriptor_df[c].isna().mean()) for c in descriptor_df.columns],
}).sort_values(["missing_frac", "missing_n"], ascending=[False, False])

# --------------------------------------------------
# SAVE OUTPUTS
# --------------------------------------------------
MASTER_DESC_PATH = DESC_DIR / "step20_master_descriptor_table.csv"
RANKED_PATH = DESC_DIR / "step20_ranked_descriptor_table.csv"
DOPANT_SUMMARY_PATH = DESC_DIR / "step20_descriptor_summary_by_dopant.csv"
PFAS_SUMMARY_PATH = DESC_DIR / "step20_descriptor_summary_by_pfas.csv"
MISSINGNESS_PATH = DESC_DIR / "step20_descriptor_missingness_report.csv"

descriptor_df.to_csv(MASTER_DESC_PATH, index=False)
ranked_df.to_csv(RANKED_PATH, index=False)
summary_by_dopant.to_csv(DOPANT_SUMMARY_PATH, index=False)
summary_by_pfas.to_csv(PFAS_SUMMARY_PATH, index=False)
missingness_df.to_csv(MISSINGNESS_PATH, index=False)

# --------------------------------------------------
# DISPLAY
# --------------------------------------------------
print("Step 20 descriptor extraction complete.")
print("\nSaved:")
print(" -", MASTER_DESC_PATH)
print(" -", RANKED_PATH)
print(" -", DOPANT_SUMMARY_PATH)
print(" -", PFAS_SUMMARY_PATH)
print(" -", MISSINGNESS_PATH)

print("\nMaster descriptor table preview:")
display_cols = [
    c for c in [
        "placement_id",
        "parent_formula",
        "dopant",
        "miller_index",
        "pfas_label",
        "headgroup_type",
        "pose_label",
        "dopant_electronegativity",
        "dopant_atomic_radius_A",
        "dopant_oxidation_state_guess",
        "nearest_active_coordination_number",
        "surface_head_distance_A",
        "delta_Eads_eV",
        "max_cf_stretch_A",
        "combined_descriptor_score",
    ] if c in descriptor_df.columns
]
display(descriptor_df[display_cols].head(25))

print("\nTop ranked rows:")
display(ranked_df[display_cols].head(25))

print("\nSummary by dopant:")
display(summary_by_dopant.head(20))

print("\nSummary by PFAS:")
display(summary_by_pfas.head(20))

print("\nMost missing descriptor columns:")
display(missingness_df.head(20))


"""
STEP 21) OFFICIAL ADSORPTION GNN / FOUNDATION-MODEL STEP

Purpose
- make Step 21 adsorption-only for now
- learn adsorption energy first using transfer learning from CHGNet crystal embeddings
- train only on placement-level rows with usable adsorption labels
- split by host / dopant / PFAS groups to reduce chemistry leakage
- save clean train / val / test metrics, candidate-level predictions, uncertainty, and feature-importance proxies
- make this the official source for downstream candidate ranking

Main outputs
- results/step21_official_adsorption_gnn/step21_official_training_table.csv
- results/step21_official_adsorption_gnn/step21_official_embedding_metadata.csv
- results/step21_official_adsorption_gnn/step21_official_split_assignments.csv
- results/step21_official_adsorption_gnn/step21_official_metrics_by_split.csv
- results/step21_official_adsorption_gnn/step21_official_feature_importance.csv
- results/step21_official_adsorption_gnn/step21_official_predictions_all_candidates.csv
- results/step21_official_adsorption_gnn/step21_official_predictions_untested_candidates.csv
- results/step21_official_adsorption_gnn/step21_official_best_pose_per_surface_pfas.csv
- results/step21_official_adsorption_gnn/step21_official_candidate_summary.csv
- results/step21_official_adsorption_gnn/step21_official_status.txt
- results/official_adsorption_ranking.csv
"""

import os
import re
import sys
import math
import json
import time
import warnings
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

warnings.filterwarnings("ignore")


def ensure_import(module_name: str, pip_name: Optional[str] = None) -> None:
    try:
        __import__(module_name)
    except Exception:
        target = pip_name or module_name
        print(f"Installing {target} ...")
        subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", target])
        __import__(module_name)


ensure_import("numpy")
ensure_import("pandas")
ensure_import("joblib")
ensure_import("sklearn")
ensure_import("ase")
ensure_import("pymatgen")
ensure_import("matplotlib")
ensure_import("torch")

try:
    ensure_import("chgnet")
    HAS_CHGNET = True
except Exception:
    HAS_CHGNET = False

import joblib
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from ase import Atoms
from ase.io import read as ase_read
from ase.neighborlist import neighbor_list, natural_cutoffs
from pymatgen.core import Lattice, Structure
from pymatgen.io.ase import AseAtomsAdaptor

from sklearn.impute import SimpleImputer
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import GroupShuffleSplit
from sklearn.neural_network import MLPRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

try:
    import torch
except Exception:
    torch = None

if HAS_CHGNET:
    try:
        from chgnet.model import CHGNet
    except Exception:
        from chgnet.model.model import CHGNet

try:
    from IPython.display import display
except Exception:
    def display(x):
        print(x)


# --------------------------------------------------
# PATHS
# --------------------------------------------------
BASE_DIR = Path(".").resolve()
RESULTS_DIR = BASE_DIR / "results"

STEP21_DIR = RESULTS_DIR / "step21_official_adsorption_gnn"
MODELS_DIR = STEP21_DIR / "models"
PLOTS_DIR = STEP21_DIR / "plots"

for folder in [STEP21_DIR, MODELS_DIR, PLOTS_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

STEP14_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv",
    RESULTS_DIR / "step14_adsorbate_placements" / "adsorbate_placement_metadata.csv",
]

STEP16_COMBINED_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_relaxations" / "relaxed_surface_pfas_metadata.csv",
    RESULTS_DIR / "step16_fast_relaxation" / "step16_status_table.csv",
    RESULTS_DIR / "step16_geometry_relaxation" / "geometry_relaxation_summary.csv",
]

STEP17_CANDIDATES = [
    RESULTS_DIR / "adsorption_energy" / "step17_adsorption_energy_best_pose_per_surface_pfas.csv",
    RESULTS_DIR / "adsorption_energy" / "step17_adsorption_energy_all_poses.csv",
    RESULTS_DIR / "step17_adsorption_energy" / "adsorption_energy_summary.csv",
]

STEP20_CANDIDATES = [
    RESULTS_DIR / "descriptor_analysis" / "step20_master_descriptor_table.csv",
    RESULTS_DIR / "descriptor_analysis" / "master_descriptor_table.csv",
]

TRAINING_TABLE_PATH = STEP21_DIR / "step21_official_training_table.csv"
EMBED_META_PATH = STEP21_DIR / "step21_official_embedding_metadata.csv"
SPLIT_ASSIGN_PATH = STEP21_DIR / "step21_official_split_assignments.csv"
METRICS_PATH = STEP21_DIR / "step21_official_metrics_by_split.csv"
FEATURE_IMPORTANCE_PATH = STEP21_DIR / "step21_official_feature_importance.csv"
PRED_ALL_PATH = STEP21_DIR / "step21_official_predictions_all_candidates.csv"
PRED_UNTESTED_PATH = STEP21_DIR / "step21_official_predictions_untested_candidates.csv"
BEST_POSE_PATH = STEP21_DIR / "step21_official_best_pose_per_surface_pfas.csv"
CANDIDATE_SUMMARY_PATH = STEP21_DIR / "step21_official_candidate_summary.csv"
STATUS_PATH = STEP21_DIR / "step21_official_status.txt"

EMBED_CACHE_PATH = MODELS_DIR / "step21_embedding_cache.joblib"
EVAL_MODEL_PATH = MODELS_DIR / "step21_adsorption_eval_ensemble.joblib"
FINAL_MODEL_PATH = MODELS_DIR / "step21_adsorption_official_ensemble.joblib"
OFFICIAL_RANKING_ALIAS_PATH = RESULTS_DIR / "official_adsorption_ranking.csv"


# --------------------------------------------------
# SETTINGS
# --------------------------------------------------
RANDOM_SEEDS = [11, 23, 37, 41, 59]
TEST_FRACTION = 0.20
VAL_FRACTION = 0.20
MIN_LABELED_ROWS = 10
MIN_GROUPS_FOR_3WAY_SPLIT = 6

MAX_AUX_FEATURES = 48
AUX_MIN_NON_NULL_FRAC = 0.35
AUX_MIN_STD = 1e-12

TARGET_EADS_CENTER_EV = -1.50
TOO_WEAK_LIMIT_EV = -0.50
TOO_STICKY_LIMIT_EV = -3.00

VACUUM_PADDING_A = 12.0

# Graph embedding backend:
# - "auto": use CHGNet if available, otherwise fallback geometry fingerprint
# - "chgnet": require CHGNet-style foundation embeddings when available
# - "fallback": force the fast handcrafted geometry fingerprint backend
GRAPH_BACKEND_MODE = "auto"
PRINT_EMBED_PROGRESS_EVERY = 1
SAVE_CACHE_EVERY = 1


# --------------------------------------------------
# HELPERS
# --------------------------------------------------
def write_status(text: str) -> None:
    STATUS_PATH.write_text(text.strip() + "\n", encoding="utf-8")


def safe_read_csv(path: Optional[Path]) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame()
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except Exception:
        return pd.DataFrame()


def first_existing(paths: Sequence[Path]) -> Optional[Path]:
    for p in paths:
        p = Path(p)
        if p.exists() and p.stat().st_size > 0:
            return p
    return None


def first_existing_col(df: pd.DataFrame, candidates: Sequence[str]) -> Optional[str]:
    for c in candidates:
        if c in df.columns:
            return c
    return None


def safe_text(x) -> str:
    if x is None:
        return ""
    try:
        if pd.isna(x):
            return ""
    except Exception:
        pass
    return str(x)


def sanitize_name(text) -> str:
    txt = safe_text(text)
    txt = re.sub(r"[^A-Za-z0-9._-]+", "_", txt)
    txt = re.sub(r"_+", "_", txt).strip("_.")
    return txt or "item"


def detect_existing_path(value) -> Optional[Path]:
    if value is None:
        return None
    s = safe_text(value).strip()
    if not s or s.lower() in {"nan", "none", "null"}:
        return None
    p = Path(s)
    if p.exists():
        return p.resolve()
    p2 = (BASE_DIR / s).resolve()
    if p2.exists():
        return p2
    return None


def make_pfas_id_from_row(row: pd.Series) -> str:
    label = (
        safe_text(row.get("pfas_label", ""))
        or safe_text(row.get("pfas_name", ""))
        or safe_text(row.get("adsorbate_label", ""))
        or "pfas"
    )
    cid = safe_text(row.get("pfas_cid", "")) or safe_text(row.get("cid", "")) or "NA"
    return sanitize_name(f"{label}_cid{cid}")


def dedupe_columns(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    out = df.copy()
    if out.columns.duplicated().any():
        out = out.loc[:, ~out.columns.duplicated()].copy()
    return out


def ensure_core_ids(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()

    out = dedupe_columns(df)

    if "placement_id" not in out.columns:
        pid_col = first_existing_col(out, ["config_id", "configuration_id", "adsorption_id", "placement_label"])
        if pid_col is not None:
            out = out.rename(columns={pid_col: "placement_id"})
            out = dedupe_columns(out)

    if "pose_label" not in out.columns:
        pose_col = first_existing_col(out, ["site", "placement_mode", "best_pose_label"])
        if pose_col is not None:
            out = out.rename(columns={pose_col: "pose_label"})
            out = dedupe_columns(out)

    if "pfas_label" not in out.columns:
        pfas_label_col = first_existing_col(out, ["pfas_name", "adsorbate_label", "label"])
        if pfas_label_col is not None:
            out = out.rename(columns={pfas_label_col: "pfas_label"})
            out = dedupe_columns(out)

    if "pfas_id" not in out.columns and "pfas_label" in out.columns:
        out["pfas_id"] = out.apply(make_pfas_id_from_row, axis=1)

    if "slab_id" not in out.columns:
        slab_col = first_existing_col(out, ["source_id"])
        if slab_col is not None and "miller_index" in out.columns:
            out["slab_id"] = (
                out.get("candidate_type", pd.Series(["slab"] * len(out), index=out.index)).astype(str)
                + "_"
                + out[slab_col].astype(str)
                + "_"
                + out["miller_index"].astype(str)
                + "_term"
                + out.get("termination_number", pd.Series(["0"] * len(out), index=out.index)).astype(str)
            ).map(sanitize_name)

    if "candidate_label" not in out.columns:
        if "placement_id" in out.columns:
            out["candidate_label"] = out["placement_id"].astype(str)
        elif "slab_id" in out.columns:
            out["candidate_label"] = out["slab_id"].astype(str)
        else:
            out["candidate_label"] = [f"row_{i}" for i in range(len(out))]

    return dedupe_columns(out)


def standardize_step16(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()

    out = ensure_core_ids(df)

    if "task_type" in out.columns:
        mask = out["task_type"].astype(str).str.lower().eq("combined")
        if mask.any():
            out = out.loc[mask].copy()

    if "structure_kind" in out.columns:
        mask = out["structure_kind"].astype(str).str.contains("adsorb|combined|surface_pfas", case=False, na=False)
        if mask.any():
            out = out.loc[mask].copy()

    rename_map = {}
    for src, dst in [
        ("final_energy_eV", "combined_final_energy_eV_step16"),
        ("energy_eV", "combined_energy_eV_step16"),
        ("converged", "combined_converged_step16"),
        ("success", "combined_success_step16"),
        ("system_id", "combined_system_id_step16"),
        ("output_file_path", "combined_relaxed_path_step16"),
        ("relaxed_cif_path", "combined_relaxed_cif_path_step16"),
        ("relaxed_xyz_path", "combined_relaxed_xyz_path_step16"),
        ("combined_cif_path", "combined_input_cif_path_step16"),
        ("combined_xyz_path", "combined_input_xyz_path_step16"),
    ]:
        if src in out.columns:
            rename_map[src] = dst
    out = out.rename(columns=rename_map)

    return out


def standardize_step17(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()

    out = ensure_core_ids(df)

    ads_col = first_existing_col(
        out,
        [
            "delta_Eads_eV",
            "relaxed_adsorption_energy_eV",
            "adsorption_energy_eV",
            "final_adsorption_energy_eV",
        ],
    )
    if ads_col is not None and ads_col != "adsorption_target_eV":
        out = out.rename(columns={ads_col: "adsorption_target_eV"})

    return out


def choose_merge_keys(left: pd.DataFrame, right: pd.DataFrame) -> Optional[List[str]]:
    candidates = [
        ["placement_id"],
        ["slab_id", "pfas_id", "pose_label"],
        ["slab_id", "pfas_label", "pose_label"],
        ["slab_id", "pfas_id"],
        ["slab_id", "pfas_label"],
        ["parent_material_id", "dopant", "miller_index", "pfas_label"],
        ["parent_formula", "dopant", "miller_index", "pfas_label"],
    ]
    for keys in candidates:
        if all(k in left.columns and k in right.columns for k in keys):
            return keys
    return None


def coalesce_from_suffix(df: pd.DataFrame, base_col: str, alt_cols: Sequence[str]) -> pd.DataFrame:
    if base_col not in df.columns:
        df[base_col] = np.nan
    for alt in alt_cols:
        if alt in df.columns:
            df[base_col] = df[base_col].combine_first(df[alt])
    return df


def merge_prefer_keys(
    master: pd.DataFrame,
    other: pd.DataFrame,
    suffix: str,
    explicit_keys: Optional[List[List[str]]] = None,
) -> pd.DataFrame:
    if other.empty:
        return master

    master = dedupe_columns(master)
    other = dedupe_columns(other)

    key_sets = explicit_keys or []
    chosen = None
    for keys in key_sets:
        if all(k in master.columns and k in other.columns for k in keys):
            chosen = keys
            break
    if chosen is None:
        chosen = choose_merge_keys(master, other)
    if chosen is None:
        return master

    keep_cols = []
    seen = set()
    for c in list(chosen) + list(other.columns):
        if c in seen:
            continue
        if c in chosen or c not in master.columns:
            keep_cols.append(c)
            seen.add(c)

    other_use = dedupe_columns(other[keep_cols].copy())
    merged = master.merge(other_use, on=chosen, how="left", suffixes=("", suffix))
    return dedupe_columns(merged)


def load_structure_any(path: Path) -> Structure:
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in {".cif", ".vasp", ".poscar", ".contcar", ".json"}:
        return Structure.from_file(str(path))

    atoms = ase_read(str(path))
    if not isinstance(atoms, Atoms):
        raise ValueError(f"Could not read structure as ASE Atoms: {path}")

    cell = np.array(atoms.cell)
    pbc = np.array(atoms.pbc, dtype=bool)

    if cell.size == 0 or np.linalg.norm(cell) < 1e-8 or not pbc.any():
        positions = np.array(atoms.get_positions(), dtype=float)
        mins = positions.min(axis=0)
        maxs = positions.max(axis=0)
        spans = np.maximum(maxs - mins, 1.0)
        box_lengths = spans + VACUUM_PADDING_A
        shifted = positions - mins + 0.5 * VACUUM_PADDING_A
        lattice = Lattice.from_parameters(
            a=float(box_lengths[0]),
            b=float(box_lengths[1]),
            c=float(box_lengths[2]),
            alpha=90,
            beta=90,
            gamma=90,
        )
        return Structure(
            lattice=lattice,
            species=list(atoms.get_chemical_symbols()),
            coords=shifted,
            coords_are_cartesian=True,
        )

    return AseAtomsAdaptor.get_structure(atoms)


def load_chgnet_model(graph_backend_mode: str = "auto"):
    mode = safe_text(graph_backend_mode).strip().lower() or "auto"

    if mode == "fallback":
        return None, "fallback_geometry_fingerprint"

    if not HAS_CHGNET:
        return None, "fallback_geometry_fingerprint"

    if torch is not None:
        try:
            if torch.cuda.is_available():
                model = CHGNet.load().to("cuda")
                return model, "chgnet_cuda"
        except Exception:
            pass

    try:
        model = CHGNet.load()
        return model, "chgnet_cpu"
    except Exception:
        if mode == "chgnet":
            raise
        return None, "fallback_geometry_fingerprint"


def extract_fallback_geometry_embedding(structure: Structure) -> Tuple[np.ndarray, dict]:
    atoms = AseAtomsAdaptor.get_atoms(structure)
    symbols = np.array(atoms.get_chemical_symbols())
    z = np.array([a.number for a in atoms], dtype=float)
    pos = np.array(atoms.get_positions(), dtype=float)

    cutoffs = natural_cutoffs(atoms, mult=1.15)
    i_idx, _ = neighbor_list("ij", atoms, cutoffs)
    degree = np.bincount(i_idx, minlength=len(atoms)).astype(float)

    if len(pos) > 1:
        centroid = pos.mean(axis=0)
        radial = np.linalg.norm(pos - centroid, axis=1)
    else:
        radial = np.array([0.0])

    def stats(arr):
        arr = np.asarray(arr, dtype=float)
        return [
            float(np.nanmean(arr)) if len(arr) else 0.0,
            float(np.nanstd(arr)) if len(arr) else 0.0,
            float(np.nanmin(arr)) if len(arr) else 0.0,
            float(np.nanmax(arr)) if len(arr) else 0.0,
        ]

    common_elems = ["H", "C", "O", "F", "Si", "Al", "Ti", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "In", "Sn"]
    composition = [float((symbols == el).mean()) for el in common_elems]

    embedding = np.array(
        stats(z) + stats(degree) + stats(radial) + [float(len(atoms))] + composition,
        dtype=float,
    )
    meta = {"graph_backend": "fallback_geometry_fingerprint", "n_atoms": float(len(atoms))}
    return embedding, meta


def extract_graph_embedding(path: Path, model=None) -> Tuple[np.ndarray, dict]:
    structure = load_structure_any(path)

    if model is None:
        return extract_fallback_geometry_embedding(structure)

    crystal_fea = None
    energy_per_atom = np.nan
    try:
        out = model.predict_structure(structure, return_crystal_feas=True)
        if isinstance(out, dict):
            crystal_fea = out.get("crystal_fea", None)
            if "e" in out:
                energy_per_atom = float(out["e"])
        elif isinstance(out, tuple) and len(out) >= 2:
            crystal_fea = out[1]
        elif hasattr(out, "get"):
            crystal_fea = out.get("crystal_fea", None)
    except Exception:
        crystal_fea = None

    if crystal_fea is None:
        return extract_fallback_geometry_embedding(structure)

    crystal_fea = np.asarray(crystal_fea, dtype=float).reshape(-1)
    meta = {
        "graph_backend": "chgnet_crystal_fea",
        "n_atoms": float(len(structure)),
        "chgnet_energy_per_atom_eV": energy_per_atom,
    }
    return crystal_fea, meta


def choose_auxiliary_numeric_features(df: pd.DataFrame) -> List[str]:
    exclude_exact = {
        "placement_id",
        "candidate_label",
        "slab_id",
        "pfas_id",
        "host_id",
        "dopant_id",
        "adsorption_target_eV",
        "pred_relaxed_adsorption_energy_eV",
        "pred_relaxed_adsorption_energy_std",
        "pred_balance_distance_from_target_eV",
        "pred_is_in_balanced_window",
        "step21_priority_score",
        "step21_rank",
        "embedding_dim",
    }
    exclude_substrings = ["path", "file", "rank", "status", "label", "id", "pred_", "target", "split"]

    candidates = []
    for c in df.columns:
        if c in exclude_exact:
            continue
        lc = c.lower()
        if any(sub in lc for sub in exclude_substrings):
            continue
        if not pd.api.types.is_numeric_dtype(df[c]):
            continue

        s = pd.to_numeric(df[c], errors="coerce")
        non_null_frac = float(s.notna().mean())
        std_val = float(s.std(skipna=True)) if s.notna().sum() > 1 else 0.0
        if non_null_frac < AUX_MIN_NON_NULL_FRAC:
            continue
        if not np.isfinite(std_val) or std_val <= AUX_MIN_STD:
            continue
        candidates.append((c, non_null_frac, std_val))

    candidates = sorted(candidates, key=lambda x: (x[1], x[2]), reverse=True)[:MAX_AUX_FEATURES]
    return [c[0] for c in candidates]


def make_regression_pipeline(seed: int) -> Pipeline:
    model = MLPRegressor(
        hidden_layer_sizes=(256, 128),
        activation="relu",
        solver="adam",
        alpha=1e-4,
        batch_size="auto",
        learning_rate_init=1e-3,
        max_iter=700,
        early_stopping=True,
        validation_fraction=0.15,
        n_iter_no_change=30,
        random_state=seed,
    )
    return Pipeline(
        [
            ("imputer", SimpleImputer(strategy="median")),
            ("scaler", StandardScaler()),
            ("model", model),
        ]
    )


def summarize_regression_split(y_true: np.ndarray, y_pred: np.ndarray, split_name: str, n_groups: int) -> dict:
    row = {
        "split": split_name,
        "n_rows": int(len(y_true)),
        "n_groups": int(n_groups),
        "mae": float(mean_absolute_error(y_true, y_pred)) if len(y_true) else np.nan,
        "rmse": float(np.sqrt(mean_squared_error(y_true, y_pred))) if len(y_true) else np.nan,
        "r2": float(r2_score(y_true, y_pred)) if len(y_true) > 1 and len(np.unique(y_true)) > 1 else np.nan,
    }
    return row


def build_host_id(df: pd.DataFrame) -> pd.Series:
    host = pd.Series([""] * len(df), index=df.index, dtype=object)
    for col in ["parent_material_id", "source_id", "parent_formula", "host_material", "material_id"]:
        if col in df.columns:
            vals = df[col].astype(str)
            mask = host.eq("") & vals.ne("") & ~vals.str.lower().isin({"nan", "none", "null"})
            host.loc[mask] = vals.loc[mask]
    if "slab_id" in df.columns:
        vals = df["slab_id"].astype(str)
        mask = host.eq("")
        host.loc[mask] = vals.loc[mask]
    return host.map(sanitize_name)


def build_dopant_id(df: pd.DataFrame) -> pd.Series:
    dop = pd.Series(["undoped"] * len(df), index=df.index, dtype=object)
    for col in ["dopant", "dopant_element", "dopant_label"]:
        if col in df.columns:
            vals = df[col].astype(str)
            mask = vals.ne("") & ~vals.str.lower().isin({"nan", "none", "null"})
            dop.loc[mask] = vals.loc[mask]
            break
    return dop.map(sanitize_name)


def build_surface_pfas_id(df: pd.DataFrame) -> pd.Series:
    if {"slab_id", "pfas_id"}.issubset(df.columns):
        return df["slab_id"].astype(str) + "||" + df["pfas_id"].astype(str)
    return df["candidate_label"].astype(str)


def build_split_group_id(df: pd.DataFrame) -> pd.Series:
    return (
        df["host_id"].astype(str)
        + "||"
        + df["dopant_id"].astype(str)
        + "||"
        + df["pfas_id"].astype(str)
    )


def three_way_group_split(groups: pd.Series) -> pd.Series:
    groups = groups.astype(str)
    unique_groups = pd.Index(sorted(groups.unique()))
    split = pd.Series(["train"] * len(groups), index=groups.index, dtype=object)

    if len(unique_groups) < MIN_GROUPS_FOR_3WAY_SPLIT:
        return split

    dummy_X = np.zeros((len(groups), 1), dtype=float)
    dummy_y = np.zeros(len(groups), dtype=float)

    outer = GroupShuffleSplit(n_splits=1, test_size=TEST_FRACTION, random_state=42)
    trainval_idx, test_idx = next(outer.split(dummy_X, dummy_y, groups=groups))

    split.iloc[test_idx] = "test"

    groups_trainval = groups.iloc[trainval_idx].reset_index(drop=True)
    if groups_trainval.nunique() < 2:
        return split

    rel_val = VAL_FRACTION / (1.0 - TEST_FRACTION)
    inner = GroupShuffleSplit(n_splits=1, test_size=rel_val, random_state=314)
    tv_X = np.zeros((len(trainval_idx), 1), dtype=float)
    tv_y = np.zeros(len(trainval_idx), dtype=float)

    inner_train_idx, inner_val_idx = next(inner.split(tv_X, tv_y, groups=groups_trainval))
    val_original_idx = np.array(trainval_idx)[inner_val_idx]
    split.iloc[val_original_idx] = "val"

    return split


def ensemble_predict(models: Sequence[Pipeline], X: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    preds = np.column_stack([m.predict(X) for m in models])
    return preds.mean(axis=1), preds.std(axis=1)


def train_ensemble(X: np.ndarray, y: np.ndarray, seeds: Sequence[int]) -> List[Pipeline]:
    models = []
    for seed in seeds:
        pipe = make_regression_pipeline(seed)
        pipe.fit(X, y)
        models.append(pipe)
    return models


def permutation_importance_summary(
    models: Sequence[Pipeline],
    X_base: np.ndarray,
    y_true: np.ndarray,
    embed_cols: List[str],
    aux_cols: List[str],
    feature_cols: List[str],
    n_repeats: int = 3,
) -> pd.DataFrame:
    if len(y_true) == 0:
        return pd.DataFrame()

    baseline_pred, _ = ensemble_predict(models, X_base)
    baseline_rmse = float(np.sqrt(mean_squared_error(y_true, baseline_pred)))

    results = []

    feature_groups = [("__embedding_block__", embed_cols)]
    feature_groups += [(c, [c]) for c in aux_cols]

    col_to_idx = {c: i for i, c in enumerate(feature_cols)}

    rng = np.random.RandomState(123)
    for feature_name, cols in feature_groups:
        idxs = [col_to_idx[c] for c in cols if c in col_to_idx]
        if not idxs:
            continue

        deltas = []
        for _ in range(n_repeats):
            X_perm = X_base.copy()
            perm = rng.permutation(len(X_perm))
            X_perm[:, idxs] = X_perm[perm][:, idxs]
            perm_pred, _ = ensemble_predict(models, X_perm)
            perm_rmse = float(np.sqrt(mean_squared_error(y_true, perm_pred)))
            deltas.append(perm_rmse - baseline_rmse)

        results.append(
            {
                "feature_or_block": feature_name,
                "n_columns": int(len(idxs)),
                "baseline_rmse": baseline_rmse,
                "mean_delta_rmse": float(np.mean(deltas)),
                "std_delta_rmse": float(np.std(deltas)),
            }
        )

    out = pd.DataFrame(results).sort_values("mean_delta_rmse", ascending=False)
    return out


# --------------------------------------------------
# LOAD BASE TABLES
# --------------------------------------------------
placement_path = first_existing(STEP14_CANDIDATES)
if placement_path is None:
    write_status("Step 21 official adsorption step stopped: could not find Step 14 placement metadata.")
    raise FileNotFoundError("Missing Step 14 placement metadata.")

placement_df = ensure_core_ids(safe_read_csv(placement_path))
if placement_df.empty:
    write_status(f"Step 21 official adsorption step stopped: Step 14 file exists but is empty: {placement_path}")
    raise ValueError("Step 14 placement metadata was empty.")

step16_path = first_existing(STEP16_COMBINED_CANDIDATES)
step17_path = first_existing(STEP17_CANDIDATES)
step20_path = first_existing(STEP20_CANDIDATES)

step16_df = standardize_step16(safe_read_csv(step16_path))
step17_df = standardize_step17(safe_read_csv(step17_path))
step20_df = ensure_core_ids(safe_read_csv(step20_path))

master = placement_df.copy()

if not step16_df.empty:
    master = merge_prefer_keys(
        master,
        step16_df,
        suffix="_step16",
        explicit_keys=[
            ["placement_id"],
            ["slab_id", "pfas_id", "pose_label"],
            ["slab_id", "pfas_label", "pose_label"],
            ["slab_id", "pfas_id"],
            ["slab_id", "pfas_label"],
        ],
    )

if not step17_df.empty:
    keep_cols = [
        c
        for c in [
            "placement_id",
            "slab_id",
            "pfas_id",
            "pfas_label",
            "pose_label",
            "parent_material_id",
            "parent_formula",
            "dopant",
            "miller_index",
            "adsorption_target_eV",
            "is_in_balanced_window",
            "balance_distance_from_target_eV",
            "balance_score",
            "combined_converged_flag",
            "combined_final_fmax_eV_A",
            "E_slab_pfas_eV",
            "E_slab_eV",
            "E_pfas_eV",
            "delta_Eads_eV",
        ]
        if c in step17_df.columns
    ]
    master = merge_prefer_keys(
        master,
        step17_df[keep_cols].copy(),
        suffix="_step17",
        explicit_keys=[
            ["placement_id"],
            ["slab_id", "pfas_id", "pose_label"],
            ["slab_id", "pfas_label", "pose_label"],
            ["slab_id", "pfas_id"],
            ["slab_id", "pfas_label"],
        ],
    )
    master = coalesce_from_suffix(master, "adsorption_target_eV", ["adsorption_target_eV_step17", "delta_Eads_eV"])
    for c in ["is_in_balanced_window", "balance_distance_from_target_eV", "balance_score"]:
        master = coalesce_from_suffix(master, c, [f"{c}_step17"])

if not step20_df.empty:
    master = merge_prefer_keys(
        master,
        step20_df,
        suffix="_step20",
        explicit_keys=[
            ["placement_id"],
            ["slab_id", "pfas_id", "pose_label"],
            ["slab_id", "pfas_label", "pose_label"],
            ["slab_id", "pfas_id"],
            ["slab_id", "pfas_label"],
        ],
    )

preferred_structure_cols = [
    "combined_relaxed_cif_path_step16",
    "combined_relaxed_xyz_path_step16",
    "combined_relaxed_path_step16",
    "combined_input_cif_path_step16",
    "combined_input_xyz_path_step16",
    "combined_cif_path",
    "combined_xyz_path",
    "structure_path",
]

structure_paths = []
structure_source = []
for _, row in master.iterrows():
    chosen = None
    chosen_col = None
    for c in preferred_structure_cols:
        if c in master.columns:
            p = detect_existing_path(row.get(c, None))
            if p is not None:
                chosen = str(p)
                chosen_col = c
                break
    structure_paths.append(chosen)
    structure_source.append(chosen_col)

master["graph_structure_path"] = structure_paths
master["graph_structure_source_col"] = structure_source
master["graph_structure_found"] = master["graph_structure_path"].notna()

if "adsorption_target_eV" not in master.columns:
    master["adsorption_target_eV"] = np.nan

master["host_id"] = build_host_id(master)
master["dopant_id"] = build_dopant_id(master)
master["surface_pfas_id"] = build_surface_pfas_id(master)
master["split_group_id"] = build_split_group_id(master)
master["is_labeled_adsorption"] = pd.to_numeric(master["adsorption_target_eV"], errors="coerce").notna()
master["is_untested_for_graph_model"] = ~master["is_labeled_adsorption"]

TRAINING_TABLE_PATH.parent.mkdir(parents=True, exist_ok=True)
master.to_csv(TRAINING_TABLE_PATH, index=False)


# --------------------------------------------------
# BUILD GRAPH EMBEDDINGS
# --------------------------------------------------
embed_input_df = master.loc[master["graph_structure_found"]].copy()
unique_paths = list(dict.fromkeys(embed_input_df["graph_structure_path"].dropna().astype(str).tolist()))

if len(unique_paths) == 0:
    msg = (
        "Step 21 official adsorption step stopped: no valid combined structure files were found for graph featurization.\n"
        f"Step 14 source: {placement_path}\n"
        f"Step 16 source: {step16_path}\n"
        "This usually means Step 14/16 were not rerun in the current Colab runtime."
    )
    write_status(msg)
    raise FileNotFoundError(msg)

chgnet_model, backend_name = load_chgnet_model(GRAPH_BACKEND_MODE)
print(f"Graph backend: {backend_name}")
print(f"Embedding backend mode setting: {GRAPH_BACKEND_MODE}")

cache = {}
if EMBED_CACHE_PATH.exists():
    try:
        cache = joblib.load(EMBED_CACHE_PATH)
    except Exception:
        cache = {}

print(f"Found {len(unique_paths)} unique structure files for featurization.")
print(f"Existing embedding cache entries: {len(cache)}")

embedding_rows = []
failed_paths = []
n_paths = len(unique_paths)
n_from_cache = 0
n_new = 0

for i, path_str in enumerate(unique_paths, start=1):
    t0 = time.time()
    short_name = Path(path_str).name

    if path_str in cache:
        emb_vec, emb_meta = cache[path_str]
        source = "cache"
        n_from_cache += 1
    else:
        try:
            emb_vec, emb_meta = extract_graph_embedding(Path(path_str), model=chgnet_model)
            cache[path_str] = (emb_vec, emb_meta)
            source = "new"
            n_new += 1
            if SAVE_CACHE_EVERY and (n_new % SAVE_CACHE_EVERY == 0):
                joblib.dump(cache, EMBED_CACHE_PATH)
        except Exception as e:
            failed_paths.append({"graph_structure_path": path_str, "error": str(e)})
            print(f"[{i}/{n_paths}] FAILED | {short_name} | {e}")
            continue

    emb_vec = np.asarray(emb_vec, dtype=float).reshape(-1)
    embedding_rows.append(
        {
            "graph_structure_path": path_str,
            "embedding_dim": int(len(emb_vec)),
            **{f"emb_{i:03d}": float(v) for i, v in enumerate(emb_vec)},
            **emb_meta,
        }
    )

    dt = time.time() - t0
    if PRINT_EMBED_PROGRESS_EVERY and ((i % PRINT_EMBED_PROGRESS_EVERY == 0) or i == n_paths):
        print(
            f"[{i}/{n_paths}] done | {short_name} | source={source} | "
            f"backend={emb_meta.get('graph_backend', backend_name)} | {dt:.1f}s"
        )

joblib.dump(cache, EMBED_CACHE_PATH)
embed_df = pd.DataFrame(embedding_rows)
embed_df.to_csv(EMBED_META_PATH, index=False)

if embed_df.empty:
    fail_msg = "Step 21 official adsorption step stopped: graph featurization failed for every structure."
    if failed_paths:
        fail_msg += f" Example error: {failed_paths[0]['error']}"
    write_status(fail_msg)
    raise RuntimeError(fail_msg)

model_df = master.merge(embed_df, on="graph_structure_path", how="left")
embed_cols = [c for c in model_df.columns if c.startswith("emb_")]
model_df = model_df[model_df[embed_cols].notna().any(axis=1)].copy()

aux_features = choose_auxiliary_numeric_features(model_df)
feature_cols = embed_cols + aux_features

labeled_df = model_df[model_df["is_labeled_adsorption"]].copy()
labeled_df["adsorption_target_eV"] = pd.to_numeric(labeled_df["adsorption_target_eV"], errors="coerce")
labeled_df = labeled_df[labeled_df["adsorption_target_eV"].notna()].copy()

if len(labeled_df) < MIN_LABELED_ROWS:
    msg = f"Step 21 official adsorption step stopped: only {len(labeled_df)} labeled adsorption rows were available."
    write_status(msg)
    raise ValueError(msg)

labeled_df["split"] = three_way_group_split(labeled_df["split_group_id"])
SPLIT_ASSIGN_PATH.parent.mkdir(parents=True, exist_ok=True)
labeled_df[
    [
        c
        for c in [
            "candidate_label",
            "placement_id",
            "host_id",
            "dopant_id",
            "pfas_id",
            "slab_id",
            "surface_pfas_id",
            "split_group_id",
            "split",
            "adsorption_target_eV",
        ]
        if c in labeled_df.columns
    ]
].to_csv(SPLIT_ASSIGN_PATH, index=False)

X_labeled = labeled_df[feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
y_labeled = labeled_df["adsorption_target_eV"].to_numpy(dtype=float)

train_mask = labeled_df["split"].eq("train").to_numpy()
val_mask = labeled_df["split"].eq("val").to_numpy()
test_mask = labeled_df["split"].eq("test").to_numpy()

# If the dataset was too small for a 3-way grouped split, everything is train.
if train_mask.sum() == len(labeled_df):
    X_train, y_train = X_labeled, y_labeled
    X_val, y_val = np.empty((0, X_labeled.shape[1])), np.array([])
    X_test, y_test = np.empty((0, X_labeled.shape[1])), np.array([])
else:
    X_train, y_train = X_labeled[train_mask], y_labeled[train_mask]
    X_val, y_val = X_labeled[val_mask], y_labeled[val_mask]
    X_test, y_test = X_labeled[test_mask], y_labeled[test_mask]

eval_models = train_ensemble(X_train, y_train, RANDOM_SEEDS)
joblib.dump(
    {
        "models": eval_models,
        "feature_cols": feature_cols,
        "embed_cols": embed_cols,
        "aux_features": aux_features,
        "backend": backend_name,
        "mode": "evaluation_train_only",
    },
    EVAL_MODEL_PATH,
)

metrics_rows = []
train_pred, train_std = ensemble_predict(eval_models, X_train)
metrics_rows.append(
    summarize_regression_split(
        y_train,
        train_pred,
        "train",
        labeled_df.loc[train_mask, "split_group_id"].nunique() if train_mask.sum() else 0,
    )
)

if len(y_val):
    val_pred, val_std = ensemble_predict(eval_models, X_val)
    metrics_rows.append(
        summarize_regression_split(
            y_val,
            val_pred,
            "val",
            labeled_df.loc[val_mask, "split_group_id"].nunique() if val_mask.sum() else 0,
        )
    )
else:
    val_pred, val_std = np.array([]), np.array([])

if len(y_test):
    test_pred, test_std = ensemble_predict(eval_models, X_test)
    metrics_rows.append(
        summarize_regression_split(
            y_test,
            test_pred,
            "test",
            labeled_df.loc[test_mask, "split_group_id"].nunique() if test_mask.sum() else 0,
        )
    )
else:
    test_pred, test_std = np.array([]), np.array([])

metrics_df = pd.DataFrame(metrics_rows)
metrics_df["backend"] = backend_name
metrics_df["n_total_labeled"] = int(len(labeled_df))
metrics_df["n_total_groups"] = int(labeled_df["split_group_id"].nunique())
metrics_df.to_csv(METRICS_PATH, index=False)

if len(y_val):
    importance_df = permutation_importance_summary(
        models=eval_models,
        X_base=X_val,
        y_true=y_val,
        embed_cols=embed_cols,
        aux_cols=aux_features,
        feature_cols=feature_cols,
        n_repeats=3,
    )
else:
    importance_df = pd.DataFrame(
        [{"feature_or_block": "__not_available__", "n_columns": 0, "baseline_rmse": np.nan, "mean_delta_rmse": np.nan, "std_delta_rmse": np.nan}]
    )
importance_df.to_csv(FEATURE_IMPORTANCE_PATH, index=False)

# Refit official deployment model on all labeled rows after frozen evaluation.
final_models = train_ensemble(X_labeled, y_labeled, RANDOM_SEEDS)
joblib.dump(
    {
        "models": final_models,
        "feature_cols": feature_cols,
        "embed_cols": embed_cols,
        "aux_features": aux_features,
        "backend": backend_name,
        "mode": "official_refit_all_labeled",
    },
    FINAL_MODEL_PATH,
)

X_all = model_df[feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
pred_mean, pred_std = ensemble_predict(final_models, X_all)
model_df["pred_relaxed_adsorption_energy_eV"] = pred_mean
model_df["pred_relaxed_adsorption_energy_std"] = pred_std
model_df["pred_relaxed_adsorption_energy_lower95_eV"] = pred_mean - 1.96 * pred_std
model_df["pred_relaxed_adsorption_energy_upper95_eV"] = pred_mean + 1.96 * pred_std

model_df["pred_is_in_balanced_window"] = model_df["pred_relaxed_adsorption_energy_eV"].between(
    TOO_STICKY_LIMIT_EV, TOO_WEAK_LIMIT_EV, inclusive="both"
)
model_df["pred_balance_distance_from_target_eV"] = (
    model_df["pred_relaxed_adsorption_energy_eV"] - TARGET_EADS_CENTER_EV
).abs()

uncert_penalty = model_df["pred_relaxed_adsorption_energy_std"].fillna(
    model_df["pred_relaxed_adsorption_energy_std"].median()
)
window_bonus = model_df["pred_is_in_balanced_window"].fillna(False).astype(int)

model_df["step21_priority_score"] = (
    1.50 * window_bonus
    + 1.00 / (1.00 + model_df["pred_balance_distance_from_target_eV"].fillna(9.0))
    - 0.35 * uncert_penalty.fillna(0.0)
)

model_df["official_downstream_source"] = "step21_official_adsorption_gnn"
model_df["official_downstream_use"] = True

model_df = model_df.sort_values(
    by=["step21_priority_score", "pred_relaxed_adsorption_energy_eV"],
    ascending=[False, True],
    na_position="last",
).reset_index(drop=True)
model_df["step21_rank"] = np.arange(1, len(model_df) + 1)

best_pose_df = model_df.copy()
if {"surface_pfas_id"}.issubset(best_pose_df.columns):
    best_pose_df = (
        best_pose_df.sort_values(
            by=["step21_priority_score", "pred_balance_distance_from_target_eV", "pred_relaxed_adsorption_energy_eV"],
            ascending=[False, True, True],
            na_position="last",
        )
        .drop_duplicates(subset=["surface_pfas_id"], keep="first")
        .copy()
    )

summary_group_cols = [c for c in ["host_id", "dopant_id", "pfas_label", "pfas_id"] if c in model_df.columns]
if summary_group_cols:
    candidate_summary_df = (
        model_df.groupby(summary_group_cols, dropna=False)
        .agg(
            n_rows=("candidate_label", "size"),
            n_labeled_adsorption=("is_labeled_adsorption", "sum"),
            best_priority_score=("step21_priority_score", "max"),
            best_pred_relaxed_adsorption_energy_eV=("pred_relaxed_adsorption_energy_eV", "min"),
            mean_prediction_std=("pred_relaxed_adsorption_energy_std", "mean"),
        )
        .reset_index()
        .sort_values(["best_priority_score", "best_pred_relaxed_adsorption_energy_eV"], ascending=[False, True])
    )
else:
    candidate_summary_df = pd.DataFrame()

model_df.to_csv(PRED_ALL_PATH, index=False)
model_df[model_df["is_untested_for_graph_model"]].copy().to_csv(PRED_UNTESTED_PATH, index=False)
best_pose_df.to_csv(BEST_POSE_PATH, index=False)
candidate_summary_df.to_csv(CANDIDATE_SUMMARY_PATH, index=False)
best_pose_df.to_csv(OFFICIAL_RANKING_ALIAS_PATH, index=False)

# --------------------------------------------------
# PLOTS
# --------------------------------------------------
try:
    plot_df = best_pose_df.head(20).copy().sort_values("step21_priority_score", ascending=True)
    plt.figure(figsize=(10, 6))
    plt.barh(plot_df["candidate_label"].astype(str), plot_df["step21_priority_score"])
    plt.xlabel("Official Step 21 adsorption priority score")
    plt.ylabel("Best pose candidate")
    plt.title("Top Step 21 adsorption-ranked candidates")
    plt.tight_layout()
    plt.savefig(PLOTS_DIR / "step21_official_top_candidates.png", dpi=200, bbox_inches="tight")
    plt.close()

    if len(y_test):
        plt.figure(figsize=(7, 6))
        plt.scatter(y_test, test_pred)
        min_v = float(min(np.min(y_test), np.min(test_pred)))
        max_v = float(max(np.max(y_test), np.max(test_pred)))
        plt.plot([min_v, max_v], [min_v, max_v], linestyle="--")
        plt.xlabel("True adsorption energy (eV)")
        plt.ylabel("Predicted adsorption energy (eV)")
        plt.title("Step 21 grouped test performance")
        plt.tight_layout()
        plt.savefig(PLOTS_DIR / "step21_official_test_true_vs_pred.png", dpi=200, bbox_inches="tight")
        plt.close()
except Exception as e:
    print(f"[INFO] Plotting skipped: {e}")

status_lines = [
    "Step 21 official adsorption GNN step completed.",
    f"Step 14 source: {placement_path}",
    f"Step 16 source: {step16_path}",
    f"Step 17 source: {step17_path}",
    f"Step 20 source: {step20_path}",
    f"Graph backend used: {backend_name}",
    f"Rows in merged placement table: {len(master)}",
    f"Rows with usable graph embeddings: {len(model_df)}",
    f"Labeled adsorption rows used for training: {int(len(labeled_df))}",
    f"Unique host/dopant/PFAS groups: {int(labeled_df['split_group_id'].nunique())}",
    f"Auxiliary numeric features kept: {len(aux_features)}",
    f"Unique graph structures featurized: {len(embed_df)}",
    f"Embedding backend mode setting: {GRAPH_BACKEND_MODE}",
    f"Embeddings loaded from cache: {n_from_cache}",
    f"Embeddings newly computed this run: {n_new}",
    "Official downstream ranking file: results/official_adsorption_ranking.csv",
]
if failed_paths:
    status_lines.append(f"Graph featurization failures: {len(failed_paths)}")
write_status("\n".join(status_lines))

print("\n" + "\n".join(status_lines))
print("\nSaved:")
for p in [
    TRAINING_TABLE_PATH,
    EMBED_META_PATH,
    SPLIT_ASSIGN_PATH,
    METRICS_PATH,
    FEATURE_IMPORTANCE_PATH,
    PRED_ALL_PATH,
    PRED_UNTESTED_PATH,
    BEST_POSE_PATH,
    CANDIDATE_SUMMARY_PATH,
    STATUS_PATH,
    OFFICIAL_RANKING_ALIAS_PATH,
    MODELS_DIR,
    PLOTS_DIR,
]:
    print(" -", p)

print("\nMetrics by split:")
display(metrics_df)

show_cols = [
    "step21_rank",
    "candidate_label",
    "host_id",
    "dopant_id",
    "slab_id",
    "pfas_id",
    "pose_label",
    "pred_relaxed_adsorption_energy_eV",
    "pred_relaxed_adsorption_energy_std",
    "pred_relaxed_adsorption_energy_lower95_eV",
    "pred_relaxed_adsorption_energy_upper95_eV",
    "step21_priority_score",
    "is_untested_for_graph_model",
]
show_cols = [c for c in show_cols if c in model_df.columns]

print("\nTop official Step 21 candidates:")
display(best_pose_df[show_cols].head(30))

print("\nTop untested candidates:")
untested_df = model_df[model_df["is_untested_for_graph_model"]].copy()
if untested_df.empty:
    print("No untested placement-level candidates were found in the current Step 14 table.")
else:
    display(untested_df[show_cols].head(30))


# ============================================
# 22) HIGH-THROUGHPUT SCREENING NOTEBOOK
# FALLBACK VERSION: uses existing screened pair tables
# instead of a trainable Step 21 surrogate, because
# no numeric relaxed adsorption-label table exists on disk.
#
# Outputs:
#   - top Net surfaces
#   - top Blade dopants
#   - best combined systems
#   - best systems per PFAS
# ============================================

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")

# ----------------------------
# PATHS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"
DATA_PROCESSED = BASE_DIR / "data" / "processed"
STEP22_DIR = RESULTS_DIR / "step22_high_throughput_screen"
STEP22_DIR.mkdir(parents=True, exist_ok=True)

PAIR_TABLE_CANDIDATES = [
    RESULTS_DIR / "operation_ares_final_rankings.csv",
    RESULTS_DIR / "pfas_material_pair_rankings_with_selectivity.csv",
    RESULTS_DIR / "pfas_material_pair_rankings.csv",
    RESULTS_DIR / "pair_rankings.csv",
]

HOST_TABLE_CANDIDATES = [
    RESULTS_DIR / "candidate_materials_featured.csv",
    RESULTS_DIR / "top20_material_shortlist_with_dopants.csv",
    RESULTS_DIR / "top_materials_ranked_v2.csv",
    DATA_PROCESSED / "candidate_materials.csv",
]

PFAS_TABLE_CANDIDATES = [
    DATA_PROCESSED / "pfas_big10_library_metadata.csv",
    DATA_PROCESSED / "pfas_targets.csv",
]

# ----------------------------
# HELPERS
# ----------------------------
def choose_existing_path(paths):
    for p in paths:
        if Path(p).exists():
            return Path(p)
    return None

def first_existing_col(df, candidates):
    lower_map = {c.lower(): c for c in df.columns}
    for name in candidates:
        if name.lower() in lower_map:
            return lower_map[name.lower()]
    for name in candidates:
        for c in df.columns:
            if name.lower() in c.lower():
                return c
    return None

def safe_text_col(df, col, default=""):
    if col not in df.columns:
        return pd.Series([default] * len(df), index=df.index, dtype=object)
    return df[col].fillna(default).astype(str)

def safe_num_col(df, col, default=np.nan):
    if col not in df.columns:
        return pd.Series([default] * len(df), index=df.index, dtype=float)
    return pd.to_numeric(df[col], errors="coerce")

def parse_formula_tokens(formula):
    import re
    if not isinstance(formula, str) or not formula.strip():
        return []
    return re.findall(r"([A-Z][a-z]?)(\d*)", formula)

def formula_to_dict(formula):
    out = {}
    for el, n in parse_formula_tokens(formula):
        out[el] = out.get(el, 0) + (int(n) if n else 1)
    return out

def metal_elements(formula):
    comp = formula_to_dict(formula)
    return [el for el in comp if el != "O"]

def identify_host_family(formula):
    mets = metal_elements(formula)
    if len(mets) == 1:
        m = mets[0]
        mapping = {
            "Ti": "titania_family",
            "Zn": "zinc_oxide_family",
            "Ga": "gallium_oxide_family",
            "In": "indium_oxide_family",
            "Sn": "tin_oxide_family",
            "Al": "alumina_family",
            "Bi": "bismuth_oxide_family",
        }
        return mapping.get(m, f"{m.lower()}_oxide_family")
    elif len(mets) > 1:
        return "mixed_metal_oxide"
    return "unknown"

def minmax_scale(s):
    s = pd.to_numeric(s, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.nan, index=s.index)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smax == smin:
        return pd.Series(1.0, index=s.index)
    return (s - smin) / (smax - smin)

def reverse_minmax_scale(s):
    return 1.0 - minmax_scale(s)

def topk_mean(series, k=5):
    s = pd.Series(series).dropna().sort_values(ascending=False)
    if len(s) == 0:
        return np.nan
    return s.head(min(k, len(s))).mean()

def build_candidate_label(df):
    if "candidate_label" in df.columns:
        return safe_text_col(df, "candidate_label")

    material_col = first_existing_col(df, ["material_id", "parent_material_id", "mp_id"])
    formula_col = first_existing_col(df, ["formula", "host_formula", "parent_formula", "surface_formula"])
    dopant_col = first_existing_col(df, ["dopant"])

    material = safe_text_col(df, material_col, "mat") if material_col else pd.Series(["mat"] * len(df), index=df.index)
    formula = safe_text_col(df, formula_col, "unknown") if formula_col else pd.Series(["unknown"] * len(df), index=df.index)
    dopant = safe_text_col(df, dopant_col, "host") if dopant_col else pd.Series(["host"] * len(df), index=df.index)

    return formula + "|" + material + "|" + dopant

# ----------------------------
# LOAD MAIN PAIR TABLE
# ----------------------------
pair_path = choose_existing_path(PAIR_TABLE_CANDIDATES)
if pair_path is None:
    raise FileNotFoundError(
        "Missing pair table. Expected one of:\n"
        " - results/operation_ares_final_rankings.csv\n"
        " - results/pfas_material_pair_rankings_with_selectivity.csv\n"
        " - results/pfas_material_pair_rankings.csv\n"
        " - results/pair_rankings.csv"
    )

pair_df = pd.read_csv(pair_path).copy()
print("[INFO] Loaded pair table:", pair_path)
print("[INFO] Pair-table rows:", len(pair_df))

# ----------------------------
# DETECT MAIN COLUMNS
# ----------------------------
total_score_col = first_existing_col(pair_df, [
    "operation_ares_reactor_score",
    "final_reactor_score",
    "total_pair_score_with_selectivity",
    "total_pair_score",
    "overall_score",
    "pair_score",
    "score",
])

capture_col = first_existing_col(pair_df, [
    "capture_score",
    "material_capture_strength",
    "capture_component",
    "capture_term",
    "adsorption_component",
    "net_score",
])

destruction_col = first_existing_col(pair_df, [
    "destruction_score",
    "material_destruction_strength",
    "destruction_component",
    "destruction_term",
    "activation_component",
    "blade_score",
])

if total_score_col is None:
    raise ValueError("Could not find a usable total score column in the pair table.")

# optional columns
selectivity_col = first_existing_col(pair_df, [
    "selectivity_score",
    "real_water_selectivity_score",
    "selectivity_component",
])

stability_col = first_existing_col(pair_df, [
    "rank_stability_score",
    "robustness_component",
    "stability_component",
])

# IDs / metadata
pair_df["candidate_label"] = build_candidate_label(pair_df)
pair_df["label"] = safe_text_col(pair_df, first_existing_col(pair_df, ["label", "pfas_label", "adsorbate", "molecule_label"]), "unknown_pfas")
pair_df["dopant"] = safe_text_col(pair_df, first_existing_col(pair_df, ["dopant"]), "none")
pair_df["material_id"] = safe_text_col(pair_df, first_existing_col(pair_df, ["material_id"]), "")
pair_df["parent_material_id"] = safe_text_col(pair_df, first_existing_col(pair_df, ["parent_material_id", "material_id"]), "")
pair_df["formula"] = safe_text_col(pair_df, first_existing_col(pair_df, ["formula", "host_formula", "parent_formula", "surface_formula"]), "")
pair_df["candidate_type"] = safe_text_col(pair_df, first_existing_col(pair_df, ["candidate_type"]), "candidate")
pair_df["host_family"] = safe_text_col(pair_df, first_existing_col(pair_df, ["host_family"]), "")

# numeric versions
pair_df["total_score"] = safe_num_col(pair_df, total_score_col)
pair_df["capture_score"] = safe_num_col(pair_df, capture_col, np.nan) if capture_col else np.nan
pair_df["destruction_score"] = safe_num_col(pair_df, destruction_col, np.nan) if destruction_col else np.nan
pair_df["selectivity_score"] = safe_num_col(pair_df, selectivity_col, np.nan) if selectivity_col else np.nan
pair_df["stability_support_score"] = safe_num_col(pair_df, stability_col, np.nan) if stability_col else np.nan

# backfill if needed
if pair_df["capture_score"].isna().all():
    pair_df["capture_score"] = pair_df["total_score"]

if pair_df["destruction_score"].isna().all():
    pair_df["destruction_score"] = pair_df["total_score"]

# infer host family if missing
missing_family = pair_df["host_family"].eq("") | pair_df["host_family"].eq("nan")
pair_df.loc[missing_family, "host_family"] = pair_df.loc[missing_family, "formula"].apply(identify_host_family)

# ----------------------------
# OPTIONAL MERGE: HOST TABLE
# ----------------------------
host_path = choose_existing_path(HOST_TABLE_CANDIDATES)
if host_path is not None:
    host_df = pd.read_csv(host_path).copy()
    print("[INFO] Loaded host table:", host_path)

    if "material_id" not in host_df.columns:
        mid = first_existing_col(host_df, ["material_id", "parent_material_id", "mp_id"])
        if mid:
            host_df["material_id"] = safe_text_col(host_df, mid)

    if "formula" not in host_df.columns:
        fc = first_existing_col(host_df, ["formula", "parent_formula", "host_formula", "surface_formula"])
        if fc:
            host_df["formula"] = safe_text_col(host_df, fc)

    if "host_family" not in host_df.columns and "formula" in host_df.columns:
        host_df["host_family"] = host_df["formula"].apply(identify_host_family)

    for c in ["material_id", "formula", "host_family"]:
        if c in host_df.columns:
            host_df[c] = host_df[c].astype(str)

    host_merge_cols = [
        c for c in [
            "material_id",
            "formula",
            "host_family",
            "band_gap",
            "energy_above_hull",
            "density",
            "nsites",
            "screen_score_v2",
            "baseline_score",
            "suggested_dopants",
        ]
        if c in host_df.columns
    ]

    if "material_id" in host_df.columns:
        pair_df = pair_df.merge(
            host_df[host_merge_cols].drop_duplicates(subset=["material_id"]),
            left_on="parent_material_id",
            right_on="material_id",
            how="left",
            suffixes=("", "_host")
        )

        # backfill
        for c in ["formula", "host_family"]:
            host_c = f"{c}_host"
            if host_c in pair_df.columns:
                pair_df[c] = pair_df[c].replace("", np.nan).fillna(pair_df[host_c])

        if "screen_score_v2" not in pair_df.columns:
            if "baseline_score" in pair_df.columns:
                pair_df["screen_score_v2"] = safe_num_col(pair_df, "baseline_score")
            else:
                pair_df["screen_score_v2"] = np.nan
else:
    print("[INFO] No separate host table found.")
    pair_df["screen_score_v2"] = np.nan

# ----------------------------
# OPTIONAL MERGE: PFAS TABLE
# ----------------------------
pfas_path = choose_existing_path(PFAS_TABLE_CANDIDATES)
if pfas_path is not None:
    pfas_df = pd.read_csv(pfas_path).copy()
    print("[INFO] Loaded PFAS table:", pfas_path)

    if "label" in pfas_df.columns:
        pfas_df["label"] = pfas_df["label"].astype(str)
        pfas_merge_cols = [
            c for c in [
                "label",
                "pfas_class",
                "fluorine_count",
                "carbon_count",
                "is_long_chain",
                "molecular_weight",
            ]
            if c in pfas_df.columns
        ]
        pair_df = pair_df.merge(
            pfas_df[pfas_merge_cols].drop_duplicates(subset=["label"]),
            on="label",
            how="left"
        )

# fill missing PFAS descriptors if absent
if "pfas_class" not in pair_df.columns:
    pair_df["pfas_class"] = "unknown"
if "fluorine_count" not in pair_df.columns:
    pair_df["fluorine_count"] = np.nan
if "carbon_count" not in pair_df.columns:
    pair_df["carbon_count"] = np.nan
if "is_long_chain" not in pair_df.columns:
    pair_df["is_long_chain"] = np.nan

pair_df["is_long_chain"] = pd.to_numeric(pair_df["is_long_chain"], errors="coerce")
pair_df["carbon_count"] = pd.to_numeric(pair_df["carbon_count"], errors="coerce")
pair_df["is_long_chain"] = pair_df["is_long_chain"].fillna((pair_df["carbon_count"].fillna(0) >= 6).astype(int)).astype(int)

# ----------------------------
# NORMALIZED SCREENING COMPONENTS
# ----------------------------
pair_df["total_score_norm"] = minmax_scale(pair_df["total_score"]).fillna(0.5)
pair_df["capture_score_norm"] = minmax_scale(pair_df["capture_score"]).fillna(pair_df["total_score_norm"])
pair_df["destruction_score_norm"] = minmax_scale(pair_df["destruction_score"]).fillna(pair_df["total_score_norm"])

if pair_df["selectivity_score"].notna().sum() > 0:
    pair_df["selectivity_score_norm"] = minmax_scale(pair_df["selectivity_score"]).fillna(0.5)
else:
    pair_df["selectivity_score_norm"] = 0.5

if pair_df["stability_support_score"].notna().sum() > 0:
    pair_df["stability_support_norm"] = minmax_scale(pair_df["stability_support_score"]).fillna(0.5)
else:
    pair_df["stability_support_norm"] = minmax_scale(pair_df.get("screen_score_v2", pd.Series(np.nan, index=pair_df.index))).fillna(0.5)

# Long-chain / headgroup weights, mild only
pair_df["pfas_weight"] = 1.0 + 0.04 * pair_df["is_long_chain"]
pair_df.loc[pair_df["pfas_class"].astype(str).str.contains("sulfon", case=False, na=False), "pfas_weight"] += 0.03

# Final Step 22 combined score
pair_df["step22_combined_score"] = (
    0.40 * pair_df["capture_score_norm"] +
    0.40 * pair_df["destruction_score_norm"] +
    0.15 * pair_df["selectivity_score_norm"] +
    0.05 * pair_df["stability_support_norm"]
) * pair_df["pfas_weight"]

pair_df["pareto_like_flag"] = (
    (pair_df["capture_score_norm"] >= pair_df["capture_score_norm"].quantile(0.85)) &
    (pair_df["destruction_score_norm"] >= pair_df["destruction_score_norm"].quantile(0.85))
).astype(int)

# ----------------------------
# BEST COMBINED SYSTEMS
# ----------------------------
best_combined_systems = (
    pair_df.sort_values(
        ["step22_combined_score", "pareto_like_flag", "capture_score_norm", "destruction_score_norm"],
        ascending=[False, False, False, False]
    )
    .drop_duplicates(subset=["candidate_label", "label"])
    .reset_index(drop=True)
)

# ----------------------------
# TOP NET SURFACES  [PATCHED]
# host-level / host-family-level capture-first aggregation
# ----------------------------
net_group_cols = ["parent_material_id", "formula", "host_family"]

top_net_base = (
    pair_df.groupby(net_group_cols, dropna=False)
    .agg(
        mean_capture_score=("capture_score_norm", "mean"),
        top5_capture_score=("capture_score_norm", topk_mean),
        mean_total_score=("total_score_norm", "mean"),
        best_combined_score=("step22_combined_score", "max"),
        top_hit_count=("pareto_like_flag", "sum"),
        n_pairs=("candidate_label", "size"),
    )
    .reset_index()
)

# best row per host group
best_net_idx = pair_df.groupby(net_group_cols, dropna=False)["step22_combined_score"].idxmax()
best_net_rows = (
    pair_df.loc[best_net_idx, net_group_cols + ["dopant", "label"]]
    .rename(columns={"dopant": "best_dopant", "label": "best_pfas"})
    .reset_index(drop=True)
)

top_net_surfaces = top_net_base.merge(
    best_net_rows,
    on=net_group_cols,
    how="left"
)

top_net_surfaces["net_surface_score"] = (
    0.50 * top_net_surfaces["top5_capture_score"].fillna(top_net_surfaces["mean_capture_score"]) +
    0.25 * top_net_surfaces["best_combined_score"].fillna(0) +
    0.15 * minmax_scale(top_net_surfaces["top_hit_count"]).fillna(0.5) +
    0.10 * minmax_scale(top_net_surfaces["mean_total_score"]).fillna(0.5)
)

top_net_surfaces = top_net_surfaces.sort_values("net_surface_score", ascending=False).reset_index(drop=True)


# ----------------------------
# TOP BLADE DOPANTS  [PATCHED]
# dopant-level destruction-first aggregation
# ----------------------------
blade_source = pair_df[pair_df["dopant"].str.lower().ne("none")].copy()

top_blade_base = (
    blade_source.groupby(["dopant"], dropna=False)
    .agg(
        mean_destruction_score=("destruction_score_norm", "mean"),
        top5_destruction_score=("destruction_score_norm", topk_mean),
        mean_total_score=("total_score_norm", "mean"),
        best_combined_score=("step22_combined_score", "max"),
        top_hit_count=("pareto_like_flag", "sum"),
        n_pairs=("candidate_label", "size"),
    )
    .reset_index()
)

# best row per dopant
best_blade_idx = blade_source.groupby("dopant", dropna=False)["step22_combined_score"].idxmax()
best_blade_rows = (
    blade_source.loc[best_blade_idx, ["dopant", "formula", "label", "host_family"]]
    .rename(columns={
        "formula": "best_host",
        "label": "best_pfas",
        "host_family": "best_family",
    })
    .reset_index(drop=True)
)

top_blade_dopants = top_blade_base.merge(
    best_blade_rows,
    on="dopant",
    how="left"
)

top_blade_dopants["blade_dopant_score"] = (
    0.50 * top_blade_dopants["top5_destruction_score"].fillna(top_blade_dopants["mean_destruction_score"]) +
    0.25 * top_blade_dopants["best_combined_score"].fillna(0) +
    0.15 * minmax_scale(top_blade_dopants["top_hit_count"]).fillna(0.5) +
    0.10 * minmax_scale(top_blade_dopants["mean_total_score"]).fillna(0.5)
)

top_blade_dopants = top_blade_dopants.sort_values("blade_dopant_score", ascending=False).reset_index(drop=True)

# ----------------------------
# BEST SYSTEM PER PFAS
# ----------------------------
best_systems_per_pfas = (
    best_combined_systems.sort_values("step22_combined_score", ascending=False)
    .groupby("label", as_index=False)
    .head(5)
    .reset_index(drop=True)
)

# ----------------------------
# BEST DOPANT FOR EACH HOST
# ----------------------------
best_dopant_per_host = (
    blade_source.sort_values(
        ["parent_material_id", "step22_combined_score", "destruction_score_norm"],
        ascending=[True, False, False]
    )
    .drop_duplicates(subset=["parent_material_id"])
    [
        [
            "parent_material_id",
            "formula",
            "host_family",
            "dopant",
            "label",
            "step22_combined_score",
            "capture_score_norm",
            "destruction_score_norm",
        ]
    ]
    .reset_index(drop=True)
)

# ----------------------------
# SAVE OUTPUTS
# ----------------------------
full_path = STEP22_DIR / "step22_full_screen_rankings.csv"
best_combined_path = STEP22_DIR / "step22_best_combined_systems.csv"
top_net_path = STEP22_DIR / "step22_top_net_surfaces.csv"
top_blade_path = STEP22_DIR / "step22_top_blade_dopants.csv"
best_per_pfas_path = STEP22_DIR / "step22_best_systems_per_pfas.csv"
best_dopant_per_host_path = STEP22_DIR / "step22_best_dopant_per_host.csv"
summary_path = STEP22_DIR / "step22_summary.csv"

pair_df.to_csv(full_path, index=False)
best_combined_systems.to_csv(best_combined_path, index=False)
top_net_surfaces.to_csv(top_net_path, index=False)
top_blade_dopants.to_csv(top_blade_path, index=False)
best_systems_per_pfas.to_csv(best_per_pfas_path, index=False)
best_dopant_per_host.to_csv(best_dopant_per_host_path, index=False)

summary_df = pd.DataFrame({
    "metric": [
        "pair_table_used",
        "pair_rows",
        "total_score_column",
        "capture_column",
        "destruction_column",
        "host_table_used",
        "pfas_table_used",
        "n_best_combined_systems",
        "n_top_net_surfaces",
        "n_top_blade_dopants",
    ],
    "value": [
        str(pair_path),
        len(pair_df),
        total_score_col,
        capture_col,
        destruction_col,
        str(host_path) if host_path is not None else "",
        str(pfas_path) if pfas_path is not None else "",
        len(best_combined_systems),
        len(top_net_surfaces),
        len(top_blade_dopants),
    ]
})
summary_df.to_csv(summary_path, index=False)

print("\nSaved files:")
print(" -", full_path)
print(" -", best_combined_path)
print(" -", top_net_path)
print(" -", top_blade_path)
print(" -", best_per_pfas_path)
print(" -", best_dopant_per_host_path)
print(" -", summary_path)

print("\nTop Net surfaces:")
display(
    top_net_surfaces[
        [
            "parent_material_id",
            "formula",
            "host_family",
            "net_surface_score",
            "top5_capture_score",
            "best_combined_score",
            "best_dopant",
            "best_pfas",
            "top_hit_count",
            "n_pairs",
        ]
    ].head(15)
)

print("\nTop Blade dopants:")
display(
    top_blade_dopants[
        [
            "dopant",
            "blade_dopant_score",
            "top5_destruction_score",
            "best_combined_score",
            "best_host",
            "best_family",
            "best_pfas",
            "top_hit_count",
            "n_pairs",
        ]
    ].head(15)
)

print("\nBest combined systems:")
display(
    best_combined_systems[
        [
            "label",
            "candidate_label",
            "parent_material_id",
            "formula",
            "host_family",
            "dopant",
            "candidate_type",
            "step22_combined_score",
            "capture_score_norm",
            "destruction_score_norm",
            "selectivity_score_norm",
            "pareto_like_flag",
        ]
    ].head(25)
)

print("\nBest systems per PFAS:")
display(
    best_systems_per_pfas[
        [
            "label",
            "candidate_label",
            "parent_material_id",
            "formula",
            "host_family",
            "dopant",
            "step22_combined_score",
            "capture_score_norm",
            "destruction_score_norm",
        ]
    ]
)

# ----------------------------
# PLOTS
# ----------------------------
plt.figure(figsize=(10, 6))
plot_net = top_net_surfaces.head(12).copy().sort_values("net_surface_score", ascending=True)
plt.barh(
    plot_net["formula"].astype(str) + " | " + plot_net["parent_material_id"].astype(str),
    plot_net["net_surface_score"]
)
plt.xlabel("Net surface score")
plt.ylabel("Host surface")
plt.title("Top Net surfaces")
plt.tight_layout()
plt.show()

if len(top_blade_dopants) > 0:
    plt.figure(figsize=(9, 6))
    plot_blade = top_blade_dopants.head(12).copy().sort_values("blade_dopant_score", ascending=True)
    plt.barh(plot_blade["dopant"], plot_blade["blade_dopant_score"])
    plt.xlabel("Blade dopant score")
    plt.ylabel("Dopant")
    plt.title("Top Blade dopants")
    plt.tight_layout()
    plt.show()

plt.figure(figsize=(8, 6))
plt.scatter(best_combined_systems["capture_score_norm"], best_combined_systems["destruction_score_norm"], s=20, alpha=0.7)
plt.xlabel("Capture score (normalized)")
plt.ylabel("Destruction score (normalized)")
plt.title("Capture vs destruction among screened systems")
plt.tight_layout()
plt.show()


# ============================================
# 23) COMPOSITE NET + BLADE RANKING NOTEBOOK
# PATCHED FOR STEP 18 ACTIVATION FALLBACK MERGES
# ============================================

import sys
import subprocess
import warnings
warnings.filterwarnings("ignore")

def _pip_install(packages):
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", *packages], check=False)

_pip_install(["pandas", "numpy", "matplotlib"])

import re
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

try:
    from IPython.display import display
except Exception:
    def display(x):
        print(x)

# ----------------------------
# SETTINGS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

STEP23_DIR = RESULTS_DIR / "step23_composite_net_blade"
PLOTS_DIR = STEP23_DIR / "plots"
STEP23_DIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

STEP21_CANDIDATES = [
    RESULTS_DIR / "step21_official_adsorption_gnn" / "step21_official_predictions_all_candidates.csv",
    RESULTS_DIR / "step21_official_adsorption_gnn" / "step21_official_best_pose_per_surface_pfas.csv",
    RESULTS_DIR / "step21_graph_adsorption" / "step21_graph_predictions_all_candidates.csv",
    RESULTS_DIR / "step21_graph_adsorption" / "step21_graph_predictions_best_pose_per_surface_pfas.csv",
    RESULTS_DIR / "official_adsorption_ranking.csv",
    RESULTS_DIR / "step21_ml_surrogate" / "step21_predictions_all_candidates.csv",
]

STEP18_CANDIDATES = [
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_summary.csv",
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_per_bond.csv",
    RESULTS_DIR / "cf_bond_activation_summary.csv",
]

STEP19_CANDIDATES = [
    RESULTS_DIR / "step19_dopant_site_sweep" / "step19_dopant_site_sweep_ranked.csv",
    RESULTS_DIR / "step19_dopant_site_sweep" / "step19_dopant_site_sweep_metadata.csv",
]

SELECTIVITY_CANDIDATES = [
    RESULTS_DIR / "pfas_pair_selectivity_table.csv",
    RESULTS_DIR / "pfas_material_pair_rankings.csv",
    RESULTS_DIR / "pfas_overall_top_material_pairs.csv",
    RESULTS_DIR / "operation_ares_final_rankings.csv",
]

HOST_META_CANDIDATES = [
    RESULTS_DIR / "structures" / "host_structure_metadata.csv",
]

# Final bifunctional weights
W_NET = 0.35
W_BLADE = 0.30
W_STABILITY = 0.20
W_PRACTICALITY = 0.15

# Net-only adsorption ranking weights
W_NETONLY_NET = 0.55
W_NETONLY_STABILITY = 0.25
W_NETONLY_PRACTICALITY = 0.20

# Net internal weights
W_CAPTURE_IN_NET = 0.35
W_SELECTIVITY_IN_NET = 0.35
W_ADSORPTION_IN_NET = 0.30

# Blade internal weights
W_ACTIVATION_DELTA_IN_BLADE = 0.60
W_ACTIVATION_PROB_IN_BLADE = 0.40

# Stronger evidence penalties
SURROGATE_ONLY_PENALTY = 0.18
ADSORPTION_ONLY_SUPPORT_PENALTY = 0.05
ACTIVATION_ONLY_SUPPORT_PENALTY = 0.08
FULLY_VALIDATED_PENALTY = 0.00

DOPANT_EASE = {
    "Al": 0.95,
    "Fe": 0.94,
    "Ti": 0.92,
    "Zn": 0.88,
    "Cu": 0.82,
    "Ni": 0.78,
    "Co": 0.76,
    "Ga": 0.64,
    "Sn": 0.68,
    "In": 0.48,
}

ACTIVATION_TARGET_COLS = [
    "max_delta_cf_bond_length_A",
    "max_final_cf_bond_length_A",
    "best_bond_activation_class",
    "best_bond_meaningful_activation_flag",
]

# ----------------------------
# OUTPUT PATHS
# ----------------------------
RANKING_PATH = STEP23_DIR / "step23_composite_ranking_table.csv"
TOP_BIFUNCTIONAL_PATH = STEP23_DIR / "step23_top_bifunctional_candidates.csv"
TOP_NET_PATH = STEP23_DIR / "step23_top_adsorption_net_candidates.csv"
TOP_PATH = STEP23_DIR / "step23_top_candidates.csv"  # compatibility alias
SUMMARY_PATH = STEP23_DIR / "step23_summary_by_host_dopant.csv"
BREAKDOWN_PATH = STEP23_DIR / "step23_component_breakdown.csv"
STATUS_PATH = STEP23_DIR / "step23_status.txt"
WEIGHTS_PATH = STEP23_DIR / "step23_weights_used.json"
ACTIVATION_MERGE_REPORT_PATH = STEP23_DIR / "step23_activation_merge_report.csv"

# ----------------------------
# HELPERS
# ----------------------------
def first_existing(paths):
    for p in paths:
        p = Path(p)
        if p.exists() and p.stat().st_size > 0:
            return p
    return None

def safe_read_csv(path):
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except Exception:
        return pd.DataFrame()

def safe_str(x, default=""):
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    return str(x)

def safe_bool(x):
    if isinstance(x, bool):
        return x
    s = safe_str(x).strip().lower()
    if s in {"true", "1", "yes", "y"}:
        return True
    if s in {"false", "0", "no", "n"}:
        return False
    return np.nan

def sanitize_name(x):
    x = safe_str(x, default="unknown")
    x = re.sub(r"[^A-Za-z0-9_.-]+", "_", x)
    return x.strip("_") or "unknown"

def first_existing_col(df, cols):
    for c in cols:
        if c in df.columns:
            return c
    return None

def coalesce_cols(df, cols, default=np.nan):
    if len(df) == 0:
        return pd.Series(dtype=float)
    out = pd.Series([default] * len(df), index=df.index)
    for c in cols:
        if c in df.columns:
            out = out.where(pd.notna(out), df[c])
    return out

def coalesce_str_cols(df, cols, default=""):
    if len(df) == 0:
        return pd.Series(dtype=object)
    out = pd.Series([default] * len(df), index=df.index, dtype=object)
    for c in cols:
        if c in df.columns:
            series = df[c].fillna(default).astype(str)
            mask = out.astype(str).str.strip().eq("")
            out = out.where(~mask, series)
    return out

def get_numeric_series(df, col, default=np.nan):
    if col in df.columns:
        return pd.to_numeric(df[col], errors="coerce")
    return pd.Series(default, index=df.index)

def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if len(s) == 0:
        return pd.Series(dtype=float)
    if s.notna().sum() == 0:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smin == smax:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    return (s - smin) / (smax - smin)

def inverse_minmax_scale(series):
    return 1.0 - minmax_scale(series)

def write_status(message):
    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write(str(message).strip() + "\n")
    print(message)

def save_empty_outputs(message):
    for p in [RANKING_PATH, TOP_BIFUNCTIONAL_PATH, TOP_NET_PATH, TOP_PATH, SUMMARY_PATH, BREAKDOWN_PATH, ACTIVATION_MERGE_REPORT_PATH]:
        pd.DataFrame().to_csv(p, index=False)
    write_status(message)

def parse_candidate_label(label):
    s = safe_str(label).strip()
    if not s:
        return {}

    # Example:
    # doped_mp-554278_Ga_0_0_1_term1_GenX_cid114481_near_dopant_active_site
    m = re.match(
        r"^(?:doped_)?(?P<host>mp-[^_]+)_(?P<dopant>[^_]+)_(?P<h>-?\d+)_(?P<k>-?\d+)_(?P<l>-?\d+)_term(?P<term>\d+)_(?P<pfas>.+?)_cid\d+_(?P<pose>.+)$",
        s
    )
    if not m:
        return {}
    return {
        "parsed_host_material_id": m.group("host"),
        "parsed_dopant": m.group("dopant"),
        "parsed_facet": f"{m.group('h')}_{m.group('k')}_{m.group('l')}",
        "parsed_termination_label": f"term{m.group('term')}",
        "parsed_pfas_label": m.group("pfas"),
        "parsed_pose_label": m.group("pose"),
    }

def add_parsed_candidate_fields(df):
    if df.empty:
        return df.copy()
    out = df.copy()

    label_source = coalesce_str_cols(out, ["candidate_label", "system_id", "combined_system_id_step16", "combined_system_id_step18"], default="")
    parsed = pd.DataFrame([parse_candidate_label(x) for x in label_source], index=out.index)

    for col in parsed.columns:
        out[col] = parsed[col]

    return out

def canonicalize_keys(df):
    if df.empty:
        return df.copy()

    out = df.copy()

    if "candidate_label" not in out.columns:
        if "system_id" in out.columns:
            out["candidate_label"] = out["system_id"].astype(str)
        elif "placement_id" in out.columns:
            out["candidate_label"] = out["placement_id"].astype(str)
        else:
            out["candidate_label"] = [f"candidate_{i}" for i in range(len(out))]

    out["host_material_id"] = coalesce_str_cols(out, ["host_material_id", "parent_material_id", "material_id"], default="")
    out["host_formula"] = coalesce_str_cols(out, ["host_formula", "parent_formula", "formula"], default="")
    out["dopant"] = coalesce_str_cols(out, ["dopant"], default="")
    out["pfas_label"] = coalesce_str_cols(out, ["pfas_label", "adsorbate_label", "pfas_name", "label"], default="")
    out["pfas_id"] = coalesce_str_cols(out, ["pfas_id"], default="")
    out["facet"] = coalesce_str_cols(out, ["facet", "miller_index"], default="")
    out["pose_label"] = coalesce_str_cols(out, ["pose_label", "site", "placement_mode"], default="")
    out["slab_id"] = coalesce_str_cols(out, ["slab_id"], default="")
    out["placement_id"] = coalesce_str_cols(out, ["placement_id"], default="")
    out["combined_system_id_step16"] = coalesce_str_cols(out, ["combined_system_id_step16"], default="")
    out["combined_system_id_step18"] = coalesce_str_cols(out, ["combined_system_id_step18", "system_id"], default="")
    out["system_id"] = coalesce_str_cols(out, ["system_id", "combined_system_id_step18", "combined_system_id_step16"], default="")

    out = add_parsed_candidate_fields(out)

    # Fill missing harmonized fields from parsed candidate label when possible.
    for dest, parsed_col in [
        ("host_material_id", "parsed_host_material_id"),
        ("dopant", "parsed_dopant"),
        ("facet", "parsed_facet"),
        ("pfas_label", "parsed_pfas_label"),
        ("pose_label", "parsed_pose_label"),
    ]:
        if parsed_col in out.columns:
            mask = out[dest].astype(str).str.strip().eq("")
            out.loc[mask, dest] = out.loc[mask, parsed_col].fillna("").astype(str)

    # Normalize facet appearance a bit
    out["facet"] = out["facet"].astype(str).str.replace(r"[\(\)\[\], ]+", "_", regex=True).str.replace(r"_+", "_", regex=True).str.strip("_")

    return out

def choose_merge_keys(left, right):
    candidates = [
        ["candidate_label"],
        ["placement_id"],
        ["combined_system_id_step16"],
        ["combined_system_id_step18"],
        ["slab_id", "pfas_id", "pose_label"],
        ["slab_id", "pfas_label", "pose_label"],
        ["host_material_id", "dopant", "facet", "pfas_label", "pose_label"],
        ["host_formula", "dopant", "facet", "pfas_label", "pose_label"],
        ["host_material_id", "dopant", "facet", "pfas_label"],
        ["host_formula", "dopant", "facet", "pfas_label"],
    ]
    for keys in candidates:
        if all(k in left.columns and k in right.columns for k in keys):
            return keys
    return None

def build_host_pair_aggregate():
    pair_path = first_existing(SELECTIVITY_CANDIDATES)
    if pair_path is None:
        return pd.DataFrame()

    pair_df = safe_read_csv(pair_path)
    if pair_df.empty:
        return pd.DataFrame()

    pair_df = pair_df.copy()
    material_col = first_existing_col(pair_df, ["parent_material_id", "material_id"])
    formula_col = first_existing_col(pair_df, ["parent_formula", "formula"])

    if material_col is None and formula_col is None:
        return pd.DataFrame()

    pair_df["host_material_id"] = pair_df[material_col].astype(str) if material_col is not None else ""
    pair_df["host_formula"] = pair_df[formula_col].astype(str) if formula_col is not None else ""

    capture_col = first_existing_col(pair_df, [
        "pfas_binding_score",
        "capture_score",
        "mean_pfas_binding_score",
        "total_pair_score",
        "operation_ares_reactor_score",
    ])
    selectivity_col = first_existing_col(pair_df, [
        "selectivity_margin",
        "selective_total_score",
        "mean_competitor_binding_score_0to10",
        "total_pair_score_with_selectivity",
    ])
    pair_total_col = first_existing_col(pair_df, [
        "total_pair_score",
        "total_pair_score_with_selectivity",
        "operation_ares_reactor_score",
    ])
    stability_col = first_existing_col(pair_df, [
        "stability_score_norm",
        "energy_above_hull",
        "e_above_hull",
        "energy_above_hull_eV",
        "formation_energy_per_atom",
    ])

    grouped = pair_df.groupby(["host_material_id", "host_formula"], as_index=False)

    agg_dict = {}
    if capture_col is not None:
        agg_dict[capture_col] = ["mean", "max"]
    if selectivity_col is not None:
        agg_dict[selectivity_col] = ["mean", "max"]
    if pair_total_col is not None:
        agg_dict[pair_total_col] = ["mean", "max"]
    if stability_col is not None:
        agg_dict[stability_col] = ["mean"]

    if not agg_dict:
        return pd.DataFrame()

    temp = grouped.agg(agg_dict)
    temp.columns = ["_".join([x for x in col if x]).strip("_") for col in temp.columns.to_flat_index()]
    temp = temp.rename(columns={
        "host_material_id_": "host_material_id",
        "host_formula_": "host_formula",
    })

    rename_map = {}
    if capture_col is not None:
        rename_map[f"{capture_col}_mean"] = "host_capture_raw_mean"
        rename_map[f"{capture_col}_max"] = "host_capture_raw_max"
    if selectivity_col is not None:
        rename_map[f"{selectivity_col}_mean"] = "host_selectivity_raw_mean"
        rename_map[f"{selectivity_col}_max"] = "host_selectivity_raw_max"
    if pair_total_col is not None:
        rename_map[f"{pair_total_col}_mean"] = "host_pair_score_raw_mean"
        rename_map[f"{pair_total_col}_max"] = "host_pair_score_raw_max"
    if stability_col is not None:
        rename_map[f"{stability_col}_mean"] = "host_stability_raw_mean"

    return temp.rename(columns=rename_map)

def merge_host_metadata(df):
    host_meta_path = first_existing(HOST_META_CANDIDATES)
    if host_meta_path is None:
        return df

    host_df = safe_read_csv(host_meta_path)
    if host_df.empty:
        return df

    host_df = host_df.copy()
    if "material_id" not in host_df.columns:
        host_df["material_id"] = ""
    if "formula" not in host_df.columns:
        host_df["formula"] = ""

    keep_cols = [c for c in [
        "material_id",
        "formula",
        "host_family",
        "host_element_for_substitution",
        "n_sites",
        "stability_score_norm",
        "energy_above_hull",
        "e_above_hull",
        "energy_above_hull_eV",
        "formation_energy_per_atom",
        "base_material_score_norm",
    ] if c in host_df.columns]

    if not keep_cols:
        return df

    host_df = host_df[keep_cols].drop_duplicates().copy()
    host_df = host_df.rename(columns={"material_id": "host_material_id", "formula": "host_formula"})
    return df.merge(host_df, on=["host_material_id", "host_formula"], how="left", suffixes=("", "_hostmeta"))

def pick_base_candidate_table():
    step21_path = first_existing(STEP21_CANDIDATES)
    if step21_path is not None:
        df = safe_read_csv(step21_path)
        if not df.empty:
            return canonicalize_keys(df), step21_path, "step21"

    step19_path = first_existing(STEP19_CANDIDATES)
    if step19_path is not None:
        df = safe_read_csv(step19_path)
        if not df.empty:
            return canonicalize_keys(df), step19_path, "step19"

    return pd.DataFrame(), None, None

def load_step18_activation_table():
    step18_path = first_existing(STEP18_CANDIDATES)
    if step18_path is None:
        return pd.DataFrame(), None

    act_df = safe_read_csv(step18_path)
    if act_df.empty:
        return pd.DataFrame(), step18_path

    # Promote system_id to candidate_label when needed
    if "candidate_label" not in act_df.columns and "system_id" in act_df.columns:
        act_df["candidate_label"] = act_df["system_id"].astype(str)

    act_df = canonicalize_keys(act_df)

    keep_cols = [c for c in [
        "candidate_label",
        "placement_id",
        "slab_id",
        "pfas_id",
        "pfas_label",
        "pose_label",
        "host_material_id",
        "host_formula",
        "dopant",
        "facet",
        "system_id",
        "combined_system_id_step18",
        "max_delta_cf_bond_length_A",
        "max_final_cf_bond_length_A",
        "best_bond_activation_class",
        "best_bond_meaningful_activation_flag",
    ] if c in act_df.columns]

    return act_df[keep_cols].copy(), step18_path

def count_activation_supported(df):
    if df.empty:
        return 0
    count = pd.to_numeric(coalesce_cols(df, ["max_delta_cf_bond_length_A"], default=np.nan), errors="coerce").notna().sum()
    if "best_bond_meaningful_activation_flag" in df.columns:
        count = max(count, int(df["best_bond_meaningful_activation_flag"].apply(lambda x: pd.notna(safe_bool(x))).sum()))
    return int(count)

def merge_stage_fill(base_df, other_df, left_keys, right_keys, stage_name, report_rows):
    if base_df.empty or other_df.empty:
        return base_df

    before = count_activation_supported(base_df)

    use_cols = list(dict.fromkeys(list(right_keys) + ACTIVATION_TARGET_COLS))
    use_cols = [c for c in use_cols if c in other_df.columns]
    if not set(ACTIVATION_TARGET_COLS).intersection(use_cols):
        report_rows.append({
            "stage": stage_name,
            "left_keys": "|".join(left_keys),
            "right_keys": "|".join(right_keys),
            "before_activation_supported": before,
            "after_activation_supported": before,
            "rows_gained": 0,
            "status": "skipped_no_activation_cols",
        })
        return base_df

    right = other_df[use_cols].copy().drop_duplicates(subset=[c for c in right_keys if c in use_cols])
    rename_map = {rk: lk for lk, rk in zip(left_keys, right_keys)}
    right = right.rename(columns=rename_map)

    suffix = f"__{sanitize_name(stage_name)}"
    merged = base_df.merge(right, on=left_keys, how="left", suffixes=("", suffix))

    for col in ACTIVATION_TARGET_COLS:
        temp_col = col + suffix
        if temp_col in merged.columns:
            if col not in merged.columns:
                merged[col] = merged[temp_col]
            else:
                if col == "best_bond_meaningful_activation_flag":
                    left_missing = merged[col].apply(lambda x: pd.isna(safe_bool(x)))
                    merged.loc[left_missing, col] = merged.loc[left_missing, temp_col]
                else:
                    merged[col] = merged[col].combine_first(merged[temp_col])

    drop_cols = [c for c in merged.columns if c.endswith(suffix)]
    merged = merged.drop(columns=drop_cols, errors="ignore")

    after = count_activation_supported(merged)
    report_rows.append({
        "stage": stage_name,
        "left_keys": "|".join(left_keys),
        "right_keys": "|".join(right_keys),
        "before_activation_supported": before,
        "after_activation_supported": after,
        "rows_gained": int(after - before),
        "status": "ok",
    })
    return merged

def enrich_with_step18_activation(base_df, step18_df):
    if base_df.empty or step18_df.empty:
        return base_df, pd.DataFrame()

    base = canonicalize_keys(base_df)
    act = canonicalize_keys(step18_df)
    report_rows = []

    # Stage 1: exact candidate labels
    base = merge_stage_fill(base, act, ["candidate_label"], ["candidate_label"], "candidate_label_exact", report_rows)

    # Stage 2: exact placement ids
    if "placement_id" in base.columns and "placement_id" in act.columns:
        base = merge_stage_fill(base, act, ["placement_id"], ["placement_id"], "placement_id_exact", report_rows)

    # Stage 3: system-id bridge
    if "combined_system_id_step16" in base.columns:
        if "combined_system_id_step18" in act.columns:
            base = merge_stage_fill(base, act, ["combined_system_id_step16"], ["combined_system_id_step18"], "system_id_bridge_combined", report_rows)
        if "system_id" in act.columns:
            base = merge_stage_fill(base, act, ["combined_system_id_step16"], ["system_id"], "system_id_bridge_system_id", report_rows)
        if "candidate_label" in act.columns:
            base = merge_stage_fill(base, act, ["combined_system_id_step16"], ["candidate_label"], "system_id_bridge_candidate_label", report_rows)

    # Stage 4: placement chemistry keys
    if all(c in base.columns for c in ["slab_id", "pfas_id", "pose_label"]) and all(c in act.columns for c in ["slab_id", "pfas_id", "pose_label"]):
        base = merge_stage_fill(base, act, ["slab_id", "pfas_id", "pose_label"], ["slab_id", "pfas_id", "pose_label"], "slab_pfasid_pose", report_rows)

    if all(c in base.columns for c in ["slab_id", "pfas_label", "pose_label"]) and all(c in act.columns for c in ["slab_id", "pfas_label", "pose_label"]):
        base = merge_stage_fill(base, act, ["slab_id", "pfas_label", "pose_label"], ["slab_id", "pfas_label", "pose_label"], "slab_pfaslabel_pose", report_rows)

    # Stage 5: parsed label fallback, still fairly specific
    if all(c in base.columns for c in ["host_material_id", "dopant", "facet", "pfas_label", "pose_label"]) and all(c in act.columns for c in ["host_material_id", "dopant", "facet", "pfas_label", "pose_label"]):
        base = merge_stage_fill(base, act,
                                ["host_material_id", "dopant", "facet", "pfas_label", "pose_label"],
                                ["host_material_id", "dopant", "facet", "pfas_label", "pose_label"],
                                "host_dopant_facet_pfas_pose", report_rows)

    if all(c in base.columns for c in ["host_formula", "dopant", "facet", "pfas_label", "pose_label"]) and all(c in act.columns for c in ["host_formula", "dopant", "facet", "pfas_label", "pose_label"]):
        base = merge_stage_fill(base, act,
                                ["host_formula", "dopant", "facet", "pfas_label", "pose_label"],
                                ["host_formula", "dopant", "facet", "pfas_label", "pose_label"],
                                "formula_dopant_facet_pfas_pose", report_rows)

    report_df = pd.DataFrame(report_rows)
    return base, report_df

# ----------------------------
# LOAD BASE TABLE
# ----------------------------
base_df, base_path, base_source = pick_base_candidate_table()

if base_df.empty:
    save_empty_outputs("No Step 21 or Step 19 candidate table was found, so Step 23 could not run.")
else:
    df = canonicalize_keys(base_df)

    # Merge Step 18 actual activation evidence using fallback bridge logic
    step18_df, step18_path = load_step18_activation_table()
    activation_report_df = pd.DataFrame()
    if not step18_df.empty:
        df, activation_report_df = enrich_with_step18_activation(df, step18_df)
    activation_report_df.to_csv(ACTIVATION_MERGE_REPORT_PATH, index=False)

    # Core defaults
    df["facet"] = coalesce_str_cols(df, ["facet"], default="bulk")
    df["substitution_count"] = pd.to_numeric(coalesce_cols(df, ["substitution_count"], default=np.nan), errors="coerce")
    df["dopant_fraction_of_replaceable_sites"] = pd.to_numeric(coalesce_cols(df, ["dopant_fraction_of_replaceable_sites"], default=np.nan), errors="coerce")

    # Merge host-level Net/selectivity information
    host_pair_agg = build_host_pair_aggregate()
    if not host_pair_agg.empty:
        df = df.merge(host_pair_agg, on=["host_material_id", "host_formula"], how="left")

    # Merge host metadata / stability fields
    df = merge_host_metadata(df)

    # ----------------------------
    # CAPTURE + SELECTIVITY COMPONENTS
    # ----------------------------
    df["capture_strength_raw"] = coalesce_cols(df, [
        "host_capture_raw_mean",
        "host_capture_raw_max",
        "capture_score",
        "pfas_binding_score",
        "host_pair_score_raw_mean",
    ], default=np.nan)

    df["selectivity_raw"] = coalesce_cols(df, [
        "host_selectivity_raw_mean",
        "host_selectivity_raw_max",
        "selectivity_margin",
        "selective_total_score",
    ], default=np.nan)

    df["selectivity_raw"] = pd.to_numeric(df["selectivity_raw"], errors="coerce")
    missing_sel = df["selectivity_raw"].isna()
    if missing_sel.any():
        df.loc[missing_sel, "selectivity_raw"] = pd.to_numeric(
            coalesce_cols(df.loc[missing_sel], ["host_pair_score_raw_mean", "host_pair_score_raw_max"], default=np.nan),
            errors="coerce"
        )

    df["capture_strength_norm"] = minmax_scale(df["capture_strength_raw"])
    df["selectivity_norm"] = minmax_scale(df["selectivity_raw"])

    # ----------------------------
    # ADSORPTION / ACTIVATION COMPONENTS
    # ----------------------------
    df["used_adsorption_energy_eV"] = pd.to_numeric(coalesce_cols(df, [
        "relaxed_adsorption_energy_eV",
        "adsorption_target_eV",
        "pred_relaxed_adsorption_energy_eV",
        "adsorption_energy_eV",
    ], default=np.nan), errors="coerce")

    df["adsorption_quality_norm"] = inverse_minmax_scale(df["used_adsorption_energy_eV"])

    df["used_activation_delta_A"] = pd.to_numeric(coalesce_cols(df, [
        "max_delta_cf_bond_length_A",
        "pred_max_delta_cf_bond_length_A",
    ], default=np.nan), errors="coerce")
    df["activation_delta_norm"] = minmax_scale(df["used_activation_delta_A"])

    if "best_bond_meaningful_activation_flag" in df.columns:
        actual_flag = df["best_bond_meaningful_activation_flag"].apply(safe_bool)
    else:
        actual_flag = pd.Series([np.nan] * len(df), index=df.index)

    pred_prob = pd.to_numeric(coalesce_cols(df, [
        "pred_meaningful_activation_probability",
    ], default=np.nan), errors="coerce")

    df["used_activation_probability"] = pred_prob.copy()
    df.loc[actual_flag == True, "used_activation_probability"] = 1.0
    df.loc[actual_flag == False, "used_activation_probability"] = 0.0
    df["used_activation_probability"] = df["used_activation_probability"].fillna(0.5)

    # ----------------------------
    # THERMODYNAMIC STABILITY COMPONENT
    # ----------------------------
    direct_stability = pd.to_numeric(coalesce_cols(df, [
        "stability_score_norm",
        "base_material_score_norm",
    ], default=np.nan), errors="coerce")

    hull_like = pd.to_numeric(coalesce_cols(df, [
        "energy_above_hull",
        "e_above_hull",
        "energy_above_hull_eV",
        "host_stability_raw_mean",
    ], default=np.nan), errors="coerce")
    hull_quality = inverse_minmax_scale(hull_like)

    form_like = pd.to_numeric(coalesce_cols(df, [
        "formation_energy_per_atom",
    ], default=np.nan), errors="coerce")
    formation_quality = inverse_minmax_scale(form_like)

    steric_quality = minmax_scale(pd.to_numeric(coalesce_cols(df, [
        "min_interatomic_distance_A"
    ], default=np.nan), errors="coerce"))

    df["stability_quality_norm"] = direct_stability.copy()
    df["stability_quality_norm"] = df["stability_quality_norm"].where(pd.notna(df["stability_quality_norm"]), hull_quality)
    df["stability_quality_norm"] = df["stability_quality_norm"].where(pd.notna(df["stability_quality_norm"]), formation_quality)
    df["stability_quality_norm"] = df["stability_quality_norm"].where(pd.notna(df["stability_quality_norm"]), steric_quality)
    df["stability_quality_norm"] = df["stability_quality_norm"].fillna(0.5)

    # ----------------------------
    # PRACTICALITY COMPONENT
    # ----------------------------
    df["dopant_ease_score"] = df["dopant"].map(DOPANT_EASE).fillna(0.70)
    df["substitution_ease_score"] = inverse_minmax_scale(df["substitution_count"]).fillna(0.5)

    df["distance_penalty_ease_score"] = inverse_minmax_scale(pd.to_numeric(
        coalesce_cols(df, ["combo_distance_penalty"], default=np.nan), errors="coerce"
    )).fillna(0.5)

    df["site_priority_ease_score"] = minmax_scale(pd.to_numeric(
        coalesce_cols(df, ["avg_site_priority_score"], default=np.nan), errors="coerce"
    )).fillna(0.5)

    df["practicality_score"] = (
        0.45 * df["dopant_ease_score"] +
        0.25 * df["substitution_ease_score"] +
        0.15 * df["distance_penalty_ease_score"] +
        0.15 * df["site_priority_ease_score"]
    )

    # ----------------------------
    # NET + BLADE COMPONENTS
    # ----------------------------
    df["net_score"] = (
        W_CAPTURE_IN_NET * df["capture_strength_norm"].fillna(0.5) +
        W_SELECTIVITY_IN_NET * df["selectivity_norm"].fillna(0.5) +
        W_ADSORPTION_IN_NET * df["adsorption_quality_norm"].fillna(0.5)
    )

    df["blade_score"] = (
        W_ACTIVATION_DELTA_IN_BLADE * df["activation_delta_norm"].fillna(0.5) +
        W_ACTIVATION_PROB_IN_BLADE * df["used_activation_probability"].fillna(0.5)
    )

    # ----------------------------
    # EVIDENCE / VALIDATION COLUMNS
    # ----------------------------
    actual_adsorption = pd.to_numeric(coalesce_cols(df, [
        "relaxed_adsorption_energy_eV",
        "adsorption_target_eV",
    ], default=np.nan), errors="coerce").notna()

    actual_activation = pd.to_numeric(coalesce_cols(df, [
        "max_delta_cf_bond_length_A",
    ], default=np.nan), errors="coerce").notna()

    if "best_bond_meaningful_activation_flag" in df.columns:
        bool_supported = df["best_bond_meaningful_activation_flag"].apply(lambda x: pd.notna(safe_bool(x)))
        actual_activation = actual_activation | bool_supported

    df["adsorption_supported"] = actual_adsorption
    df["activation_supported"] = actual_activation
    df["fully_validated"] = df["adsorption_supported"] & df["activation_supported"]

    df["evidence_level"] = np.select(
        [
            df["fully_validated"],
            df["adsorption_supported"] & ~df["activation_supported"],
            ~df["adsorption_supported"] & df["activation_supported"],
        ],
        [
            "fully_validated",
            "adsorption_supported_only",
            "activation_supported_only",
        ],
        default="surrogate_only"
    )

    # Optional uncertainty penalty from Step 21 if present
    ads_unc = get_numeric_series(df, "pred_relaxed_adsorption_energy_std")
    act_unc = get_numeric_series(df, "pred_max_delta_cf_bond_length_std")
    unc_proxy = pd.concat([ads_unc.rename("ads_unc"), act_unc.rename("act_unc")], axis=1).mean(axis=1, skipna=True)
    unc_penalty = minmax_scale(unc_proxy).fillna(0.0)

    df["evidence_penalty"] = np.select(
        [
            df["fully_validated"],
            df["adsorption_supported"] & ~df["activation_supported"],
            ~df["adsorption_supported"] & df["activation_supported"],
        ],
        [
            FULLY_VALIDATED_PENALTY,
            ADSORPTION_ONLY_SUPPORT_PENALTY,
            ACTIVATION_ONLY_SUPPORT_PENALTY,
        ],
        default=SURROGATE_ONLY_PENALTY
    )

    # ----------------------------
    # FINAL SCORES
    # ----------------------------
    df["composite_net_blade_score_raw"] = (
        W_NET * df["net_score"].fillna(0.5) +
        W_BLADE * df["blade_score"].fillna(0.5) +
        W_STABILITY * df["stability_quality_norm"].fillna(0.5) +
        W_PRACTICALITY * df["practicality_score"].fillna(0.5)
    )
    df["composite_net_blade_score"] = (
        df["composite_net_blade_score_raw"]
        - 0.05 * unc_penalty
        - df["evidence_penalty"]
    ).clip(lower=0.0, upper=1.0)

    df["adsorption_net_score_raw"] = (
        W_NETONLY_NET * df["net_score"].fillna(0.5) +
        W_NETONLY_STABILITY * df["stability_quality_norm"].fillna(0.5) +
        W_NETONLY_PRACTICALITY * df["practicality_score"].fillna(0.5)
    )
    df["adsorption_net_score"] = (
        df["adsorption_net_score_raw"]
        - 0.05 * minmax_scale(ads_unc).fillna(0.0)
        - 0.75 * df["evidence_penalty"]
    ).clip(lower=0.0, upper=1.0)

    df["net_blade_balance_gap"] = (df["net_score"] - df["blade_score"]).abs()
    df["bifunctional_balance_score"] = 1.0 - minmax_scale(df["net_blade_balance_gap"]).fillna(0.5)

    # Separate ranks
    df = df.sort_values(
        ["composite_net_blade_score", "blade_score", "net_score", "stability_quality_norm"],
        ascending=[False, False, False, False]
    ).reset_index(drop=True)
    df["step23_bifunctional_rank"] = np.arange(1, len(df) + 1)

    df = df.sort_values(
        ["adsorption_net_score", "net_score", "stability_quality_norm", "practicality_score"],
        ascending=[False, False, False, False]
    ).reset_index(drop=True)
    df["step23_adsorption_net_rank"] = np.arange(1, len(df) + 1)

    # Re-sort main table by bifunctional ranking
    df = df.sort_values(
        ["composite_net_blade_score", "blade_score", "net_score", "stability_quality_norm"],
        ascending=[False, False, False, False]
    ).reset_index(drop=True)

    df["recommended_tier"] = np.select(
        [
            df["composite_net_blade_score"] >= 0.80,
            df["composite_net_blade_score"] >= 0.65,
            df["composite_net_blade_score"] >= 0.50,
        ],
        [
            "Tier_1_priority",
            "Tier_2_followup",
            "Tier_3_exploratory",
        ],
        default="Tier_4_low_priority"
    )

    breakdown_cols = [
        "candidate_label",
        "host_formula",
        "host_material_id",
        "facet",
        "dopant",
        "pfas_label",
        "pose_label",
        "substitution_count",
        "capture_strength_raw",
        "capture_strength_norm",
        "selectivity_raw",
        "selectivity_norm",
        "used_adsorption_energy_eV",
        "adsorption_quality_norm",
        "used_activation_delta_A",
        "activation_delta_norm",
        "used_activation_probability",
        "net_score",
        "blade_score",
        "stability_quality_norm",
        "practicality_score",
        "adsorption_supported",
        "activation_supported",
        "fully_validated",
        "evidence_level",
        "evidence_penalty",
        "adsorption_net_score",
        "composite_net_blade_score",
        "step23_adsorption_net_rank",
        "step23_bifunctional_rank",
        "recommended_tier",
    ]
    breakdown_cols = [c for c in breakdown_cols if c in df.columns]
    breakdown_df = df[breakdown_cols].copy()

    top_bifunctional_df = df.sort_values(
        ["composite_net_blade_score", "blade_score", "net_score"],
        ascending=[False, False, False]
    ).head(50).copy()

    top_net_df = df.sort_values(
        ["adsorption_net_score", "net_score", "stability_quality_norm"],
        ascending=[False, False, False]
    ).head(50).copy()

    summary_df = (
        df.groupby(
            ["host_formula", "host_material_id", "dopant", "substitution_count"],
            as_index=False,
            dropna=False
        )
        .agg(
            n_candidates=("candidate_label", "size"),
            n_adsorption_supported=("adsorption_supported", "sum"),
            n_activation_supported=("activation_supported", "sum"),
            n_fully_validated=("fully_validated", "sum"),
            best_bifunctional_score=("composite_net_blade_score", "max"),
            best_adsorption_net_score=("adsorption_net_score", "max"),
            mean_bifunctional_score=("composite_net_blade_score", "mean"),
            best_net_score=("net_score", "max"),
            best_blade_score=("blade_score", "max"),
            mean_stability=("stability_quality_norm", "mean"),
            mean_practicality=("practicality_score", "mean"),
        )
        .sort_values(
            ["best_bifunctional_score", "best_adsorption_net_score", "best_blade_score"],
            ascending=[False, False, False]
        )
        .reset_index(drop=True)
    )

    df.to_csv(RANKING_PATH, index=False)
    top_bifunctional_df.to_csv(TOP_BIFUNCTIONAL_PATH, index=False)
    top_net_df.to_csv(TOP_NET_PATH, index=False)
    top_bifunctional_df.to_csv(TOP_PATH, index=False)
    summary_df.to_csv(SUMMARY_PATH, index=False)
    breakdown_df.to_csv(BREAKDOWN_PATH, index=False)

    weights_used = {
        "base_source": str(base_path) if base_path is not None else None,
        "step18_source": str(step18_path) if step18_path is not None else None,
        "step21_candidates_checked_in_order": [str(p) for p in STEP21_CANDIDATES],
        "step18_candidates_checked_in_order": [str(p) for p in STEP18_CANDIDATES],
        "activation_merge_report_path": str(ACTIVATION_MERGE_REPORT_PATH),
        "final_bifunctional_weights": {
            "net": W_NET,
            "blade": W_BLADE,
            "stability": W_STABILITY,
            "practicality": W_PRACTICALITY,
        },
        "adsorption_net_weights": {
            "net": W_NETONLY_NET,
            "stability": W_NETONLY_STABILITY,
            "practicality": W_NETONLY_PRACTICALITY,
        },
        "net_component_weights": {
            "capture_strength": W_CAPTURE_IN_NET,
            "selectivity": W_SELECTIVITY_IN_NET,
            "adsorption_quality": W_ADSORPTION_IN_NET,
        },
        "blade_component_weights": {
            "activation_delta": W_ACTIVATION_DELTA_IN_BLADE,
            "activation_probability": W_ACTIVATION_PROB_IN_BLADE,
        },
        "evidence_penalties": {
            "fully_validated": FULLY_VALIDATED_PENALTY,
            "adsorption_supported_only": ADSORPTION_ONLY_SUPPORT_PENALTY,
            "activation_supported_only": ACTIVATION_ONLY_SUPPORT_PENALTY,
            "surrogate_only": SURROGATE_ONLY_PENALTY,
        },
        "notes": [
            "Real newer Step 21 graph outputs are preferred first.",
            "Step 18 activation is merged using fallback keys: candidate_label, placement_id, system_id bridge, and parsed host/dopant/facet/pfas/pose keys.",
            "Actual labels are preferred over surrogate predictions wherever available.",
            "Surrogate-only candidates receive a stronger final penalty.",
            "Two rankings are produced: adsorption/net and bifunctional net+blade."
        ],
    }
    with open(WEIGHTS_PATH, "w", encoding="utf-8") as f:
        json.dump(weights_used, f, indent=2)

    write_status(
        "Step 23 completed successfully. "
        f"Base source: {base_source} | Rows ranked: {len(df)} | "
        f"Adsorption-supported: {int(df['adsorption_supported'].sum())} | "
        f"Activation-supported: {int(df['activation_supported'].sum())} | "
        f"Fully validated: {int(df['fully_validated'].sum())}"
    )

    print("\nSaved:")
    print(" -", RANKING_PATH)
    print(" -", TOP_BIFUNCTIONAL_PATH)
    print(" -", TOP_NET_PATH)
    print(" -", TOP_PATH)
    print(" -", SUMMARY_PATH)
    print(" -", BREAKDOWN_PATH)
    print(" -", ACTIVATION_MERGE_REPORT_PATH)
    print(" -", STATUS_PATH)
    print(" -", WEIGHTS_PATH)

    print("\nTop bifunctional Net + Blade candidates:")
    show_cols = [
        "step23_bifunctional_rank",
        "candidate_label",
        "host_formula",
        "host_material_id",
        "facet",
        "dopant",
        "pfas_label",
        "pose_label",
        "net_score",
        "blade_score",
        "stability_quality_norm",
        "practicality_score",
        "composite_net_blade_score",
        "adsorption_supported",
        "activation_supported",
        "fully_validated",
        "evidence_level",
        "recommended_tier",
    ]
    show_cols = [c for c in show_cols if c in df.columns]
    display(top_bifunctional_df[show_cols].head(30))

    print("\nTop adsorption / Net candidates:")
    net_show_cols = [
        "step23_adsorption_net_rank",
        "candidate_label",
        "host_formula",
        "host_material_id",
        "facet",
        "dopant",
        "pfas_label",
        "pose_label",
        "net_score",
        "stability_quality_norm",
        "practicality_score",
        "adsorption_net_score",
        "adsorption_supported",
        "activation_supported",
        "fully_validated",
        "evidence_level",
    ]
    net_show_cols = [c for c in net_show_cols if c in df.columns]
    display(top_net_df[net_show_cols].head(30))

    print("\nActivation merge report:")
    display(activation_report_df)

    print("\nComponent breakdown for the top candidates:")
    display(breakdown_df.head(20))

    print("\nSummary by host / dopant / substitution count:")
    display(summary_df.head(30))

    try:
        plot_df = top_bifunctional_df.head(20).copy().sort_values("composite_net_blade_score", ascending=True)
        plt.figure(figsize=(10, 6))
        plt.barh(plot_df["candidate_label"].astype(str), plot_df["composite_net_blade_score"])
        plt.xlabel("Composite Net + Blade score")
        plt.ylabel("Candidate")
        plt.title("Top bifunctional candidates")
        plt.tight_layout()
        plt.savefig(PLOTS_DIR / "step23_top_bifunctional_candidates.png", dpi=200, bbox_inches="tight")
        plt.show()

        plot_df2 = top_net_df.head(20).copy().sort_values("adsorption_net_score", ascending=True)
        plt.figure(figsize=(10, 6))
        plt.barh(plot_df2["candidate_label"].astype(str), plot_df2["adsorption_net_score"])
        plt.xlabel("Adsorption / Net score")
        plt.ylabel("Candidate")
        plt.title("Top adsorption / Net candidates")
        plt.tight_layout()
        plt.savefig(PLOTS_DIR / "step23_top_adsorption_net_candidates.png", dpi=200, bbox_inches="tight")
        plt.show()

        plt.figure(figsize=(8, 6))
        plt.scatter(df["net_score"], df["blade_score"])
        plt.xlabel("Net score")
        plt.ylabel("Blade score")
        plt.title("Net vs Blade tradeoff map")
        plt.tight_layout()
        plt.savefig(PLOTS_DIR / "step23_net_vs_blade.png", dpi=200, bbox_inches="tight")
        plt.show()
    except Exception as e:
        print(f"[INFO] Plotting skipped: {e}")


!mkdir -p "/content/drive/MyDrive/Stockholm Results from Code"
!rm -rf "/content/drive/MyDrive/Stockholm Results from Code"/*
!cp -r /content/results/* "/content/drive/MyDrive/Stockholm Results from Code/"


# ============================================
# 24) FINAL PHYSICS VALIDATION NOTEBOOK
# ADSORBATE-SYSTEM VALIDATION BRIDGE VERSION
# ============================================
# What changed relative to the old Step 24:
# - prioritizes real slab+PFAS adsorbate systems, not bulk-only systems
# - feeds in top candidates from Step 23
# - resolves actual initial + relaxed adsorbate-system paths from Step 16 / Step 14
# - saves before/after bond lengths
# - saves adsorption geometry screenshots / summaries
# - saves charge-transfer / DOS outputs when available
# - stops gracefully if no real adsorbate systems can be resolved
#
# Main outputs:
# - results/step24_final_physics_validation/step24_validation_summary.csv
# - results/step24_final_physics_validation/step24_validation_failures.csv
# - results/step24_final_physics_validation/top_systems_selected.csv
# - results/step24_final_physics_validation/step24_candidate_merge_report.csv
# - results/step24_final_physics_validation/geometry_summaries/*.json
# - results/step24_final_physics_validation/plots/*.png
# - results/step24_final_physics_validation/relaxed_structures/*.cif
# - results/step24_final_physics_validation/relaxed_structures/*.xyz
# - results/step24_final_physics_validation/step24_validation_status.txt

import sys
import subprocess
import warnings
warnings.filterwarnings("ignore")

def _pip_install(packages):
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", *packages], check=False)

_pip_install(["pandas", "numpy", "matplotlib", "ase", "torch"])
_pip_install(["chgnet", "matgl"])
_pip_install(["gpaw"])  # optional, okay if unavailable

import re
import ast
import json
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt

from ase.io import read, write
from ase.optimize import FIRE
from ase.constraints import FixAtoms

try:
    from ase.visualize.plot import plot_atoms
    ASE_PLOT_OK = True
except Exception:
    ASE_PLOT_OK = False

try:
    from IPython.display import display
except Exception:
    def display(x):
        print(x)

# ----------------------------
# SETTINGS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

STEP24_DIR = RESULTS_DIR / "step24_final_physics_validation"
PLOTS_DIR = STEP24_DIR / "plots"
RELAX_DIR = STEP24_DIR / "relaxed_structures"
LOG_DIR = STEP24_DIR / "optimizer_logs"
TRAJ_DIR = STEP24_DIR / "optimizer_trajs"
GEOM_SUMMARY_DIR = STEP24_DIR / "geometry_summaries"

for d in [STEP24_DIR, PLOTS_DIR, RELAX_DIR, LOG_DIR, TRAJ_DIR, GEOM_SUMMARY_DIR]:
    d.mkdir(parents=True, exist_ok=True)

STEP23_CANDIDATES = [
    RESULTS_DIR / "step23_composite_net_blade" / "step23_composite_ranking_table.csv",
]

STEP18_CANDIDATES = [
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_summary.csv",
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_candidate_summary.csv",
]

STEP16_COMBINED_METADATA_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_relaxations" / "relaxed_surface_pfas_metadata.csv",
    RESULTS_DIR / "step16_geometry_relaxation" / "geometry_relaxation_summary.csv",
]

PLACEMENT_METADATA_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv",
    RESULTS_DIR / "step14_adsorbate_placements" / "adsorbate_placement_metadata.csv",
    RESULTS_DIR / "adsorbate_placements" / "adsorbate_placement_metadata.csv",
    RESULTS_DIR / "adsorbate_placements" / "pfas_surface_placement_metadata.csv",
]

STEP16_RELAXED_DIR_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_relaxations" / "cif",
    RESULTS_DIR / "surface_pfas_relaxations" / "xyz",
    RESULTS_DIR / "step16_geometry_relaxation" / "relaxed_structures",
]

TOP_N = 3

# tighter but still feasible
FMAX_TARGET = 0.08
MAX_STEPS = 220
BOTTOM_SLAB_FREEZE_FRACTION = 0.30

# adsorption / C-F checks
ADSORBATE_WEAKLY_BOUND_A = 3.2
ADSORBATE_DESORBED_A = 4.5
CF_MIN_BOND_A = 1.15
CF_MAX_BOND_A = 1.70
COORDINATION_CUTOFF_A = 3.2

# DOS
USE_GPAW_DOS_IF_AVAILABLE = True
GPAW_MAX_ATOMS_FOR_DOS = 120
GPAW_KPTS = (1, 1, 1)
GPAW_PW_CUTOFF = 300
DOS_WIDTH = 0.20

# ----------------------------
# OUTPUT PATHS
# ----------------------------
SUMMARY_PATH = STEP24_DIR / "step24_validation_summary.csv"
FAILURES_PATH = STEP24_DIR / "step24_validation_failures.csv"
STATUS_PATH = STEP24_DIR / "step24_validation_status.txt"
TOP_SELECTED_PATH = STEP24_DIR / "top_systems_selected.csv"
MERGE_REPORT_PATH = STEP24_DIR / "step24_candidate_merge_report.csv"

# ----------------------------
# HELPERS
# ----------------------------
def first_existing(paths):
    for p in paths:
        p = Path(p)
        if p.exists() and p.stat().st_size > 0:
            return p
    return None

def safe_read_csv(path):
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except Exception:
        return pd.DataFrame()

def safe_str(x, default=""):
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    return str(x)

def safe_float(x, default=np.nan):
    try:
        return float(x)
    except Exception:
        return default

def safe_bool(x):
    if isinstance(x, bool):
        return x
    s = str(x).strip().lower()
    if s in {"true", "1", "yes", "y"}:
        return True
    if s in {"false", "0", "no", "n"}:
        return False
    return np.nan

def sanitize_name(x):
    x = safe_str(x, default="unknown")
    x = re.sub(r"[^A-Za-z0-9_.-]+", "_", x)
    return x.strip("_") or "unknown"

def first_existing_col(df, cols):
    for c in cols:
        if c in df.columns:
            return c
    return None

def coalesce_str_cols(df, cols, default=""):
    if len(df) == 0:
        return pd.Series(dtype=object)
    out = pd.Series([default] * len(df), index=df.index, dtype=object)
    for c in cols:
        if c in df.columns:
            s = df[c].fillna(default).astype(str)
            mask = out.astype(str).str.strip().eq("")
            out = out.where(~mask, s)
    return out

def coalesce_cols(df, cols, default=np.nan):
    if len(df) == 0:
        return pd.Series(dtype=float)
    out = pd.Series([default] * len(df), index=df.index)
    for c in cols:
        if c in df.columns:
            out = out.where(pd.notna(out), df[c])
    return out

def parse_index_field(value):
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except Exception:
        pass

    if isinstance(value, (list, tuple, np.ndarray)):
        out = []
        for v in value:
            try:
                out.append(int(v))
            except Exception:
                pass
        out = sorted(set(out))
        return out if out else None

    s = str(value).strip()
    if not s:
        return None

    try:
        parsed = ast.literal_eval(s)
        if isinstance(parsed, (list, tuple, np.ndarray)):
            out = []
            for v in parsed:
                try:
                    out.append(int(v))
                except Exception:
                    pass
            out = sorted(set(out))
            return out if out else None
    except Exception:
        pass

    out = []
    for tok in re.split(r"[\s,;|]+", s):
        tok = tok.strip()
        if not tok:
            continue
        if re.fullmatch(r"\d+\s*:\s*\d+", tok):
            a, b = [int(v.strip()) for v in tok.split(":")]
            out.extend(list(range(a, b)))
        else:
            try:
                out.append(int(tok))
            except Exception:
                pass
    out = sorted(set(out))
    return out if out else None

def read_structure_any(path):
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix == ".traj":
        return read(str(path), index=-1)
    if suffix == ".vasp" or path.name.startswith("POSCAR"):
        return read(str(path), format="vasp")
    return read(str(path))

def resolve_existing_path(value):
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except Exception:
        pass
    s = str(value).strip()
    if not s:
        return None
    p = Path(s)
    if p.exists():
        return p.resolve()
    p2 = (BASE_DIR / s).resolve()
    if p2.exists():
        return p2
    return None

def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if len(s) == 0:
        return pd.Series(dtype=float)
    if s.notna().sum() == 0:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smin == smax:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    return (s - smin) / (smax - smin)

def get_distance(atoms, i, j):
    try:
        return float(atoms.get_distance(int(i), int(j), mic=True))
    except Exception:
        return float(np.linalg.norm(atoms.positions[int(i)] - atoms.positions[int(j)]))

def min_group_distance(atoms, idx_a, idx_b):
    if idx_a is None or idx_b is None or len(idx_a) == 0 or len(idx_b) == 0:
        return np.nan
    try:
        dmat = atoms.get_all_distances(mic=True)
        return float(np.min(dmat[np.ix_(idx_a, idx_b)]))
    except Exception:
        dmin = np.inf
        for i in idx_a:
            for j in idx_b:
                d = get_distance(atoms, i, j)
                dmin = min(dmin, d)
        return float(dmin)

def group_center_of_mass(atoms, indices):
    if indices is None or len(indices) == 0:
        return np.array([np.nan, np.nan, np.nan])
    return atoms[indices].get_center_of_mass()

def infer_slab_indices(atoms, adsorbate_indices):
    if adsorbate_indices is None:
        return None
    ads_set = set(adsorbate_indices)
    slab = [i for i in range(len(atoms)) if i not in ads_set]
    return slab if slab else None

def infer_fixed_bottom_indices(atoms, slab_indices, adsorbate_indices=None, freeze_fraction=0.30):
    if slab_indices is None or len(slab_indices) == 0:
        return []
    pos = atoms.get_positions()
    slab_z = pos[slab_indices, 2]
    z_cut = np.quantile(slab_z, freeze_fraction)
    fixed = [i for i in slab_indices if pos[i, 2] <= z_cut]
    if adsorbate_indices is not None:
        ads_set = set(adsorbate_indices)
        fixed = [i for i in fixed if i not in ads_set]
    return sorted(set(fixed))

def min_interatomic_distance(atoms):
    try:
        dmat = np.array(atoms.get_all_distances(mic=True), dtype=float)
        np.fill_diagonal(dmat, np.inf)
        return float(np.min(dmat))
    except Exception:
        return np.nan

def average_coordination(atoms, cutoff=COORDINATION_CUTOFF_A):
    try:
        dmat = np.array(atoms.get_all_distances(mic=True), dtype=float)
        cns = []
        for i in range(len(atoms)):
            mask = (dmat[i] < cutoff) & (dmat[i] > 1e-8)
            cns.append(np.sum(mask))
        return float(np.mean(cns))
    except Exception:
        return np.nan

def try_get_charges(atoms):
    try:
        if hasattr(atoms, "arrays") and "charges" in atoms.arrays:
            arr = np.array(atoms.arrays["charges"], dtype=float)
            if len(arr) == len(atoms):
                return arr
    except Exception:
        pass
    for getter_name in ["get_charges", "get_initial_charges"]:
        try:
            getter = getattr(atoms, getter_name, None)
            if getter is not None:
                arr = np.array(getter(), dtype=float)
                if len(arr) == len(atoms):
                    return arr
        except Exception:
            pass
    return None

def plot_geometry_triptych(initial_atoms, relaxed_atoms, validated_atoms, title, outpath):
    if not ASE_PLOT_OK:
        return False
    try:
        fig, axes = plt.subplots(3, 3, figsize=(12, 11))
        panels = [
            ("Initial", initial_atoms),
            ("Step16 relaxed", relaxed_atoms),
            ("Step24 validated", validated_atoms),
        ]
        rots = ["0x,0y,0z", "90x,0y,0z", "0x,90y,0z"]
        for row_idx, (label, atoms) in enumerate(panels):
            for col_idx, rot in enumerate(rots):
                ax = axes[row_idx, col_idx]
                plot_atoms(atoms, ax, rotation=rot, radii=0.35, show_unit_cell=1)
                if col_idx == 0:
                    ax.set_title(label)
                ax.set_axis_off()
        fig.suptitle(title)
        plt.tight_layout()
        plt.savefig(outpath, dpi=220, bbox_inches="tight")
        plt.show()
        return True
    except Exception:
        return False

def standardize_metadata_columns(df):
    if df.empty:
        return df.copy()

    out = df.copy()

    if "placement_id" not in out.columns:
        pid_col = first_existing_col(out, ["config_id", "configuration_id", "adsorption_id", "placement_label"])
        if pid_col is not None:
            out = out.rename(columns={pid_col: "placement_id"})

    if "pose_label" not in out.columns:
        pose_col = first_existing_col(out, ["site", "placement_mode", "best_pose_label"])
        if pose_col is not None:
            out = out.rename(columns={pose_col: "pose_label"})

    if "pfas_label" not in out.columns:
        pfas_col = first_existing_col(out, ["adsorbate_label", "pfas_name", "label"])
        if pfas_col is not None:
            out = out.rename(columns={pfas_col: "pfas_label"})

    if "host_material_id" not in out.columns:
        mat_col = first_existing_col(out, ["parent_material_id", "material_id"])
        if mat_col is not None:
            out["host_material_id"] = out[mat_col].astype(str)

    if "host_formula" not in out.columns:
        form_col = first_existing_col(out, ["parent_formula", "formula"])
        if form_col is not None:
            out["host_formula"] = out[form_col].astype(str)

    if "candidate_label" not in out.columns:
        if "placement_id" in out.columns:
            out["candidate_label"] = out["placement_id"].astype(str)
        elif "system_id" in out.columns:
            out["candidate_label"] = out["system_id"].astype(str)
        else:
            out["candidate_label"] = [f"candidate_{i}" for i in range(len(out))]

    if "pfas_id" not in out.columns:
        lbl = coalesce_str_cols(out, ["pfas_label"], default="")
        cid = coalesce_str_cols(out, ["pfas_cid", "cid"], default="NA")
        out["pfas_id"] = (lbl + "_cid" + cid).map(sanitize_name)

    out["facet"] = coalesce_str_cols(out, ["facet", "miller_index"], default="bulk")
    out["dopant"] = coalesce_str_cols(out, ["dopant"], default="")
    out["pose_label"] = coalesce_str_cols(out, ["pose_label"], default="")
    out["pfas_label"] = coalesce_str_cols(out, ["pfas_label"], default="")
    out["host_material_id"] = coalesce_str_cols(out, ["host_material_id"], default="")
    out["host_formula"] = coalesce_str_cols(out, ["host_formula"], default="")
    out["placement_id"] = coalesce_str_cols(out, ["placement_id"], default="")
    out["slab_id"] = coalesce_str_cols(out, ["slab_id"], default="")
    out["candidate_label"] = coalesce_str_cols(out, ["candidate_label"], default="")
    return out

def load_placement_metadata():
    meta_path = first_existing(PLACEMENT_METADATA_CANDIDATES)
    if meta_path is None:
        return pd.DataFrame(), None

    df = safe_read_csv(meta_path)
    if df.empty:
        return pd.DataFrame(), meta_path

    df = standardize_metadata_columns(df)

    path_cols = [
        "placed_structure_path",
        "combined_structure_path",
        "initial_structure_path",
        "structure_path",
        "cif_path",
        "xyz_path",
        "adsorbate_structure_path",
    ]

    resolved = []
    for _, row in df.iterrows():
        found = None
        rowd = row.to_dict()
        for c in path_cols:
            if c in rowd:
                found = resolve_existing_path(rowd[c])
                if found is not None:
                    break
        resolved.append(str(found) if found is not None else np.nan)

    df["resolved_initial_path"] = resolved
    return df, meta_path

def load_step16_combined_metadata():
    meta_path = first_existing(STEP16_COMBINED_METADATA_CANDIDATES)
    if meta_path is None:
        return pd.DataFrame(), None

    df = safe_read_csv(meta_path)
    if df.empty:
        return pd.DataFrame(), meta_path

    df = standardize_metadata_columns(df)
    lower_name = meta_path.name.lower()
    if "geometry_relaxation_summary" in lower_name:
        if "task_type" in df.columns:
            mask = df["task_type"].astype(str).str.lower().eq("combined")
            if mask.any():
                df = df[mask].copy()
        if "structure_kind" in df.columns:
            mask = df["structure_kind"].astype(str).str.contains("adsorb|combined|surface_pfas", case=False, na=False)
            if mask.any():
                df = df[mask].copy()

    return df, meta_path

def build_lookup_on_resolved_path(df):
    lookup = {}
    if df.empty or "resolved_initial_path" not in df.columns:
        return lookup
    for _, r in df.dropna(subset=["resolved_initial_path"]).iterrows():
        lookup[str(Path(r["resolved_initial_path"]).resolve())] = r.to_dict()
    return lookup

def infer_relaxed_path_from_row(rowd):
    for c in ["relaxed_cif_path", "relaxed_xyz_path", "output_file_path"]:
        if c in rowd:
            p = resolve_existing_path(rowd[c])
            if p is not None:
                return p

    system_id = sanitize_name(rowd.get("system_id", ""))
    if system_id:
        for folder in STEP16_RELAXED_DIR_CANDIDATES:
            folder = Path(folder)
            if not folder.exists():
                continue
            for ext in [".cif", ".xyz"]:
                p = folder / f"{system_id}_relaxed{ext}"
                if p.exists():
                    return p.resolve()
    return None

def infer_initial_path_from_row(rowd, placement_lookup=None):
    for c in ["input_structure_path", "structure_path", "placed_structure_path", "combined_structure_path", "initial_structure_path"]:
        if c in rowd:
            p = resolve_existing_path(rowd[c])
            if p is not None:
                return p

    if placement_lookup is not None:
        sys_id = sanitize_name(rowd.get("system_id", ""))
        placement_id = sanitize_name(rowd.get("placement_id", ""))
        candidate_label = sanitize_name(rowd.get("candidate_label", ""))
        for init_path, meta in placement_lookup.items():
            possible_keys = [
                sanitize_name(meta.get("placement_id", "")),
                sanitize_name(meta.get("system_id", "")),
                sanitize_name(meta.get("candidate_label", "")),
                sanitize_name(Path(init_path).stem),
            ]
            if sys_id and sys_id in possible_keys:
                p = Path(init_path)
                if p.exists():
                    return p.resolve()
            if placement_id and placement_id in possible_keys:
                p = Path(init_path)
                if p.exists():
                    return p.resolve()
            if candidate_label and candidate_label in possible_keys:
                p = Path(init_path)
                if p.exists():
                    return p.resolve()
    return None

def merge_step16_with_placement(step16_df, placement_lookup):
    if step16_df.empty:
        return step16_df.copy()

    rows = []
    for _, row in step16_df.iterrows():
        rowd = row.to_dict()
        init_path = infer_initial_path_from_row(rowd, placement_lookup=placement_lookup)
        relaxed_path = infer_relaxed_path_from_row(rowd)

        merged = dict(rowd)
        if init_path is not None:
            merged["resolved_initial_path"] = str(init_path)
            key = str(Path(init_path).resolve())
            if key in placement_lookup:
                meta = placement_lookup[key]
                for k, v in meta.items():
                    if k not in merged or pd.isna(merged[k]) or str(merged[k]).strip() == "":
                        merged[k] = v

        if relaxed_path is not None:
            merged["resolved_relaxed_path"] = str(relaxed_path)

        if not merged.get("candidate_label"):
            merged["candidate_label"] = merged.get("placement_id", merged.get("system_id", ""))

        rows.append(merged)

    out = pd.DataFrame(rows)
    out = standardize_metadata_columns(out)
    return out

def choose_merge_keys(left, right):
    candidates = [
        ["candidate_label"],
        ["placement_id"],
        ["slab_id", "pfas_id", "pose_label"],
        ["slab_id", "pfas_label", "pose_label"],
        ["host_material_id", "dopant", "facet", "pfas_label", "pose_label"],
        ["host_formula", "dopant", "facet", "pfas_label", "pose_label"],
    ]
    for keys in candidates:
        if all(k in left.columns and k in right.columns for k in keys):
            return keys
    return None

def merge_step23_to_adsorbate_universe(step23_df, universe_df):
    merge_records = []
    if step23_df.empty or universe_df.empty:
        return pd.DataFrame(), pd.DataFrame()

    left = standardize_metadata_columns(step23_df)
    right = standardize_metadata_columns(universe_df)

    left = left.copy()
    right = right.copy()

    left["__row_id"] = np.arange(len(left))
    left["matched"] = False

    merged_rows = []

    stages = [
        ("candidate_label_exact", ["candidate_label"]),
        ("placement_id_exact", ["placement_id"]),
        ("slab_pfasid_pose", ["slab_id", "pfas_id", "pose_label"]),
        ("slab_pfaslabel_pose", ["slab_id", "pfas_label", "pose_label"]),
        ("host_dopant_facet_pfas_pose", ["host_material_id", "dopant", "facet", "pfas_label", "pose_label"]),
        ("formula_dopant_facet_pfas_pose", ["host_formula", "dopant", "facet", "pfas_label", "pose_label"]),
    ]

    matched_ids = set()

    for stage_name, keys in stages:
        lsub = left[~left["__row_id"].isin(matched_ids)].copy()
        if lsub.empty:
            merge_records.append({
                "stage": stage_name,
                "keys": "|".join(keys),
                "rows_gained": 0,
                "status": "left_empty",
            })
            continue
        if not all(k in right.columns for k in keys):
            merge_records.append({
                "stage": stage_name,
                "keys": "|".join(keys),
                "rows_gained": 0,
                "status": "missing_right_keys",
            })
            continue

        use_left = lsub.drop_duplicates(subset=keys).copy()
        use_right = right.drop_duplicates(subset=keys).copy()

        merged = use_left.merge(use_right, on=keys, how="inner", suffixes=("_step23", ""))
        if merged.empty:
            merge_records.append({
                "stage": stage_name,
                "keys": "|".join(keys),
                "rows_gained": 0,
                "status": "ok",
            })
            continue

        gained = 0
        for _, row in merged.iterrows():
            rid = int(row["__row_id"])
            if rid in matched_ids:
                continue
            matched_ids.add(rid)
            gained += 1

            rowd = row.to_dict()
            combined = {}
            # preserve original step23 fields
            for c in use_left.columns:
                if c == "__row_id":
                    continue
                if c in rowd:
                    combined[c] = rowd[c]
                elif f"{c}_step23" in rowd:
                    combined[c] = rowd[f"{c}_step23"]

            # add adsorbate-universe fields
            for c in right.columns:
                if c not in combined and c in rowd:
                    combined[c] = rowd[c]

            combined["step24_merge_stage"] = stage_name
            merged_rows.append(combined)

        merge_records.append({
            "stage": stage_name,
            "keys": "|".join(keys),
            "rows_gained": gained,
            "status": "ok",
        })

    out = pd.DataFrame(merged_rows)
    if not out.empty:
        out = standardize_metadata_columns(out)
    return out, pd.DataFrame(merge_records)

def infer_adsorbate_indices_from_row(rowd, atoms, placement_lookup=None, initial_path=None):
    for col in ["adsorbate_atom_indices", "adsorbate_indices", "molecule_atom_indices", "pfas_atom_indices"]:
        if col in rowd and pd.notna(rowd[col]):
            idx = parse_index_field(rowd[col])
            if idx:
                idx = [i for i in idx if 0 <= i < len(atoms)]
                if idx:
                    return sorted(set(idx))

    for col in ["n_slab_atoms", "slab_atom_count"]:
        if col in rowd and pd.notna(rowd[col]):
            try:
                n_slab = int(float(rowd[col]))
                if 0 < n_slab < len(atoms):
                    return list(range(n_slab, len(atoms)))
            except Exception:
                pass

    for col in ["n_adsorbate_atoms", "adsorbate_n_atoms", "molecule_n_atoms"]:
        if col in rowd and pd.notna(rowd[col]):
            try:
                n_ads = int(float(rowd[col]))
                if 0 < n_ads < len(atoms):
                    return list(range(len(atoms) - n_ads, len(atoms)))
            except Exception:
                pass

    if placement_lookup is not None and initial_path is not None:
        key = str(Path(initial_path).resolve())
        if key in placement_lookup:
            meta = placement_lookup[key]
            for col in ["adsorbate_atom_indices", "adsorbate_indices", "molecule_atom_indices", "pfas_atom_indices"]:
                if col in meta:
                    idx = parse_index_field(meta[col])
                    if idx:
                        idx = [i for i in idx if 0 <= i < len(atoms)]
                        if idx:
                            return sorted(set(idx))
            for col in ["n_slab_atoms", "slab_atom_count"]:
                if col in meta and pd.notna(meta[col]):
                    try:
                        n_slab = int(float(meta[col]))
                        if 0 < n_slab < len(atoms):
                            return list(range(n_slab, len(atoms)))
                    except Exception:
                        pass
            for col in ["n_adsorbate_atoms", "adsorbate_n_atoms", "molecule_n_atoms"]:
                if col in meta and pd.notna(meta[col]):
                    try:
                        n_ads = int(float(meta[col]))
                        if 0 < n_ads < len(atoms):
                            return list(range(len(atoms) - n_ads, len(atoms)))
                    except Exception:
                        pass

    # last-resort geometry heuristic: top-z atoms are probably the adsorbate
    if len(atoms) >= 8:
        z = atoms.get_positions()[:, 2]
        z_cut = np.quantile(z, 0.82)
        idx = [i for i, zi in enumerate(z) if zi >= z_cut]
        if 1 <= len(idx) < len(atoms):
            return sorted(set(idx))

    return None

def detect_cf_bonds_from_initial(initial_atoms, adsorbate_indices):
    if adsorbate_indices is None or len(adsorbate_indices) == 0:
        return []
    syms = initial_atoms.get_chemical_symbols()
    carbons = [i for i in adsorbate_indices if syms[i] == "C"]
    fluorines = [i for i in adsorbate_indices if syms[i] == "F"]
    rows = []
    for c in carbons:
        for f in fluorines:
            d = get_distance(initial_atoms, c, f)
            if CF_MIN_BOND_A <= d <= CF_MAX_BOND_A:
                rows.append((c, f, d))
    if not rows:
        return []
    bdf = pd.DataFrame(rows, columns=["c_idx", "f_idx", "initial_A"])
    bdf = bdf.sort_values(["c_idx", "initial_A"], ascending=[True, True]).groupby("c_idx", as_index=False).head(3)
    bdf = bdf.sort_values(["f_idx", "initial_A"], ascending=[True, True]).groupby("f_idx", as_index=False).head(1)
    return bdf.to_dict("records")

def classify_adsorption_state(initial_atoms, final_atoms, adsorbate_indices, slab_indices):
    if adsorbate_indices is None or slab_indices is None:
        return {
            "initial_min_adsorbate_surface_distance_A": np.nan,
            "final_min_adsorbate_surface_distance_A": np.nan,
            "adsorbate_com_displacement_A": np.nan,
            "adsorption_state": "unknown",
        }

    d0 = min_group_distance(initial_atoms, adsorbate_indices, slab_indices)
    d1 = min_group_distance(final_atoms, adsorbate_indices, slab_indices)
    com0 = group_center_of_mass(initial_atoms, adsorbate_indices)
    com1 = group_center_of_mass(final_atoms, adsorbate_indices)
    disp = float(np.linalg.norm(com1 - com0))

    if np.isnan(d1):
        state = "unknown"
    elif d1 > ADSORBATE_DESORBED_A:
        state = "popped_off"
    elif d1 > ADSORBATE_WEAKLY_BOUND_A:
        state = "weakly_bound"
    else:
        state = "adsorbed"

    return {
        "initial_min_adsorbate_surface_distance_A": d0,
        "final_min_adsorbate_surface_distance_A": d1,
        "adsorbate_com_displacement_A": disp,
        "adsorption_state": state,
    }

# ----------------------------
# BACKEND BUILDERS
# ----------------------------
def try_build_backend(name):
    if name == "chgnet":
        try:
            import torch
            from chgnet.model.model import CHGNet
            from chgnet.model.dynamics import CHGNetCalculator
            device = "cuda" if torch.cuda.is_available() else "cpu"
            model = CHGNet.load()
            calc = CHGNetCalculator(model=model, use_device=device)
            return calc, f"chgnet_{device}", None
        except Exception as e:
            return None, None, str(e)

    if name == "m3gnet":
        try:
            import matgl
            from matgl.ext.ase import PESCalculator
            potential = matgl.load_model("M3GNet-MP-2021.2.8-PES")
            try:
                calc = PESCalculator(potential)
            except Exception:
                calc = PESCalculator(potential=potential)
            return calc, "m3gnet", None
        except Exception as e:
            return None, None, str(e)

    if name == "emt":
        try:
            from ase.calculators.emt import EMT
            return EMT(), "emt", None
        except Exception as e:
            return None, None, str(e)

    return None, None, "unknown backend"

def relax_with_backend(atoms_in, system_id, backend_name, fixed_indices=None):
    atoms = atoms_in.copy()
    if fixed_indices:
        atoms.set_constraint(FixAtoms(indices=fixed_indices))

    calc, backend_label, err = try_build_backend(backend_name)
    if calc is None:
        return None, {
            "success": False,
            "backend": backend_name,
            "backend_label": "",
            "error": f"backend init failed: {err}",
        }

    atoms.calc = calc
    traj_path = TRAJ_DIR / f"{system_id}_{backend_name}.traj"
    log_path = LOG_DIR / f"{system_id}_{backend_name}.log"

    try:
        e0 = np.nan
        try:
            e0 = float(atoms.get_potential_energy())
        except Exception:
            pass

        dyn = FIRE(atoms, trajectory=str(traj_path), logfile=str(log_path))
        dyn.run(fmax=FMAX_TARGET, steps=MAX_STEPS)

        efinal = np.nan
        try:
            efinal = float(atoms.get_potential_energy())
        except Exception:
            pass

        final_forces = atoms.get_forces()
        final_max_force = float(np.max(np.linalg.norm(final_forces, axis=1)))
        converged = bool(final_max_force <= FMAX_TARGET + 1e-8)

        return atoms, {
            "success": True,
            "backend": backend_name,
            "backend_label": backend_label,
            "error": "",
            "initial_energy_eV": e0,
            "final_energy_eV": efinal,
            "energy_change_eV": efinal - e0 if pd.notna(e0) and pd.notna(efinal) else np.nan,
            "final_max_force_eV_per_A": final_max_force,
            "converged": converged,
            "traj_path": str(traj_path),
            "log_path": str(log_path),
            "calculator_object": calc,
        }
    except Exception as e:
        return None, {
            "success": False,
            "backend": backend_name,
            "backend_label": backend_label,
            "error": str(e),
        }

def try_gpaw_dos(atoms, system_id):
    if not USE_GPAW_DOS_IF_AVAILABLE:
        return {
            "dos_available": False,
            "dos_gap_eV": np.nan,
            "dos_fermi_eV": np.nan,
            "dos_plot_path": "",
            "dos_note": "GPAW DOS disabled",
        }

    if len(atoms) > GPAW_MAX_ATOMS_FOR_DOS:
        return {
            "dos_available": False,
            "dos_gap_eV": np.nan,
            "dos_fermi_eV": np.nan,
            "dos_plot_path": "",
            "dos_note": f"GPAW DOS skipped because system has {len(atoms)} atoms (> {GPAW_MAX_ATOMS_FOR_DOS})",
        }

    try:
        from gpaw import GPAW, PW, FermiDirac
        from gpaw.dos import DOSCalculator

        atoms2 = atoms.copy()
        calc = GPAW(
            mode=PW(GPAW_PW_CUTOFF),
            kpts=GPAW_KPTS,
            occupations=FermiDirac(0.10),
            txt=None,
            maxiter=120,
        )
        atoms2.calc = calc
        _ = atoms2.get_potential_energy()

        doscalc = DOSCalculator(calc, width=DOS_WIDTH)
        energies = doscalc.get_energies()
        dos = doscalc.raw_dos(energies)

        try:
            ef = float(calc.get_fermi_level())
        except Exception:
            ef = 0.0

        e_rel = energies - ef
        dos_gap = np.nan
        mask = (e_rel > -2.0) & (e_rel < 2.0)
        if np.any(mask):
            local_e = e_rel[mask]
            local_dos = dos[mask]
            thresh = 0.02 * np.nanmax(local_dos) if np.nanmax(local_dos) > 0 else 1e-12
            occ_mask = (local_e < 0) & (local_dos > thresh)
            unocc_mask = (local_e > 0) & (local_dos > thresh)
            if np.any(occ_mask) and np.any(unocc_mask):
                vb_max = np.max(local_e[occ_mask])
                cb_min = np.min(local_e[unocc_mask])
                if cb_min > vb_max:
                    dos_gap = float(cb_min - vb_max)

        plot_path = str(PLOTS_DIR / f"{system_id}_dos.png")
        plt.figure(figsize=(7, 5))
        plt.plot(e_rel, dos)
        plt.axvline(0.0, linestyle="--")
        plt.xlabel("Energy - E_F (eV)")
        plt.ylabel("DOS (a.u.)")
        plt.title(f"DOS-style validation: {system_id}")
        plt.tight_layout()
        plt.savefig(plot_path, dpi=220, bbox_inches="tight")
        plt.show()

        return {
            "dos_available": True,
            "dos_gap_eV": dos_gap,
            "dos_fermi_eV": ef,
            "dos_plot_path": plot_path,
            "dos_note": "GPAW DOS calculated successfully",
        }
    except Exception as e:
        return {
            "dos_available": False,
            "dos_gap_eV": np.nan,
            "dos_fermi_eV": np.nan,
            "dos_plot_path": "",
            "dos_note": f"GPAW DOS unavailable/failed: {e}",
        }

# ----------------------------
# LOAD INPUT TABLES
# ----------------------------
step23_path = first_existing(STEP23_CANDIDATES)
step18_path = first_existing(STEP18_CANDIDATES)
step16_path = first_existing(STEP16_COMBINED_METADATA_CANDIDATES)
placement_path = first_existing(PLACEMENT_METADATA_CANDIDATES)

step23 = safe_read_csv(step23_path) if step23_path is not None else pd.DataFrame()
step18 = safe_read_csv(step18_path) if step18_path is not None else pd.DataFrame()
step16 = safe_read_csv(step16_path) if step16_path is not None else pd.DataFrame()
placement = safe_read_csv(placement_path) if placement_path is not None else pd.DataFrame()

step23 = standardize_metadata_columns(step23)
step18 = standardize_metadata_columns(step18)
step16 = standardize_metadata_columns(step16)
placement = standardize_metadata_columns(placement)

if step23.empty:
    pd.DataFrame().to_csv(SUMMARY_PATH, index=False)
    pd.DataFrame([{"reason": "No Step 23 ranking table found"}]).to_csv(FAILURES_PATH, index=False)
    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write("Step 24 could not run because Step 23 ranking was not found.\n")
    raise RuntimeError("No Step 23 ranking table found.")

if step16.empty:
    pd.DataFrame().to_csv(SUMMARY_PATH, index=False)
    pd.DataFrame([{"reason": "No Step 16 adsorbate-system metadata found"}]).to_csv(FAILURES_PATH, index=False)
    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write("Step 24 could not run because Step 16 adsorbate-system metadata was not found.\n")
    raise RuntimeError("No Step 16 adsorbate-system metadata found.")

placement_lookup = build_lookup_on_resolved_path(placement) if not placement.empty else {}
adsorbate_universe = merge_step16_with_placement(step16, placement_lookup)

if adsorbate_universe.empty:
    pd.DataFrame().to_csv(SUMMARY_PATH, index=False)
    pd.DataFrame([{"reason": "Could not build any adsorbate-system universe from Step 16 + Step 14"}]).to_csv(FAILURES_PATH, index=False)
    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write("Step 24 could not build any adsorbate-system universe from Step 16 + Step 14.\n")
    raise RuntimeError("Could not build any adsorbate-system universe.")

# prioritize fully validated / activation-supported actual winners from Step 23
priority_cols = []
if "fully_validated" in step23.columns:
    priority_cols.append("fully_validated")
if "activation_supported" in step23.columns:
    priority_cols.append("activation_supported")
if "adsorption_supported" in step23.columns:
    priority_cols.append("adsorption_supported")
if "composite_net_blade_score" in step23.columns:
    priority_cols.append("composite_net_blade_score")
if "adsorption_net_score" in step23.columns:
    priority_cols.append("adsorption_net_score")

if priority_cols:
    ascending = []
    for c in priority_cols:
        ascending.append(False)
    step23 = step23.sort_values(priority_cols, ascending=ascending).reset_index(drop=True)

merged_candidates, merge_report = merge_step23_to_adsorbate_universe(step23, adsorbate_universe)
merge_report.to_csv(MERGE_REPORT_PATH, index=False)

if merged_candidates.empty:
    pd.DataFrame().to_csv(SUMMARY_PATH, index=False)
    pd.DataFrame([{"reason": "No Step 23 candidates could be resolved to real adsorbate systems from Step 16"}]).to_csv(FAILURES_PATH, index=False)
    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write("Step 24 could not resolve any Step 23 candidates to real adsorbate systems.\n")
    raise RuntimeError("No Step 23 candidates could be resolved to real adsorbate systems.")

# enrich with Step 18 exact candidate info if available
if not step18.empty:
    step18_use = step18.copy()
    keep_cols = [c for c in [
        "candidate_label", "placement_id", "slab_id", "pfas_id", "pfas_label", "pose_label",
        "original_cf_bond_length_A", "relaxed_cf_bond_length_A", "delta_cf_bond_length_A",
        "weak_activation_flag", "moderate_activation_flag", "strong_activation_flag",
        "best_bond_activation_class", "best_bond_meaningful_activation_flag",
    ] if c in step18_use.columns]
    step18_use = step18_use[keep_cols].copy()

    for keys in [
        ["candidate_label"],
        ["placement_id"],
        ["slab_id", "pfas_id", "pose_label"],
        ["slab_id", "pfas_label", "pose_label"],
    ]:
        if all(k in merged_candidates.columns and k in step18_use.columns for k in keys):
            dedup = step18_use.drop_duplicates(subset=keys)
            merged_candidates = merged_candidates.merge(dedup, on=keys, how="left", suffixes=("", "_step18"))
            break

# filter to true adsorbate systems with both paths
mask_paths = merged_candidates["resolved_initial_path"].notna() & merged_candidates["resolved_relaxed_path"].notna()
selected_pool = merged_candidates[mask_paths].copy()

# infer if actual adsorbate system likely
selected_pool["selection_priority"] = 0
selected_pool.loc[selected_pool.get("fully_validated", pd.Series(False, index=selected_pool.index)) == True, "selection_priority"] += 100
selected_pool.loc[selected_pool.get("activation_supported", pd.Series(False, index=selected_pool.index)) == True, "selection_priority"] += 40
selected_pool.loc[selected_pool.get("adsorption_supported", pd.Series(False, index=selected_pool.index)) == True, "selection_priority"] += 20
if "composite_net_blade_score" in selected_pool.columns:
    selected_pool["selection_priority"] += 10 * pd.to_numeric(selected_pool["composite_net_blade_score"], errors="coerce").fillna(0.0)
if "adsorption_net_score" in selected_pool.columns:
    selected_pool["selection_priority"] += 5 * pd.to_numeric(selected_pool["adsorption_net_score"], errors="coerce").fillna(0.0)

selected_pool = selected_pool.sort_values(
    ["selection_priority", "composite_net_blade_score", "adsorption_net_score"],
    ascending=[False, False, False]
).reset_index(drop=True)

top_df = selected_pool.head(TOP_N).copy()
top_df.to_csv(TOP_SELECTED_PATH, index=False)

print("Selected adsorbate systems for Step 24:")
show_cols = [c for c in [
    "candidate_label", "host_formula", "host_material_id", "dopant", "pfas_label", "pose_label",
    "fully_validated", "activation_supported", "adsorption_supported",
    "composite_net_blade_score", "resolved_initial_path", "resolved_relaxed_path",
] if c in top_df.columns]
display(top_df[show_cols])

# ----------------------------
# MAIN VALIDATION LOOP
# ----------------------------
summary_rows = []
failure_rows = []

backend_order = ["chgnet", "m3gnet", "emt"]

for _, row in top_df.iterrows():
    rowd = row.to_dict()
    system_id = sanitize_name(rowd.get("candidate_label", rowd.get("system_id", "step24_system")))
    initial_path = Path(str(rowd["resolved_initial_path"]))
    relaxed_path = Path(str(rowd["resolved_relaxed_path"]))

    try:
        atoms_initial = read_structure_any(initial_path)
        atoms_relaxed = read_structure_any(relaxed_path)
    except Exception as e:
        failure_rows.append({
            "system_id": system_id,
            "reason": f"Could not read initial/relaxed adsorbate structures: {e}",
            "initial_path": str(initial_path),
            "relaxed_path": str(relaxed_path),
        })
        print(f"[FAIL] {system_id}: could not read adsorbate structures")
        continue

    if len(atoms_initial) != len(atoms_relaxed):
        failure_rows.append({
            "system_id": system_id,
            "reason": "Atom count mismatch between initial and existing relaxed adsorbate structures",
            "initial_path": str(initial_path),
            "relaxed_path": str(relaxed_path),
        })
        print(f"[FAIL] {system_id}: atom count mismatch")
        continue

    adsorbate_indices = infer_adsorbate_indices_from_row(rowd, atoms_initial, placement_lookup=placement_lookup, initial_path=initial_path)
    slab_indices = infer_slab_indices(atoms_initial, adsorbate_indices)

    if adsorbate_indices is None or slab_indices is None or len(adsorbate_indices) == 0:
        failure_rows.append({
            "system_id": system_id,
            "reason": "Could not infer adsorbate/slab partition for actual adsorbate system",
            "initial_path": str(initial_path),
            "relaxed_path": str(relaxed_path),
        })
        print(f"[FAIL] {system_id}: no adsorbate/slab partition")
        continue

    fixed_indices = infer_fixed_bottom_indices(
        atoms_relaxed, slab_indices, adsorbate_indices=adsorbate_indices,
        freeze_fraction=BOTTOM_SLAB_FREEZE_FRACTION
    )

    success = False
    best_atoms = None
    best_meta = None
    backend_errors = []

    # start from the already-relaxed adsorbate system
    for backend_name in backend_order:
        relaxed_atoms, meta = relax_with_backend(
            atoms_in=atoms_relaxed,
            system_id=system_id,
            backend_name=backend_name,
            fixed_indices=fixed_indices
        )
        if meta["success"]:
            best_atoms = relaxed_atoms
            best_meta = meta
            success = True
            print(f"[OK] {system_id}: validation succeeded with backend={meta['backend_label']}")
            break
        else:
            backend_errors.append(f"{backend_name}: {meta['error']}")
            print(f"[WARN] {system_id}: backend {backend_name} failed")

    if not success:
        failure_rows.append({
            "system_id": system_id,
            "reason": "All backends failed during adsorbate-system validation",
            "backend_errors": " | ".join(backend_errors),
            "initial_path": str(initial_path),
            "relaxed_path": str(relaxed_path),
        })
        print(f"[FAIL] {system_id}: all backends failed")
        continue

    atoms_validated = best_atoms

    out_cif = RELAX_DIR / f"{system_id}_validated_relaxed.cif"
    out_xyz = RELAX_DIR / f"{system_id}_validated_relaxed.xyz"
    try:
        write(str(out_cif), atoms_validated)
    except Exception:
        out_cif = ""
    try:
        write(str(out_xyz), atoms_validated)
    except Exception:
        out_xyz = ""

    # before/after adsorption geometry
    geom_step16 = classify_adsorption_state(atoms_initial, atoms_relaxed, adsorbate_indices, slab_indices)
    geom_step24 = classify_adsorption_state(atoms_initial, atoms_validated, adsorbate_indices, slab_indices)

    # before/after C-F bonds
    cf_initial = detect_cf_bonds_from_initial(atoms_initial, adsorbate_indices)
    bond_rows = []
    for b in cf_initial:
        c_idx = int(b["c_idx"])
        f_idx = int(b["f_idx"])
        d0 = float(b["initial_A"])
        d1 = get_distance(atoms_relaxed, c_idx, f_idx)
        d2 = get_distance(atoms_validated, c_idx, f_idx)
        bond_rows.append({
            "c_idx": c_idx,
            "f_idx": f_idx,
            "initial_A": d0,
            "step16_relaxed_A": d1,
            "step24_validated_A": d2,
            "delta_step16_vs_initial_A": d1 - d0,
            "delta_step24_vs_initial_A": d2 - d0,
            "delta_step24_vs_step16_A": d2 - d1,
        })

    bond_df = pd.DataFrame(bond_rows).sort_values(
        ["delta_step24_vs_initial_A", "step24_validated_A"],
        ascending=[False, False]
    ).reset_index(drop=True)

    if bond_df.empty:
        failure_rows.append({
            "system_id": system_id,
            "reason": "No detectable initial C-F bonds in adsorbate region",
            "initial_path": str(initial_path),
            "relaxed_path": str(relaxed_path),
        })
        print(f"[FAIL] {system_id}: no C-F bonds")
        continue

    best_bond = bond_df.iloc[0].to_dict()

    # charge-transfer / DOS evidence
    charges_initial = try_get_charges(atoms_initial)
    charges_relaxed = try_get_charges(atoms_relaxed)
    charges_validated = try_get_charges(atoms_validated)

    charge_sum_adsorbate_initial = float(np.sum(charges_initial[adsorbate_indices])) if charges_initial is not None else np.nan
    charge_sum_adsorbate_step16 = float(np.sum(charges_relaxed[adsorbate_indices])) if charges_relaxed is not None else np.nan
    charge_sum_adsorbate_step24 = float(np.sum(charges_validated[adsorbate_indices])) if charges_validated is not None else np.nan

    if pd.notna(charge_sum_adsorbate_initial) and pd.notna(charge_sum_adsorbate_step24):
        charge_transfer_adsorbate_delta = charge_sum_adsorbate_step24 - charge_sum_adsorbate_initial
        charge_transfer_note = "real_charge_sum_delta_on_adsorbate"
    else:
        charge_transfer_adsorbate_delta = np.nan
        charge_transfer_note = "real_charges_unavailable"

    d_contact_step16 = min_group_distance(atoms_relaxed, adsorbate_indices, slab_indices)
    d_contact_step24 = min_group_distance(atoms_validated, adsorbate_indices, slab_indices)
    contact_proxy_step16 = 1.0 / d_contact_step16 if pd.notna(d_contact_step16) and d_contact_step16 > 0 else np.nan
    contact_proxy_step24 = 1.0 / d_contact_step24 if pd.notna(d_contact_step24) and d_contact_step24 > 0 else np.nan

    dos_info = try_gpaw_dos(atoms_validated, system_id)

    # screenshots / summaries
    geom_plot_path = ""
    try:
        geom_plot_path = str(PLOTS_DIR / f"{system_id}_adsorbate_geometry_triptych.png")
        ok = plot_geometry_triptych(
            atoms_initial, atoms_relaxed, atoms_validated,
            f"{system_id} adsorbate-system validation",
            geom_plot_path
        )
        if not ok:
            geom_plot_path = ""
    except Exception:
        geom_plot_path = ""

    cf_plot_path = ""
    try:
        cf_plot_path = str(PLOTS_DIR / f"{system_id}_cf_before_after.png")
        plot_df = bond_df.head(10).copy()
        plot_df["bond"] = [f"C{int(c)}-F{int(f)}" for c, f in zip(plot_df["c_idx"], plot_df["f_idx"])]
        plot_df = plot_df.sort_values("delta_step24_vs_initial_A", ascending=True)

        plt.figure(figsize=(9, 6))
        y = np.arange(len(plot_df))
        plt.barh(y - 0.2, plot_df["initial_A"], height=0.2, label="Initial")
        plt.barh(y, plot_df["step16_relaxed_A"], height=0.2, label="Step16 relaxed")
        plt.barh(y + 0.2, plot_df["step24_validated_A"], height=0.2, label="Step24 validated")
        plt.yticks(y, plot_df["bond"])
        plt.xlabel("C-F bond length (A)")
        plt.title(f"Before/after C-F bond lengths: {system_id}")
        plt.legend()
        plt.tight_layout()
        plt.savefig(cf_plot_path, dpi=220, bbox_inches="tight")
        plt.show()
    except Exception:
        cf_plot_path = ""

    geom_summary = {
        "system_id": system_id,
        "candidate_label": rowd.get("candidate_label", ""),
        "host_formula": rowd.get("host_formula", ""),
        "host_material_id": rowd.get("host_material_id", ""),
        "dopant": rowd.get("dopant", ""),
        "pfas_label": rowd.get("pfas_label", ""),
        "pose_label": rowd.get("pose_label", ""),
        "step16_adsorption_state": geom_step16["adsorption_state"],
        "step24_adsorption_state": geom_step24["adsorption_state"],
        "step16_contact_distance_A": d_contact_step16,
        "step24_contact_distance_A": d_contact_step24,
        "best_bond": {
            "c_idx": int(best_bond["c_idx"]),
            "f_idx": int(best_bond["f_idx"]),
            "initial_A": float(best_bond["initial_A"]),
            "step16_relaxed_A": float(best_bond["step16_relaxed_A"]),
            "step24_validated_A": float(best_bond["step24_validated_A"]),
            "delta_step16_vs_initial_A": float(best_bond["delta_step16_vs_initial_A"]),
            "delta_step24_vs_initial_A": float(best_bond["delta_step24_vs_initial_A"]),
            "delta_step24_vs_step16_A": float(best_bond["delta_step24_vs_step16_A"]),
        },
        "charge_transfer": {
            "charge_sum_adsorbate_initial": charge_sum_adsorbate_initial,
            "charge_sum_adsorbate_step16": charge_sum_adsorbate_step16,
            "charge_sum_adsorbate_step24": charge_sum_adsorbate_step24,
            "charge_transfer_adsorbate_delta": charge_transfer_adsorbate_delta,
            "contact_proxy_step16": contact_proxy_step16,
            "contact_proxy_step24": contact_proxy_step24,
            "charge_transfer_note": charge_transfer_note,
        },
        "dos": dos_info,
    }
    geom_summary_path = GEOM_SUMMARY_DIR / f"{system_id}_geometry_summary.json"
    with open(geom_summary_path, "w", encoding="utf-8") as f:
        json.dump(geom_summary, f, indent=2)

    # compact validation score
    cf_score = min(1.0, max(0.0, float(best_bond["delta_step24_vs_initial_A"]) / 0.06))
    ads_score = 1.0 if geom_step24["adsorption_state"] == "adsorbed" else (0.5 if geom_step24["adsorption_state"] == "weakly_bound" else 0.0)
    relax_score = 1.0 if best_meta.get("converged", False) else 0.3
    charge_proxy_score = minmax_scale(pd.Series([contact_proxy_step24])).iloc[0] if pd.notna(contact_proxy_step24) else 0.5
    dos_score = 1.0 if dos_info["dos_available"] else 0.5

    validation_score = 0.30 * relax_score + 0.25 * ads_score + 0.25 * cf_score + 0.10 * charge_proxy_score + 0.10 * dos_score

    summary_rows.append({
        "system_id": system_id,
        "candidate_label": rowd.get("candidate_label", ""),
        "host_formula": rowd.get("host_formula", ""),
        "host_material_id": rowd.get("host_material_id", ""),
        "facet": rowd.get("facet", ""),
        "dopant": rowd.get("dopant", ""),
        "pfas_label": rowd.get("pfas_label", ""),
        "pose_label": rowd.get("pose_label", ""),
        "validation_mode": "adsorbate_validation",
        "backend_used": best_meta["backend_label"],
        "resolved_initial_path": str(initial_path),
        "resolved_step16_relaxed_path": str(relaxed_path),
        "validated_relaxed_cif_path": str(out_cif) if out_cif else "",
        "validated_relaxed_xyz_path": str(out_xyz) if out_xyz else "",
        "optimizer_log_path": best_meta.get("log_path", ""),
        "trajectory_path": best_meta.get("traj_path", ""),
        "n_atoms": len(atoms_validated),
        "converged_tight": best_meta.get("converged", False),
        "initial_energy_eV": best_meta.get("initial_energy_eV", np.nan),
        "final_energy_eV": best_meta.get("final_energy_eV", np.nan),
        "tight_relaxation_energy_change_eV": best_meta.get("energy_change_eV", np.nan),
        "final_max_force_eV_per_A": best_meta.get("final_max_force_eV_per_A", np.nan),
        "initial_min_interatomic_distance_A": min_interatomic_distance(atoms_initial),
        "final_min_interatomic_distance_A": min_interatomic_distance(atoms_validated),
        "avg_coordination_initial": average_coordination(atoms_initial),
        "avg_coordination_final": average_coordination(atoms_validated),
        "step16_adsorption_state": geom_step16["adsorption_state"],
        "step24_adsorption_state": geom_step24["adsorption_state"],
        "initial_min_adsorbate_surface_distance_A": geom_step16["initial_min_adsorbate_surface_distance_A"],
        "step16_min_adsorbate_surface_distance_A": geom_step16["final_min_adsorbate_surface_distance_A"],
        "step24_min_adsorbate_surface_distance_A": geom_step24["final_min_adsorbate_surface_distance_A"],
        "step24_adsorbate_com_displacement_A": geom_step24["adsorbate_com_displacement_A"],
        "best_cf_bond": f"C{int(best_bond['c_idx'])}-F{int(best_bond['f_idx'])}",
        "initial_cf_bond_length_A": best_bond["initial_A"],
        "step16_relaxed_cf_bond_length_A": best_bond["step16_relaxed_A"],
        "step24_validated_cf_bond_length_A": best_bond["step24_validated_A"],
        "delta_cf_step16_vs_initial_A": best_bond["delta_step16_vs_initial_A"],
        "delta_cf_step24_vs_initial_A": best_bond["delta_step24_vs_initial_A"],
        "delta_cf_step24_vs_step16_A": best_bond["delta_step24_vs_step16_A"],
        "charge_sum_adsorbate_initial": charge_sum_adsorbate_initial,
        "charge_sum_adsorbate_step16": charge_sum_adsorbate_step16,
        "charge_sum_adsorbate_step24": charge_sum_adsorbate_step24,
        "charge_transfer_adsorbate_delta": charge_transfer_adsorbate_delta,
        "contact_proxy_step16": contact_proxy_step16,
        "contact_proxy_step24": contact_proxy_step24,
        "charge_transfer_note": charge_transfer_note,
        "dos_available": dos_info["dos_available"],
        "dos_gap_eV": dos_info["dos_gap_eV"],
        "dos_fermi_eV": dos_info["dos_fermi_eV"],
        "dos_note": dos_info["dos_note"],
        "geometry_plot_path": geom_plot_path,
        "cf_plot_path": cf_plot_path,
        "dos_plot_path": dos_info["dos_plot_path"],
        "geometry_summary_path": str(geom_summary_path),
        "step23_composite_net_blade_score": rowd.get("composite_net_blade_score", np.nan),
        "step23_net_score": rowd.get("net_score", np.nan),
        "step23_blade_score": rowd.get("blade_score", np.nan),
        "step23_recommended_tier": rowd.get("recommended_tier", ""),
        "step24_validation_score": validation_score,
        "backend_failures_before_success": " | ".join(backend_errors),
    })

# ----------------------------
# SAVE + REPORT
# ----------------------------
summary_df = pd.DataFrame(summary_rows)
failure_df = pd.DataFrame(failure_rows)

summary_df.to_csv(SUMMARY_PATH, index=False)
failure_df.to_csv(FAILURES_PATH, index=False)

if summary_df.empty:
    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write(
            "Step 24 completed with no successful adsorbate-system validations.\n"
            "The script did not crash. Check step24_validation_failures.csv and step24_candidate_merge_report.csv.\n"
        )
    print("Step 24 completed with no successful adsorbate-system validations.")
    print("Check:", FAILURES_PATH)
else:
    summary_df = summary_df.sort_values("step24_validation_score", ascending=False).reset_index(drop=True)
    summary_df["step24_rank"] = np.arange(1, len(summary_df) + 1)
    summary_df.to_csv(SUMMARY_PATH, index=False)

    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write(
            "Step 24 completed successfully.\n"
            f"Successful adsorbate validations: {len(summary_df)}\n"
            f"Candidates selected from Step 23: {len(top_df)}\n"
            "This version prioritizes real slab+PFAS adsorbate systems rather than bulk-only structures.\n"
        )

    print("\nSaved:")
    print(" -", SUMMARY_PATH)
    print(" -", FAILURES_PATH)
    print(" -", STATUS_PATH)
    print(" -", TOP_SELECTED_PATH)
    print(" -", MERGE_REPORT_PATH)
    print(" -", GEOM_SUMMARY_DIR)
    print(" -", PLOTS_DIR)
    print(" -", RELAX_DIR)

    print("\nFinal Step 24 summary:")
    show_cols = [c for c in [
        "step24_rank",
        "candidate_label",
        "host_formula",
        "dopant",
        "pfas_label",
        "pose_label",
        "backend_used",
        "converged_tight",
        "step16_adsorption_state",
        "step24_adsorption_state",
        "initial_cf_bond_length_A",
        "step16_relaxed_cf_bond_length_A",
        "step24_validated_cf_bond_length_A",
        "delta_cf_step24_vs_initial_A",
        "charge_transfer_adsorbate_delta",
        "dos_available",
        "step24_validation_score",
    ] if c in summary_df.columns]
    display(summary_df[show_cols])

    if not failure_df.empty:
        print("\nFailures:")
        display(failure_df.head(20))


!rm -rf "/content/drive/MyDrive/Stockholm Results from Code"
!mkdir -p "/content/drive/MyDrive/Stockholm Results from Code"
!cp -r /content/results "/content/drive/MyDrive/Stockholm Results from Code/"


# ============================================
# 25) REACTOR-LEVEL PERFORMANCE ESTIMATION NOTEBOOK
# CONSERVATIVE / EVIDENCE-AWARE VERSION
# ============================================
# This rewrite is based on the older Step 25 proxy reactor model, but makes it
# more conservative and more explicit about uncertainty and evidence.
#
# Main changes:
# - uses newer official Step 21 outputs first
# - merges evidence from Steps 17/18/23/24 when available
# - only allows candidates into the evidence-backed reactor ranking if they pass
#   minimum evidence thresholds
# - keeps exploratory reactor estimates separate from evidence-backed estimates
# - adds uncertainty bands to reactor metrics and final scores
#
# Main outputs:
# - results/step25_reactor_level_estimation/step25_reactor_scenario_table.csv
# - results/step25_reactor_level_estimation/step25_exploratory_baseline_ranking.csv
# - results/step25_reactor_level_estimation/step25_evidence_backed_adsorption_baseline_ranking.csv
# - results/step25_reactor_level_estimation/step25_evidence_backed_bifunctional_baseline_ranking.csv
# - results/step25_reactor_level_estimation/step25_evidence_backed_baseline_ranking.csv
#   (compatibility alias for the strongest evidence-backed track available)
# - results/step25_reactor_level_estimation/step25_baseline_ranking.csv
#   (compatibility alias; bifunctional preferred, then adsorption-backed, else exploratory)
# - results/step25_reactor_level_estimation/step25_best_scenario_by_candidate.csv
# - results/step25_reactor_level_estimation/step25_summary_by_host_dopant.csv
# - results/step25_reactor_level_estimation/step25_evidence_gate_report.csv
# - results/step25_reactor_level_estimation/step25_assumptions.json
# - results/step25_reactor_level_estimation/step25_status.txt
# - results/step25_reactor_level_estimation/plots/*.png

import sys
import subprocess
import warnings
warnings.filterwarnings("ignore")

def _pip_install(packages):
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", *packages], check=False)

_pip_install(["pandas", "numpy", "matplotlib"])

import re
import json
import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

try:
    from IPython.display import display
except Exception:
    def display(x):
        print(x)

# ----------------------------
# SETTINGS / ASSUMPTIONS
# ----------------------------
BASE_DIR = Path(".")
RESULTS_DIR = BASE_DIR / "results"

STEP25_DIR = RESULTS_DIR / "step25_reactor_level_estimation"
PLOTS_DIR = STEP25_DIR / "plots"
STEP25_DIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

STEP24_CANDIDATES = [
    RESULTS_DIR / "step24_final_physics_validation" / "step24_validation_summary.csv",
]
STEP23_CANDIDATES = [
    RESULTS_DIR / "step23_composite_net_blade" / "step23_composite_ranking_table.csv",
]
STEP21_CANDIDATES = [
    RESULTS_DIR / "step21_official_adsorption_gnn" / "step21_official_predictions_all_candidates.csv",
    RESULTS_DIR / "step21_official_adsorption_gnn" / "step21_official_best_pose_per_surface_pfas.csv",
    RESULTS_DIR / "official_adsorption_ranking.csv",
    RESULTS_DIR / "step21_graph_adsorption" / "step21_graph_predictions_all_candidates.csv",
    RESULTS_DIR / "step21_ml_surrogate" / "step21_predictions_all_candidates.csv",
]
STEP18_CANDIDATES = [
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_summary.csv",
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_candidate_summary.csv",
]
# Step 17 is treated as the earlier Net/selectivity evidence stage.
STEP17_CANDIDATES = [
    RESULTS_DIR / "pfas_pair_selectivity_table.csv",
    RESULTS_DIR / "pfas_material_pair_rankings.csv",
    RESULTS_DIR / "pfas_overall_top_material_pairs.csv",
    RESULTS_DIR / "operation_ares_final_rankings.csv",
]
STEP19_CANDIDATES = [
    RESULTS_DIR / "step19_dopant_site_sweep" / "step19_dopant_site_sweep_ranked.csv",
    RESULTS_DIR / "step19_dopant_site_sweep" / "step19_dopant_site_sweep_metadata.csv",
]

# Reactor geometry assumptions
REACTOR_LENGTH_M = 0.50
INNER_DIAMETER_M = 0.020
BED_POROSITY = 0.65
ILLUMINATED_FRACTION = 0.85

# Catalyst / surface assumptions
CATALYST_MASS_G = 40.0
BASE_SURFACE_AREA_M2_G = 80.0
REFERENCE_SURFACE_AREA_M2_G = 100.0

# Influent assumptions
PFAS_INFLUENT_UG_L = 100.0
REFERENCE_RESIDENCE_TIME_S = 60.0
REFERENCE_LIGHT_EXPOSURE_J_L = 150.0

# Scenario sweep
FLOW_RATE_L_MIN_SCENARIOS = [0.10, 0.25, 0.50]
LIGHT_INTENSITY_MW_CM2_SCENARIOS = [10.0, 30.0, 60.0]

# Capacity / destruction proxy scales
BASE_CAPACITY_SCALE_MG_G = 40.0
MAX_SELF_REGEN_MULTIPLIER = 4.0

# Final reactor score weights
W_REMOVAL = 0.25
W_BREAKTHROUGH = 0.20
W_REGEN = 0.15
W_CAPACITY = 0.15
W_BALANCE = 0.15
W_PRACTICAL = 0.10

BASELINE_FLOW_L_MIN = 0.25
BASELINE_LIGHT_MW_CM2 = 30.0

# Evidence thresholds
MIN_STEP17_CAPTURE_NORM = 0.45
MIN_STEP17_SELECTIVITY_NORM = 0.45
MIN_STEP23_COMPOSITE_SCORE = 0.45
MIN_STEP23_ADSORPTION_NET_SCORE = 0.50
MIN_STEP24_VALIDATION_SCORE = 0.65

# Uncertainty
MIN_UNCERTAINTY_FRAC = 0.05
MAX_UNCERTAINTY_FRAC = 0.35

# ----------------------------
# OUTPUT PATHS
# ----------------------------
SCENARIO_TABLE_PATH = STEP25_DIR / "step25_reactor_scenario_table.csv"
EXPLORATORY_BASELINE_PATH = STEP25_DIR / "step25_exploratory_baseline_ranking.csv"
EVIDENCE_BACKED_ADSORPTION_BASELINE_PATH = STEP25_DIR / "step25_evidence_backed_adsorption_baseline_ranking.csv"
EVIDENCE_BACKED_BIFUNCTIONAL_BASELINE_PATH = STEP25_DIR / "step25_evidence_backed_bifunctional_baseline_ranking.csv"
EVIDENCE_BASED_BASELINE_PATH = STEP25_DIR / "step25_evidence_backed_baseline_ranking.csv"  # compatibility alias
BASELINE_RANKING_PATH = STEP25_DIR / "step25_baseline_ranking.csv"
BEST_SCENARIO_PATH = STEP25_DIR / "step25_best_scenario_by_candidate.csv"
SUMMARY_PATH = STEP25_DIR / "step25_summary_by_host_dopant.csv"
GATE_REPORT_PATH = STEP25_DIR / "step25_evidence_gate_report.csv"
ASSUMPTIONS_PATH = STEP25_DIR / "step25_assumptions.json"
STATUS_PATH = STEP25_DIR / "step25_status.txt"

# ----------------------------
# HELPERS
# ----------------------------
def first_existing(paths):
    for p in paths:
        p = Path(p)
        if p.exists() and p.stat().st_size > 0:
            return p
    return None

def safe_read_csv(path):
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except Exception:
        return pd.DataFrame()

def safe_str(x, default=""):
    try:
        if pd.isna(x):
            return default
    except Exception:
        pass
    return str(x)

def safe_float(x, default=np.nan):
    try:
        return float(x)
    except Exception:
        return default

def safe_bool(x):
    if isinstance(x, bool):
        return x
    s = str(x).strip().lower()
    if s in {"true", "1", "yes", "y"}:
        return True
    if s in {"false", "0", "no", "n"}:
        return False
    return np.nan

def first_existing_col(df, cols):
    for c in cols:
        if c in df.columns:
            return c
    return None

def coalesce_num_cols(df, cols, default=np.nan):
    if len(df) == 0:
        return pd.Series(dtype=float)
    out = pd.Series([default] * len(df), index=df.index, dtype=float)
    for c in cols:
        if c in df.columns:
            vals = pd.to_numeric(df[c], errors="coerce")
            mask = out.isna()
            out = out.where(~mask, vals)
    return out

def coalesce_str_cols(df, cols, default=""):
    if len(df) == 0:
        return pd.Series(dtype=object)
    out = pd.Series([default] * len(df), index=df.index, dtype=object)
    for c in cols:
        if c in df.columns:
            vals = df[c].fillna(default).astype(str)
            mask = out.astype(str).str.strip().eq("")
            out = out.where(~mask, vals)
    return out

def minmax_scale(series):
    s = pd.to_numeric(series, errors="coerce")
    if len(s) == 0:
        return pd.Series(dtype=float)
    if s.notna().sum() == 0:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    smin = s.min()
    smax = s.max()
    if pd.isna(smin) or pd.isna(smax) or smin == smax:
        return pd.Series(np.ones(len(s)) * 0.5, index=s.index)
    return (s - smin) / (smax - smin)

def inverse_minmax_scale(series):
    return 1.0 - minmax_scale(series)

def write_status(message):
    with open(STATUS_PATH, "w", encoding="utf-8") as f:
        f.write(str(message).strip() + "\n")
    print(message)

def save_empty_outputs(message):
    for p in [
        SCENARIO_TABLE_PATH,
        EXPLORATORY_BASELINE_PATH,
        EVIDENCE_BACKED_ADSORPTION_BASELINE_PATH,
        EVIDENCE_BACKED_BIFUNCTIONAL_BASELINE_PATH,
        EVIDENCE_BASED_BASELINE_PATH,
        BASELINE_RANKING_PATH,
        BEST_SCENARIO_PATH,
        SUMMARY_PATH,
        GATE_REPORT_PATH,
    ]:
        pd.DataFrame().to_csv(p, index=False)
    with open(ASSUMPTIONS_PATH, "w", encoding="utf-8") as f:
        json.dump({}, f, indent=2)
    write_status(message)

def standardize_candidate_columns(df):
    if df.empty:
        return df.copy()
    out = df.copy()

    if "candidate_label" not in out.columns:
        if "system_id" in out.columns:
            out["candidate_label"] = out["system_id"].astype(str)
        elif "placement_id" in out.columns:
            out["candidate_label"] = out["placement_id"].astype(str)
        else:
            out["candidate_label"] = [f"candidate_{i}" for i in range(len(out))]

    out["host_formula"] = coalesce_str_cols(out, ["host_formula", "formula"], default="")
    out["host_material_id"] = coalesce_str_cols(out, ["host_material_id", "material_id"], default="")
    out["dopant"] = coalesce_str_cols(out, ["dopant"], default="")
    out["facet"] = coalesce_str_cols(out, ["facet", "miller_index"], default="bulk")
    out["pfas_label"] = coalesce_str_cols(out, ["pfas_label", "adsorbate_label"], default="")
    out["pose_label"] = coalesce_str_cols(out, ["pose_label"], default="")
    return out

def choose_base_candidate_table():
    step23_path = first_existing(STEP23_CANDIDATES)
    if step23_path is not None:
        df = safe_read_csv(step23_path)
        if not df.empty:
            return standardize_candidate_columns(df), "step23"

    step24_path = first_existing(STEP24_CANDIDATES)
    if step24_path is not None:
        df = safe_read_csv(step24_path)
        if not df.empty:
            return standardize_candidate_columns(df), "step24"

    step21_path = first_existing(STEP21_CANDIDATES)
    if step21_path is not None:
        df = safe_read_csv(step21_path)
        if not df.empty:
            return standardize_candidate_columns(df), "step21"

    step19_path = first_existing(STEP19_CANDIDATES)
    if step19_path is not None:
        df = safe_read_csv(step19_path)
        if not df.empty:
            return standardize_candidate_columns(df), "step19"

    return pd.DataFrame(), None

def merge_on_candidate_label(left, right, prefix):
    if left.empty or right.empty or "candidate_label" not in left.columns or "candidate_label" not in right.columns:
        return left
    right = right.copy()
    rename = {}
    for c in right.columns:
        if c == "candidate_label":
            continue
        if c in left.columns:
            rename[c] = f"{prefix}{c}"
    right = right.rename(columns=rename)
    right = right.drop_duplicates(subset=["candidate_label"])
    return left.merge(right, on="candidate_label", how="left")

def build_step17_host_aggregate():
    path = first_existing(STEP17_CANDIDATES)
    if path is None:
        return pd.DataFrame()

    df = safe_read_csv(path)
    if df.empty:
        return pd.DataFrame()

    mat_col = first_existing_col(df, ["parent_material_id", "material_id"])
    form_col = first_existing_col(df, ["parent_formula", "formula"])
    if mat_col is None and form_col is None:
        return pd.DataFrame()

    work = df.copy()
    work["host_material_id"] = work[mat_col].astype(str) if mat_col is not None else ""
    work["host_formula"] = work[form_col].astype(str) if form_col is not None else ""

    capture_col = first_existing_col(work, [
        "pfas_binding_score",
        "capture_score",
        "mean_pfas_binding_score",
        "total_pair_score",
        "operation_ares_reactor_score",
    ])
    selectivity_col = first_existing_col(work, [
        "selectivity_margin",
        "selective_total_score",
        "mean_competitor_binding_score_0to10",
        "total_pair_score_with_selectivity",
    ])

    if capture_col is None and selectivity_col is None:
        return pd.DataFrame()

    agg_dict = {}
    if capture_col is not None:
        agg_dict[capture_col] = ["mean", "max"]
    if selectivity_col is not None:
        agg_dict[selectivity_col] = ["mean", "max"]

    out = work.groupby(["host_material_id", "host_formula"], as_index=False).agg(agg_dict)
    out.columns = ["_".join([x for x in col if x]).strip("_") for col in out.columns.to_flat_index()]
    out = out.rename(columns={
        "host_material_id_": "host_material_id",
        "host_formula_": "host_formula",
    })

    rename_map = {}
    if capture_col is not None:
        rename_map[f"{capture_col}_mean"] = "step17_capture_raw_mean"
        rename_map[f"{capture_col}_max"] = "step17_capture_raw_max"
    if selectivity_col is not None:
        rename_map[f"{selectivity_col}_mean"] = "step17_selectivity_raw_mean"
        rename_map[f"{selectivity_col}_max"] = "step17_selectivity_raw_max"

    out = out.rename(columns=rename_map)
    return out

def merge_step19_metadata(df):
    step19_path = first_existing(STEP19_CANDIDATES)
    step19 = safe_read_csv(step19_path) if step19_path is not None else pd.DataFrame()
    step19 = standardize_candidate_columns(step19)
    if step19.empty:
        return df

    keep_cols = [c for c in [
        "candidate_label",
        "host_formula",
        "host_material_id",
        "facet",
        "dopant",
        "substitution_count",
        "dopant_fraction_of_replaceable_sites",
        "avg_site_priority_score",
        "avg_local_coordination",
        "avg_oxygen_coordination",
        "combo_priority_score",
        "combo_distance_penalty",
        "min_interatomic_distance_A",
        "practicality_score",
        "sweep_priority_score",
    ] if c in step19.columns]

    if "candidate_label" not in keep_cols:
        return df

    step19_use = step19[keep_cols].drop_duplicates(subset=["candidate_label"]).copy()
    return df.merge(step19_use, on="candidate_label", how="left", suffixes=("", "_step19"))

def build_candidate_table():
    base_df, source = choose_base_candidate_table()
    if base_df.empty:
        return pd.DataFrame(), None

    df = base_df.copy()

    # Merge Step 24 exact validation rows when available
    step24_path = first_existing(STEP24_CANDIDATES)
    step24 = safe_read_csv(step24_path) if step24_path is not None else pd.DataFrame()
    step24 = standardize_candidate_columns(step24)
    if not step24.empty:
        keep_cols = [c for c in [
            "candidate_label",
            "converged_tight",
            "step16_adsorption_state",
            "step24_adsorption_state",
            "step24_validation_score",
            "charge_transfer_adsorbate_delta",
            "dos_available",
            "dos_gap_eV",
            "initial_cf_bond_length_A",
            "step16_relaxed_cf_bond_length_A",
            "step24_validated_cf_bond_length_A",
            "delta_cf_step24_vs_initial_A",
            "delta_cf_step24_vs_step16_A",
            "backend_used",
        ] if c in step24.columns]
        if keep_cols:
            df = merge_on_candidate_label(df, step24[keep_cols], prefix="step24_")

    # Merge Step 18 candidate evidence
    step18_path = first_existing(STEP18_CANDIDATES)
    step18 = safe_read_csv(step18_path) if step18_path is not None else pd.DataFrame()
    step18 = standardize_candidate_columns(step18)
    if not step18.empty:
        keep_cols = [c for c in [
            "candidate_label",
            "host_formula",
            "host_material_id",
            "dopant",
            "facet",
            "pfas_label",
            "pose_label",
            "original_cf_bond_length_A",
            "relaxed_cf_bond_length_A",
            "delta_cf_bond_length_A",
            "weak_activation_flag",
            "moderate_activation_flag",
            "strong_activation_flag",
            "best_bond_activation_class",
            "best_bond_meaningful_activation_flag",
            "max_delta_cf_bond_length_A",
            "max_final_cf_bond_length_A",
            "activation_score",
        ] if c in step18.columns]
        step18 = step18[keep_cols].copy()

        # exact candidate merge first
        if "candidate_label" in step18.columns:
            df = merge_on_candidate_label(df, step18, prefix="step18_")

        # fallback host/dopant/facet/pfas/pose only for missing evidence
        if "step18_activation_score" not in df.columns:
            df["step18_activation_score"] = np.nan
        if "step18_best_bond_activation_class" not in df.columns:
            df["step18_best_bond_activation_class"] = np.nan
        if all(c in step18.columns for c in ["host_material_id", "dopant", "facet", "pfas_label", "pose_label"]):
            missing_mask = df["step18_activation_score"].isna()
            if missing_mask.any():
                fallback = step18.drop_duplicates(
                    subset=["host_material_id", "dopant", "facet", "pfas_label", "pose_label"]
                ).copy()
                fb = df.loc[missing_mask, [
                    "candidate_label", "host_material_id", "dopant", "facet", "pfas_label", "pose_label"
                ]].merge(
                    fallback,
                    on=["host_material_id", "dopant", "facet", "pfas_label", "pose_label"],
                    how="left",
                    suffixes=("", "_fb"),
                )
                for c in [
                    "original_cf_bond_length_A",
                    "relaxed_cf_bond_length_A",
                    "delta_cf_bond_length_A",
                    "weak_activation_flag",
                    "moderate_activation_flag",
                    "strong_activation_flag",
                    "best_bond_activation_class",
                    "best_bond_meaningful_activation_flag",
                    "max_delta_cf_bond_length_A",
                    "max_final_cf_bond_length_A",
                    "activation_score",
                ]:
                    left_col = f"step18_{c}"
                    right_col = c
                    if left_col not in df.columns:
                        df[left_col] = np.nan
                    fill_map = fb.set_index("candidate_label")[right_col].to_dict()
                    df[left_col] = df[left_col].where(df[left_col].notna(), df["candidate_label"].map(fill_map))

    # Merge Step 21 uncertainty / adsorption predictions
    step21_path = first_existing(STEP21_CANDIDATES)
    step21 = safe_read_csv(step21_path) if step21_path is not None else pd.DataFrame()
    step21 = standardize_candidate_columns(step21)
    if not step21.empty:
        keep_cols = [c for c in [
            "candidate_label",
            "pred_relaxed_adsorption_energy_eV",
            "pred_relaxed_adsorption_energy_std",
            "relaxed_adsorption_energy_eV",
            "adsorption_target_eV",
        ] if c in step21.columns]
        if keep_cols:
            df = merge_on_candidate_label(df, step21[keep_cols], prefix="step21_")

    # Merge Step 19 metadata
    df = merge_step19_metadata(df)

    # Merge Step 17 host-level evidence
    step17_host = build_step17_host_aggregate()
    if not step17_host.empty:
        df = df.merge(step17_host, on=["host_material_id", "host_formula"], how="left")

    # Identity columns
    df = standardize_candidate_columns(df)

    # Core scores from newer pipeline where possible
    df["net_score"] = pd.to_numeric(coalesce_num_cols(df, [
        "net_score",
        "step23_net_score",
    ], default=np.nan), errors="coerce")

    df["blade_score"] = pd.to_numeric(coalesce_num_cols(df, [
        "blade_score",
        "step23_blade_score",
    ], default=np.nan), errors="coerce")

    df["stability_quality_norm"] = pd.to_numeric(coalesce_num_cols(df, [
        "stability_quality_norm",
        "volume_stability_score",
        "tight_relax_quality",
    ], default=np.nan), errors="coerce")

    df["practicality_score"] = pd.to_numeric(coalesce_num_cols(df, [
        "practicality_score",
        "sweep_priority_score",
        "avg_site_priority_score",
    ], default=np.nan), errors="coerce")

    df["capture_strength_norm"] = pd.to_numeric(coalesce_num_cols(df, [
        "capture_strength_norm",
    ], default=np.nan), errors="coerce")

    df["selectivity_norm"] = pd.to_numeric(coalesce_num_cols(df, [
        "selectivity_norm",
    ], default=np.nan), errors="coerce")

    df["adsorption_quality_norm"] = pd.to_numeric(coalesce_num_cols(df, [
        "adsorption_quality_norm",
    ], default=np.nan), errors="coerce")

    df["used_adsorption_energy_eV"] = pd.to_numeric(coalesce_num_cols(df, [
        "used_adsorption_energy_eV",
        "step21_relaxed_adsorption_energy_eV",
        "step21_adsorption_target_eV",
        "step21_pred_relaxed_adsorption_energy_eV",
    ], default=np.nan), errors="coerce")

    df["used_activation_delta_A"] = pd.to_numeric(coalesce_num_cols(df, [
        "used_activation_delta_A",
        "max_delta_cf_bond_length_A",
        "step18_max_delta_cf_bond_length_A",
        "step18_delta_cf_bond_length_A",
    ], default=np.nan), errors="coerce")

    df["used_activation_probability"] = pd.to_numeric(coalesce_num_cols(df, [
        "used_activation_probability",
    ], default=np.nan), errors="coerce")

    df["composite_net_blade_score"] = pd.to_numeric(coalesce_num_cols(df, [
        "composite_net_blade_score",
    ], default=np.nan), errors="coerce")

    df["adsorption_net_score"] = pd.to_numeric(coalesce_num_cols(df, [
        "adsorption_net_score",
    ], default=np.nan), errors="coerce")

    # fill missing normalized quantities from evidence/raw values
    if df["capture_strength_norm"].notna().sum() == 0 and "step17_capture_raw_mean" in df.columns:
        df["capture_strength_norm"] = minmax_scale(coalesce_num_cols(df, ["step17_capture_raw_mean", "step17_capture_raw_max"], default=np.nan))
    df["capture_strength_norm"] = df["capture_strength_norm"].fillna(df["net_score"]).fillna(0.5)

    if df["selectivity_norm"].notna().sum() == 0 and "step17_selectivity_raw_mean" in df.columns:
        df["selectivity_norm"] = minmax_scale(coalesce_num_cols(df, ["step17_selectivity_raw_mean", "step17_selectivity_raw_max"], default=np.nan))
    df["selectivity_norm"] = df["selectivity_norm"].fillna(df["net_score"] * 0.90).fillna(0.5)

    if df["adsorption_quality_norm"].notna().sum() == 0:
        if df["used_adsorption_energy_eV"].notna().sum() > 0:
            df["adsorption_quality_norm"] = inverse_minmax_scale(df["used_adsorption_energy_eV"])
        else:
            df["adsorption_quality_norm"] = df["net_score"] * 0.95
    df["adsorption_quality_norm"] = df["adsorption_quality_norm"].fillna(0.5)

    if df["net_score"].notna().sum() == 0:
        df["net_score"] = (
            0.40 * df["capture_strength_norm"] +
            0.35 * df["selectivity_norm"] +
            0.25 * df["adsorption_quality_norm"]
        )
    df["net_score"] = df["net_score"].fillna(0.5)

    if df["used_activation_delta_A"].notna().sum() > 0:
        df["activation_delta_norm"] = minmax_scale(df["used_activation_delta_A"])
    else:
        df["activation_delta_norm"] = df["blade_score"]
    df["activation_delta_norm"] = df["activation_delta_norm"].fillna(0.5)

    if df["used_activation_probability"].notna().sum() == 0:
        # use actual Step18 activation evidence as conservative fallback
        step18_weak = pd.Series(False, index=df.index)
        if "step18_weak_activation_flag" in df.columns:
            step18_weak = df["step18_weak_activation_flag"].apply(safe_bool).fillna(False)
        df["used_activation_probability"] = np.where(step18_weak, 0.55, df["blade_score"] * 0.90)
    df["used_activation_probability"] = df["used_activation_probability"].fillna(0.5)

    if df["blade_score"].notna().sum() == 0:
        df["blade_score"] = (
            0.60 * df["activation_delta_norm"] +
            0.40 * df["used_activation_probability"]
        )
    df["blade_score"] = df["blade_score"].fillna(0.5)

    df["stability_quality_norm"] = df["stability_quality_norm"].fillna(0.60)
    df["practicality_score"] = df["practicality_score"].fillna(0.60)

    if df["composite_net_blade_score"].notna().sum() == 0:
        df["composite_net_blade_score"] = (
            0.35 * df["net_score"] +
            0.30 * df["blade_score"] +
            0.20 * df["stability_quality_norm"] +
            0.15 * df["practicality_score"]
        )
    df["composite_net_blade_score"] = df["composite_net_blade_score"].fillna(0.5)

    if df["adsorption_net_score"].notna().sum() == 0:
        df["adsorption_net_score"] = (
            0.55 * df["net_score"] +
            0.25 * df["stability_quality_norm"] +
            0.20 * df["practicality_score"]
        )
    df["adsorption_net_score"] = df["adsorption_net_score"].fillna(0.5)

    return df, source

def reactor_geometry():
    cross_section_m2 = math.pi * (INNER_DIAMETER_M / 2.0) ** 2
    reactor_volume_m3 = cross_section_m2 * REACTOR_LENGTH_M
    reactor_volume_L = reactor_volume_m3 * 1000.0
    void_volume_L = reactor_volume_L * BED_POROSITY
    illuminated_area_m2 = math.pi * INNER_DIAMETER_M * REACTOR_LENGTH_M * ILLUMINATED_FRACTION
    return {
        "cross_section_m2": cross_section_m2,
        "reactor_volume_L": reactor_volume_L,
        "void_volume_L": void_volume_L,
        "illuminated_area_m2": illuminated_area_m2,
    }

# ----------------------------
# LOAD CANDIDATES + EVIDENCE GATES
# ----------------------------
cand_df, source_used = build_candidate_table()

if cand_df.empty:
    save_empty_outputs("No usable Step 23 / Step 24 / Step 21 / Step 18 / Step 17 candidate table was found for Step 25.")
else:
    # Step 17 gate: earlier Net/selectivity evidence
    cand_df["step17_capture_norm_for_gate"] = cand_df["capture_strength_norm"].fillna(0.5)
    cand_df["step17_selectivity_norm_for_gate"] = cand_df["selectivity_norm"].fillna(0.5)
    cand_df["step17_evidence_source"] = np.where(
        cand_df.filter(regex="^step17_").notna().any(axis=1),
        "step17_files",
        "step23_net_fallback"
    )
    cand_df["step17_net_evidence_pass"] = (
        (cand_df["step17_capture_norm_for_gate"] >= MIN_STEP17_CAPTURE_NORM) &
        (cand_df["step17_selectivity_norm_for_gate"] >= MIN_STEP17_SELECTIVITY_NORM)
    )

    # Step 18 gate: actual Blade evidence
    step18_support = pd.Series(False, index=cand_df.index)
    if "activation_supported" in cand_df.columns:
        step18_support = step18_support | cand_df["activation_supported"].apply(safe_bool).fillna(False)
    for c in ["step18_weak_activation_flag", "step18_moderate_activation_flag", "step18_strong_activation_flag", "step18_best_bond_meaningful_activation_flag"]:
        if c in cand_df.columns:
            step18_support = step18_support | cand_df[c].apply(safe_bool).fillna(False)
    cand_df["step18_blade_evidence_pass"] = step18_support

    # Step 23 gate: ranking/adsorption evidence
    cand_df["step23_adsorption_supported"] = cand_df.get("adsorption_supported", pd.Series(False, index=cand_df.index)).apply(safe_bool).fillna(False)
    cand_df["step23_fully_validated"] = cand_df.get("fully_validated", pd.Series(False, index=cand_df.index)).apply(safe_bool).fillna(False)
    cand_df["step23_ranking_evidence_pass"] = (
        cand_df["step23_adsorption_supported"] &
        (
            (cand_df["composite_net_blade_score"] >= MIN_STEP23_COMPOSITE_SCORE) |
            (cand_df["adsorption_net_score"] >= MIN_STEP23_ADSORPTION_NET_SCORE)
        )
    )

    # Step 24 gate: actual adsorbate-system validation
    cand_df["step24_converged_tight"] = cand_df.get("step24_converged_tight", pd.Series(False, index=cand_df.index)).apply(safe_bool).fillna(False)
    cand_df["step24_dos_available"] = cand_df.get("step24_dos_available", pd.Series(False, index=cand_df.index)).apply(safe_bool).fillna(False)
    cand_df["step24_adsorbate_validation_present"] = cand_df["step24_step24_validation_score"].notna() if "step24_step24_validation_score" in cand_df.columns else False
    step24_state = coalesce_str_cols(cand_df, ["step24_step24_adsorption_state"], default="")
    cand_df["step24_validation_evidence_pass"] = (
        cand_df["step24_adsorbate_validation_present"] &
        step24_state.astype(str).str.lower().eq("adsorbed") &
        (pd.to_numeric(cand_df.get("step24_step24_validation_score", np.nan), errors="coerce") >= MIN_STEP24_VALIDATION_SCORE)
    )

    # Minimum entry versus evidence-backed entry
    cand_df["minimum_reactor_entry_pass"] = (
        cand_df["step17_net_evidence_pass"] &
        cand_df["step23_ranking_evidence_pass"]
    )

    # New split: adsorption-backed vs stricter bifunctional-backed
    cand_df["evidence_backed_adsorption_pass"] = (
        cand_df["minimum_reactor_entry_pass"] &
        cand_df["step23_adsorption_supported"] &
        cand_df["step24_validation_evidence_pass"]
    )
    cand_df["evidence_backed_bifunctional_pass"] = (
        cand_df["evidence_backed_adsorption_pass"] &
        cand_df["step18_blade_evidence_pass"]
    )
    cand_df["evidence_backed_pass"] = cand_df["evidence_backed_bifunctional_pass"] | cand_df["evidence_backed_adsorption_pass"]
    cand_df["exploratory_pass"] = (
        cand_df["minimum_reactor_entry_pass"] &
        ~cand_df["evidence_backed_adsorption_pass"]
    )

    cand_df["estimate_track"] = np.select(
        [
            cand_df["evidence_backed_bifunctional_pass"],
            cand_df["evidence_backed_adsorption_pass"],
            cand_df["exploratory_pass"],
        ],
        [
            "evidence_backed_bifunctional",
            "evidence_backed_adsorption",
            "exploratory",
        ],
        default="screened_out"
    )

    gate_report_cols = [
        "candidate_label", "host_formula", "host_material_id", "dopant", "facet", "pfas_label", "pose_label",
        "step17_net_evidence_pass", "step18_blade_evidence_pass", "step23_ranking_evidence_pass", "step24_validation_evidence_pass",
        "minimum_reactor_entry_pass", "evidence_backed_adsorption_pass", "evidence_backed_bifunctional_pass",
        "evidence_backed_pass", "exploratory_pass", "estimate_track",
        "step17_capture_norm_for_gate", "step17_selectivity_norm_for_gate",
        "composite_net_blade_score", "adsorption_net_score",
    ]
    gate_report_cols = [c for c in gate_report_cols if c in cand_df.columns]
    gate_report_df = cand_df[gate_report_cols].copy()
    gate_report_df.to_csv(GATE_REPORT_PATH, index=False)

    eligible_df = cand_df[cand_df["minimum_reactor_entry_pass"]].copy()
    if eligible_df.empty:
        save_empty_outputs("Step 25 found candidates, but none passed the minimum evidence threshold chain for reactor entry.")
    else:
        geom = reactor_geometry()

        # candidate-specific surface area assumption
        surface_factor = (
            0.50
            + 0.30 * eligible_df["practicality_score"].fillna(0.5)
            + 0.20 * pd.to_numeric(coalesce_num_cols(eligible_df, ["avg_site_priority_score"], default=0.5), errors="coerce").fillna(0.5)
        )
        eligible_df["effective_surface_area_m2_g"] = BASE_SURFACE_AREA_M2_G * surface_factor
        eligible_df["total_accessible_surface_area_m2"] = eligible_df["effective_surface_area_m2_g"] * CATALYST_MASS_G

        # uncertainty seed from evidence + model outputs
        ads_unc = pd.to_numeric(coalesce_num_cols(eligible_df, ["step21_pred_relaxed_adsorption_energy_std"], default=np.nan), errors="coerce")
        ads_unc_norm = minmax_scale(ads_unc).fillna(0.0)

        evidence_strength = (
            0.20 * eligible_df["step17_net_evidence_pass"].astype(float) +
            0.20 * eligible_df["step18_blade_evidence_pass"].astype(float) +
            0.25 * eligible_df["step23_ranking_evidence_pass"].astype(float) +
            0.25 * eligible_df["step24_validation_evidence_pass"].astype(float) +
            0.05 * eligible_df["step24_converged_tight"].astype(float) +
            0.05 * eligible_df["step24_dos_available"].astype(float)
        )

        uncertainty_frac = (
            0.30
            - 0.15 * evidence_strength
            + 0.10 * ads_unc_norm
            + 0.05 * (eligible_df["estimate_track"] == "exploratory").astype(float)
            - 0.03 * (eligible_df["estimate_track"] == "evidence_backed_adsorption").astype(float)
            - 0.05 * (eligible_df["estimate_track"] == "evidence_backed_bifunctional").astype(float)
        )
        eligible_df["reactor_uncertainty_frac"] = uncertainty_frac.clip(lower=MIN_UNCERTAINTY_FRAC, upper=MAX_UNCERTAINTY_FRAC)

        scenario_rows = []

        for _, row in eligible_df.iterrows():
            rowd = row.to_dict()
            ufrac = safe_float(rowd["reactor_uncertainty_frac"], 0.20)

            for flow_l_min in FLOW_RATE_L_MIN_SCENARIOS:
                for light_mw_cm2 in LIGHT_INTENSITY_MW_CM2_SCENARIOS:
                    flow_l_s = flow_l_min / 60.0
                    flow_l_h = flow_l_min * 60.0

                    residence_time_s = geom["void_volume_L"] / flow_l_s if flow_l_s > 0 else np.nan
                    residence_factor = 1.0 - np.exp(-residence_time_s / REFERENCE_RESIDENCE_TIME_S) if pd.notna(residence_time_s) else 0.5

                    irradiance_w_m2 = light_mw_cm2 * 10.0
                    light_power_w = irradiance_w_m2 * geom["illuminated_area_m2"]
                    light_exposure_proxy_j_l = (
                        light_power_w * residence_time_s / geom["void_volume_L"]
                        if pd.notna(residence_time_s) and geom["void_volume_L"] > 0
                        else np.nan
                    )
                    light_utilization_factor = (
                        1.0 - np.exp(-light_exposure_proxy_j_l / REFERENCE_LIGHT_EXPOSURE_J_L)
                        if pd.notna(light_exposure_proxy_j_l)
                        else 0.5
                    )

                    surface_area_factor = safe_float(rowd["effective_surface_area_m2_g"], BASE_SURFACE_AREA_M2_G) / REFERENCE_SURFACE_AREA_M2_G

                    # 1) adsorption capacity proxy
                    adsorption_capacity_proxy_mg_g = (
                        BASE_CAPACITY_SCALE_MG_G
                        * (0.25 + 0.75 * safe_float(rowd["capture_strength_norm"], 0.5))
                        * (0.25 + 0.75 * safe_float(rowd["selectivity_norm"], 0.5))
                        * (0.35 + 0.65 * surface_area_factor)
                        * (0.40 + 0.60 * safe_float(rowd["stability_quality_norm"], 0.6))
                    )
                    adsorption_capacity_total_mg = adsorption_capacity_proxy_mg_g * CATALYST_MASS_G

                    # 2) capture fraction per pass
                    capture_fraction_per_pass = (
                        (0.12 + 0.88 * safe_float(rowd["net_score"], 0.5))
                        * (0.30 + 0.70 * safe_float(rowd["selectivity_norm"], 0.5))
                        * residence_factor
                        * np.sqrt(max(surface_area_factor, 1e-8))
                    )
                    capture_fraction_per_pass = float(np.clip(capture_fraction_per_pass, 0.0, 0.995))

                    # 3) destruction fraction of captured PFAS
                    destruction_fraction_of_captured = (
                        (0.05 + 0.95 * safe_float(rowd["blade_score"], 0.5))
                        * (0.25 + 0.75 * light_utilization_factor)
                        * (0.40 + 0.60 * safe_float(rowd["stability_quality_norm"], 0.6))
                        * (0.20 + 0.80 * safe_float(rowd["used_activation_probability"], 0.5))
                        * (0.25 + 0.75 * residence_factor)
                    )
                    destruction_fraction_of_captured = float(np.clip(destruction_fraction_of_captured, 0.0, 0.995))

                    balance_score = 1.0 - abs(capture_fraction_per_pass - destruction_fraction_of_captured)
                    balance_score = float(np.clip(balance_score, 0.0, 1.0))

                    destruction_fraction_of_influent = capture_fraction_per_pass * destruction_fraction_of_captured
                    retained_fraction_on_bed = capture_fraction_per_pass * (1.0 - destruction_fraction_of_captured)
                    total_removed_fraction_proxy = capture_fraction_per_pass * (0.55 + 0.45 * destruction_fraction_of_captured)
                    total_removed_fraction_proxy = float(np.clip(total_removed_fraction_proxy, 0.0, 0.999))

                    influent_mg_l = PFAS_INFLUENT_UG_L / 1000.0
                    influent_mass_rate_mg_h = influent_mg_l * flow_l_h

                    destroyed_mass_rate_mg_h = influent_mass_rate_mg_h * destruction_fraction_of_influent
                    retained_mass_rate_mg_h = influent_mass_rate_mg_h * retained_fraction_on_bed

                    self_regen_factor = 1.0 + 3.0 * destruction_fraction_of_captured * balance_score
                    self_regen_factor = float(np.clip(self_regen_factor, 1.0, MAX_SELF_REGEN_MULTIPLIER))
                    effective_working_capacity_mg = adsorption_capacity_total_mg * self_regen_factor

                    if retained_mass_rate_mg_h > 1e-12:
                        breakthrough_time_h = effective_working_capacity_mg / retained_mass_rate_mg_h
                    else:
                        breakthrough_time_h = np.inf

                    regeneration_cycles_proxy = (
                        5.0
                        + 195.0
                        * (0.45 + 0.55 * safe_float(rowd["stability_quality_norm"], 0.6))
                        * (0.35 + 0.65 * destruction_fraction_of_captured)
                        * (0.35 + 0.65 * safe_float(rowd["selectivity_norm"], 0.5))
                    )

                    sustainable_throughput_l_day = (
                        flow_l_min * 60.0 * 24.0
                        * total_removed_fraction_proxy
                        * (0.50 + 0.50 * safe_float(rowd["practicality_score"], 0.6))
                    )

                    scenario_rows.append({
                        "candidate_label": rowd.get("candidate_label", ""),
                        "host_formula": rowd.get("host_formula", ""),
                        "host_material_id": rowd.get("host_material_id", ""),
                        "dopant": rowd.get("dopant", ""),
                        "facet": rowd.get("facet", ""),
                        "pfas_label": rowd.get("pfas_label", ""),
                        "pose_label": rowd.get("pose_label", ""),
                        "source_used": source_used,
                        "estimate_track": rowd.get("estimate_track", ""),
                        "minimum_reactor_entry_pass": bool(rowd.get("minimum_reactor_entry_pass", False)),
                        "evidence_backed_pass": bool(rowd.get("evidence_backed_pass", False)),
                        "exploratory_pass": bool(rowd.get("exploratory_pass", False)),
                        "step17_net_evidence_pass": bool(rowd.get("step17_net_evidence_pass", False)),
                        "step18_blade_evidence_pass": bool(rowd.get("step18_blade_evidence_pass", False)),
                        "step23_ranking_evidence_pass": bool(rowd.get("step23_ranking_evidence_pass", False)),
                        "step24_validation_evidence_pass": bool(rowd.get("step24_validation_evidence_pass", False)),
                        "reactor_uncertainty_frac": ufrac,

                        "flow_rate_L_min": flow_l_min,
                        "light_intensity_mW_cm2": light_mw_cm2,
                        "reactor_length_m": REACTOR_LENGTH_M,
                        "inner_diameter_m": INNER_DIAMETER_M,
                        "reactor_volume_L": geom["reactor_volume_L"],
                        "void_volume_L": geom["void_volume_L"],
                        "illuminated_area_m2": geom["illuminated_area_m2"],
                        "residence_time_s": residence_time_s,
                        "light_power_W": light_power_w,
                        "light_exposure_proxy_J_L": light_exposure_proxy_j_l,
                        "light_utilization_factor": light_utilization_factor,

                        "catalyst_mass_g": CATALYST_MASS_G,
                        "effective_surface_area_m2_g": rowd["effective_surface_area_m2_g"],
                        "total_accessible_surface_area_m2": rowd["total_accessible_surface_area_m2"],

                        "net_score": safe_float(rowd["net_score"], 0.5),
                        "blade_score": safe_float(rowd["blade_score"], 0.5),
                        "stability_quality_norm": safe_float(rowd["stability_quality_norm"], 0.6),
                        "practicality_score": safe_float(rowd["practicality_score"], 0.6),
                        "capture_strength_norm": safe_float(rowd["capture_strength_norm"], 0.5),
                        "selectivity_norm": safe_float(rowd["selectivity_norm"], 0.5),
                        "adsorption_quality_norm": safe_float(rowd["adsorption_quality_norm"], 0.5),
                        "used_activation_probability": safe_float(rowd["used_activation_probability"], 0.5),
                        "used_activation_delta_A": safe_float(rowd.get("used_activation_delta_A", np.nan), np.nan),

                        "adsorption_capacity_proxy_mg_g": adsorption_capacity_proxy_mg_g,
                        "adsorption_capacity_total_mg": adsorption_capacity_total_mg,
                        "capture_fraction_per_pass": capture_fraction_per_pass,
                        "destruction_fraction_of_captured": destruction_fraction_of_captured,
                        "destruction_fraction_of_influent": destruction_fraction_of_influent,
                        "retained_fraction_on_bed": retained_fraction_on_bed,
                        "capture_destruction_balance": balance_score,
                        "influent_mass_rate_mg_h": influent_mass_rate_mg_h,
                        "destroyed_mass_rate_mg_h": destroyed_mass_rate_mg_h,
                        "retained_mass_rate_mg_h": retained_mass_rate_mg_h,
                        "self_regeneration_factor": self_regen_factor,
                        "effective_working_capacity_mg": effective_working_capacity_mg,
                        "breakthrough_time_h": breakthrough_time_h,
                        "regeneration_cycles_proxy": regeneration_cycles_proxy,
                        "sustainable_throughput_L_day": sustainable_throughput_l_day,
                        "total_removed_fraction_proxy": total_removed_fraction_proxy,
                    })

        scenario_df = pd.DataFrame(scenario_rows)

        track_order_map = {
            "evidence_backed_bifunctional": 0,
            "evidence_backed_adsorption": 1,
            "exploratory": 2,
            "screened_out": 3,
        }
        scenario_df["estimate_track_order"] = scenario_df["estimate_track"].map(track_order_map).fillna(9)

        # final reactor score
        scenario_df["capacity_norm"] = minmax_scale(scenario_df["adsorption_capacity_proxy_mg_g"])
        finite_breakthrough = scenario_df["breakthrough_time_h"].replace([np.inf, -np.inf], np.nan)
        if finite_breakthrough.notna().sum() > 0:
            fill_breakthrough = finite_breakthrough.max()
            scenario_df["breakthrough_norm"] = minmax_scale(finite_breakthrough.fillna(fill_breakthrough))
        else:
            scenario_df["breakthrough_norm"] = 0.5
        scenario_df["regen_norm"] = minmax_scale(scenario_df["regeneration_cycles_proxy"])
        scenario_df["removal_norm"] = minmax_scale(scenario_df["total_removed_fraction_proxy"])
        scenario_df["balance_norm"] = minmax_scale(scenario_df["capture_destruction_balance"])
        scenario_df["throughput_norm"] = minmax_scale(scenario_df["sustainable_throughput_L_day"])

        scenario_df["reactor_level_score"] = (
            W_REMOVAL * scenario_df["removal_norm"].fillna(0.5) +
            W_BREAKTHROUGH * scenario_df["breakthrough_norm"].fillna(0.5) +
            W_REGEN * scenario_df["regen_norm"].fillna(0.5) +
            W_CAPACITY * scenario_df["capacity_norm"].fillna(0.5) +
            W_BALANCE * scenario_df["balance_norm"].fillna(0.5) +
            W_PRACTICAL * scenario_df["practicality_score"].fillna(0.6)
        )

        # uncertainty bands
        scenario_df["total_removed_fraction_proxy_lower"] = (scenario_df["total_removed_fraction_proxy"] * (1.0 - scenario_df["reactor_uncertainty_frac"])).clip(lower=0.0)
        scenario_df["total_removed_fraction_proxy_upper"] = (scenario_df["total_removed_fraction_proxy"] * (1.0 + scenario_df["reactor_uncertainty_frac"])).clip(upper=0.999)
        scenario_df["breakthrough_time_h_lower"] = scenario_df["breakthrough_time_h"] * (1.0 - scenario_df["reactor_uncertainty_frac"])
        scenario_df["breakthrough_time_h_upper"] = scenario_df["breakthrough_time_h"] * (1.0 + scenario_df["reactor_uncertainty_frac"])
        scenario_df["sustainable_throughput_L_day_lower"] = scenario_df["sustainable_throughput_L_day"] * (1.0 - scenario_df["reactor_uncertainty_frac"])
        scenario_df["sustainable_throughput_L_day_upper"] = scenario_df["sustainable_throughput_L_day"] * (1.0 + scenario_df["reactor_uncertainty_frac"])
        scenario_df["reactor_level_score_lower"] = (scenario_df["reactor_level_score"] - 0.5 * scenario_df["reactor_uncertainty_frac"]).clip(lower=0.0)
        scenario_df["reactor_level_score_upper"] = (scenario_df["reactor_level_score"] + 0.5 * scenario_df["reactor_uncertainty_frac"]).clip(upper=1.0)

        scenario_df = scenario_df.sort_values(
            ["estimate_track_order", "reactor_level_score", "total_removed_fraction_proxy", "breakthrough_time_h"],
            ascending=[True, False, False, False]
        ).reset_index(drop=True)

        # baseline tables
        baseline_df = scenario_df[
            (scenario_df["flow_rate_L_min"] == BASELINE_FLOW_L_MIN) &
            (scenario_df["light_intensity_mW_cm2"] == BASELINE_LIGHT_MW_CM2)
        ].copy()

        exploratory_baseline_df = baseline_df[baseline_df["estimate_track"] == "exploratory"].copy()
        exploratory_baseline_df = exploratory_baseline_df.sort_values(
            ["reactor_level_score", "reactor_level_score_lower"],
            ascending=[False, False]
        ).reset_index(drop=True)
        exploratory_baseline_df["baseline_rank"] = np.arange(1, len(exploratory_baseline_df) + 1)

        evidence_backed_adsorption_baseline_df = baseline_df[baseline_df["estimate_track"] == "evidence_backed_adsorption"].copy()
        evidence_backed_adsorption_baseline_df = evidence_backed_adsorption_baseline_df.sort_values(
            ["reactor_level_score", "reactor_level_score_lower"],
            ascending=[False, False]
        ).reset_index(drop=True)
        evidence_backed_adsorption_baseline_df["baseline_rank"] = np.arange(1, len(evidence_backed_adsorption_baseline_df) + 1)

        evidence_backed_bifunctional_baseline_df = baseline_df[baseline_df["estimate_track"] == "evidence_backed_bifunctional"].copy()
        evidence_backed_bifunctional_baseline_df = evidence_backed_bifunctional_baseline_df.sort_values(
            ["reactor_level_score", "reactor_level_score_lower"],
            ascending=[False, False]
        ).reset_index(drop=True)
        evidence_backed_bifunctional_baseline_df["baseline_rank"] = np.arange(1, len(evidence_backed_bifunctional_baseline_df) + 1)

        # compatibility aliases
        if not evidence_backed_bifunctional_baseline_df.empty:
            evidence_baseline_df = evidence_backed_bifunctional_baseline_df.copy()
            baseline_rank_df = evidence_backed_bifunctional_baseline_df.copy()
        elif not evidence_backed_adsorption_baseline_df.empty:
            evidence_baseline_df = evidence_backed_adsorption_baseline_df.copy()
            baseline_rank_df = evidence_backed_adsorption_baseline_df.copy()
        else:
            evidence_baseline_df = pd.DataFrame(columns=baseline_df.columns)
            baseline_rank_df = exploratory_baseline_df.copy()

        # best scenario per candidate
        best_scenario_df = (
            scenario_df.sort_values(
                ["candidate_label", "reactor_level_score"],
                ascending=[True, False]
            )
            .groupby("candidate_label", as_index=False)
            .head(1)
            .sort_values(["estimate_track_order", "reactor_level_score"], ascending=[True, False])
            .reset_index(drop=True)
        )
        best_scenario_df["best_scenario_rank"] = np.arange(1, len(best_scenario_df) + 1)

        summary_df = (
            scenario_df.groupby(
                ["host_formula", "host_material_id", "dopant", "facet", "estimate_track", "estimate_track_order"],
                as_index=False
            )
            .agg(
                n_scenarios=("candidate_label", "size"),
                best_reactor_score=("reactor_level_score", "max"),
                best_reactor_score_lower=("reactor_level_score_lower", "max"),
                mean_reactor_score=("reactor_level_score", "mean"),
                best_breakthrough_h=("breakthrough_time_h", "max"),
                mean_capacity_mg_g=("adsorption_capacity_proxy_mg_g", "mean"),
                mean_cycles=("regeneration_cycles_proxy", "mean"),
                mean_removed_fraction=("total_removed_fraction_proxy", "mean"),
                mean_sustainable_throughput_L_day=("sustainable_throughput_L_day", "mean"),
            )
            .sort_values(
                ["estimate_track_order", "best_reactor_score", "best_breakthrough_h", "mean_removed_fraction"],
                ascending=[True, False, False, False]
            )
            .reset_index(drop=True)
        )

        # save
        scenario_df.to_csv(SCENARIO_TABLE_PATH, index=False)
        exploratory_baseline_df.to_csv(EXPLORATORY_BASELINE_PATH, index=False)
        evidence_backed_adsorption_baseline_df.to_csv(EVIDENCE_BACKED_ADSORPTION_BASELINE_PATH, index=False)
        evidence_backed_bifunctional_baseline_df.to_csv(EVIDENCE_BACKED_BIFUNCTIONAL_BASELINE_PATH, index=False)
        evidence_baseline_df.to_csv(EVIDENCE_BASED_BASELINE_PATH, index=False)
        baseline_rank_df.to_csv(BASELINE_RANKING_PATH, index=False)
        best_scenario_df.to_csv(BEST_SCENARIO_PATH, index=False)
        summary_df.to_csv(SUMMARY_PATH, index=False)

        assumptions = {
            "geometry": {
                "reactor_length_m": REACTOR_LENGTH_M,
                "inner_diameter_m": INNER_DIAMETER_M,
                "bed_porosity": BED_POROSITY,
                "illuminated_fraction": ILLUMINATED_FRACTION,
            },
            "surface_and_catalyst": {
                "catalyst_mass_g": CATALYST_MASS_G,
                "base_surface_area_m2_g": BASE_SURFACE_AREA_M2_G,
                "reference_surface_area_m2_g": REFERENCE_SURFACE_AREA_M2_G,
            },
            "influent": {
                "pfas_influent_ug_L": PFAS_INFLUENT_UG_L,
            },
            "scenarios": {
                "flow_rate_L_min": FLOW_RATE_L_MIN_SCENARIOS,
                "light_intensity_mW_cm2": LIGHT_INTENSITY_MW_CM2_SCENARIOS,
                "baseline_flow_L_min": BASELINE_FLOW_L_MIN,
                "baseline_light_mW_cm2": BASELINE_LIGHT_MW_CM2,
            },
            "evidence_thresholds": {
                "min_step17_capture_norm": MIN_STEP17_CAPTURE_NORM,
                "min_step17_selectivity_norm": MIN_STEP17_SELECTIVITY_NORM,
                "min_step23_composite_score": MIN_STEP23_COMPOSITE_SCORE,
                "min_step23_adsorption_net_score": MIN_STEP23_ADSORPTION_NET_SCORE,
                "min_step24_validation_score": MIN_STEP24_VALIDATION_SCORE,
            },
            "score_weights": {
                "removal": W_REMOVAL,
                "breakthrough": W_BREAKTHROUGH,
                "regeneration": W_REGEN,
                "capacity": W_CAPACITY,
                "balance": W_BALANCE,
                "practicality": W_PRACTICAL,
            },
            "notes": [
                "Evidence-backed bifunctional estimates require the full threshold chain from Steps 17/18/23/24.",
                "Evidence-backed adsorption estimates require strong Step23 adsorption support plus Step24 adsorbate-system validation, even if Blade evidence remains incomplete.",
                "Exploratory estimates still require minimum Step17 + Step23 entry gates, but do not satisfy an evidence-backed track.",
                "Uncertainty bands widen when evidence is weaker or model-side uncertainty is larger.",
                "These remain engineering proxies, not experimental guarantees."
            ]
        }

        with open(ASSUMPTIONS_PATH, "w", encoding="utf-8") as f:
            json.dump(assumptions, f, indent=2)

        write_status(
            "Step 25 completed successfully. "
            f"Base source: {source_used} | "
            f"Candidates considered: {cand_df['candidate_label'].nunique()} | "
            f"Eligible reactor candidates: {eligible_df['candidate_label'].nunique()} | "
            f"Evidence-backed bifunctional baseline rows: {len(evidence_backed_bifunctional_baseline_df)} | "
            f"Evidence-backed adsorption baseline rows: {len(evidence_backed_adsorption_baseline_df)} | "
            f"Exploratory baseline rows: {len(exploratory_baseline_df)}"
        )

        print("\nSaved:")
        print(" -", SCENARIO_TABLE_PATH)
        print(" -", EXPLORATORY_BASELINE_PATH)
        print(" -", EVIDENCE_BACKED_ADSORPTION_BASELINE_PATH)
        print(" -", EVIDENCE_BACKED_BIFUNCTIONAL_BASELINE_PATH)
        print(" -", EVIDENCE_BASED_BASELINE_PATH)
        print(" -", BASELINE_RANKING_PATH)
        print(" -", BEST_SCENARIO_PATH)
        print(" -", SUMMARY_PATH)
        print(" -", GATE_REPORT_PATH)
        print(" -", ASSUMPTIONS_PATH)
        print(" -", STATUS_PATH)

        print("\nTop evidence-backed baseline reactor candidates:")
        evidence_show_cols = [
            "baseline_rank",
            "candidate_label",
            "host_formula",
            "dopant",
            "pfas_label",
            "facet",
            "flow_rate_L_min",
            "light_intensity_mW_cm2",
            "adsorption_capacity_proxy_mg_g",
            "regeneration_cycles_proxy",
            "capture_destruction_balance",
            "breakthrough_time_h",
            "breakthrough_time_h_lower",
            "breakthrough_time_h_upper",
            "total_removed_fraction_proxy",
            "total_removed_fraction_proxy_lower",
            "total_removed_fraction_proxy_upper",
            "reactor_level_score",
            "reactor_level_score_lower",
            "reactor_level_score_upper",
        ]
        evidence_show_cols = [c for c in evidence_show_cols if c in evidence_baseline_df.columns]
        display(evidence_baseline_df[evidence_show_cols].head(30) if not evidence_baseline_df.empty else evidence_baseline_df)

        print("\nTop exploratory baseline reactor candidates:")
        expl_show_cols = evidence_show_cols.copy()
        expl_show_cols = [c for c in expl_show_cols if c in exploratory_baseline_df.columns]
        display(exploratory_baseline_df[expl_show_cols].head(30) if not exploratory_baseline_df.empty else exploratory_baseline_df)

        print("\nBest scenario for each candidate:")
        best_show_cols = [
            "best_scenario_rank",
            "candidate_label",
            "estimate_track",
            "host_formula",
            "dopant",
            "pfas_label",
            "flow_rate_L_min",
            "light_intensity_mW_cm2",
            "residence_time_s",
            "light_exposure_proxy_J_L",
            "adsorption_capacity_proxy_mg_g",
            "breakthrough_time_h",
            "total_removed_fraction_proxy",
            "reactor_level_score",
            "reactor_level_score_lower",
            "reactor_level_score_upper",
        ]
        best_show_cols = [c for c in best_show_cols if c in best_scenario_df.columns]
        display(best_scenario_df[best_show_cols].head(30))

        print("\nSummary by host / dopant:")
        display(summary_df.head(30))

        try:
            # evidence-backed plots
            if not evidence_backed_bifunctional_baseline_df.empty:
                plot_df = evidence_backed_bifunctional_baseline_df.head(15).copy().sort_values("reactor_level_score", ascending=True)
                plt.figure(figsize=(10, 6))
                plt.barh(plot_df["candidate_label"], plot_df["reactor_level_score"])
                plt.xlabel("Reactor-level score")
                plt.ylabel("Candidate")
                plt.title("Top evidence-backed bifunctional baseline reactor candidates")
                plt.tight_layout()
                plt.savefig(PLOTS_DIR / "step25_top_evidence_backed_bifunctional_baseline_candidates.png", dpi=220, bbox_inches="tight")
                plt.show()

            if not evidence_backed_adsorption_baseline_df.empty:
                plot_df = evidence_backed_adsorption_baseline_df.head(15).copy().sort_values("reactor_level_score", ascending=True)
                plt.figure(figsize=(10, 6))
                plt.barh(plot_df["candidate_label"], plot_df["reactor_level_score"])
                plt.xlabel("Reactor-level score")
                plt.ylabel("Candidate")
                plt.title("Top evidence-backed adsorption baseline reactor candidates")
                plt.tight_layout()
                plt.savefig(PLOTS_DIR / "step25_top_evidence_backed_adsorption_baseline_candidates.png", dpi=220, bbox_inches="tight")
                plt.show()

            if not exploratory_baseline_df.empty:
                plot_df = exploratory_baseline_df.head(15).copy().sort_values("reactor_level_score", ascending=True)
                plt.figure(figsize=(10, 6))
                plt.barh(plot_df["candidate_label"], plot_df["reactor_level_score"])
                plt.xlabel("Reactor-level score")
                plt.ylabel("Candidate")
                plt.title("Top exploratory baseline reactor candidates")
                plt.tight_layout()
                plt.savefig(PLOTS_DIR / "step25_top_exploratory_baseline_candidates.png", dpi=220, bbox_inches="tight")
                plt.show()

            plt.figure(figsize=(8, 6))
            for track in ["evidence_backed_bifunctional", "evidence_backed_adsorption", "exploratory"]:
                sub = best_scenario_df[best_scenario_df["estimate_track"] == track]
                if not sub.empty:
                    plt.scatter(sub["breakthrough_time_h"], sub["total_removed_fraction_proxy"], label=track)
            plt.xlabel("Breakthrough time proxy (h)")
            plt.ylabel("Total removed fraction proxy")
            plt.title("Reactor tradeoff: longevity vs removal")
            plt.legend()
            plt.tight_layout()
            plt.savefig(PLOTS_DIR / "step25_breakthrough_vs_removal.png", dpi=220, bbox_inches="tight")
            plt.show()

        except Exception as e:
            print(f"[INFO] Plotting skipped: {e}")



"""
STEP 26) UNIFIED MULTITASK PFAS NET + BLADE GNN

Why this rewrite exists
- The older GNN step was adsorption-only.
- This rewrite keeps the strong parts of the current Step 21/26 setup
  (group-aware splits, graph featurization, CHGNet foundation embeddings,
  descriptor augmentation, ensemble uncertainty, Colab/Drive path handling),
  but extends the model so it can learn the full bifunctional story:
    1) NET  -> PFAS capture / adsorption
    2) NET  -> PFAS-vs-competitor selectivity
    3) BLADE -> C-F bond activation / bond weakening
    4) Joint composite ranking for downstream screening

What this script tries to do
- Build one master table from existing project outputs.
- Use real slab+PFAS structures from earlier steps.
- Train a shared graph encoder with multiple task heads when PyTorch Geometric
  is available.
- Fall back to CHGNet/foundation-embedding + classical MLP models when a real
  graph GNN is not available.
- Save both per-task predictions and a final composite ranking that the later
  steps can consume.

Expected upstream inputs (uses any that exist)
- Step 14: surface_pfas_placement_metadata.csv
- Step 15: pfas_pair_selectivity_table.csv (preferred) or related pair/selectivity tables
- Step 16: relaxed_surface_pfas_metadata.csv (optional but preferred for geometry)
- Step 17: step17_adsorption_energy_all_poses.csv (required for adsorption labels)
- Step 18: cf_bond_activation_summary.csv or cf_bond_activation_candidate_summary.csv
- Step 20: step20_master_descriptor_table.csv (optional)
- Step 24: step24_validation_summary.csv (optional evidence boost only)

Main outputs
- results/step21_unified_multitask_gnn/step21_multitask_training_table.csv
- results/step21_unified_multitask_gnn/step21_multitask_split_assignments.csv
- results/step21_unified_multitask_gnn/step21_multitask_graph_metadata.csv
- results/step21_unified_multitask_gnn/step21_multitask_foundation_embedding_metadata.csv
- results/step21_unified_multitask_gnn/step21_multitask_aux_feature_report.csv
- results/step21_unified_multitask_gnn/step21_multitask_metrics_by_task_and_split.csv
- results/step21_unified_multitask_gnn/step21_multitask_prediction_error_table.csv
- results/step21_unified_multitask_gnn/step21_multitask_predictions_all_candidates.csv
- results/step21_unified_multitask_gnn/step21_multitask_predictions_untested_candidates.csv
- results/step21_unified_multitask_gnn/step21_multitask_predictions_best_pose_per_surface_pfas.csv
- results/step21_unified_multitask_gnn/step21_multitask_candidate_summary.csv
- results/step21_unified_multitask_gnn/step21_multitask_composite_ranking.csv
- results/step21_unified_multitask_gnn/step21_multitask_top_bifunctional_candidates.csv
- results/step21_unified_multitask_gnn/plots/*.png
- results/step21_unified_multitask_gnn/models/*
- results/step21_unified_multitask_gnn/step21_multitask_status.txt

Design notes
- This script still does NOT claim final destruction proof by itself.
- It upgrades the ML screening step so the model is not limited to adsorption only.
- Downstream physics validation / DOS / reactor steps still matter.
"""

import copy
import json
import math
import os
import random
import re
import subprocess
import sys
import time
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

warnings.filterwarnings("ignore")


# ============================================================
# CONFIG
# ============================================================
RANDOM_SEEDS = [11, 23, 37, 41, 59]

TEST_GROUP_FRACTION = 0.20
VAL_GROUP_FRACTION = 0.20
MIN_GROUPS_FOR_SPLIT = 8
MIN_ROWS_FOR_ANY_MODEL = 24

TARGET_EADS_CENTER_EV = -1.50
TOO_WEAK_LIMIT_EV = -0.50
TOO_STICKY_LIMIT_EV = -3.00

SELECTIVITY_POSITIVE_THRESHOLD = 0.0
ACTIVATION_MEANINGFUL_DELTA_A = 0.06
ACTIVATION_STRONG_FINAL_CF_A = 1.40

GRAPH_CUTOFF_A = 5.5
GRAPH_MAX_NEIGHBORS_PER_ATOM = 24
VACUUM_PADDING_A = 12.0
MIN_RELAXED_COVERAGE_FOR_PRIMARY = 0.80

MAX_AUX_FEATURES = 80
AUX_MIN_NON_NULL_FRAC = 0.25
AUX_MIN_STD = 1e-12

USE_CHGNET_FOUNDATION_EMBEDDINGS = True
MAX_FOUNDATION_DIM = 256

TRAIN_EPOCHS = 280
BATCH_SIZE = 8
LEARNING_RATE = 2e-4
WEIGHT_DECAY = 1e-4
EARLY_STOPPING_PATIENCE = 40
HIDDEN_DIM = 112
N_GNN_LAYERS = 3
DROPOUT = 0.15

LOSS_WEIGHTS = {
    "ads_reg": 1.00,
    "ads_balanced_cls": 0.40,
    "sel_reg": 0.60,
    "sel_cls": 0.35,
    "act_reg": 0.70,
    "act_cls": 0.50,
}

COMPOSITE_WEIGHTS = {
    "net_adsorption": 0.35,
    "net_selectivity": 0.25,
    "blade_activation": 0.25,
    "evidence": 0.10,
    "uncertainty_penalty": 0.05,
}


# ============================================================
# INSTALL / IMPORT HELPERS
# ============================================================
def ensure_import(module_name: str, pip_name: Optional[str] = None) -> None:
    try:
        __import__(module_name)
    except Exception:
        target = pip_name or module_name
        print(f"Installing {target} ...")
        subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", target])
        __import__(module_name)


ensure_import("numpy")
ensure_import("pandas")
ensure_import("joblib")
ensure_import("sklearn")
ensure_import("ase")
ensure_import("pymatgen")
ensure_import("matplotlib")
ensure_import("torch")

try:
    ensure_import("torch_geometric")
    HAS_PYG = True
except Exception:
    HAS_PYG = False

try:
    ensure_import("chgnet")
    HAS_CHGNET = True
except Exception:
    HAS_CHGNET = False

import joblib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
from ase import Atoms
from ase.io import read as ase_read
from ase.neighborlist import neighbor_list, natural_cutoffs
from pymatgen.core import Element, Lattice, Structure
from pymatgen.io.ase import AseAtomsAdaptor
from sklearn.impute import SimpleImputer
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    f1_score,
    mean_absolute_error,
    mean_squared_error,
    precision_recall_fscore_support,
    r2_score,
    roc_auc_score,
)
from sklearn.model_selection import GroupShuffleSplit
from sklearn.neural_network import MLPClassifier, MLPRegressor
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

if HAS_PYG:
    from torch_geometric.data import Data
    from torch_geometric.loader import DataLoader
    from torch_geometric.nn import BatchNorm, GINEConv, global_max_pool, global_mean_pool

if HAS_CHGNET:
    try:
        from chgnet.model import CHGNet
    except Exception:
        from chgnet.model.model import CHGNet


# ============================================================
# GENERAL HELPERS
# ============================================================
def set_global_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def first_existing(paths: Sequence[Path]) -> Optional[Path]:
    for p in paths:
        p = Path(p)
        if p.exists():
            return p.resolve()
    return None


def first_existing_file(paths: Sequence[Path]) -> Optional[Path]:
    for p in paths:
        p = Path(p)
        if p.exists() and p.stat().st_size > 0:
            return p.resolve()
    return None


def safe_read_csv(path: Optional[Path]) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame()
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path)
    except Exception:
        return pd.DataFrame()


def safe_text(x) -> str:
    if x is None:
        return ""
    try:
        if pd.isna(x):
            return ""
    except Exception:
        pass
    return str(x)


def sanitize_name(text) -> str:
    txt = safe_text(text)
    txt = re.sub(r"[^A-Za-z0-9._-]+", "_", txt)
    txt = re.sub(r"_+", "_", txt).strip("_.")
    return txt or "item"


def write_status(path: Path, text: str) -> None:
    path.write_text(text.strip() + "\n", encoding="utf-8")


def mse_rmse(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    return float(np.sqrt(mean_squared_error(y_true, y_pred)))


def clamp01(x):
    return np.clip(np.asarray(x, dtype=float), 0.0, 1.0)


def minmax01(series: pd.Series) -> pd.Series:
    s = pd.to_numeric(series, errors="coerce")
    if s.notna().sum() == 0:
        return pd.Series(np.nan, index=s.index)
    smin = float(s.min())
    smax = float(s.max())
    if not np.isfinite(smin) or not np.isfinite(smax) or abs(smax - smin) < 1e-12:
        return pd.Series(0.5, index=s.index)
    return (s - smin) / (smax - smin)


def sigmoid(x):
    x = np.asarray(x, dtype=float)
    return 1.0 / (1.0 + np.exp(-x))


def safe_auc(y_true: np.ndarray, y_prob: np.ndarray) -> float:
    try:
        if len(np.unique(y_true)) < 2:
            return np.nan
        return float(roc_auc_score(y_true, y_prob))
    except Exception:
        return np.nan


def safe_ap(y_true: np.ndarray, y_prob: np.ndarray) -> float:
    try:
        if len(np.unique(y_true)) < 2:
            return np.nan
        return float(average_precision_score(y_true, y_prob))
    except Exception:
        return np.nan


def default_prob_from_margin(x):
    return sigmoid(np.asarray(x, dtype=float))


def regression_metric_row(y_true: np.ndarray, y_pred: np.ndarray, task_name: str, split_name: str, seed_label: str, n_groups: int, backend: str) -> Dict:
    row = {
        "task": task_name,
        "task_type": "regression",
        "model_backend": backend,
        "split": split_name,
        "seed_label": seed_label,
        "n_rows": int(len(y_true)),
        "n_groups": int(n_groups),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "rmse": mse_rmse(y_true, y_pred),
        "r2": float(r2_score(y_true, y_pred)) if len(np.unique(y_true)) > 1 else np.nan,
    }
    return row


def classification_metric_row(y_true: np.ndarray, y_prob: np.ndarray, task_name: str, split_name: str, seed_label: str, n_groups: int, backend: str, threshold: float = 0.5) -> Dict:
    y_true = np.asarray(y_true).astype(int)
    y_prob = np.asarray(y_prob, dtype=float)
    y_pred = (y_prob >= threshold).astype(int)
    pr, rc, f1, _ = precision_recall_fscore_support(y_true, y_pred, average="binary", zero_division=0)
    return {
        "task": task_name,
        "task_type": "classification",
        "model_backend": backend,
        "split": split_name,
        "seed_label": seed_label,
        "n_rows": int(len(y_true)),
        "n_groups": int(n_groups),
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "precision": float(pr),
        "recall": float(rc),
        "f1": float(f1),
        "auroc": safe_auc(y_true, y_prob),
        "average_precision": safe_ap(y_true, y_prob),
    }


# ============================================================
# DRIVE / PATH DISCOVERY
# ============================================================
def try_mount_google_drive() -> None:
    try:
        from google.colab import drive  # type: ignore
        drive_root = Path("/content/drive")
        if not drive_root.exists():
            drive.mount("/content/drive", force_remount=False)
    except Exception:
        pass


def candidate_drive_roots() -> List[Path]:
    roots: List[Path] = []
    env_hint = os.environ.get("STOCKHOLM_RESULTS_ROOT", "").strip()
    if env_hint:
        roots.append(Path(env_hint))

    roots.extend([
        Path("/content/drive/MyDrive/Stockholm Results from Code"),
        Path("/content/drive/My Drive/Stockholm Results from Code"),
        Path("/content/drive/MyDrive/Stockholm_Results_from_Code"),
        Path("/content/drive/My Drive/Stockholm_Results_from_Code"),
        Path("/content/drive/MyDrive/Stockholm Results from Code/results"),
        Path("/content/drive/My Drive/Stockholm Results from Code/results"),
        Path("/content/drive/MyDrive/Stockholm_Results_from_Code/results"),
        Path("/content/drive/My Drive/Stockholm_Results_from_Code/results"),
    ])
    return roots


def normalize_candidate_results_dir(p: Path) -> Optional[Path]:
    if not p.exists():
        return None
    p = p.resolve()

    if (p / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv").exists():
        return p
    if (p / "results" / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv").exists():
        return (p / "results").resolve()
    if p.name == "surface_pfas_placements" and (p / "surface_pfas_placement_metadata.csv").exists():
        return p.parent.resolve()
    return None


def find_results_dir() -> Path:
    try_mount_google_drive()
    cwd = Path(".").resolve()

    for p in candidate_drive_roots():
        hit = normalize_candidate_results_dir(p)
        if hit is not None:
            return hit

    candidates = [
        Path("/content/results"),
        cwd / "results",
        cwd.parent / "results",
    ]
    hit = first_existing(candidates)
    if hit is not None:
        return hit

    search_roots = [
        Path("/content/drive/MyDrive"),
        Path("/content/drive/My Drive"),
        Path("/content"),
        cwd,
        cwd.parent,
    ]
    seen = set()
    for root in search_roots:
        try:
            root = root.resolve()
        except Exception:
            continue
        if root in seen or not root.exists():
            continue
        seen.add(root)
        try:
            for p in root.rglob("surface_pfas_placement_metadata.csv"):
                if p.name == "surface_pfas_placement_metadata.csv":
                    return p.parent.resolve()
        except Exception:
            pass

    raise FileNotFoundError(
        "Could not locate the project results directory. "
        "Expected either /content/results or your Google Drive folder "
        "'Stockholm Results from Code'."
    )


RESULTS_DIR = find_results_dir()
BASE_DIR = RESULTS_DIR.parent

STEP21_DIR = RESULTS_DIR / "step21_unified_multitask_gnn"
MODELS_DIR = STEP21_DIR / "models"
PLOTS_DIR = STEP21_DIR / "plots"
for folder in [STEP21_DIR, MODELS_DIR, PLOTS_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

TRAINING_TABLE_PATH = STEP21_DIR / "step21_multitask_training_table.csv"
SPLIT_ASSIGN_PATH = STEP21_DIR / "step21_multitask_split_assignments.csv"
GRAPH_META_PATH = STEP21_DIR / "step21_multitask_graph_metadata.csv"
FOUNDATION_META_PATH = STEP21_DIR / "step21_multitask_foundation_embedding_metadata.csv"
AUX_REPORT_PATH = STEP21_DIR / "step21_multitask_aux_feature_report.csv"
METRICS_PATH = STEP21_DIR / "step21_multitask_metrics_by_task_and_split.csv"
ERROR_TABLE_PATH = STEP21_DIR / "step21_multitask_prediction_error_table.csv"
PRED_ALL_PATH = STEP21_DIR / "step21_multitask_predictions_all_candidates.csv"
PRED_UNTESTED_PATH = STEP21_DIR / "step21_multitask_predictions_untested_candidates.csv"
PRED_BEST_POSE_PATH = STEP21_DIR / "step21_multitask_predictions_best_pose_per_surface_pfas.csv"
CANDIDATE_SUMMARY_PATH = STEP21_DIR / "step21_multitask_candidate_summary.csv"
RANKING_PATH = STEP21_DIR / "step21_multitask_composite_ranking.csv"
TOP_PATH = STEP21_DIR / "step21_multitask_top_bifunctional_candidates.csv"
STATUS_PATH = STEP21_DIR / "step21_multitask_status.txt"
WEIGHTS_PATH = STEP21_DIR / "step21_multitask_weights_used.json"

GRAPH_CACHE_PATH = MODELS_DIR / "step21_multitask_graph_cache.joblib"
FOUNDATION_CACHE_PATH = MODELS_DIR / "step21_multitask_foundation_embedding_cache.joblib"
AUX_PREPROCESSOR_PATH = MODELS_DIR / "step21_multitask_aux_preprocessor.joblib"
ENSEMBLE_PATH = MODELS_DIR / "step21_multitask_ensemble.joblib"

STEP14_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_placements" / "surface_pfas_placement_metadata.csv",
    RESULTS_DIR / "step14_adsorbate_placements" / "adsorbate_placement_metadata.csv",
]
STEP15_CANDIDATES = [
    RESULTS_DIR / "pfas_pair_selectivity_table.csv",
    RESULTS_DIR / "candidate_competitor_summary.csv",
    RESULTS_DIR / "pfas_material_pair_rankings.csv",
    RESULTS_DIR / "pfas_overall_top_material_pairs.csv",
    RESULTS_DIR / "operation_ares_final_rankings.csv",
]
STEP16_CANDIDATES = [
    RESULTS_DIR / "surface_pfas_relaxations" / "relaxed_surface_pfas_metadata.csv",
    RESULTS_DIR / "step16_fast_relaxation" / "step16_status_table.csv",
    RESULTS_DIR / "step16_geometry_relaxation" / "geometry_relaxation_summary.csv",
]
STEP17_CANDIDATES = [
    RESULTS_DIR / "adsorption_energy" / "step17_adsorption_energy_all_poses.csv",
    RESULTS_DIR / "adsorption_energy" / "step17_adsorption_energy_best_pose_per_surface_pfas.csv",
    RESULTS_DIR / "step17_adsorption_energy" / "adsorption_energy_summary.csv",
]
STEP18_CANDIDATES = [
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_summary.csv",
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_candidate_summary.csv",
    RESULTS_DIR / "step18_cf_bond_activation" / "cf_bond_activation_per_bond.csv",
]
STEP20_CANDIDATES = [
    RESULTS_DIR / "descriptor_analysis" / "step20_master_descriptor_table.csv",
    RESULTS_DIR / "descriptor_analysis" / "master_descriptor_table.csv",
]
STEP24_CANDIDATES = [
    RESULTS_DIR / "step24_final_physics_validation" / "step24_validation_summary.csv",
]


# ============================================================
# PATH RESOLUTION / STANDARDIZATION
# ============================================================
def resolve_results_relative_path(raw_value) -> Optional[Path]:
    if raw_value is None:
        return None
    s = safe_text(raw_value).strip()
    if not s or s.lower() in {"nan", "none", "null"}:
        return None

    direct = Path(s)
    if direct.exists():
        return direct.resolve()

    candidates = []
    if s.startswith("/content/results/"):
        candidates.append(RESULTS_DIR / s.split("/content/results/", 1)[1])
    elif s.startswith("results/"):
        candidates.append(RESULTS_DIR / s.split("results/", 1)[1])
    elif "/results/" in s:
        candidates.append(RESULTS_DIR / s.split("/results/", 1)[1])
    else:
        candidates.append(BASE_DIR / s)
        candidates.append(RESULTS_DIR / s)

    for p in candidates:
        if p.exists():
            return p.resolve()
    return None


def first_existing_col(df: pd.DataFrame, candidates: Sequence[str]) -> Optional[str]:
    for c in candidates:
        if c in df.columns:
            return c
    lower_map = {c.lower(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lower_map:
            return lower_map[c.lower()]
    for c in candidates:
        for real in df.columns:
            if c.lower() in real.lower():
                return real
    return None


def make_pfas_id_from_row(row: pd.Series) -> str:
    label = (
        safe_text(row.get("pfas_label", ""))
        or safe_text(row.get("pfas_name", ""))
        or safe_text(row.get("adsorbate_label", ""))
        or "pfas"
    )
    cid = safe_text(row.get("pfas_cid", "")) or safe_text(row.get("cid", "")) or "NA"
    return sanitize_name(f"{label}_cid{cid}")


def ensure_core_ids(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    out = df.copy()

    rename_candidates = [
        (["config_id", "configuration_id", "adsorption_id", "placement_label"], "placement_id"),
        (["site", "placement_mode", "best_pose_label"], "pose_label"),
        (["pfas_name", "adsorbate_label", "label"], "pfas_label"),
    ]
    for src_candidates, dst in rename_candidates:
        if dst not in out.columns:
            src = first_existing_col(out, src_candidates)
            if src is not None:
                out = out.rename(columns={src: dst})

    if "pfas_id" not in out.columns and "pfas_label" in out.columns:
        out["pfas_id"] = out.apply(make_pfas_id_from_row, axis=1)

    if "candidate_label" not in out.columns:
        if "placement_id" in out.columns:
            out["candidate_label"] = out["placement_id"].astype(str)
        elif "slab_id" in out.columns:
            out["candidate_label"] = out["slab_id"].astype(str)
        else:
            out["candidate_label"] = [f"row_{i}" for i in range(len(out))]

    return out


def standardize_step16(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    out = ensure_core_ids(df)
    rename_map = {}
    for src, dst in [
        ("final_energy_eV", "combined_final_energy_eV_step16"),
        ("energy_eV", "combined_energy_eV_step16"),
        ("converged", "combined_converged_step16"),
        ("success", "combined_success_step16"),
        ("system_id", "combined_system_id_step16"),
        ("output_file_path", "combined_relaxed_path_step16"),
        ("relaxed_cif_path", "combined_relaxed_cif_path_step16"),
        ("relaxed_xyz_path", "combined_relaxed_xyz_path_step16"),
        ("combined_cif_path", "combined_input_cif_path_step16"),
        ("combined_xyz_path", "combined_input_xyz_path_step16"),
    ]:
        if src in out.columns:
            rename_map[src] = dst
    return out.rename(columns=rename_map)


def standardize_step17(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    out = ensure_core_ids(df)

    ads_col = first_existing_col(
        out,
        ["delta_Eads_eV", "relaxed_adsorption_energy_eV", "adsorption_energy_eV", "final_adsorption_energy_eV"],
    )
    if ads_col is not None and ads_col != "adsorption_target_eV":
        out = out.rename(columns={ads_col: "adsorption_target_eV"})

    return out


def standardize_step15(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    out = ensure_core_ids(df)

    # normalize key names
    for src, dst in [
        ("pair_score", "pair_score_step15"),
        ("net_score", "net_score_step15"),
        ("selectivity_score", "selectivity_score_step15"),
        ("selectivity_margin", "selectivity_margin_step15"),
        ("pfas_minus_best_competitor", "selectivity_margin_step15"),
        ("pfas_vs_best_competitor_delta", "selectivity_margin_step15"),
        ("pfas_preference_over_competitor", "selectivity_margin_step15"),
        ("best_competitor_binding_eV", "best_competitor_binding_eV"),
        ("pfas_binding_eV", "pfas_binding_eV_step15"),
    ]:
        if src in out.columns and dst not in out.columns:
            out = out.rename(columns={src: dst})

    if "selectivity_margin_step15" not in out.columns:
        pfas_col = first_existing_col(out, ["pfas_binding_eV_step15", "pfas_binding_eV", "pfas_adsorption_energy_eV"])
        comp_col = first_existing_col(out, ["best_competitor_binding_eV", "competitor_binding_eV", "background_binding_eV"])
        if pfas_col is not None and comp_col is not None:
            out["selectivity_margin_step15"] = pd.to_numeric(out[comp_col], errors="coerce") - pd.to_numeric(out[pfas_col], errors="coerce")

    if "selectivity_target_margin" not in out.columns and "selectivity_margin_step15" in out.columns:
        out["selectivity_target_margin"] = pd.to_numeric(out["selectivity_margin_step15"], errors="coerce")

    if "selectivity_positive_flag" not in out.columns and "selectivity_target_margin" in out.columns:
        out["selectivity_positive_flag"] = (pd.to_numeric(out["selectivity_target_margin"], errors="coerce") > SELECTIVITY_POSITIVE_THRESHOLD).astype(float)

    return out


def standardize_step18(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    out = ensure_core_ids(df)

    rename_map = {}
    for src, dst in [
        ("max_delta_cf_bond_length_A", "activation_delta_cf_A"),
        ("best_delta_cf_bond_length_A", "activation_delta_cf_A"),
        ("max_final_cf_bond_length_A", "activation_final_cf_A"),
        ("best_final_cf_bond_length_A", "activation_final_cf_A"),
        ("best_bond_meaningful_activation_flag", "activation_positive_flag"),
        ("meaningful_activation_flag", "activation_positive_flag"),
        ("best_bond_activation_class", "activation_class"),
        ("activation_probability", "activation_probability"),
    ]:
        if src in out.columns and dst not in out.columns:
            rename_map[src] = dst
    out = out.rename(columns=rename_map)

    if "activation_delta_cf_A" not in out.columns and "activation_final_cf_A" in out.columns:
        final_cf = pd.to_numeric(out["activation_final_cf_A"], errors="coerce")
        out["activation_delta_cf_A"] = final_cf - 1.34

    if "activation_positive_flag" not in out.columns:
        final_cf = pd.to_numeric(out.get("activation_final_cf_A", np.nan), errors="coerce")
        delta_cf = pd.to_numeric(out.get("activation_delta_cf_A", np.nan), errors="coerce")
        out["activation_positive_flag"] = (
            (final_cf >= ACTIVATION_STRONG_FINAL_CF_A) | (delta_cf >= ACTIVATION_MEANINGFUL_DELTA_A)
        ).astype(float)

    return out


def standardize_step24(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df.copy()
    out = ensure_core_ids(df)
    if "validation_support_flag" not in out.columns:
        val_cols = [c for c in out.columns if "pass" in c.lower() or "success" in c.lower() or "supported" in c.lower()]
        if val_cols:
            val_sum = np.zeros(len(out), dtype=float)
            for c in val_cols[:6]:
                val_sum += pd.to_numeric(out[c], errors="coerce").fillna(0).astype(float).to_numpy()
            out["validation_support_flag"] = (val_sum > 0).astype(float)
        else:
            out["validation_support_flag"] = 0.0
    return out


def choose_merge_keys(left: pd.DataFrame, right: pd.DataFrame) -> Optional[List[str]]:
    candidates = [
        ["placement_id"],
        ["slab_id", "pfas_id", "pose_label"],
        ["slab_id", "pfas_label", "pose_label"],
        ["slab_id", "pfas_id"],
        ["slab_id", "pfas_label"],
        ["parent_material_id", "dopant", "pfas_id"],
        ["parent_formula", "dopant", "pfas_id"],
    ]
    for keys in candidates:
        if all(k in left.columns and k in right.columns for k in keys):
            return keys
    return None


def merge_prefer_keys(master: pd.DataFrame, other: pd.DataFrame, explicit_keys: Optional[List[List[str]]] = None, keep_only_new: bool = False) -> pd.DataFrame:
    if other.empty:
        return master

    other = other.loc[:, ~other.columns.duplicated()].copy()

    # Clean up stale pandas-merge suffix columns if the unsuffixed version is also present.
    stale_suffix_cols = [c for c in other.columns if (c.endswith("_x") or c.endswith("_y")) and c[:-2] in other.columns]
    if stale_suffix_cols:
        other = other.drop(columns=stale_suffix_cols, errors="ignore")

    chosen = None
    for keys in explicit_keys or []:
        if all(k in master.columns and k in other.columns for k in keys):
            chosen = keys
            break
    if chosen is None:
        chosen = choose_merge_keys(master, other)
    if chosen is None:
        return master

    chosen = list(chosen)

    if keep_only_new:
        keep_cols = chosen + [c for c in other.columns if c not in master.columns and c not in chosen]
        return master.merge(other[keep_cols].copy(), on=chosen, how="left")

    overlap_nonkeys = [c for c in other.columns if c in master.columns and c not in chosen]
    if not overlap_nonkeys:
        keep_cols = chosen + [c for c in other.columns if c not in chosen]
        return master.merge(other[keep_cols].copy(), on=chosen, how="left")

    # For overlapping non-key columns, merge them under temporary names, then fill only missing
    # values in the master table. This avoids pandas suffix collisions like *_x / *_y.
    rename_overlap = {c: f"{c}__rhs" for c in overlap_nonkeys}
    other_renamed = other.rename(columns=rename_overlap)

    keep_cols = chosen + [
        rename_overlap.get(c, c)
        for c in other.columns
        if c not in chosen
    ]

    merged = master.merge(other_renamed[keep_cols].copy(), on=chosen, how="left")

    for c in overlap_nonkeys:
        rhs = rename_overlap[c]
        if rhs in merged.columns:
            merged[c] = merged[c].where(merged[c].notna(), merged[rhs])
            merged = merged.drop(columns=[rhs])

    return merged


def coalesce_from_suffix(df: pd.DataFrame, base_col: str, alt_cols: Sequence[str]) -> pd.DataFrame:
    out = df.copy()
    if base_col not in out.columns:
        out[base_col] = np.nan
    for c in alt_cols:
        if c in out.columns:
            out[base_col] = out[base_col].where(out[base_col].notna(), out[c])
    return out


def build_group_id(df: pd.DataFrame) -> pd.Series:
    if {"parent_material_id", "dopant", "pfas_id"}.issubset(df.columns):
        return df["parent_material_id"].astype(str) + "||" + df["dopant"].astype(str) + "||" + df["pfas_id"].astype(str)
    if {"parent_formula", "dopant", "pfas_id"}.issubset(df.columns):
        return df["parent_formula"].astype(str) + "||" + df["dopant"].astype(str) + "||" + df["pfas_id"].astype(str)
    if {"slab_id", "pfas_id"}.issubset(df.columns):
        return df["slab_id"].astype(str) + "||" + df["pfas_id"].astype(str)
    return df["candidate_label"].astype(str)


def split_group_ids_three_way(group_ids: pd.Series) -> Dict[str, set]:
    unique_groups = pd.Series(group_ids).astype(str).dropna().drop_duplicates().tolist()
    if len(unique_groups) < MIN_GROUPS_FOR_SPLIT:
        return {"train_groups": set(unique_groups), "val_groups": set(), "test_groups": set()}

    groups_df = pd.DataFrame({"group_id": unique_groups})
    dummy = np.zeros(len(groups_df))
    splitter_test = GroupShuffleSplit(n_splits=1, test_size=TEST_GROUP_FRACTION, random_state=42)
    train_val_idx, test_idx = next(splitter_test.split(dummy, groups=groups_df["group_id"]))
    train_val_groups = groups_df.iloc[train_val_idx]["group_id"].tolist()
    test_groups = set(groups_df.iloc[test_idx]["group_id"].tolist())

    if len(train_val_groups) < MIN_GROUPS_FOR_SPLIT:
        return {"train_groups": set(train_val_groups), "val_groups": set(), "test_groups": test_groups}

    rel_val_fraction = VAL_GROUP_FRACTION / max(1e-9, (1.0 - TEST_GROUP_FRACTION))
    rel_val_fraction = min(max(rel_val_fraction, 0.05), 0.50)

    train_val_df = pd.DataFrame({"group_id": train_val_groups})
    dummy2 = np.zeros(len(train_val_df))
    splitter_val = GroupShuffleSplit(n_splits=1, test_size=rel_val_fraction, random_state=43)
    train_idx, val_idx = next(splitter_val.split(dummy2, groups=train_val_df["group_id"]))

    return {
        "train_groups": set(train_val_df.iloc[train_idx]["group_id"].tolist()),
        "val_groups": set(train_val_df.iloc[val_idx]["group_id"].tolist()),
        "test_groups": test_groups,
    }


def rows_for_groups(df: pd.DataFrame, groups: set) -> pd.DataFrame:
    if not groups:
        return df.iloc[0:0].copy()
    return df[df["group_id"].astype(str).isin(groups)].copy()


# ============================================================
# STRUCTURE HELPERS
# ============================================================
def load_structure_any(path: Path) -> Structure:
    path = Path(path)
    suffix = path.suffix.lower()

    if suffix in {".cif", ".vasp", ".poscar", ".contcar", ".json"}:
        return Structure.from_file(str(path))

    atoms = ase_read(str(path))
    if not isinstance(atoms, Atoms):
        raise ValueError(f"Could not read structure as ASE Atoms: {path}")

    cell = np.array(atoms.cell)
    pbc = np.array(atoms.pbc, dtype=bool)
    if cell.size == 0 or np.linalg.norm(cell) < 1e-8 or not pbc.any():
        positions = np.array(atoms.get_positions(), dtype=float)
        mins = positions.min(axis=0)
        maxs = positions.max(axis=0)
        spans = np.maximum(maxs - mins, 1.0)
        box_lengths = spans + VACUUM_PADDING_A
        shifted = positions - mins + 0.5 * VACUUM_PADDING_A
        lattice = Lattice.from_parameters(
            a=float(box_lengths[0]),
            b=float(box_lengths[1]),
            c=float(box_lengths[2]),
            alpha=90,
            beta=90,
            gamma=90,
        )
        return Structure(
            lattice=lattice,
            species=list(atoms.get_chemical_symbols()),
            coords=shifted,
            coords_are_cartesian=True,
        )

    return AseAtomsAdaptor.get_structure(atoms)


_slab_atom_count_cache: Dict[str, int] = {}
_structure_cache: Dict[str, Structure] = {}


def get_structure_cached(path: Path) -> Structure:
    path = str(Path(path).resolve())
    if path not in _structure_cache:
        _structure_cache[path] = load_structure_any(Path(path))
    return _structure_cache[path]


def get_atom_count_for_path(path: Optional[Path]) -> Optional[int]:
    if path is None:
        return None
    key = str(Path(path).resolve())
    if key in _slab_atom_count_cache:
        return _slab_atom_count_cache[key]
    try:
        n = len(get_structure_cached(Path(key)))
        _slab_atom_count_cache[key] = int(n)
        return int(n)
    except Exception:
        return None


def make_element_feature_vector(symbol: str) -> List[float]:
    el = Element(symbol)
    group = el.group if el.group is not None else 0
    row = el.row if el.row is not None else 0
    radius = el.atomic_radius if el.atomic_radius is not None else 0.0
    eneg = el.X if el.X is not None else 0.0
    mass = float(el.atomic_mass)
    return [
        el.Z / 100.0,
        mass / 250.0,
        float(eneg) / 4.0,
        float(radius) / 3.0,
        float(group) / 18.0,
        float(row) / 7.0,
        float(el.is_metal),
        float(el.is_transition_metal),
        float(el.is_halogen),
        float(symbol == "O"),
        float(symbol == "F"),
        float(symbol == "C"),
        float(symbol == "H"),
        float(symbol == "S"),
    ]


def build_graph_payload(structure_path: Path, row: pd.Series, cutoff_a: float = GRAPH_CUTOFF_A) -> Tuple[dict, dict]:
    structure = get_structure_cached(structure_path)
    atoms = AseAtomsAdaptor.get_atoms(structure)
    positions = np.array(atoms.get_positions(), dtype=float)
    symbols = np.array(atoms.get_chemical_symbols())
    n_atoms = len(symbols)
    if n_atoms == 0:
        raise ValueError("Empty structure")

    slab_path = resolve_results_relative_path(
        row.get("slab_cif_path", None)
        or row.get("slab_structure_path_used", None)
        or row.get("slab_relaxed_cif_path", None)
    )
    slab_atom_count = get_atom_count_for_path(slab_path)
    if slab_atom_count is None:
        slab_atom_count = max(0, n_atoms - 1)
    slab_atom_count = int(min(max(slab_atom_count, 0), n_atoms))

    dopant_symbol = safe_text(row.get("dopant", "")).strip()
    z_vals = positions[:, 2]
    z_min, z_max = float(z_vals.min()), float(z_vals.max())
    z_span = max(z_max - z_min, 1e-6)
    centroid = positions.mean(axis=0)
    radial = np.linalg.norm(positions - centroid, axis=1)
    radial_scale = max(float(radial.max()), 1e-6)

    is_adsorbate = np.zeros(n_atoms, dtype=float)
    if 0 < slab_atom_count < n_atoms:
        is_adsorbate[slab_atom_count:] = 1.0

    x_rows = []
    for i, sym in enumerate(symbols):
        feat = make_element_feature_vector(sym)
        feat += [
            is_adsorbate[i],
            float(sym == dopant_symbol),
            float((z_vals[i] - z_min) / z_span),
            float(radial[i] / radial_scale),
        ]
        x_rows.append(feat)
    x = np.asarray(x_rows, dtype=np.float32)

    diffs = positions[:, None, :] - positions[None, :, :]
    dists = np.linalg.norm(diffs, axis=2)

    edge_src = []
    edge_dst = []
    edge_attr = []
    for i in range(n_atoms):
        nbrs = [(j, dists[i, j]) for j in range(n_atoms) if j != i and 1e-8 < dists[i, j] <= cutoff_a]
        nbrs = sorted(nbrs, key=lambda t: t[1])[:GRAPH_MAX_NEIGHBORS_PER_ATOM]
        for j, dist_ij in nbrs:
            edge_src.append(i)
            edge_dst.append(j)
            cross_edge = float(is_adsorbate[i] != is_adsorbate[j])
            same_element = float(symbols[i] == symbols[j])
            dz = abs(float(z_vals[i] - z_vals[j])) / max(cutoff_a, 1e-6)
            edge_attr.append([
                float(dist_ij / cutoff_a),
                float(math.exp(-dist_ij)),
                float(1.0 / (1.0 + dist_ij)),
                cross_edge,
                same_element,
                dz,
            ])

    if not edge_attr:
        for i in range(n_atoms - 1):
            j = i + 1
            dist_ij = float(np.linalg.norm(positions[i] - positions[j]))
            edge_src.extend([i, j])
            edge_dst.extend([j, i])
            for a, b in [(i, j), (j, i)]:
                cross_edge = float(is_adsorbate[a] != is_adsorbate[b])
                same_element = float(symbols[a] == symbols[b])
                dz = abs(float(z_vals[a] - z_vals[b])) / max(cutoff_a, 1e-6)
                edge_attr.append([
                    float(min(dist_ij, cutoff_a) / cutoff_a),
                    float(math.exp(-dist_ij)),
                    float(1.0 / (1.0 + dist_ij)),
                    cross_edge,
                    same_element,
                    dz,
                ])

    payload = {
        "x": np.asarray(x, dtype=np.float32),
        "edge_index": np.asarray([edge_src, edge_dst], dtype=np.int64),
        "edge_attr": np.asarray(edge_attr, dtype=np.float32),
        "n_nodes": int(n_atoms),
        "slab_atom_count": int(slab_atom_count),
        "structure_path": str(structure_path),
    }
    meta = {
        "n_nodes": int(n_atoms),
        "n_edges": int(len(edge_attr)),
        "slab_atom_count": int(slab_atom_count),
        "adsorbate_atom_count": int(max(0, n_atoms - slab_atom_count)),
        "edge_cutoff_A": float(cutoff_a),
    }
    return payload, meta


# ============================================================
# FOUNDATION EMBEDDINGS
# ============================================================
def load_chgnet_model():
    if not HAS_CHGNET or not USE_CHGNET_FOUNDATION_EMBEDDINGS:
        return None, "disabled_or_unavailable"

    if torch.cuda.is_available():
        try:
            model = CHGNet.load().to("cuda")
            return model, "chgnet_cuda"
        except Exception:
            pass

    try:
        model = CHGNet.load()
        return model, "chgnet_cpu"
    except Exception:
        return None, "unavailable"


def extract_fallback_geometry_embedding(structure: Structure) -> Tuple[np.ndarray, dict]:
    atoms = AseAtomsAdaptor.get_atoms(structure)
    symbols = np.array(atoms.get_chemical_symbols())
    z = np.array([a.number for a in atoms], dtype=float)
    pos = np.array(atoms.get_positions(), dtype=float)
    cutoffs = natural_cutoffs(atoms, mult=1.15)
    i_idx, _ = neighbor_list("ij", atoms, cutoffs)
    degree = np.bincount(i_idx, minlength=len(atoms)).astype(float)
    centroid = pos.mean(axis=0)
    radial = np.linalg.norm(pos - centroid, axis=1)

    def stats(arr):
        arr = np.asarray(arr, dtype=float)
        return [
            float(np.nanmean(arr)) if len(arr) else 0.0,
            float(np.nanstd(arr)) if len(arr) else 0.0,
            float(np.nanmin(arr)) if len(arr) else 0.0,
            float(np.nanmax(arr)) if len(arr) else 0.0,
        ]

    common_elems = ["H", "C", "O", "F", "Si", "Al", "Ti", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "In", "Sn", "Bi"]
    composition = [float((symbols == el).mean()) for el in common_elems]
    emb = np.array(stats(z) + stats(degree) + stats(radial) + [float(len(atoms))] + composition, dtype=float)
    return emb, {"graph_backend": "fallback_geometry_fingerprint", "embedding_dim": int(len(emb)), "n_atoms": int(len(atoms))}


def extract_foundation_embedding(path: Path, chgnet_model=None) -> Tuple[np.ndarray, dict]:
    structure = get_structure_cached(path)
    if chgnet_model is None:
        return extract_fallback_geometry_embedding(structure)

    try:
        out = chgnet_model.predict_structure(structure, return_crystal_feas=True)
        crystal_fea = None
        energy_pa = np.nan
        if isinstance(out, dict):
            crystal_fea = out.get("crystal_fea", None)
            if "e" in out:
                energy_pa = float(out["e"])
        elif isinstance(out, tuple) and len(out) >= 2:
            crystal_fea = out[1]
        if crystal_fea is None:
            return extract_fallback_geometry_embedding(structure)
        arr = np.asarray(crystal_fea, dtype=float).reshape(-1)
        if MAX_FOUNDATION_DIM and arr.shape[0] > MAX_FOUNDATION_DIM:
            arr = arr[:MAX_FOUNDATION_DIM]
        return arr, {
            "graph_backend": "chgnet_crystal_fea",
            "embedding_dim": int(arr.shape[0]),
            "n_atoms": int(len(structure)),
            "chgnet_energy_per_atom_eV": energy_pa,
        }
    except Exception:
        return extract_fallback_geometry_embedding(structure)


# ============================================================
# AUXILIARY FEATURE HANDLING
# ============================================================
@dataclass
class AuxPreprocessor:
    feature_cols: List[str]
    imputer: SimpleImputer
    scaler: StandardScaler
    foundation_cols: List[str]

    def transform(self, df: pd.DataFrame) -> np.ndarray:
        if not self.feature_cols:
            return np.zeros((len(df), 0), dtype=np.float32)
        mat = df[self.feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        mat = self.imputer.transform(mat)
        mat = self.scaler.transform(mat)
        return np.asarray(mat, dtype=np.float32)


def choose_auxiliary_numeric_features(df: pd.DataFrame) -> List[str]:
    exclude_exact = {
        "placement_id", "candidate_label", "slab_id", "pfas_id", "group_id",
        "adsorption_target_eV", "selectivity_target_margin", "activation_delta_cf_A",
        "activation_final_cf_A", "adsorption_balanced_flag",
        "selectivity_positive_flag", "activation_positive_flag",
        "composite_score", "bifunctional_score",
    }
    exclude_substrings = ["path", "file", "rank", "status", "label", "id", "pred_", "target", "embedding"]
    candidates = []
    for c in df.columns:
        if c in exclude_exact:
            continue
        lc = c.lower()
        if any(sub in lc for sub in exclude_substrings):
            continue
        if c.startswith("fm_"):
            continue
        if not pd.api.types.is_numeric_dtype(df[c]):
            continue
        series = pd.to_numeric(df[c], errors="coerce")
        non_null_frac = float(series.notna().mean())
        std_val = float(series.std(skipna=True)) if series.notna().sum() > 1 else 0.0
        if non_null_frac < AUX_MIN_NON_NULL_FRAC:
            continue
        if not np.isfinite(std_val) or std_val <= AUX_MIN_STD:
            continue
        candidates.append((c, non_null_frac, std_val))
    candidates = sorted(candidates, key=lambda x: (x[1], x[2]), reverse=True)[:MAX_AUX_FEATURES]
    return [c[0] for c in candidates]


def fit_aux_preprocessor(df_train: pd.DataFrame, feature_cols: List[str], foundation_cols: List[str]) -> AuxPreprocessor:
    if not feature_cols:
        imp = SimpleImputer(strategy="median")
        imp.fit(np.zeros((1, 1)))
        sc = StandardScaler()
        sc.fit(np.zeros((1, 1)))
        return AuxPreprocessor(feature_cols=feature_cols, imputer=imp, scaler=sc, foundation_cols=foundation_cols)

    X = df_train[feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    imputer = SimpleImputer(strategy="median")
    X_imp = imputer.fit_transform(X)
    scaler = StandardScaler()
    scaler.fit(X_imp)
    return AuxPreprocessor(feature_cols=feature_cols, imputer=imputer, scaler=scaler, foundation_cols=foundation_cols)


def attach_scaled_aux(df: pd.DataFrame, pre: AuxPreprocessor) -> pd.DataFrame:
    out = df.copy()
    aux_scaled = pre.transform(out)
    out["_aux_vec"] = list(aux_scaled)
    return out


# ============================================================
# LOAD UPSTREAM TABLES
# ============================================================
placement_path = first_existing_file(STEP14_CANDIDATES)
step15_path = first_existing_file(STEP15_CANDIDATES)
step16_path = first_existing_file(STEP16_CANDIDATES)
step17_path = first_existing_file(STEP17_CANDIDATES)
step18_path = first_existing_file(STEP18_CANDIDATES)
step20_path = first_existing_file(STEP20_CANDIDATES)
step24_path = first_existing_file(STEP24_CANDIDATES)

placement_df = ensure_core_ids(safe_read_csv(placement_path))
step15_df = standardize_step15(safe_read_csv(step15_path))
step16_df = standardize_step16(safe_read_csv(step16_path))
step17_df = standardize_step17(safe_read_csv(step17_path))
step18_df = standardize_step18(safe_read_csv(step18_path))
step20_df = ensure_core_ids(safe_read_csv(step20_path))
step24_df = standardize_step24(safe_read_csv(step24_path))

if placement_df.empty:
    msg = f"Step 21C stopped: Step 14 placement metadata not found. Tried: {STEP14_CANDIDATES}"
    print(msg)
    write_status(STATUS_PATH, msg)
    raise FileNotFoundError(msg)

if step17_df.empty:
    msg = f"Step 21C stopped: Step 17 adsorption labels not found. Tried: {STEP17_CANDIDATES}"
    print(msg)
    write_status(STATUS_PATH, msg)
    raise FileNotFoundError(msg)

print("Results directory:", RESULTS_DIR)
print("Step 14 source:", placement_path)
print("Step 15 source:", step15_path)
print("Step 16 source:", step16_path)
print("Step 17 source:", step17_path)
print("Step 18 source:", step18_path)
print("Step 20 source:", step20_path)
print("Step 24 source:", step24_path)
print()

master = placement_df.copy()

if not step16_df.empty:
    keep_cols = [c for c in [
        "placement_id", "slab_id", "pfas_id", "pfas_label", "pose_label",
        "combined_relaxed_cif_path_step16", "combined_relaxed_xyz_path_step16",
        "combined_relaxed_path_step16", "combined_energy_eV_step16",
        "combined_final_energy_eV_step16", "combined_converged_step16",
        "combined_system_id_step16", "combined_input_cif_path_step16",
        "combined_input_xyz_path_step16",
    ] if c in step16_df.columns]
    master = merge_prefer_keys(master, step16_df[keep_cols].copy(), explicit_keys=[
        ["placement_id"], ["slab_id", "pfas_id", "pose_label"], ["slab_id", "pfas_label", "pose_label"],
        ["slab_id", "pfas_id"], ["slab_id", "pfas_label"],
    ])

if not step17_df.empty:
    keep_cols = [c for c in [
        "placement_id", "slab_id", "pfas_id", "pfas_label", "pose_label",
        "parent_material_id", "parent_formula", "dopant", "miller_index",
        "adsorption_target_eV", "delta_Eads_eV", "is_in_balanced_window",
        "balance_distance_from_target_eV", "balance_score", "combined_converged_flag",
        "combined_final_fmax_eV_A", "E_slab_pfas_eV", "E_slab_eV", "E_pfas_eV",
        "input_structure_path", "relaxed_cif_path", "relaxed_xyz_path",
    ] if c in step17_df.columns]
    master = merge_prefer_keys(master, step17_df[keep_cols].copy(), explicit_keys=[
        ["placement_id"], ["slab_id", "pfas_id", "pose_label"], ["slab_id", "pfas_label", "pose_label"],
        ["slab_id", "pfas_id"], ["slab_id", "pfas_label"],
    ])
    master = coalesce_from_suffix(master, "adsorption_target_eV", ["delta_Eads_eV"])

if not step15_df.empty:
    master = merge_prefer_keys(master, step15_df, explicit_keys=[
        ["placement_id"], ["slab_id", "pfas_id", "pose_label"], ["slab_id", "pfas_label", "pose_label"],
        ["slab_id", "pfas_id"], ["slab_id", "pfas_label"], ["parent_material_id", "dopant", "pfas_id"],
    ])

if not step18_df.empty:
    master = merge_prefer_keys(master, step18_df, explicit_keys=[
        ["placement_id"], ["slab_id", "pfas_id", "pose_label"], ["slab_id", "pfas_label", "pose_label"],
        ["slab_id", "pfas_id"], ["slab_id", "pfas_label"], ["parent_material_id", "dopant", "pfas_id"],
    ])

if not step20_df.empty:
    master = merge_prefer_keys(master, step20_df, explicit_keys=[
        ["placement_id"], ["slab_id", "pfas_id", "pose_label"], ["slab_id", "pfas_label", "pose_label"],
    ])

if not step24_df.empty:
    master = merge_prefer_keys(master, step24_df, explicit_keys=[
        ["placement_id"], ["slab_id", "pfas_id", "pose_label"], ["slab_id", "pfas_label", "pose_label"],
        ["slab_id", "pfas_id"], ["slab_id", "pfas_label"],
    ])

# Build task labels
if "adsorption_target_eV" not in master.columns:
    master["adsorption_target_eV"] = np.nan
master["adsorption_target_eV"] = pd.to_numeric(master["adsorption_target_eV"], errors="coerce")

master["adsorption_balanced_flag"] = (
    master["adsorption_target_eV"].between(TOO_STICKY_LIMIT_EV, TOO_WEAK_LIMIT_EV, inclusive="both")
).astype(float)
master.loc[master["adsorption_target_eV"].isna(), "adsorption_balanced_flag"] = np.nan

if "selectivity_target_margin" not in master.columns:
    master["selectivity_target_margin"] = np.nan
master["selectivity_target_margin"] = pd.to_numeric(master["selectivity_target_margin"], errors="coerce")

if "selectivity_positive_flag" not in master.columns:
    master["selectivity_positive_flag"] = np.where(
        master["selectivity_target_margin"].notna(),
        (master["selectivity_target_margin"] > SELECTIVITY_POSITIVE_THRESHOLD).astype(float),
        np.nan,
    )
else:
    master["selectivity_positive_flag"] = pd.to_numeric(master["selectivity_positive_flag"], errors="coerce")

if "activation_delta_cf_A" not in master.columns:
    master["activation_delta_cf_A"] = np.nan
master["activation_delta_cf_A"] = pd.to_numeric(master["activation_delta_cf_A"], errors="coerce")

if "activation_final_cf_A" not in master.columns:
    master["activation_final_cf_A"] = np.nan
master["activation_final_cf_A"] = pd.to_numeric(master["activation_final_cf_A"], errors="coerce")

if "activation_positive_flag" not in master.columns:
    master["activation_positive_flag"] = np.where(
        master["activation_delta_cf_A"].notna() | master["activation_final_cf_A"].notna(),
        (
            (master["activation_delta_cf_A"].fillna(-999) >= ACTIVATION_MEANINGFUL_DELTA_A) |
            (master["activation_final_cf_A"].fillna(-999) >= ACTIVATION_STRONG_FINAL_CF_A)
        ).astype(float),
        np.nan,
    )
else:
    master["activation_positive_flag"] = pd.to_numeric(master["activation_positive_flag"], errors="coerce")

if "validation_support_flag" not in master.columns:
    master["validation_support_flag"] = 0.0
master["validation_support_flag"] = pd.to_numeric(master["validation_support_flag"], errors="coerce").fillna(0.0)

master["has_adsorption_label"] = master["adsorption_target_eV"].notna()
master["has_selectivity_label"] = master["selectivity_target_margin"].notna()
master["has_activation_label"] = master["activation_delta_cf_A"].notna() | master["activation_positive_flag"].notna()
master["task_label_count"] = (
    master["has_adsorption_label"].astype(int)
    + master["has_selectivity_label"].astype(int)
    + master["has_activation_label"].astype(int)
)

master["group_id"] = build_group_id(master)
master["candidate_label"] = master.get("candidate_label", master.get("placement_id", pd.Series(range(len(master)))))

# structure path selection
master["input_structure_cif_resolved"] = master.get("combined_input_cif_path_step16", pd.Series([None] * len(master))).apply(resolve_results_relative_path)
master["input_structure_xyz_resolved"] = master.get("combined_input_xyz_path_step16", pd.Series([None] * len(master))).apply(resolve_results_relative_path)
master["relaxed_structure_cif_resolved"] = master.get("combined_relaxed_cif_path_step16", pd.Series([None] * len(master))).apply(resolve_results_relative_path)
master["relaxed_structure_xyz_resolved"] = master.get("combined_relaxed_xyz_path_step16", pd.Series([None] * len(master))).apply(resolve_results_relative_path)
master["step17_input_structure_resolved"] = master.get("input_structure_path", pd.Series([None] * len(master))).apply(resolve_results_relative_path)
master["step17_relaxed_cif_resolved"] = master.get("relaxed_cif_path", pd.Series([None] * len(master))).apply(resolve_results_relative_path)
master["step17_relaxed_xyz_resolved"] = master.get("relaxed_xyz_path", pd.Series([None] * len(master))).apply(resolve_results_relative_path)

labeled_any_mask = master["task_label_count"] > 0
relaxed_available = (
    master.loc[labeled_any_mask, "relaxed_structure_cif_resolved"].notna()
    | master.loc[labeled_any_mask, "relaxed_structure_xyz_resolved"].notna()
    | master.loc[labeled_any_mask, "step17_relaxed_cif_resolved"].notna()
    | master.loc[labeled_any_mask, "step17_relaxed_xyz_resolved"].notna()
).mean() if labeled_any_mask.sum() > 0 else 0.0

if relaxed_available >= MIN_RELAXED_COVERAGE_FOR_PRIMARY:
    preferred_cols = [
        "relaxed_structure_cif_resolved", "relaxed_structure_xyz_resolved",
        "step17_relaxed_cif_resolved", "step17_relaxed_xyz_resolved",
        "input_structure_cif_resolved", "input_structure_xyz_resolved",
        "step17_input_structure_resolved",
    ]
    structure_mode = "prefer_relaxed_then_input"
else:
    preferred_cols = [
        "input_structure_cif_resolved", "input_structure_xyz_resolved", "step17_input_structure_resolved",
        "relaxed_structure_cif_resolved", "relaxed_structure_xyz_resolved",
        "step17_relaxed_cif_resolved", "step17_relaxed_xyz_resolved",
    ]
    structure_mode = "prefer_input_then_relaxed"

chosen_paths, chosen_sources = [], []
for _, row in master.iterrows():
    found_path = None
    found_col = None
    for col in preferred_cols:
        p = row.get(col, None)
        if p is not None and safe_text(p):
            found_path = str(p)
            found_col = col
            break
    chosen_paths.append(found_path)
    chosen_sources.append(found_col)

master["graph_structure_path"] = chosen_paths
master["graph_structure_source_col"] = chosen_sources
master["graph_structure_found"] = master["graph_structure_path"].notna()
master["is_untested_for_model"] = master["task_label_count"].eq(0)

if not master["graph_structure_found"].any():
    msg = "Step 21C stopped: no structure files were found for graph featurization."
    print(msg)
    write_status(STATUS_PATH, msg)
    raise FileNotFoundError(msg)

master.to_csv(TRAINING_TABLE_PATH, index=False)

print("Rows in master table:", len(master))
print("Rows with any task label:", int((master["task_label_count"] > 0).sum()))
print("Adsorption labels:", int(master["has_adsorption_label"].sum()))
print("Selectivity labels:", int(master["has_selectivity_label"].sum()))
print("Activation labels:", int(master["has_activation_label"].sum()))
print("Rows with featurizable structures:", int(master["graph_structure_found"].sum()))
print("Relaxed-structure coverage among labeled rows:", round(float(relaxed_available), 3))
print("Chosen structure mode:", structure_mode)
print()


# ============================================================
# FOUNDATION EMBEDDINGS
# ============================================================
foundation_cols: List[str] = []
foundation_meta_rows: List[dict] = []

if FOUNDATION_CACHE_PATH.exists():
    try:
        foundation_cache = joblib.load(FOUNDATION_CACHE_PATH)
        if not isinstance(foundation_cache, dict):
            foundation_cache = {}
    except Exception:
        foundation_cache = {}
else:
    foundation_cache = {}

chgnet_model, foundation_backend = load_chgnet_model()
unique_structure_paths = list(dict.fromkeys(master.loc[master["graph_structure_found"], "graph_structure_path"].dropna().astype(str).tolist()))

print("Foundation backend:", foundation_backend)
print("Unique structure files for foundation features:", len(unique_structure_paths))

new_foundation_count = 0
for i, path_str in enumerate(unique_structure_paths, start=1):
    if path_str in foundation_cache:
        continue
    try:
        emb, meta = extract_foundation_embedding(Path(path_str), chgnet_model)
        foundation_cache[path_str] = {"embedding": np.asarray(emb, dtype=float), "meta": meta}
        new_foundation_count += 1
        if new_foundation_count <= 3 or i % 100 == 0:
            print(f"[foundation {i}/{len(unique_structure_paths)}] done | {Path(path_str).name}")
    except Exception as e:
        foundation_cache[path_str] = {"embedding": None, "meta": {"graph_backend": "failed", "error": str(e)}}
        print(f"[foundation {i}/{len(unique_structure_paths)}] failed | {Path(path_str).name} | {e}")

joblib.dump(foundation_cache, FOUNDATION_CACHE_PATH)

foundation_dim = None
for path_str in unique_structure_paths:
    item = foundation_cache.get(path_str, {})
    emb = item.get("embedding", None)
    if emb is not None:
        foundation_dim = int(np.asarray(emb).reshape(-1).shape[0])
        break
if foundation_dim is None:
    foundation_dim = 0

if foundation_dim > 0:
    foundation_matrix = np.full((len(master), foundation_dim), np.nan, dtype=float)
    for row_idx, row in master.iterrows():
        p = row.get("graph_structure_path", None)
        if p is None or not safe_text(p):
            continue
        item = foundation_cache.get(str(p), {})
        emb = item.get("embedding", None)
        meta = item.get("meta", {})
        if emb is not None:
            arr = np.asarray(emb, dtype=float).reshape(-1)
            if arr.shape[0] == foundation_dim:
                foundation_matrix[row_idx, :] = arr
        foundation_meta_rows.append({
            "placement_id": safe_text(row.get("placement_id", "")),
            "candidate_label": safe_text(row.get("candidate_label", "")),
            "group_id": safe_text(row.get("group_id", "")),
            "graph_structure_path": safe_text(p),
            "graph_backend": safe_text(meta.get("graph_backend", foundation_backend)),
            "n_atoms": meta.get("n_atoms", np.nan),
            "embedding_dim": meta.get("embedding_dim", foundation_dim),
            "chgnet_energy_per_atom_eV": meta.get("chgnet_energy_per_atom_eV", np.nan),
            "embedding_success": emb is not None,
            "error": safe_text(meta.get("error", "")),
        })
    foundation_cols = [f"fm_{j:03d}" for j in range(foundation_dim)]
    for j, c in enumerate(foundation_cols):
        master[c] = foundation_matrix[:, j]
else:
    foundation_meta_rows = []

pd.DataFrame(foundation_meta_rows).to_csv(FOUNDATION_META_PATH, index=False)


# ============================================================
# GRAPH CACHE
# ============================================================
if GRAPH_CACHE_PATH.exists():
    try:
        graph_cache = joblib.load(GRAPH_CACHE_PATH)
        if not isinstance(graph_cache, dict):
            graph_cache = {}
    except Exception:
        graph_cache = {}
else:
    graph_cache = {}

print("Graph backend available:", HAS_PYG)
print("Existing graph cache entries:", len(graph_cache))

new_graph_count = 0
for i, path_str in enumerate(unique_structure_paths, start=1):
    if path_str in graph_cache:
        continue
    try:
        sample_rows = master.loc[master["graph_structure_path"] == path_str]
        row0 = sample_rows.iloc[0]
        payload, meta = build_graph_payload(Path(path_str), row0)
        graph_cache[path_str] = {"payload": payload, "meta": meta}
        new_graph_count += 1
        if new_graph_count <= 3 or i % 100 == 0:
            print(f"[graph {i}/{len(unique_structure_paths)}] done | {Path(path_str).name}")
    except Exception as e:
        graph_cache[path_str] = {"payload": None, "meta": {"error": str(e)}}
        print(f"[graph {i}/{len(unique_structure_paths)}] failed | {Path(path_str).name} | {e}")

joblib.dump(graph_cache, GRAPH_CACHE_PATH)

graph_meta_rows = []
master["graph_payload_success"] = master["graph_structure_path"].map(
    lambda p: bool(graph_cache.get(str(p), {}).get("payload", None)) if pd.notna(p) else False
)
for _, row in master.iterrows():
    p = row.get("graph_structure_path", None)
    if p is None or not safe_text(p):
        continue
    item = graph_cache.get(str(p), {})
    payload = item.get("payload", None)
    meta = item.get("meta", {})
    graph_meta_rows.append({
        "placement_id": safe_text(row.get("placement_id", "")),
        "candidate_label": safe_text(row.get("candidate_label", "")),
        "group_id": safe_text(row.get("group_id", "")),
        "graph_structure_path": safe_text(p),
        "graph_structure_source_col": safe_text(row.get("graph_structure_source_col", "")),
        "graph_success": payload is not None,
        "n_nodes": meta.get("n_nodes", np.nan),
        "n_edges": meta.get("n_edges", np.nan),
        "slab_atom_count": meta.get("slab_atom_count", np.nan),
        "adsorbate_atom_count": meta.get("adsorbate_atom_count", np.nan),
        "edge_cutoff_A": meta.get("edge_cutoff_A", np.nan),
        "error": safe_text(meta.get("error", "")),
    })
pd.DataFrame(graph_meta_rows).to_csv(GRAPH_META_PATH, index=False)


# ============================================================
# FEATURE MATRIX / MODELING TABLES
# ============================================================
aux_feature_cols = choose_auxiliary_numeric_features(master)
feature_cols = aux_feature_cols + foundation_cols

aux_report_rows = []
for c in feature_cols:
    ser = pd.to_numeric(master[c], errors="coerce")
    aux_report_rows.append({
        "feature_name": c,
        "feature_type": "foundation" if c.startswith("fm_") else "aux_numeric",
        "non_null_fraction": float(ser.notna().mean()),
        "std": float(ser.std(skipna=True)) if ser.notna().sum() > 1 else 0.0,
    })
pd.DataFrame(aux_report_rows).to_csv(AUX_REPORT_PATH, index=False)

labeled_df = master.loc[
    (master["task_label_count"] > 0) &
    master["graph_structure_found"] &
    master["graph_payload_success"]
].copy()

if len(labeled_df) < MIN_ROWS_FOR_ANY_MODEL:
    msg = f"Step 21C stopped: only {len(labeled_df)} labeled graph-featurizable rows are available; need at least {MIN_ROWS_FOR_ANY_MODEL}."
    print(msg)
    write_status(STATUS_PATH, msg)
    raise RuntimeError(msg)

split_groups = split_group_ids_three_way(labeled_df["group_id"])
train_df = rows_for_groups(labeled_df, split_groups["train_groups"])
val_df = rows_for_groups(labeled_df, split_groups["val_groups"])
test_df = rows_for_groups(labeled_df, split_groups["test_groups"])

if val_df.empty and len(train_df) >= 8:
    train_df = train_df.sample(frac=1.0, random_state=42).reset_index(drop=True)
    n_val = max(1, int(0.15 * len(train_df)))
    val_df = train_df.iloc[:n_val].copy()
    train_df = train_df.iloc[n_val:].copy()

split_assignment_df = labeled_df[["placement_id", "candidate_label", "group_id"]].copy()
split_assignment_df["split_tag"] = np.select(
    [
        split_assignment_df["group_id"].astype(str).isin(split_groups["train_groups"]),
        split_assignment_df["group_id"].astype(str).isin(split_groups["val_groups"]),
        split_assignment_df["group_id"].astype(str).isin(split_groups["test_groups"]),
    ],
    ["train", "val", "test"],
    default="unassigned",
)
split_assignment_df.to_csv(SPLIT_ASSIGN_PATH, index=False)

print("Labeled rows used for model:", len(labeled_df))
print("Train/Val/Test rows:", len(train_df), len(val_df), len(test_df))
print("Train/Val/Test groups:", train_df["group_id"].nunique(), val_df["group_id"].nunique(), test_df["group_id"].nunique())
print()

aux_preprocessor = fit_aux_preprocessor(train_df, feature_cols=feature_cols, foundation_cols=foundation_cols)
joblib.dump(aux_preprocessor, AUX_PREPROCESSOR_PATH)

train_df = attach_scaled_aux(train_df, aux_preprocessor)
val_df = attach_scaled_aux(val_df, aux_preprocessor)
test_df = attach_scaled_aux(test_df, aux_preprocessor)
all_model_df = master.loc[master["graph_structure_found"] & master["graph_payload_success"]].copy()
all_model_df = attach_scaled_aux(all_model_df, aux_preprocessor)

# task-specific normalization
ads_train = pd.to_numeric(train_df["adsorption_target_eV"], errors="coerce")
sel_train = pd.to_numeric(train_df["selectivity_target_margin"], errors="coerce")
act_train = pd.to_numeric(train_df["activation_delta_cf_A"], errors="coerce")

ads_mean = float(ads_train.mean()) if ads_train.notna().any() else 0.0
ads_std = float(ads_train.std()) if ads_train.notna().sum() > 1 and ads_train.std() > 1e-8 else 1.0
sel_mean = float(sel_train.mean()) if sel_train.notna().any() else 0.0
sel_std = float(sel_train.std()) if sel_train.notna().sum() > 1 and sel_train.std() > 1e-8 else 1.0
act_mean = float(act_train.mean()) if act_train.notna().any() else 0.0
act_std = float(act_train.std()) if act_train.notna().sum() > 1 and act_train.std() > 1e-8 else 1.0


# ============================================================
# DATASET BUILDERS
# ============================================================
def row_task_bundle(row: pd.Series):
    y_ads = row.get("adsorption_target_eV", np.nan)
    y_sel = row.get("selectivity_target_margin", np.nan)
    y_act = row.get("activation_delta_cf_A", np.nan)

    task = {
        "ads_reg_mask": float(pd.notna(y_ads)),
        "ads_bal_cls_mask": float(pd.notna(row.get("adsorption_balanced_flag", np.nan))),
        "sel_reg_mask": float(pd.notna(y_sel)),
        "sel_cls_mask": float(pd.notna(row.get("selectivity_positive_flag", np.nan))),
        "act_reg_mask": float(pd.notna(y_act)),
        "act_cls_mask": float(pd.notna(row.get("activation_positive_flag", np.nan))),
        "ads_reg_y": 0.0 if pd.isna(y_ads) else float((float(y_ads) - ads_mean) / ads_std),
        "ads_bal_cls_y": 0.0 if pd.isna(row.get("adsorption_balanced_flag", np.nan)) else float(row.get("adsorption_balanced_flag")),
        "sel_reg_y": 0.0 if pd.isna(y_sel) else float((float(y_sel) - sel_mean) / sel_std),
        "sel_cls_y": 0.0 if pd.isna(row.get("selectivity_positive_flag", np.nan)) else float(row.get("selectivity_positive_flag")),
        "act_reg_y": 0.0 if pd.isna(y_act) else float((float(y_act) - act_mean) / act_std),
        "act_cls_y": 0.0 if pd.isna(row.get("activation_positive_flag", np.nan)) else float(row.get("activation_positive_flag")),
    }
    return task


def make_pyg_data(row: pd.Series):
    payload = graph_cache[str(row["graph_structure_path"])]["payload"]
    data = Data(
        x=torch.tensor(payload["x"], dtype=torch.float32),
        edge_index=torch.tensor(payload["edge_index"], dtype=torch.long),
        edge_attr=torch.tensor(payload["edge_attr"], dtype=torch.float32),
    )
    aux_vec = np.asarray(row["_aux_vec"], dtype=np.float32)
    data.aux = torch.tensor(aux_vec, dtype=torch.float32).view(1, -1)

    task = row_task_bundle(row)
    for k, v in task.items():
        setattr(data, k, torch.tensor([v], dtype=torch.float32))

    data.row_id = torch.tensor([int(row.name)], dtype=torch.long)
    data.group_id_text = safe_text(row.get("group_id", ""))
    data.placement_id_text = safe_text(row.get("placement_id", ""))
    data.candidate_label_text = safe_text(row.get("candidate_label", ""))
    return data


def build_dataset(df: pd.DataFrame):
    if not HAS_PYG:
        return []
    dataset = []
    for _, row in df.iterrows():
        dataset.append(make_pyg_data(row))
    return dataset


# ============================================================
# MODEL DEFINITIONS
# ============================================================
class MultiTaskPFASGNN(nn.Module):
    def __init__(self, node_dim: int, edge_dim: int, aux_dim: int, hidden_dim: int = HIDDEN_DIM, n_layers: int = N_GNN_LAYERS, dropout: float = DROPOUT):
        super().__init__()
        self.node_encoder = nn.Linear(node_dim, hidden_dim)
        self.edge_encoder = nn.Linear(edge_dim, edge_dim)
        self.convs = nn.ModuleList()
        self.norms = nn.ModuleList()
        for _ in range(n_layers):
            mlp = nn.Sequential(
                nn.Linear(hidden_dim, hidden_dim),
                nn.SiLU(),
                nn.Linear(hidden_dim, hidden_dim),
            )
            self.convs.append(GINEConv(mlp, edge_dim=edge_dim))
            self.norms.append(BatchNorm(hidden_dim))
        self.dropout = dropout
        if aux_dim > 0:
            aux_hidden = max(32, hidden_dim // 2)
            self.aux_net = nn.Sequential(
                nn.Linear(aux_dim, aux_hidden),
                nn.SiLU(),
                nn.Dropout(dropout),
                nn.Linear(aux_hidden, aux_hidden),
                nn.SiLU(),
            )
        else:
            aux_hidden = 0
            self.aux_net = None

        head_in = hidden_dim * 2 + aux_hidden
        self.shared_head = nn.Sequential(
            nn.Linear(head_in, hidden_dim),
            nn.SiLU(),
            nn.Dropout(dropout),
        )

        def reg_head():
            return nn.Sequential(
                nn.Linear(hidden_dim, hidden_dim // 2),
                nn.SiLU(),
                nn.Linear(hidden_dim // 2, 1),
            )

        def cls_head():
            return nn.Sequential(
                nn.Linear(hidden_dim, hidden_dim // 2),
                nn.SiLU(),
                nn.Linear(hidden_dim // 2, 1),
            )

        self.ads_reg_head = reg_head()
        self.ads_balanced_cls_head = cls_head()
        self.sel_reg_head = reg_head()
        self.sel_cls_head = cls_head()
        self.act_reg_head = reg_head()
        self.act_cls_head = cls_head()

    def forward(self, data):
        x = self.node_encoder(data.x)
        edge_attr = self.edge_encoder(data.edge_attr)
        for conv, norm in zip(self.convs, self.norms):
            h = conv(x, data.edge_index, edge_attr)
            h = norm(h)
            h = F.silu(h)
            h = F.dropout(h, p=self.dropout, training=self.training)
            x = x + h

        pooled = torch.cat([global_mean_pool(x, data.batch), global_max_pool(x, data.batch)], dim=1)
        if self.aux_net is not None:
            aux = data.aux
            if aux.dim() == 1:
                aux = aux.unsqueeze(0)
            aux_latent = self.aux_net(aux)
            pooled = torch.cat([pooled, aux_latent], dim=1)

        z = self.shared_head(pooled)
        out = {
            "ads_reg": self.ads_reg_head(z).view(-1),
            "ads_balanced_cls": self.ads_balanced_cls_head(z).view(-1),
            "sel_reg": self.sel_reg_head(z).view(-1),
            "sel_cls": self.sel_cls_head(z).view(-1),
            "act_reg": self.act_reg_head(z).view(-1),
            "act_cls": self.act_cls_head(z).view(-1),
        }
        return out


def multitask_loss(pred_dict, batch):
    total = 0.0
    details = {}

    def masked_reg_loss(pred, y, mask, weight):
        if mask.sum() <= 0:
            return torch.tensor(0.0, device=pred.device)
        loss = F.smooth_l1_loss(pred[mask > 0], y[mask > 0], beta=0.5)
        return weight * loss

    def masked_cls_loss(logit, y, mask, weight):
        if mask.sum() <= 0:
            return torch.tensor(0.0, device=logit.device)
        loss = F.binary_cross_entropy_with_logits(logit[mask > 0], y[mask > 0])
        return weight * loss

    task_specs = [
        ("ads_reg", batch.ads_reg_y.view(-1), batch.ads_reg_mask.view(-1), LOSS_WEIGHTS["ads_reg"], "reg"),
        ("ads_balanced_cls", batch.ads_bal_cls_y.view(-1), batch.ads_bal_cls_mask.view(-1), LOSS_WEIGHTS["ads_balanced_cls"], "cls"),
        ("sel_reg", batch.sel_reg_y.view(-1), batch.sel_reg_mask.view(-1), LOSS_WEIGHTS["sel_reg"], "reg"),
        ("sel_cls", batch.sel_cls_y.view(-1), batch.sel_cls_mask.view(-1), LOSS_WEIGHTS["sel_cls"], "cls"),
        ("act_reg", batch.act_reg_y.view(-1), batch.act_reg_mask.view(-1), LOSS_WEIGHTS["act_reg"], "reg"),
        ("act_cls", batch.act_cls_y.view(-1), batch.act_cls_mask.view(-1), LOSS_WEIGHTS["act_cls"], "cls"),
    ]

    for name, y, mask, weight, kind in task_specs:
        if kind == "reg":
            loss = masked_reg_loss(pred_dict[name], y, mask, weight)
        else:
            loss = masked_cls_loss(pred_dict[name], y, mask, weight)
        total = total + loss
        details[name] = float(loss.detach().cpu().item()) if hasattr(loss, "detach") else float(loss)

    return total, details


def make_fallback_regressor(seed: int):
    model = MLPRegressor(
        hidden_layer_sizes=(256, 128),
        activation="relu",
        solver="adam",
        alpha=1e-4,
        batch_size="auto",
        learning_rate_init=1e-3,
        max_iter=800,
        early_stopping=True,
        validation_fraction=0.15,
        n_iter_no_change=35,
        random_state=seed,
    )
    return Pipeline([
        ("imputer", SimpleImputer(strategy="median")),
        ("scaler", StandardScaler()),
        ("model", model),
    ])


def make_fallback_classifier(seed: int):
    model = MLPClassifier(
        hidden_layer_sizes=(256, 128),
        activation="relu",
        solver="adam",
        alpha=1e-4,
        batch_size="auto",
        learning_rate_init=1e-3,
        max_iter=800,
        early_stopping=True,
        validation_fraction=0.15,
        n_iter_no_change=35,
        random_state=seed,
    )
    return Pipeline([
        ("imputer", SimpleImputer(strategy="median")),
        ("scaler", StandardScaler()),
        ("model", model),
    ])


# ============================================================
# TRAINING HELPERS
# ============================================================
def loader_predict(model: nn.Module, loader: DataLoader, device: torch.device):
    model.eval()
    out_rows = []
    with torch.no_grad():
        for batch in loader:
            batch = batch.to(device)
            pred = model(batch)
            row_ids = batch.row_id.cpu().numpy().reshape(-1).tolist()
            out_rows.extend([
                {
                    "row_id": int(r),
                    "pred_ads_reg_scaled": float(pred["ads_reg"][i].cpu().item()),
                    "pred_ads_balanced_prob": float(torch.sigmoid(pred["ads_balanced_cls"][i]).cpu().item()),
                    "pred_sel_reg_scaled": float(pred["sel_reg"][i].cpu().item()),
                    "pred_sel_prob": float(torch.sigmoid(pred["sel_cls"][i]).cpu().item()),
                    "pred_selectivity_prob": float(torch.sigmoid(pred["sel_cls"][i]).cpu().item()),
                    "pred_act_reg_scaled": float(pred["act_reg"][i].cpu().item()),
                    "pred_act_prob": float(torch.sigmoid(pred["act_cls"][i]).cpu().item()),
                    "pred_activation_prob": float(torch.sigmoid(pred["act_cls"][i]).cpu().item()),
                }
                for i, r in enumerate(row_ids)
            ])
    pred_df = pd.DataFrame(out_rows)
    if pred_df.empty:
        return pred_df
    pred_df["pred_adsorption_energy_eV"] = pred_df["pred_ads_reg_scaled"] * ads_std + ads_mean
    pred_df["pred_selectivity_margin"] = pred_df["pred_sel_reg_scaled"] * sel_std + sel_mean
    pred_df["pred_activation_delta_cf_A"] = pred_df["pred_act_reg_scaled"] * act_std + act_mean
    return pred_df


def summarize_task_metrics(eval_df: pd.DataFrame, split_name: str, seed_label: str, backend: str) -> List[Dict]:
    rows = []
    n_groups = int(eval_df["group_id"].nunique()) if not eval_df.empty else 0

    if "pred_selectivity_prob" not in eval_df.columns and "pred_sel_prob" in eval_df.columns:
        eval_df = eval_df.copy()
        eval_df["pred_selectivity_prob"] = eval_df["pred_sel_prob"]
    if "pred_activation_prob" not in eval_df.columns and "pred_act_prob" in eval_df.columns:
        eval_df = eval_df.copy()
        eval_df["pred_activation_prob"] = eval_df["pred_act_prob"]
    if "pred_ads_balanced_prob" not in eval_df.columns and "pred_adsorption_balanced_prob" in eval_df.columns:
        eval_df = eval_df.copy()
        eval_df["pred_ads_balanced_prob"] = eval_df["pred_adsorption_balanced_prob"]
    if "pred_adsorption_balanced_prob" not in eval_df.columns and "pred_ads_balanced_prob" in eval_df.columns:
        eval_df = eval_df.copy()
        eval_df["pred_adsorption_balanced_prob"] = eval_df["pred_ads_balanced_prob"]

    sub = eval_df.loc[eval_df["adsorption_target_eV"].notna()].copy()
    if not sub.empty:
        y_true = pd.to_numeric(sub["adsorption_target_eV"], errors="coerce").to_numpy(dtype=float)
        y_pred = pd.to_numeric(sub["pred_adsorption_energy_eV"], errors="coerce").to_numpy(dtype=float)
        rows.append(regression_metric_row(y_true, y_pred, "adsorption_regression", split_name, seed_label, n_groups, backend))

    sub = eval_df.loc[eval_df["adsorption_balanced_flag"].notna()].copy()
    if not sub.empty:
        y_true = pd.to_numeric(sub["adsorption_balanced_flag"], errors="coerce").to_numpy(dtype=int)
        y_prob = pd.to_numeric(sub["pred_ads_balanced_prob"], errors="coerce").to_numpy(dtype=float)
        rows.append(classification_metric_row(y_true, y_prob, "adsorption_balanced_classification", split_name, seed_label, n_groups, backend))

    sub = eval_df.loc[eval_df["selectivity_target_margin"].notna()].copy()
    if not sub.empty:
        y_true = pd.to_numeric(sub["selectivity_target_margin"], errors="coerce").to_numpy(dtype=float)
        y_pred = pd.to_numeric(sub["pred_selectivity_margin"], errors="coerce").to_numpy(dtype=float)
        rows.append(regression_metric_row(y_true, y_pred, "selectivity_regression", split_name, seed_label, n_groups, backend))

    sub = eval_df.loc[eval_df["selectivity_positive_flag"].notna()].copy()
    if not sub.empty:
        y_true = pd.to_numeric(sub["selectivity_positive_flag"], errors="coerce").to_numpy(dtype=int)
        y_prob = pd.to_numeric(sub["pred_selectivity_prob"], errors="coerce").to_numpy(dtype=float)
        rows.append(classification_metric_row(y_true, y_prob, "selectivity_classification", split_name, seed_label, n_groups, backend))

    sub = eval_df.loc[eval_df["activation_delta_cf_A"].notna()].copy()
    if not sub.empty:
        y_true = pd.to_numeric(sub["activation_delta_cf_A"], errors="coerce").to_numpy(dtype=float)
        y_pred = pd.to_numeric(sub["pred_activation_delta_cf_A"], errors="coerce").to_numpy(dtype=float)
        rows.append(regression_metric_row(y_true, y_pred, "activation_regression", split_name, seed_label, n_groups, backend))

    sub = eval_df.loc[eval_df["activation_positive_flag"].notna()].copy()
    if not sub.empty:
        y_true = pd.to_numeric(sub["activation_positive_flag"], errors="coerce").to_numpy(dtype=int)
        y_prob = pd.to_numeric(sub["pred_activation_prob"], errors="coerce").to_numpy(dtype=float)
        rows.append(classification_metric_row(y_true, y_prob, "activation_classification", split_name, seed_label, n_groups, backend))

    return rows


def train_one_gnn(seed: int, train_dataset, val_dataset, node_dim: int, edge_dim: int, aux_dim: int):
    set_global_seed(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = MultiTaskPFASGNN(node_dim=node_dim, edge_dim=edge_dim, aux_dim=aux_dim).to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=LEARNING_RATE, weight_decay=WEIGHT_DECAY)

    train_loader = DataLoader(train_dataset, batch_size=BATCH_SIZE, shuffle=True)
    val_loader = DataLoader(val_dataset, batch_size=BATCH_SIZE, shuffle=False) if len(val_dataset) else None

    best_state = None
    best_score = np.inf
    best_epoch = 0
    wait = 0
    history = []

    for epoch in range(1, TRAIN_EPOCHS + 1):
        model.train()
        train_losses = []
        for batch in train_loader:
            batch = batch.to(device)
            optimizer.zero_grad()
            pred = model(batch)
            loss, details = multitask_loss(pred, batch)
            loss.backward()
            optimizer.step()
            train_losses.append(float(loss.item()))

        if val_loader is not None and len(val_dataset):
            val_pred = loader_predict(model, val_loader, device)
            val_eval = val_df.loc[val_pred["row_id"].tolist()].copy()
            val_eval = val_eval.merge(val_pred, left_index=True, right_on="row_id", how="left")
            metric_rows = summarize_task_metrics(val_eval, "val", f"seed_{seed}", "torch_geometric_multitask_gnn")
            metric_df = pd.DataFrame(metric_rows)
            if metric_df.empty:
                val_score = np.inf
            else:
                score_terms = []
                reg_rows = metric_df.loc[metric_df["task_type"] == "regression"]
                if not reg_rows.empty and "mae" in reg_rows.columns:
                    score_terms.extend(reg_rows["mae"].dropna().astype(float).tolist())
                cls_rows = metric_df.loc[metric_df["task_type"] == "classification"]
                if not cls_rows.empty and "f1" in cls_rows.columns:
                    score_terms.extend((1.0 - cls_rows["f1"].fillna(0).astype(float)).tolist())
                val_score = float(np.mean(score_terms)) if score_terms else np.inf
        else:
            val_score = float(np.mean(train_losses)) if train_losses else np.inf

        history.append({
            "epoch": epoch,
            "train_loss": float(np.mean(train_losses)) if train_losses else np.nan,
            "val_score": val_score,
        })

        if val_score < best_score:
            best_score = val_score
            best_epoch = epoch
            best_state = copy.deepcopy(model.state_dict())
            wait = 0
        else:
            wait += 1

        if wait >= EARLY_STOPPING_PATIENCE:
            break

    if best_state is not None:
        model.load_state_dict(best_state)

    return {
        "model": model,
        "device": device,
        "best_val_score": best_score,
        "best_epoch": best_epoch,
        "history": history,
    }


def make_scatter_plot(df: pd.DataFrame, y_true_col: str, y_pred_col: str, split_col: str, out_path: Path, title: str):
    sub = df.loc[df[y_true_col].notna() & df[y_pred_col].notna()].copy()
    if sub.empty:
        return
    plt.figure(figsize=(6.2, 5.5))
    for split in ["train", "val", "test"]:
        ss = sub.loc[sub[split_col] == split].copy()
        if ss.empty:
            continue
        plt.scatter(ss[y_true_col], ss[y_pred_col], s=34, alpha=0.75, label=split)
    vals = pd.concat([sub[y_true_col], sub[y_pred_col]], axis=0).astype(float)
    lo, hi = float(vals.min()), float(vals.max())
    pad = 0.05 * max(1.0, hi - lo)
    plt.plot([lo - pad, hi + pad], [lo - pad, hi + pad], linestyle="--", linewidth=1)
    plt.xlabel("True")
    plt.ylabel("Predicted")
    plt.title(title)
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close()


def make_prob_hist(df: pd.DataFrame, prob_col: str, true_col: str, out_path: Path, title: str):
    sub = df.loc[df[prob_col].notna()].copy()
    if sub.empty:
        return
    plt.figure(figsize=(6.2, 4.2))
    plt.hist(sub[prob_col].astype(float), bins=20)
    plt.xlabel(prob_col)
    plt.ylabel("Count")
    plt.title(title)
    plt.tight_layout()
    plt.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close()


# ============================================================
# TRAINING ROUTE SELECTION
# ============================================================
use_real_gnn = HAS_PYG and len(train_df) >= max(12, BATCH_SIZE)
backend_used = "torch_geometric_multitask_gnn" if use_real_gnn else "foundation_embedding_multitask_mlp_fallback"

metrics_rows = []
all_prediction_tables = []
ensemble_records = []

if use_real_gnn:
    train_dataset = build_dataset(train_df)
    val_dataset = build_dataset(val_df)
    test_dataset = build_dataset(test_df)
    all_dataset = build_dataset(all_model_df)

    node_dim = int(train_dataset[0].x.shape[1])
    edge_dim = int(train_dataset[0].edge_attr.shape[1])
    aux_dim = int(train_dataset[0].aux.shape[1]) if train_dataset[0].aux.ndim > 1 else 0

    for seed in RANDOM_SEEDS:
        print(f"Training real multitask GNN | seed={seed}")
        result = train_one_gnn(seed, train_dataset, val_dataset, node_dim=node_dim, edge_dim=edge_dim, aux_dim=aux_dim)
        model = result["model"]
        device = result["device"]

        model_path = MODELS_DIR / f"step21_multitask_seed_{seed}.pt"
        torch.save(model.state_dict(), model_path)
        ensemble_records.append({
            "seed": seed,
            "best_val_score": result["best_val_score"],
            "best_epoch": result["best_epoch"],
            "model_path": str(model_path),
        })

        for split_name, split_df, split_dataset in [
            ("train", train_df, train_dataset),
            ("val", val_df, val_dataset),
            ("test", test_df, test_dataset),
        ]:
            if split_df.empty:
                continue
            loader = DataLoader(split_dataset, batch_size=BATCH_SIZE, shuffle=False)
            pred_df = loader_predict(model, loader, device)
            eval_df = split_df.loc[pred_df["row_id"].tolist()].copy()
            eval_df = eval_df.merge(pred_df, left_index=True, right_on="row_id", how="left")
            eval_df["pred_selectivity_prob"] = eval_df["pred_sel_prob"]
            eval_df["pred_activation_prob"] = eval_df["pred_act_prob"]
            metrics_rows.extend(summarize_task_metrics(eval_df, split_name, f"seed_{seed}", backend_used))

        loader_all = DataLoader(all_dataset, batch_size=BATCH_SIZE, shuffle=False)
        pred_all = loader_predict(model, loader_all, device)
        pred_all["seed_label"] = f"seed_{seed}"
        all_prediction_tables.append(pred_all)

else:
    print("PyTorch Geometric unavailable or dataset too small. Using multitask MLP fallback.")
    X_train = train_df[feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    X_val = val_df[feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float) if not val_df.empty else None
    X_test = test_df[feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float) if not test_df.empty else None
    X_all = all_model_df[feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)

    for seed in RANDOM_SEEDS:
        models = {}
        seed_meta = {"seed": seed, "best_val_score": np.nan, "best_epoch": np.nan}

        # regression heads
        task_defs = []

        # adsorption regression
        mask = train_df["adsorption_target_eV"].notna().to_numpy()
        if mask.sum() >= 8:
            reg = make_fallback_regressor(seed)
            reg.fit(X_train[mask], train_df.loc[mask, "adsorption_target_eV"].astype(float).to_numpy())
            models["ads_reg"] = reg
            task_defs.append("ads_reg")

        mask = train_df["selectivity_target_margin"].notna().to_numpy()
        if mask.sum() >= 8:
            reg = make_fallback_regressor(seed + 101)
            reg.fit(X_train[mask], train_df.loc[mask, "selectivity_target_margin"].astype(float).to_numpy())
            models["sel_reg"] = reg
            task_defs.append("sel_reg")

        mask = train_df["activation_delta_cf_A"].notna().to_numpy()
        if mask.sum() >= 8:
            reg = make_fallback_regressor(seed + 202)
            reg.fit(X_train[mask], train_df.loc[mask, "activation_delta_cf_A"].astype(float).to_numpy())
            models["act_reg"] = reg
            task_defs.append("act_reg")

        # classification heads
        mask = train_df["adsorption_balanced_flag"].notna().to_numpy()
        if mask.sum() >= 8 and len(np.unique(train_df.loc[mask, "adsorption_balanced_flag"])) > 1:
            clf = make_fallback_classifier(seed + 303)
            clf.fit(X_train[mask], train_df.loc[mask, "adsorption_balanced_flag"].astype(int).to_numpy())
            models["ads_balanced_cls"] = clf
            task_defs.append("ads_balanced_cls")

        mask = train_df["selectivity_positive_flag"].notna().to_numpy()
        if mask.sum() >= 8 and len(np.unique(train_df.loc[mask, "selectivity_positive_flag"])) > 1:
            clf = make_fallback_classifier(seed + 404)
            clf.fit(X_train[mask], train_df.loc[mask, "selectivity_positive_flag"].astype(int).to_numpy())
            models["sel_cls"] = clf
            task_defs.append("sel_cls")

        mask = train_df["activation_positive_flag"].notna().to_numpy()
        if mask.sum() >= 8 and len(np.unique(train_df.loc[mask, "activation_positive_flag"])) > 1:
            clf = make_fallback_classifier(seed + 505)
            clf.fit(X_train[mask], train_df.loc[mask, "activation_positive_flag"].astype(int).to_numpy())
            models["act_cls"] = clf
            task_defs.append("act_cls")

        model_path = MODELS_DIR / f"step21_multitask_fallback_seed_{seed}.joblib"
        joblib.dump(models, model_path)
        seed_meta["model_path"] = str(model_path)
        seed_meta["tasks_fit"] = task_defs
        ensemble_records.append(seed_meta)

        def predict_table(X_mat, ref_df):
            out = pd.DataFrame({"row_id": ref_df.index.to_numpy()})
            if "ads_reg" in models:
                out["pred_adsorption_energy_eV"] = models["ads_reg"].predict(X_mat)
            else:
                out["pred_adsorption_energy_eV"] = np.nan

            if "ads_balanced_cls" in models:
                out["pred_ads_balanced_prob"] = models["ads_balanced_cls"].predict_proba(X_mat)[:, 1]
            else:
                out["pred_ads_balanced_prob"] = default_prob_from_margin(-(np.abs(out["pred_adsorption_energy_eV"] - TARGET_EADS_CENTER_EV)))

            if "sel_reg" in models:
                out["pred_selectivity_margin"] = models["sel_reg"].predict(X_mat)
            else:
                out["pred_selectivity_margin"] = np.nan

            if "sel_cls" in models:
                out["pred_selectivity_prob"] = models["sel_cls"].predict_proba(X_mat)[:, 1]
            else:
                out["pred_selectivity_prob"] = default_prob_from_margin(out["pred_selectivity_margin"].fillna(0.0))

            if "act_reg" in models:
                out["pred_activation_delta_cf_A"] = models["act_reg"].predict(X_mat)
            else:
                out["pred_activation_delta_cf_A"] = np.nan

            if "act_cls" in models:
                out["pred_activation_prob"] = models["act_cls"].predict_proba(X_mat)[:, 1]
            else:
                out["pred_activation_prob"] = default_prob_from_margin((out["pred_activation_delta_cf_A"].fillna(0.0) - ACTIVATION_MEANINGFUL_DELTA_A) / max(1e-9, ACTIVATION_MEANINGFUL_DELTA_A))
            return out

        for split_name, split_df, X_split in [("train", train_df, X_train), ("val", val_df, X_val), ("test", test_df, X_test)]:
            if split_df.empty:
                continue
            pred_df = predict_table(X_split, split_df)
            eval_df = split_df.copy().merge(pred_df, left_index=True, right_on="row_id", how="left")
            metrics_rows.extend(summarize_task_metrics(eval_df, split_name, f"seed_{seed}", backend_used))

        pred_all = predict_table(X_all, all_model_df)
        pred_all["seed_label"] = f"seed_{seed}"
        all_prediction_tables.append(pred_all)


# ============================================================
# ENSEMBLE PREDICTIONS
# ============================================================
if not all_prediction_tables:
    msg = "Step 21C stopped: no seed-level prediction tables were produced."
    print(msg)
    write_status(STATUS_PATH, msg)
    raise RuntimeError(msg)

seed_pred_df = pd.concat(all_prediction_tables, ignore_index=True)
agg_cols = {
    "pred_adsorption_energy_eV": ["mean", "std"],
    "pred_ads_balanced_prob": ["mean", "std"],
    "pred_selectivity_margin": ["mean", "std"],
    "pred_selectivity_prob": ["mean", "std"],
    "pred_activation_delta_cf_A": ["mean", "std"],
    "pred_activation_prob": ["mean", "std"],
}
ensemble_pred = seed_pred_df.groupby("row_id").agg(agg_cols)
ensemble_pred.columns = ["_".join(col).replace("_mean", "").replace("_std", "_std") for col in ensemble_pred.columns]
ensemble_pred = ensemble_pred.reset_index()

model_df = all_model_df.copy()
model_df = model_df.merge(ensemble_pred, left_index=True, right_on="row_id", how="left")

# rename aggregated columns to final names
rename_final = {
    "pred_adsorption_energy_eV": "pred_adsorption_energy_eV",
    "pred_adsorption_energy_eV_std": "pred_adsorption_energy_std",
    "pred_ads_balanced_prob": "pred_adsorption_balanced_prob",
    "pred_ads_balanced_prob_std": "pred_adsorption_balanced_prob_std",
    "pred_selectivity_margin": "pred_selectivity_margin",
    "pred_selectivity_margin_std": "pred_selectivity_margin_std",
    "pred_selectivity_prob": "pred_selectivity_prob",
    "pred_selectivity_prob_std": "pred_selectivity_prob_std",
    "pred_activation_delta_cf_A": "pred_activation_delta_cf_A",
    "pred_activation_delta_cf_A_std": "pred_activation_delta_cf_A_std",
    "pred_activation_prob": "pred_activation_prob",
    "pred_activation_prob_std": "pred_activation_prob_std",
}
model_df = model_df.rename(columns=rename_final)

# Keep both short and full probability column names so downstream code is robust
if "pred_ads_balanced_prob" not in model_df.columns and "pred_adsorption_balanced_prob" in model_df.columns:
    model_df["pred_ads_balanced_prob"] = model_df["pred_adsorption_balanced_prob"]
if "pred_selectivity_prob" not in model_df.columns and "pred_sel_prob" in model_df.columns:
    model_df["pred_selectivity_prob"] = model_df["pred_sel_prob"]
if "pred_activation_prob" not in model_df.columns and "pred_act_prob" in model_df.columns:
    model_df["pred_activation_prob"] = model_df["pred_act_prob"]

for c in [
    "pred_adsorption_energy_std", "pred_adsorption_balanced_prob_std", "pred_selectivity_margin_std",
    "pred_selectivity_prob_std", "pred_activation_delta_cf_A_std", "pred_activation_prob_std",
]:
    if c not in model_df.columns:
        model_df[c] = np.nan

model_df["split_tag"] = np.select(
    [
        model_df["group_id"].astype(str).isin(split_groups["train_groups"]),
        model_df["group_id"].astype(str).isin(split_groups["val_groups"]),
        model_df["group_id"].astype(str).isin(split_groups["test_groups"]),
    ],
    ["train", "val", "test"],
    default="unassigned_or_unlabeled",
)

# derived probabilities / scores
model_df["pred_adsorption_balanced_prob"] = pd.to_numeric(model_df["pred_adsorption_balanced_prob"], errors="coerce")
model_df["pred_selectivity_prob"] = pd.to_numeric(model_df["pred_selectivity_prob"], errors="coerce")
model_df["pred_activation_prob"] = pd.to_numeric(model_df["pred_activation_prob"], errors="coerce")

model_df["pred_balance_distance_from_target_eV"] = (pd.to_numeric(model_df["pred_adsorption_energy_eV"], errors="coerce") - TARGET_EADS_CENTER_EV).abs()
model_df["pred_is_in_balanced_window"] = pd.to_numeric(model_df["pred_adsorption_energy_eV"], errors="coerce").between(
    TOO_STICKY_LIMIT_EV, TOO_WEAK_LIMIT_EV, inclusive="both"
)

ads_reg_score = 1.0 - minmax01(model_df["pred_balance_distance_from_target_eV"]).fillna(1.0)
ads_cls_score = model_df["pred_adsorption_balanced_prob"].fillna(0.5)
model_df["net_adsorption_score"] = 0.55 * ads_reg_score + 0.45 * ads_cls_score

sel_reg_score = minmax01(model_df["pred_selectivity_margin"]).fillna(0.5)
sel_cls_score = model_df["pred_selectivity_prob"].fillna(0.5)
model_df["net_selectivity_score"] = 0.50 * sel_reg_score + 0.50 * sel_cls_score

act_reg_score = minmax01(model_df["pred_activation_delta_cf_A"]).fillna(0.5)
act_cls_score = model_df["pred_activation_prob"].fillna(0.5)
model_df["blade_activation_score"] = 0.50 * act_reg_score + 0.50 * act_cls_score

model_df["evidence_score"] = (
    0.60 * (model_df["task_label_count"].fillna(0).astype(float) / 3.0).clip(0, 1)
    + 0.40 * model_df["validation_support_flag"].fillna(0).clip(0, 1)
)

unc_cols = [
    "pred_adsorption_energy_std",
    "pred_selectivity_margin_std",
    "pred_activation_delta_cf_A_std",
]
unc_mean = pd.concat([pd.to_numeric(model_df[c], errors="coerce") for c in unc_cols], axis=1).mean(axis=1)
unc_score = 1.0 - minmax01(unc_mean).fillna(0.5)

model_df["composite_score"] = (
    COMPOSITE_WEIGHTS["net_adsorption"] * model_df["net_adsorption_score"].fillna(0.0)
    + COMPOSITE_WEIGHTS["net_selectivity"] * model_df["net_selectivity_score"].fillna(0.0)
    + COMPOSITE_WEIGHTS["blade_activation"] * model_df["blade_activation_score"].fillna(0.0)
    + COMPOSITE_WEIGHTS["evidence"] * model_df["evidence_score"].fillna(0.0)
    + COMPOSITE_WEIGHTS["uncertainty_penalty"] * unc_score.fillna(0.0)
)

model_df["bifunctional_support_flag"] = (
    (model_df["pred_selectivity_prob"].fillna(0.0) >= 0.50)
    & (model_df["pred_activation_prob"].fillna(0.0) >= 0.50)
    & (model_df["pred_adsorption_balanced_prob"].fillna(0.0) >= 0.50)
).astype(int)

model_df = model_df.sort_values(
    by=["composite_score", "bifunctional_support_flag", "pred_activation_prob", "pred_selectivity_prob", "pred_adsorption_balanced_prob"],
    ascending=[False, False, False, False, False],
    na_position="last",
).reset_index(drop=True)
model_df["step21_multitask_rank"] = np.arange(1, len(model_df) + 1)

best_pose_df = model_df.copy()
if {"slab_id", "pfas_id"}.issubset(best_pose_df.columns):
    best_pose_df = best_pose_df.drop_duplicates(subset=["slab_id", "pfas_id"], keep="first").copy()

candidate_summary_df = model_df.copy()
summary_keys = [k for k in ["parent_material_id", "dopant", "pfas_id"] if k in candidate_summary_df.columns]
if len(summary_keys) == 3:
    candidate_summary_df = candidate_summary_df.drop_duplicates(subset=summary_keys, keep="first").copy()

untested_df = model_df.loc[model_df["task_label_count"].fillna(0).eq(0)].copy()
ranking_df = model_df.copy()
top_df = ranking_df.head(25).copy()

# errors for rows with labels
eval_df = model_df.loc[model_df["task_label_count"] > 0].copy()
eval_df["ads_abs_error_eV"] = (pd.to_numeric(eval_df["pred_adsorption_energy_eV"], errors="coerce") - pd.to_numeric(eval_df["adsorption_target_eV"], errors="coerce")).abs()
eval_df["sel_abs_error"] = (pd.to_numeric(eval_df["pred_selectivity_margin"], errors="coerce") - pd.to_numeric(eval_df["selectivity_target_margin"], errors="coerce")).abs()
eval_df["act_abs_error_A"] = (pd.to_numeric(eval_df["pred_activation_delta_cf_A"], errors="coerce") - pd.to_numeric(eval_df["activation_delta_cf_A"], errors="coerce")).abs()

for split_name in ["train", "val", "test"]:
    sub = eval_df.loc[eval_df["split_tag"] == split_name].copy()
    if sub.empty:
        continue
    metrics_rows.extend(summarize_task_metrics(sub, split_name, "ensemble_mean", backend_used))

metrics_df = pd.DataFrame(metrics_rows)
run_summary_row = {
    "task": "run_summary",
    "task_type": "metadata",
    "model_backend": backend_used,
    "split": "all",
    "seed_label": "summary",
    "results_dir": str(RESULTS_DIR),
    "placement_source": str(placement_path) if placement_path else "",
    "step15_source": str(step15_path) if step15_path else "",
    "step16_source": str(step16_path) if step16_path else "",
    "step17_source": str(step17_path) if step17_path else "",
    "step18_source": str(step18_path) if step18_path else "",
    "step20_source": str(step20_path) if step20_path else "",
    "step24_source": str(step24_path) if step24_path else "",
    "structure_mode": structure_mode,
    "foundation_backend": foundation_backend,
    "torch_geometric_available": HAS_PYG,
    "real_gnn_used": use_real_gnn,
    "n_master_rows": int(len(master)),
    "n_anytask_rows": int((master["task_label_count"] > 0).sum()),
    "n_adsorption_rows": int(master["has_adsorption_label"].sum()),
    "n_selectivity_rows": int(master["has_selectivity_label"].sum()),
    "n_activation_rows": int(master["has_activation_label"].sum()),
    "n_graph_rows": int(master["graph_structure_found"].sum()),
    "n_graph_success_rows": int(master["graph_payload_success"].sum()),
    "n_train_rows": int(len(train_df)),
    "n_val_rows": int(len(val_df)),
    "n_test_rows": int(len(test_df)),
    "n_train_groups": int(train_df["group_id"].nunique()) if not train_df.empty else 0,
    "n_val_groups": int(val_df["group_id"].nunique()) if not val_df.empty else 0,
    "n_test_groups": int(test_df["group_id"].nunique()) if not test_df.empty else 0,
    "n_aux_features": int(len(aux_feature_cols)),
    "n_foundation_features": int(len(foundation_cols)),
    "relaxed_coverage_among_labeled_rows": float(relaxed_available),
}
metrics_df = pd.concat([metrics_df, pd.DataFrame([run_summary_row])], ignore_index=True)

# save plots
make_scatter_plot(eval_df, "adsorption_target_eV", "pred_adsorption_energy_eV", "split_tag", PLOTS_DIR / "adsorption_parity.png", "Adsorption parity")
make_scatter_plot(eval_df, "selectivity_target_margin", "pred_selectivity_margin", "split_tag", PLOTS_DIR / "selectivity_parity.png", "Selectivity parity")
make_scatter_plot(eval_df, "activation_delta_cf_A", "pred_activation_delta_cf_A", "split_tag", PLOTS_DIR / "activation_parity.png", "Activation parity")
make_prob_hist(eval_df, "pred_adsorption_balanced_prob", "adsorption_balanced_flag", PLOTS_DIR / "adsorption_balanced_prob_hist.png", "Adsorption balanced probability")
make_prob_hist(eval_df, "pred_selectivity_prob", "selectivity_positive_flag", PLOTS_DIR / "selectivity_prob_hist.png", "Selectivity probability")
make_prob_hist(eval_df, "pred_activation_prob", "activation_positive_flag", PLOTS_DIR / "activation_prob_hist.png", "Activation probability")

# save outputs
eval_df.to_csv(ERROR_TABLE_PATH, index=False)
model_df.to_csv(PRED_ALL_PATH, index=False)
untested_df.to_csv(PRED_UNTESTED_PATH, index=False)
best_pose_df.to_csv(PRED_BEST_POSE_PATH, index=False)
candidate_summary_df.to_csv(CANDIDATE_SUMMARY_PATH, index=False)
ranking_df.to_csv(RANKING_PATH, index=False)
top_df.to_csv(TOP_PATH, index=False)
metrics_df.to_csv(METRICS_PATH, index=False)

joblib.dump({
    "backend_used": backend_used,
    "use_real_gnn": use_real_gnn,
    "feature_cols": feature_cols,
    "aux_feature_cols": aux_feature_cols,
    "foundation_cols": foundation_cols,
    "seeds": RANDOM_SEEDS,
    "ensemble_records": ensemble_records,
    "split_groups": {k: sorted(v) for k, v in split_groups.items()},
    "structure_mode": structure_mode,
    "target_center_eV": TARGET_EADS_CENTER_EV,
    "ads_mean": ads_mean,
    "ads_std": ads_std,
    "sel_mean": sel_mean,
    "sel_std": sel_std,
    "act_mean": act_mean,
    "act_std": act_std,
}, ENSEMBLE_PATH)

with open(WEIGHTS_PATH, "w", encoding="utf-8") as f:
    json.dump({
        "LOSS_WEIGHTS": LOSS_WEIGHTS,
        "COMPOSITE_WEIGHTS": COMPOSITE_WEIGHTS,
        "TARGET_EADS_CENTER_EV": TARGET_EADS_CENTER_EV,
        "TOO_WEAK_LIMIT_EV": TOO_WEAK_LIMIT_EV,
        "TOO_STICKY_LIMIT_EV": TOO_STICKY_LIMIT_EV,
        "SELECTIVITY_POSITIVE_THRESHOLD": SELECTIVITY_POSITIVE_THRESHOLD,
        "ACTIVATION_MEANINGFUL_DELTA_A": ACTIVATION_MEANINGFUL_DELTA_A,
        "ACTIVATION_STRONG_FINAL_CF_A": ACTIVATION_STRONG_FINAL_CF_A,
    }, f, indent=2)

status_lines = [
    "Step 21C unified multitask PFAS GNN completed successfully.",
    f"Results dir: {RESULTS_DIR}",
    f"Backend used: {backend_used}",
    f"Rows in master table: {len(master)}",
    f"Rows with any task label: {int((master['task_label_count'] > 0).sum())}",
    f"Adsorption labels: {int(master['has_adsorption_label'].sum())}",
    f"Selectivity labels: {int(master['has_selectivity_label'].sum())}",
    f"Activation labels: {int(master['has_activation_label'].sum())}",
    f"Rows with featurizable structures: {int(master['graph_structure_found'].sum())}",
    f"Rows with graph payload success: {int(master['graph_payload_success'].sum())}",
    f"Foundation backend: {foundation_backend}",
    f"Auxiliary feature count: {len(aux_feature_cols)}",
    f"Foundation feature count: {len(foundation_cols)}",
    f"Structure mode: {structure_mode}",
    f"Real GNN used: {use_real_gnn}",
    f"Group split sizes (rows): train={len(train_df)}, val={len(val_df)}, test={len(test_df)}",
    f"Predictions saved: {PRED_ALL_PATH}",
    f"Best-pose predictions saved: {PRED_BEST_POSE_PATH}",
    f"Composite ranking saved: {RANKING_PATH}",
    f"Metrics saved: {METRICS_PATH}",
]
write_status(STATUS_PATH, "\n".join(status_lines))
print("\n".join(status_lines))



"""
STEP 27) GRAD-CAM + SHAP EXPLAINABILITY FOR THE UNIFIED MULTITASK PFAS GNN

Purpose
- explain what the multitask GNN is looking at for the best materials, the best blade
  materials, the best capture materials, and optionally high-error cases
- use a Grad-CAM-style graph attribution to show which atoms / regions of the graph
  drove the prediction
- use SHAP on the auxiliary + foundation feature branch to show which numeric features
  pushed each prediction up or down
- produce human-readable summaries for composite score, adsorption, selectivity, and
  activation

Why this design
- The Step 21 model has two interpretable branches:
  1) graph branch = atomic structure / local environment
  2) aux branch   = engineered numeric features + CHGNet/foundation embeddings
- so the cleanest explanation stack is:
  * graph Grad-CAM-style attribution for the graph branch
  * SHAP for the aux / foundation branch

Outputs
- results/step21_unified_multitask_gnn/step21_explainability/step21_explain_candidate_selection.csv
- results/step21_unified_multitask_gnn/step21_explainability/step21_explain_gradcam_nodes.csv
- results/step21_unified_multitask_gnn/step21_explainability/step21_explain_gradcam_summary.csv
- results/step21_unified_multitask_gnn/step21_explainability/step21_explain_shap_long.csv
- results/step21_unified_multitask_gnn/step21_explainability/step21_explain_shap_top_features.csv
- results/step21_unified_multitask_gnn/step21_explainability/step21_explain_feature_group_summary.csv
- results/step21_unified_multitask_gnn/step21_explainability/step21_explain_report.md
- results/step21_unified_multitask_gnn/step21_explainability/plots/*.png
"""

import copy
import json
import math
import os
import random
import subprocess
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

warnings.filterwarnings("ignore")

# ============================================================
# CONFIG
# ============================================================
# Set this manually if auto-detect does not find the results folder.
RESULTS_DIR_HINT = None
# Example:
# RESULTS_DIR_HINT = r"C:\Users\Ethan\Downloads\results"

EXPLAIN_TOP_OVERALL = 8
EXPLAIN_TOP_BLADE = 5
EXPLAIN_TOP_CAPTURE = 5
EXPLAIN_HIGH_ERROR = 4
MAX_TOTAL_CANDIDATES = 16

SHAP_MAX_CANDIDATES = 6
SHAP_BACKGROUND_ROWS = 32
SHAP_NSAMPLES = 120

TARGETS_TO_EXPLAIN = [
    "composite_score",
    "pred_adsorption_balanced_prob",
    "pred_selectivity_prob",
    "pred_activation_prob",
]

PLOT_TASKS = [
    "composite_score",
    "pred_selectivity_prob",
    "pred_activation_prob",
]

RANDOM_SEED = 42
HIDDEN_DIM = 96
N_GNN_LAYERS = 3
DROPOUT = 0.15
TARGET_EADS_CENTER_EV = -1.5

# ============================================================
# INSTALL / IMPORT HELPERS
# ============================================================
def ensure_import(module_name: str, pip_name: Optional[str] = None) -> None:
    try:
        __import__(module_name)
    except Exception:
        target = pip_name or module_name
        print(f"Installing {target} ...")
        subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", target])
        __import__(module_name)

ensure_import("numpy")
ensure_import("pandas")
ensure_import("joblib")
ensure_import("sklearn")
ensure_import("torch")
ensure_import("matplotlib")
ensure_import("ase")
ensure_import("pymatgen")
ensure_import("shap")
ensure_import("torch_geometric")

import joblib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
import torch
import torch.nn as nn
import torch.nn.functional as F
from ase import Atoms
from ase.io import read as ase_read
from pymatgen.core import Structure
from pymatgen.io.ase import AseAtomsAdaptor
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from torch_geometric.data import Data
from torch_geometric.nn import BatchNorm, GINEConv, global_max_pool, global_mean_pool

# ============================================================
# REPRO / SMALL HELPERS
# ============================================================
def set_seed(seed: int = 42) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)

set_seed(RANDOM_SEED)

def safe_text(x) -> str:
    if x is None:
        return ""
    try:
        if pd.isna(x):
            return ""
    except Exception:
        pass
    return str(x)

def first_existing(paths: Sequence[Path]) -> Optional[Path]:
    for p in paths:
        p = Path(p)
        if p.exists():
            return p.resolve()
    return None

def minmax01_scalar(x: torch.Tensor, lo: float, hi: float) -> torch.Tensor:
    denom = max(float(hi - lo), 1e-12)
    return (x - lo) / denom

def minmax01_series(s: pd.Series) -> pd.Series:
    s = pd.to_numeric(s, errors="coerce")
    lo = s.min(skipna=True)
    hi = s.max(skipna=True)
    denom = (hi - lo) if pd.notna(hi) and pd.notna(lo) and (hi - lo) > 1e-12 else 1.0
    return (s - lo) / denom

# ============================================================
# SAME CLASS NAME AS STEP 21 FOR JOBLIB UNPICKLE
# ============================================================
@dataclass
class AuxPreprocessor:
    feature_cols: List[str]
    imputer: SimpleImputer
    scaler: StandardScaler
    foundation_cols: List[str]

    def transform(self, df: pd.DataFrame) -> np.ndarray:
        if not self.feature_cols:
            return np.zeros((len(df), 0), dtype=np.float32)
        mat = df[self.feature_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        mat = self.imputer.transform(mat)
        mat = self.scaler.transform(mat)
        return np.asarray(mat, dtype=np.float32)

# ============================================================
# MODEL DEFINITION (MATCH STEP 21)
# ============================================================
class MultiTaskPFASGNN(nn.Module):
    def __init__(self, node_dim: int, edge_dim: int, aux_dim: int, hidden_dim: int = HIDDEN_DIM, n_layers: int = N_GNN_LAYERS, dropout: float = DROPOUT):
        super().__init__()
        self.node_encoder = nn.Linear(node_dim, hidden_dim)
        self.edge_encoder = nn.Linear(edge_dim, edge_dim)
        self.convs = nn.ModuleList()
        self.norms = nn.ModuleList()
        for _ in range(n_layers):
            mlp = nn.Sequential(
                nn.Linear(hidden_dim, hidden_dim),
                nn.SiLU(),
                nn.Linear(hidden_dim, hidden_dim),
            )
            self.convs.append(GINEConv(mlp, edge_dim=edge_dim))
            self.norms.append(BatchNorm(hidden_dim))
        self.dropout = dropout
        if aux_dim > 0:
            aux_hidden = max(32, hidden_dim // 2)
            self.aux_net = nn.Sequential(
                nn.Linear(aux_dim, aux_hidden),
                nn.SiLU(),
                nn.Dropout(dropout),
                nn.Linear(aux_hidden, aux_hidden),
                nn.SiLU(),
            )
        else:
            aux_hidden = 0
            self.aux_net = None

        head_in = hidden_dim * 2 + aux_hidden
        self.shared_head = nn.Sequential(
            nn.Linear(head_in, hidden_dim),
            nn.SiLU(),
            nn.Dropout(dropout),
        )

        def reg_head():
            return nn.Sequential(
                nn.Linear(hidden_dim, hidden_dim // 2),
                nn.SiLU(),
                nn.Linear(hidden_dim // 2, 1),
            )

        def cls_head():
            return nn.Sequential(
                nn.Linear(hidden_dim, hidden_dim // 2),
                nn.SiLU(),
                nn.Linear(hidden_dim // 2, 1),
            )

        self.ads_reg_head = reg_head()
        self.ads_balanced_cls_head = cls_head()
        self.sel_reg_head = reg_head()
        self.sel_cls_head = cls_head()
        self.act_reg_head = reg_head()
        self.act_cls_head = cls_head()

    def forward(self, data):
        x = self.node_encoder(data.x)
        edge_attr = self.edge_encoder(data.edge_attr)
        for conv, norm in zip(self.convs, self.norms):
            h = conv(x, data.edge_index, edge_attr)
            h = norm(h)
            h = F.silu(h)
            h = F.dropout(h, p=self.dropout, training=self.training)
            x = x + h

        pooled = torch.cat([global_mean_pool(x, data.batch), global_max_pool(x, data.batch)], dim=1)
        if self.aux_net is not None:
            aux = data.aux
            if aux.dim() == 1:
                aux = aux.unsqueeze(0)
            aux_latent = self.aux_net(aux)
            pooled = torch.cat([pooled, aux_latent], dim=1)

        z = self.shared_head(pooled)
        out = {
            "ads_reg": self.ads_reg_head(z).view(-1),
            "ads_balanced_cls": self.ads_balanced_cls_head(z).view(-1),
            "sel_reg": self.sel_reg_head(z).view(-1),
            "sel_cls": self.sel_cls_head(z).view(-1),
            "act_reg": self.act_reg_head(z).view(-1),
            "act_cls": self.act_cls_head(z).view(-1),
        }
        return out

# ============================================================
# RESULTS DIR / FILE DISCOVERY
# ============================================================
def find_results_dir() -> Path:
    if RESULTS_DIR_HINT:
        p = Path(RESULTS_DIR_HINT)
        if p.exists():
            return p.resolve()

    cwd = Path(".").resolve()
    candidates = [
        cwd / "results",
        cwd,
        Path("/content/results"),
        Path.home() / "Downloads" / "results",
        Path(r"C:\Users\Ethan\Downloads\results"),
    ]
    hit = first_existing(candidates)
    if hit is not None:
        if (hit / "step21_unified_multitask_gnn").exists() or (hit / "surface_pfas_placements").exists():
            return hit
    raise FileNotFoundError(
        "Could not locate the results directory. Set RESULTS_DIR_HINT manually at the top of this script."
    )

RESULTS_DIR = find_results_dir()
STEP21_DIR = RESULTS_DIR / "step21_unified_multitask_gnn"
MODELS_DIR = STEP21_DIR / "models"
OUT_DIR = STEP21_DIR / "step21_explainability"
PLOTS_DIR = OUT_DIR / "plots"
OUT_DIR.mkdir(parents=True, exist_ok=True)
PLOTS_DIR.mkdir(parents=True, exist_ok=True)

TRAINING_TABLE_PATH = STEP21_DIR / "step21_multitask_training_table.csv"
PRED_ALL_PATH = STEP21_DIR / "step21_multitask_predictions_all_candidates.csv"
TOP_PATH = STEP21_DIR / "step21_multitask_top_bifunctional_candidates.csv"
ERROR_PATH = STEP21_DIR / "step21_multitask_prediction_error_table.csv"
SPLIT_PATH = STEP21_DIR / "step21_multitask_split_assignments.csv"
WEIGHTS_PATH = STEP21_DIR / "step21_multitask_weights_used.json"

GRAPH_CACHE_PATH = MODELS_DIR / "step21_multitask_graph_cache.joblib"
AUX_PREPROCESSOR_PATH = MODELS_DIR / "step21_multitask_aux_preprocessor.joblib"
ENSEMBLE_PATH = MODELS_DIR / "step21_multitask_ensemble.joblib"

OUT_CANDIDATES = OUT_DIR / "step21_explain_candidate_selection.csv"
OUT_GRADCAM_NODES = OUT_DIR / "step21_explain_gradcam_nodes.csv"
OUT_GRADCAM_SUMMARY = OUT_DIR / "step21_explain_gradcam_summary.csv"
OUT_SHAP_LONG = OUT_DIR / "step21_explain_shap_long.csv"
OUT_SHAP_TOP = OUT_DIR / "step21_explain_shap_top_features.csv"
OUT_SHAP_GROUPS = OUT_DIR / "step21_explain_feature_group_summary.csv"
OUT_REPORT = OUT_DIR / "step21_explain_report.md"

required = [TRAINING_TABLE_PATH, PRED_ALL_PATH, GRAPH_CACHE_PATH, AUX_PREPROCESSOR_PATH, ENSEMBLE_PATH]
missing = [str(p) for p in required if not p.exists()]
if missing:
    raise FileNotFoundError("Missing required Step 21 explainability inputs:\n - " + "\n - ".join(missing))

# ============================================================
# LOAD DATA / ARTIFACTS
# ============================================================
training_df = pd.read_csv(TRAINING_TABLE_PATH, low_memory=False)
pred_all_df = pd.read_csv(PRED_ALL_PATH, low_memory=False)
top_df = pd.read_csv(TOP_PATH, low_memory=False) if TOP_PATH.exists() else pred_all_df.head(0).copy()
error_df = pd.read_csv(ERROR_PATH, low_memory=False) if ERROR_PATH.exists() else pred_all_df.head(0).copy()
split_df = pd.read_csv(SPLIT_PATH, low_memory=False) if SPLIT_PATH.exists() else pd.DataFrame()
weights_cfg = json.loads(Path(WEIGHTS_PATH).read_text(encoding="utf-8")) if WEIGHTS_PATH.exists() else {}
graph_cache = joblib.load(GRAPH_CACHE_PATH)
aux_preprocessor: AuxPreprocessor = joblib.load(AUX_PREPROCESSOR_PATH)
ensemble_meta = joblib.load(ENSEMBLE_PATH)

print("Results directory:", RESULTS_DIR)
print("Step 21 directory:", STEP21_DIR)
print("Explainability output directory:", OUT_DIR)

# ============================================================
# MERGE SPLITS / REFERENCE RANGES
# ============================================================
if not split_df.empty:
    pred_all_df = pred_all_df.merge(
        split_df[["placement_id", "candidate_label", "split_tag"]].drop_duplicates(),
        on=["placement_id", "candidate_label"],
        how="left",
    )

ads_dist_ref = (pd.to_numeric(pred_all_df["pred_adsorption_energy_eV"], errors="coerce") - TARGET_EADS_CENTER_EV).abs()
ads_dist_lo = float(ads_dist_ref.min(skipna=True))
ads_dist_hi = float(ads_dist_ref.max(skipna=True))
sel_lo = float(pd.to_numeric(pred_all_df["pred_selectivity_margin"], errors="coerce").min(skipna=True))
sel_hi = float(pd.to_numeric(pred_all_df["pred_selectivity_margin"], errors="coerce").max(skipna=True))
act_lo = float(pd.to_numeric(pred_all_df["pred_activation_delta_cf_A"], errors="coerce").min(skipna=True))
act_hi = float(pd.to_numeric(pred_all_df["pred_activation_delta_cf_A"], errors="coerce").max(skipna=True))

# ============================================================
# CANDIDATE SELECTION
# ============================================================
def dedup_candidates(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df
    keys = [k for k in ["placement_id", "candidate_label"] if k in df.columns]
    return df.drop_duplicates(subset=keys, keep="first").copy()

selected_frames = []

if not top_df.empty:
    selected_frames.append(dedup_candidates(top_df.sort_values("composite_score", ascending=False).head(EXPLAIN_TOP_OVERALL)))

selected_frames.append(
    dedup_candidates(pred_all_df.sort_values("blade_activation_score", ascending=False).head(EXPLAIN_TOP_BLADE))
)

selected_frames.append(
    dedup_candidates(pred_all_df.sort_values("net_adsorption_score", ascending=False).head(EXPLAIN_TOP_CAPTURE))
)

if not error_df.empty and "abs_error_adsorption_eV" in error_df.columns:
    selected_frames.append(
        dedup_candidates(error_df.sort_values("abs_error_adsorption_eV", ascending=False).head(EXPLAIN_HIGH_ERROR))
    )
elif not error_df.empty and "abs_error_eV" in error_df.columns:
    selected_frames.append(
        dedup_candidates(error_df.sort_values("abs_error_eV", ascending=False).head(EXPLAIN_HIGH_ERROR))
    )

candidate_df = pd.concat(selected_frames, ignore_index=True)
candidate_df = dedup_candidates(candidate_df)
candidate_df = candidate_df.head(MAX_TOTAL_CANDIDATES).copy()

if candidate_df.empty:
    raise RuntimeError("No candidates were selected for explainability.")

candidate_df.to_csv(OUT_CANDIDATES, index=False)
print("Candidates selected for explanation:", len(candidate_df))

# ============================================================
# STRUCTURE HELPERS
# ============================================================
def load_structure_any(path: str) -> Tuple[np.ndarray, List[str]]:
    p = Path(path)
    suffix = p.suffix.lower()
    if suffix in {".cif", ".vasp", ".poscar", ".contcar", ".json"}:
        structure = Structure.from_file(str(p))
        atoms = AseAtomsAdaptor.get_atoms(structure)
    else:
        atoms = ase_read(str(p))
        if not isinstance(atoms, Atoms):
            raise ValueError(f"Could not read structure file: {path}")
    positions = np.asarray(atoms.get_positions(), dtype=float)
    symbols = list(atoms.get_chemical_symbols())
    return positions, symbols

# ============================================================
# DATA / MODEL WRAPPERS
# ============================================================
def make_single_data(row: pd.Series) -> Data:
    path_key = safe_text(row["graph_structure_path"])
    if path_key not in graph_cache or graph_cache[path_key].get("payload", None) is None:
        raise KeyError(f"Graph payload not found for: {path_key}")
    payload = graph_cache[path_key]["payload"]

    data = Data(
        x=torch.tensor(payload["x"], dtype=torch.float32),
        edge_index=torch.tensor(payload["edge_index"], dtype=torch.long),
        edge_attr=torch.tensor(payload["edge_attr"], dtype=torch.float32),
    )
    aux_vec = aux_preprocessor.transform(pd.DataFrame([row]))[0]
    data.aux = torch.tensor(aux_vec, dtype=torch.float32).view(1, -1)
    data.batch = torch.zeros(data.x.shape[0], dtype=torch.long)
    data.row_id_text = safe_text(row.get("placement_id", ""))
    return data

def infer_arch_from_state_dict(state: Dict[str, torch.Tensor], node_dim: int, edge_dim: int, aux_dim: int) -> Dict[str, float]:
    """
    Rebuild the exact saved architecture instead of assuming the current script defaults.
    This avoids size-mismatch errors when the training run used different hidden sizes.
    """
    hidden_dim = int(state["node_encoder.bias"].shape[0])
    conv_indices = set()
    for k in state.keys():
        if k.startswith("convs."):
            try:
                conv_indices.add(int(k.split(".")[1]))
            except Exception:
                pass
    n_layers = (max(conv_indices) + 1) if conv_indices else 3

    if aux_dim > 0 and "aux_net.0.bias" in state:
        aux_hidden = int(state["aux_net.0.bias"].shape[0])
        # Training code used aux_hidden = max(32, hidden_dim // 2), so infer dropout only.
    else:
        aux_hidden = 0

    # Dropout does not affect state_dict sizes, so reuse the current script value.
    return {
        "node_dim": int(node_dim),
        "edge_dim": int(edge_dim),
        "aux_dim": int(aux_dim),
        "hidden_dim": int(hidden_dim),
        "n_layers": int(n_layers),
        "aux_hidden": int(aux_hidden),
    }


def load_models(sample_data: Data) -> List[nn.Module]:
    node_dim = int(sample_data.x.shape[1])
    edge_dim = int(sample_data.edge_attr.shape[1])
    aux_dim = int(sample_data.aux.shape[1]) if sample_data.aux.ndim > 1 else 0

    models = []
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    for rec in ensemble_meta["ensemble_records"]:
        model_path = Path(rec["model_path"])
        if not model_path.exists():
            raise FileNotFoundError(f"Missing saved model weights: {model_path}")
        state = torch.load(model_path, map_location=device)
        arch = infer_arch_from_state_dict(state, node_dim=node_dim, edge_dim=edge_dim, aux_dim=aux_dim)
        model = MultiTaskPFASGNN(
            node_dim=arch["node_dim"],
            edge_dim=arch["edge_dim"],
            aux_dim=arch["aux_dim"],
            hidden_dim=arch["hidden_dim"],
            n_layers=arch["n_layers"],
            dropout=DROPOUT,
        )
        model.load_state_dict(state)
        model.to(device)
        model.eval()
        models.append(model)
    return models

def forward_with_embeddings(model: MultiTaskPFASGNN, data: Data) -> Tuple[Dict[str, torch.Tensor], torch.Tensor]:
    x = model.node_encoder(data.x)
    edge_attr = model.edge_encoder(data.edge_attr)
    for conv, norm in zip(model.convs, model.norms):
        h = conv(x, data.edge_index, edge_attr)
        h = norm(h)
        h = F.silu(h)
        h = F.dropout(h, p=model.dropout, training=model.training)
        x = x + h

    pooled = torch.cat([global_mean_pool(x, data.batch), global_max_pool(x, data.batch)], dim=1)
    if model.aux_net is not None:
        aux = data.aux
        if aux.dim() == 1:
            aux = aux.unsqueeze(0)
        aux_latent = model.aux_net(aux)
        pooled = torch.cat([pooled, aux_latent], dim=1)

    z = model.shared_head(pooled)
    out = {
        "ads_reg": model.ads_reg_head(z).view(-1),
        "ads_balanced_cls": model.ads_balanced_cls_head(z).view(-1),
        "sel_reg": model.sel_reg_head(z).view(-1),
        "sel_cls": model.sel_cls_head(z).view(-1),
        "act_reg": model.act_reg_head(z).view(-1),
        "act_cls": model.act_cls_head(z).view(-1),
    }
    return out, x

def convert_outputs(out: Dict[str, torch.Tensor]) -> Dict[str, torch.Tensor]:
    ads_mean = float(ensemble_meta["ads_mean"])
    ads_std = float(ensemble_meta["ads_std"])
    sel_mean = float(ensemble_meta["sel_mean"])
    sel_std = float(ensemble_meta["sel_std"])
    act_mean = float(ensemble_meta["act_mean"])
    act_std = float(ensemble_meta["act_std"])

    pred = {}
    pred["pred_adsorption_energy_eV"] = out["ads_reg"] * ads_std + ads_mean
    pred["pred_adsorption_balanced_prob"] = torch.sigmoid(out["ads_balanced_cls"])
    pred["pred_selectivity_margin"] = out["sel_reg"] * sel_std + sel_mean
    pred["pred_selectivity_prob"] = torch.sigmoid(out["sel_cls"])
    pred["pred_activation_delta_cf_A"] = out["act_reg"] * act_std + act_mean
    pred["pred_activation_prob"] = torch.sigmoid(out["act_cls"])

    # Differentiable part of composite score.
    ads_dist = torch.abs(pred["pred_adsorption_energy_eV"] - TARGET_EADS_CENTER_EV)
    ads_reg_score = 1.0 - minmax01_scalar(ads_dist, ads_dist_lo, ads_dist_hi)
    sel_reg_score = minmax01_scalar(pred["pred_selectivity_margin"], sel_lo, sel_hi)
    act_reg_score = minmax01_scalar(pred["pred_activation_delta_cf_A"], act_lo, act_hi)

    pred["net_adsorption_score_surrogate"] = 0.55 * ads_reg_score + 0.45 * pred["pred_adsorption_balanced_prob"]
    pred["net_selectivity_score_surrogate"] = 0.50 * sel_reg_score + 0.50 * pred["pred_selectivity_prob"]
    pred["blade_activation_score_surrogate"] = 0.50 * act_reg_score + 0.50 * pred["pred_activation_prob"]

    comp_w = weights_cfg.get("COMPOSITE_WEIGHTS", {
        "net_adsorption": 0.35,
        "net_selectivity": 0.25,
        "blade_activation": 0.25,
        "evidence": 0.10,
        "uncertainty_penalty": 0.05,
    })
    pred["composite_score"] = (
        comp_w["net_adsorption"] * pred["net_adsorption_score_surrogate"]
        + comp_w["net_selectivity"] * pred["net_selectivity_score_surrogate"]
        + comp_w["blade_activation"] * pred["blade_activation_score_surrogate"]
    )
    return pred

def pick_target_scalar(pred: Dict[str, torch.Tensor], target_name: str) -> torch.Tensor:
    if target_name not in pred:
        raise KeyError(f"Unknown target for explanation: {target_name}")
    return pred[target_name].view(-1)[0]

# ============================================================
# GRAD-CAM-STYLE GRAPH ATTRIBUTION
# ============================================================
def gradcam_for_target(model: MultiTaskPFASGNN, data: Data, target_name: str, relu: bool = True) -> np.ndarray:
    device = next(model.parameters()).device
    x = data.x.to(device)
    edge_index = data.edge_index.to(device)
    edge_attr = data.edge_attr.to(device)
    batch = data.batch.to(device)
    aux = data.aux.to(device)

    x = model.node_encoder(x)
    edge_attr = model.edge_encoder(edge_attr)
    for conv, norm in zip(model.convs, model.norms):
        h = conv(x, edge_index, edge_attr)
        h = norm(h)
        h = F.silu(h)
        h = F.dropout(h, p=model.dropout, training=False)
        x = x + h

    x = x.requires_grad_(True)
    x.retain_grad()

    pooled = torch.cat([global_mean_pool(x, batch), global_max_pool(x, batch)], dim=1)
    if model.aux_net is not None:
        aux_latent = model.aux_net(aux)
        pooled = torch.cat([pooled, aux_latent], dim=1)

    z = model.shared_head(pooled)
    out = {
        "ads_reg": model.ads_reg_head(z).view(-1),
        "ads_balanced_cls": model.ads_balanced_cls_head(z).view(-1),
        "sel_reg": model.sel_reg_head(z).view(-1),
        "sel_cls": model.sel_cls_head(z).view(-1),
        "act_reg": model.act_reg_head(z).view(-1),
        "act_cls": model.act_cls_head(z).view(-1),
    }
    pred = convert_outputs(out)
    target = pick_target_scalar(pred, target_name)

    model.zero_grad(set_to_none=True)
    target.backward(retain_graph=False)

    grad = x.grad
    weights = grad.mean(dim=0)
    cam = (x * weights.unsqueeze(0)).sum(dim=1)
    if relu:
        cam = F.relu(cam)
    cam = cam.detach().cpu().numpy().astype(float)
    cam = cam - cam.min()
    denom = cam.max()
    if denom > 1e-12:
        cam = cam / denom
    return cam

# ============================================================
# ENSEMBLE PREDICTION + SHAP WRAPPER
# ============================================================
def predict_single_row_with_models(models: List[nn.Module], row: pd.Series) -> Dict[str, float]:
    data = make_single_data(row)
    device = next(models[0].parameters()).device
    data = data.to(device)

    preds_by_seed = []
    with torch.no_grad():
        for model in models:
            out = model(data)
            pred = convert_outputs(out)
            preds_by_seed.append({k: float(v.detach().cpu().view(-1)[0]) for k, v in pred.items()})

    keys = list(preds_by_seed[0].keys())
    mean_pred = {k: float(np.mean([p[k] for p in preds_by_seed])) for k in keys}
    std_pred = {f"{k}_std": float(np.std([p[k] for p in preds_by_seed], ddof=0)) for k in keys}
    return {**mean_pred, **std_pred}

def make_shap_model_function(models: List[nn.Module], base_row: pd.Series, target_name: str):
    feature_cols = aux_preprocessor.feature_cols

    def model_func(X: np.ndarray) -> np.ndarray:
        X = np.asarray(X, dtype=float)
        outputs = []
        for i in range(X.shape[0]):
            row = base_row.copy()
            for j, col in enumerate(feature_cols):
                row[col] = float(X[i, j])
            pred = predict_single_row_with_models(models, row)
            outputs.append(pred[target_name])
        return np.asarray(outputs, dtype=float)

    return model_func

# ============================================================
# FEATURE GROUPING
# ============================================================
def feature_group(name: str) -> str:
    n = safe_text(name).lower()
    if n.startswith("fm_"):
        return "foundation_embedding"
    if any(k in n for k in ["distance", "dist", "centroid", "xyz", "z_", "radial", "coord", "angle", "nearest", "head", "tail", "start_"]):
        return "geometry"
    if any(k in n for k in ["binding", "capture", "destruction", "activation", "selectiv", "foulant", "salt_", "background_", "score", "balance"]):
        return "descriptor_score"
    if any(k in n for k in ["chain", "pfas", "headgroup"]):
        return "pfas_identity"
    if any(k in n for k in ["miller", "termination", "anchor", "dopant"]):
        return "surface_setup"
    return "other_numeric"

# ============================================================
# PREP BACKGROUND FOR SHAP
# ============================================================
feature_cols = aux_preprocessor.feature_cols
train_like = pred_all_df.copy()
if "split_tag" in train_like.columns:
    bg_df = train_like.loc[train_like["split_tag"].fillna("") == "train"].copy()
else:
    bg_df = train_like.copy()

if bg_df.empty:
    bg_df = pred_all_df.copy()

bg_df = bg_df.sample(n=min(SHAP_BACKGROUND_ROWS, len(bg_df)), random_state=RANDOM_SEED).copy()
bg_raw = bg_df[feature_cols].apply(pd.to_numeric, errors="coerce").fillna(bg_df[feature_cols].median(numeric_only=True)).to_numpy(dtype=float)

# ============================================================
# LOAD MODELS
# ============================================================
sample_row = candidate_df.iloc[0].copy()
sample_data = make_single_data(sample_row)
models = load_models(sample_data)
print("Loaded models:", len(models))

# ============================================================
# MAIN EXPLANATION LOOP
# ============================================================
gradcam_rows = []
gradcam_summary_rows = []
shap_long_rows = []
shap_top_rows = []
feature_group_rows = []
report_lines = []

for cand_idx, (_, row) in enumerate(candidate_df.iterrows(), start=1):
    row = row.copy()
    placement_id = safe_text(row["placement_id"])
    parent_formula = safe_text(row.get("parent_formula", ""))
    dopant = safe_text(row.get("dopant", ""))
    pfas_label = safe_text(row.get("pfas_label", ""))
    display_name = f"{parent_formula}:{dopant} + {pfas_label}"

    pred_mean = predict_single_row_with_models(models, row)

    report_lines.append(f"## Candidate {cand_idx}: {display_name}")
    report_lines.append("")
    report_lines.append(f"- placement_id: `{placement_id}`")
    report_lines.append(f"- composite_score (ensemble mean): {pred_mean['composite_score']:.4f}")
    report_lines.append(f"- adsorption_energy_eV: {pred_mean['pred_adsorption_energy_eV']:.4f}")
    report_lines.append(f"- adsorption_balanced_prob: {pred_mean['pred_adsorption_balanced_prob']:.4f}")
    report_lines.append(f"- selectivity_margin: {pred_mean['pred_selectivity_margin']:.4f}")
    report_lines.append(f"- selectivity_prob: {pred_mean['pred_selectivity_prob']:.4f}")
    report_lines.append(f"- activation_delta_cf_A: {pred_mean['pred_activation_delta_cf_A']:.4f}")
    report_lines.append(f"- activation_prob: {pred_mean['pred_activation_prob']:.4f}")
    report_lines.append("")

    data = make_single_data(row)
    graph_meta = graph_cache[safe_text(row["graph_structure_path"])]["meta"]
    slab_atom_count = int(graph_meta.get("slab_atom_count", max(0, data.x.shape[0] - 1)))

    try:
        positions, symbols = load_structure_any(safe_text(row["graph_structure_path"]))
    except Exception:
        positions = np.full((data.x.shape[0], 3), np.nan, dtype=float)
        symbols = ["?"] * data.x.shape[0]

    is_adsorbate = np.zeros(data.x.shape[0], dtype=int)
    if 0 < slab_atom_count < data.x.shape[0]:
        is_adsorbate[slab_atom_count:] = 1
    is_dopant = np.array([int(sym == dopant) for sym in symbols], dtype=int)
    is_surface_oxygen = np.array([int((i < slab_atom_count) and (sym == "O")) for i, sym in enumerate(symbols)], dtype=int)

    for target_name in TARGETS_TO_EXPLAIN:
        cams = []
        for model in models:
            cam = gradcam_for_target(model, data, target_name)
            cams.append(cam)
        cam_mean = np.mean(np.vstack(cams), axis=0)
        cam_std = np.std(np.vstack(cams), axis=0)

        atom_df = pd.DataFrame({
            "placement_id": placement_id,
            "display_name": display_name,
            "task_name": target_name,
            "atom_index": np.arange(len(cam_mean)),
            "atom_symbol": symbols,
            "x_A": positions[:, 0] if len(positions) else np.nan,
            "y_A": positions[:, 1] if len(positions) else np.nan,
            "z_A": positions[:, 2] if len(positions) else np.nan,
            "is_adsorbate": is_adsorbate,
            "is_dopant": is_dopant,
            "is_surface_oxygen": is_surface_oxygen,
            "gradcam_score": cam_mean,
            "gradcam_std": cam_std,
        })
        gradcam_rows.append(atom_df)

        total_mass = float(np.sum(cam_mean)) if np.sum(cam_mean) > 0 else 1.0
        ads_mass = float(np.sum(cam_mean[is_adsorbate == 1]) / total_mass)
        dop_mass = float(np.sum(cam_mean[is_dopant == 1]) / total_mass)
        oxy_mass = float(np.sum(cam_mean[is_surface_oxygen == 1]) / total_mass)

        top_atoms = atom_df.sort_values("gradcam_score", ascending=False).head(5)
        top_atom_text = "; ".join([f"{r.atom_symbol}{int(r.atom_index)}:{r.gradcam_score:.3f}" for _, r in top_atoms.iterrows()])

        gradcam_summary_rows.append({
            "placement_id": placement_id,
            "display_name": display_name,
            "task_name": target_name,
            "gradcam_mass_adsorbate": ads_mass,
            "gradcam_mass_dopant": dop_mass,
            "gradcam_mass_surface_oxygen": oxy_mass,
            "top_atoms": top_atom_text,
        })

        # 2D x-z atom map
        if target_name in PLOT_TASKS:
            plt.figure(figsize=(7.0, 4.8))
            sc = plt.scatter(atom_df["x_A"], atom_df["z_A"], c=atom_df["gradcam_score"], s=65)
            for _, r in top_atoms.iterrows():
                plt.text(r["x_A"], r["z_A"], f"{r['atom_symbol']}{int(r['atom_index'])}", fontsize=8)
            plt.xlabel("x (Å)")
            plt.ylabel("z (Å)")
            plt.title(f"{display_name}\nGraph Grad-CAM: {target_name}")
            plt.colorbar(sc, label="node importance")
            plt.tight_layout()
            safe_name = "".join([c if c.isalnum() or c in "_-" else "_" for c in f"{placement_id}_{target_name}"])
            plt.savefig(PLOTS_DIR / f"{safe_name}_gradcam.png", dpi=220, bbox_inches="tight")
            plt.close()

        report_lines.append(f"### {target_name}")
        report_lines.append(f"- graph Grad-CAM mass on adsorbate atoms: {ads_mass:.3f}")
        report_lines.append(f"- graph Grad-CAM mass on dopant atoms: {dop_mass:.3f}")
        report_lines.append(f"- graph Grad-CAM mass on surface oxygen atoms: {oxy_mass:.3f}")
        report_lines.append(f"- top atoms: {top_atom_text}")

    # SHAP only for first SHAP_MAX_CANDIDATES candidates, since it is slower.
    if cand_idx <= SHAP_MAX_CANDIDATES and len(feature_cols) > 0:
        raw_x = pd.DataFrame([row])[feature_cols].apply(pd.to_numeric, errors="coerce")
        raw_x = raw_x.fillna(pd.DataFrame(bg_raw, columns=feature_cols).median(numeric_only=True))
        x0 = raw_x.to_numpy(dtype=float)

        for target_name in TARGETS_TO_EXPLAIN:
            model_func = make_shap_model_function(models, row, target_name)
            explainer = shap.KernelExplainer(model_func, bg_raw, feature_names=feature_cols)
            shap_values = explainer.shap_values(x0, nsamples=SHAP_NSAMPLES)
            shap_vec = np.asarray(shap_values).reshape(-1)

            shap_df = pd.DataFrame({
                "placement_id": placement_id,
                "display_name": display_name,
                "task_name": target_name,
                "feature_name": feature_cols,
                "feature_value": x0.reshape(-1),
                "shap_value": shap_vec,
                "abs_shap_value": np.abs(shap_vec),
                "feature_group": [feature_group(c) for c in feature_cols],
            }).sort_values("abs_shap_value", ascending=False)

            shap_long_rows.append(shap_df)
            shap_top_rows.append(shap_df.head(15).copy())

            group_df = (
                shap_df.groupby("feature_group", dropna=False)["abs_shap_value"]
                .sum().reset_index()
                .rename(columns={"abs_shap_value": "group_abs_shap_sum"})
            )
            total_abs = float(group_df["group_abs_shap_sum"].sum()) if not group_df.empty else 1.0
            group_df["group_abs_shap_fraction"] = group_df["group_abs_shap_sum"] / max(total_abs, 1e-12)
            group_df["placement_id"] = placement_id
            group_df["display_name"] = display_name
            group_df["task_name"] = target_name
            feature_group_rows.append(group_df)

            top_pos = shap_df.sort_values("shap_value", ascending=False).head(5)
            top_neg = shap_df.sort_values("shap_value", ascending=True).head(5)

            report_lines.append(f"- top positive SHAP features for {target_name}: " + "; ".join(
                [f"{r.feature_name} ({r.shap_value:.4f})" for _, r in top_pos.iterrows()]
            ))
            report_lines.append(f"- top negative SHAP features for {target_name}: " + "; ".join(
                [f"{r.feature_name} ({r.shap_value:.4f})" for _, r in top_neg.iterrows()]
            ))
            report_lines.append("")

            # SHAP bar plot
            plt.figure(figsize=(7.2, 4.8))
            plot_df = shap_df.head(12).iloc[::-1].copy()
            plt.barh(plot_df["feature_name"], plot_df["shap_value"])
            plt.xlabel("SHAP value")
            plt.title(f"{display_name}\nTop aux/foundation features: {target_name}")
            plt.tight_layout()
            safe_name = "".join([c if c.isalnum() or c in "_-" else "_" for c in f"{placement_id}_{target_name}"])
            plt.savefig(PLOTS_DIR / f"{safe_name}_shap.png", dpi=220, bbox_inches="tight")
            plt.close()

    report_lines.append("---")
    report_lines.append("")

# ============================================================
# SAVE OUTPUTS
# ============================================================
gradcam_nodes_df = pd.concat(gradcam_rows, ignore_index=True) if gradcam_rows else pd.DataFrame()
gradcam_summary_df = pd.DataFrame(gradcam_summary_rows)
shap_long_df = pd.concat(shap_long_rows, ignore_index=True) if shap_long_rows else pd.DataFrame()
shap_top_df = pd.concat(shap_top_rows, ignore_index=True) if shap_top_rows else pd.DataFrame()
feature_group_df = pd.concat(feature_group_rows, ignore_index=True) if feature_group_rows else pd.DataFrame()

gradcam_nodes_df.to_csv(OUT_GRADCAM_NODES, index=False)
gradcam_summary_df.to_csv(OUT_GRADCAM_SUMMARY, index=False)
shap_long_df.to_csv(OUT_SHAP_LONG, index=False)
shap_top_df.to_csv(OUT_SHAP_TOP, index=False)
feature_group_df.to_csv(OUT_SHAP_GROUPS, index=False)
Path(OUT_REPORT).write_text("\n".join(report_lines), encoding="utf-8")

print("Saved:")
print(" -", OUT_CANDIDATES)
print(" -", OUT_GRADCAM_NODES)
print(" -", OUT_GRADCAM_SUMMARY)
print(" -", OUT_SHAP_LONG)
print(" -", OUT_SHAP_TOP)
print(" -", OUT_SHAP_GROUPS)
print(" -", OUT_REPORT)
print(" - plots in", PLOTS_DIR)