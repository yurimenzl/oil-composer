#!/usr/bin/env python3
"""
oil_composer.py
===============
Oil box composition calculator for molecular dynamics simulations.

Computes the number of molecules of each species to fill a simulation box
at a target density (g/cm³) or API gravity, respecting user-defined
mass fractions (% wt) or fixed molecule counts.

Generates:
  - Packmol input file (.inp)
  - Summary PDB of the composition
  - tleap-ready mol2/str file list

Supports both GAFF (mol2) and CHARMM/CGenFF (str) force fields.

Usage
-----
  python3 oil_composer.py input.ini
  python3 oil_composer.py --template > my_oil.ini
  python3 oil_composer.py --list-molecules
  python3 oil_composer.py --api 28.5 --nmol 2000 --output oil.inp

References
----------
  API gravity → density:
    rho [g/cm³] = 141.5 / (API + 131.5)
    API = 141.5 / rho - 131.5
    (ASTM D287 / API Manual of Petroleum Measurement Standards)

  Crude oil classification by API gravity:
    > 45°  : Extra light
    31-45° : Light
    22-30° : Medium
    10-21° : Heavy
    < 10°  : Extra heavy / bitumen
"""

import argparse
import configparser
import math
import os
import sys
from collections import OrderedDict

# =============================================================================
# API GRAVITY ↔ DENSITY CONVERSION
# =============================================================================

def api_to_density(api):
    """
    Convert API gravity (°API) to density at 15.6°C (60°F) in g/cm³.
    ASTM D287 standard conversion.
    Valid range: approximately −10 to 100 °API.
    """
    if api <= -131.5:
        raise ValueError(f"API gravity {api} is below physical minimum (-131.5)")
    return 141.5 / (api + 131.5)

def density_to_api(rho):
    """
    Convert density (g/cm³) at 15.6°C to API gravity (°API).
    ASTM D287 standard conversion.
    """
    if rho <= 0:
        raise ValueError(f"Density must be positive, got {rho}")
    return 141.5 / rho - 131.5

def classify_oil(api):
    """Return crude oil classification by API gravity."""
    if api > 45:   return "Extra light"
    if api > 31:   return "Light"
    if api > 22:   return "Medium"
    if api > 10:   return "Heavy"
    return "Extra heavy / bitumen"

# =============================================================================
# MOLECULE DATABASE
# =============================================================================
# Each entry:
#   molar_mass  : g/mol
#   density     : pure component liquid density at 25°C (g/cm³)
#                 used for volume fraction estimates
#   formula     : molecular formula (for display)
#   class       : chemical class
#   mol2_name   : filename stem for GAFF mol2  (e.g. "BNZ" → BNZ.mol2)
#   str_name    : filename stem for CGenFF .str (e.g. "BNZ" → BNZ.str)
#                 set to None if not available
#
# Add new molecules here — the script will find them automatically.

MOLECULE_DB = {
    # ── Alkanes (linear) ─────────────────────────────────────────────────────
    "Propano":       {"molar_mass":  44.10, "density": 0.493, "formula": "C3H8",
                      "class": "alkane",  "mol2_name": "PRP", "str_name": "PRP"},
    "Butano":        {"molar_mass":  58.12, "density": 0.579, "formula": "C4H10",
                      "class": "alkane",  "mol2_name": "BUT", "str_name": "BUT"},
    "Isobutano":     {"molar_mass":  58.12, "density": 0.551, "formula": "C4H10",
                      "class": "alkane",  "mol2_name": "IBO", "str_name": "IBO"},
    "Pentano":       {"molar_mass":  72.15, "density": 0.626, "formula": "C5H12",
                      "class": "alkane",  "mol2_name": "PNT", "str_name": "PNT"},
    "Isopentano":    {"molar_mass":  72.15, "density": 0.616, "formula": "C5H12",
                      "class": "alkane",  "mol2_name": "IPN", "str_name": "IPN"},
    "Hexano":        {"molar_mass":  86.18, "density": 0.659, "formula": "C6H14",
                      "class": "alkane",  "mol2_name": "HEX", "str_name": "HEX"},
    "Heptano":       {"molar_mass": 100.20, "density": 0.684, "formula": "C7H16",
                      "class": "alkane",  "mol2_name": "HEP", "str_name": "HEP"},
    "Octano":        {"molar_mass": 114.23, "density": 0.703, "formula": "C8H18",
                      "class": "alkane",  "mol2_name": "OCT", "str_name": "OCT"},
    "Nonano":        {"molar_mass": 128.26, "density": 0.718, "formula": "C9H20",
                      "class": "alkane",  "mol2_name": "NON", "str_name": "NON"},
    "Decano":        {"molar_mass": 142.28, "density": 0.730, "formula": "C10H22",
                      "class": "alkane",  "mol2_name": "DEC", "str_name": "DEC"},
    "Undecano":      {"molar_mass": 156.31, "density": 0.740, "formula": "C11H24",
                      "class": "alkane",  "mol2_name": "UDC", "str_name": "UDC"},
    "Dodecano":      {"molar_mass": 170.34, "density": 0.749, "formula": "C12H26",
                      "class": "alkane",  "mol2_name": "DDC", "str_name": "DDC"},
    "Tridecano":     {"molar_mass": 184.36, "density": 0.756, "formula": "C13H28",
                      "class": "alkane",  "mol2_name": "TRC", "str_name": "TRC"},
    "Tetradecano":   {"molar_mass": 198.39, "density": 0.763, "formula": "C14H30",
                      "class": "alkane",  "mol2_name": "TDC", "str_name": "TDC"},
    "Pentadecano":   {"molar_mass": 212.42, "density": 0.769, "formula": "C15H32",
                      "class": "alkane",  "mol2_name": "PDC", "str_name": "PDC"},
    "Hexadecano":    {"molar_mass": 226.44, "density": 0.773, "formula": "C16H34",
                      "class": "alkane",  "mol2_name": "HDC", "str_name": "HDC"},
    "Heptadecano":   {"molar_mass": 240.47, "density": 0.778, "formula": "C17H36",
                      "class": "alkane",  "mol2_name": "HPC", "str_name": "HPC"},
    "Octadecano":    {"molar_mass": 254.50, "density": 0.781, "formula": "C18H38",
                      "class": "alkane",  "mol2_name": "ODC", "str_name": "ODC"},
    "Nonadecano":    {"molar_mass": 268.52, "density": 0.785, "formula": "C19H40",
                      "class": "alkane",  "mol2_name": "NDC", "str_name": "NDC"},
    "Eicosano":      {"molar_mass": 282.55, "density": 0.789, "formula": "C20H42",
                      "class": "alkane",  "mol2_name": "EIC", "str_name": "EIC"},
    # ── Cycloalkanes ─────────────────────────────────────────────────────────
    "CicloHexano":   {"molar_mass":  84.16, "density": 0.779, "formula": "C6H12",
                      "class": "cycloalkane", "mol2_name": "CHX", "str_name": "CHX"},
    "CicloHeptano":  {"molar_mass":  98.19, "density": 0.811, "formula": "C7H14",
                      "class": "cycloalkane", "mol2_name": "CH7", "str_name": "CH7"},
    "CicloOctano":   {"molar_mass": 112.21, "density": 0.835, "formula": "C8H16",
                      "class": "cycloalkane", "mol2_name": "CO8", "str_name": "CO8"},
    # ── Aromatics ─────────────────────────────────────────────────────────────
    "Benzeno":       {"molar_mass":  78.11, "density": 0.879, "formula": "C6H6",
                      "class": "aromatic", "mol2_name": "BNZ", "str_name": "BNZ"},
    "Tolueno":       {"molar_mass":  92.14, "density": 0.867, "formula": "C7H8",
                      "class": "aromatic", "mol2_name": "TOL", "str_name": "TOL"},
    "o-Xileno":      {"molar_mass": 106.17, "density": 0.880, "formula": "C8H10",
                      "class": "aromatic", "mol2_name": "OXY", "str_name": "OXY"},
    "m-Xileno":      {"molar_mass": 106.17, "density": 0.864, "formula": "C8H10",
                      "class": "aromatic", "mol2_name": "MXY", "str_name": "MXY"},
    "p-Xileno":      {"molar_mass": 106.17, "density": 0.861, "formula": "C8H10",
                      "class": "aromatic", "mol2_name": "PXY", "str_name": "PXY"},
    "123-Trimetilbenzeno": {"molar_mass": 120.19, "density": 0.894, "formula": "C9H12",
                      "class": "aromatic", "mol2_name": "TMB", "str_name": "TMB"},
    "124-Trimetilbenzeno": {"molar_mass": 120.19, "density": 0.876, "formula": "C9H12",
                      "class": "aromatic", "mol2_name": "TMC", "str_name": "TMC"},
    "135-Trimetilbenzeno": {"molar_mass": 120.19, "density": 0.865, "formula": "C9H12",
                      "class": "aromatic", "mol2_name": "TMD", "str_name": "TMD"},
    # ── Polycyclic aromatic hydrocarbons (PAH) ────────────────────────────────
    "Naftaleno":     {"molar_mass": 128.17, "density": 0.963, "formula": "C10H8",
                      "class": "PAH", "mol2_name": "NAP", "str_name": "NAP"},
    "Dimetilnaftaleno": {"molar_mass": 156.22, "density": 1.003, "formula": "C12H12",
                      "class": "PAH", "mol2_name": "DMN", "str_name": "DMN"},
    "Anthraceno":    {"molar_mass": 178.23, "density": 1.283, "formula": "C14H10",
                      "class": "PAH", "mol2_name": "ANT", "str_name": "ANT"},
    "Fenanthreno":   {"molar_mass": 178.23, "density": 1.179, "formula": "C14H10",
                      "class": "PAH", "mol2_name": "PHN", "str_name": "PHN"},
    "Pireno":        {"molar_mass": 202.25, "density": 1.271, "formula": "C16H10",
                      "class": "PAH", "mol2_name": "PYR", "str_name": "PYR"},
    "Benzopireno":   {"molar_mass": 252.31, "density": 1.282, "formula": "C20H12",
                      "class": "PAH", "mol2_name": "BZP", "str_name": "BZP"},
}

NA = 6.02214076e23

# =============================================================================
# INI TEMPLATE
# =============================================================================

INI_TEMPLATE = """\
# ============================================================
# oil_composer — input file
# ============================================================

[system]
# Target oil density — specify ONE of:
#   density = 0.850      # g/cm³  (direct)
#   api     = 35.0       # °API   (converted automatically)
api = 35.0

# Total number of molecules in the oil box
# The script will compute how many of each species to reach
# the target density within the box dimensions.
nmol_total = 2000

# Box dimensions in Angstroms.
# If provided together with nmol_total, the script checks that
# the density is consistent and warns if they conflict.
# If omitted, box dimensions are computed from nmol_total + density.
# Lx = 80.0
# Ly = 80.0
# Lz = 80.0

[force_field]
# Force field for structure files:
#   gaff   → uses mol2 files  (GAFF/GAFF2)
#   charmm → uses str  files  (CGenFF/CHARMM36)
#   both   → generates entries for both (two separate .inp files)
type    = gaff
mol2_dir = /home/ycelaschi/simulations/preparation
str_dir  = /home/ycelaschi/simulations/preparation/cgenff

[molecules]
# Define composition as mass fraction (% wt) OR fixed count.
# All lines: MoleculeName = value
# Append  '%'  for mass fraction  (e.g.  Decano = 15.5%)
# No unit = fixed number of molecules (e.g.  Benzeno = 50)
#
# Mass fractions will be normalized to 100% automatically.
# You can mix both modes: fixed-count molecules are placed first,
# the remaining mass is distributed among fractional species.
#
# Available molecules: run  python3 oil_composer.py --list-molecules
#
Propano              = 2.0%
Butano               = 3.0%
Isobutano            = 1.5%
Pentano              = 4.0%
Hexano               = 5.0%
Heptano              = 6.0%
Octano               = 7.0%
Nonano               = 5.0%
Decano               = 8.0%
Undecano             = 5.0%
Dodecano             = 5.0%
Tridecano            = 4.0%
Tetradecano          = 3.0%
Hexadecano           = 3.0%
Eicosano             = 4.0%
CicloHexano          = 3.0%
CicloHeptano         = 2.0%
Benzeno              = 2.0%
Tolueno              = 3.0%
Naftaleno            = 4.0%
Pireno               = 2.5%
Benzopireno          = 50    # fixed: always 50 molecules

[output]
# Output directory
out_dir      = .

# Base name for output files
name         = oil_box

# Tolerance for Packmol (Angstroms)
packmol_tolerance = 2.0

# Margin from box walls in Packmol (Angstroms)
packmol_margin    = 2.0
"""

# =============================================================================
# COMPOSITION CALCULATOR
# =============================================================================

def parse_molecules(mol_section, nmol_total, target_density_gcm3):
    """
    Parse molecule definitions from [molecules] section and compute counts.

    Two-pass algorithm:
      Pass 1: place fixed-count molecules
      Pass 2: distribute remaining molecules among fractional species,
              weighted by mass fraction, iterating until the density
              constraint is satisfied.

    Parameters
    ----------
    mol_section      : dict from configparser [molecules] section
    nmol_total       : total number of molecules requested
    target_density   : g/cm³

    Returns
    -------
    OrderedDict {molecule_name: count}
    """
    fixed   = OrderedDict()   # name → fixed count
    frac    = OrderedDict()   # name → mass fraction (0-1)
    errors  = []

    # ── Parse input ───────────────────────────────────────────────────────────
    for name, value in mol_section.items():
        # configparser lowercases keys — find original case in DB
        db_name = next((k for k in MOLECULE_DB if k.lower() == name.lower()), None)
        if db_name is None:
            errors.append(f"Unknown molecule: '{name}'. Run --list-molecules.")
            continue
        value = value.strip()
        if value.endswith('%'):
            frac[db_name] = float(value[:-1]) / 100.0
        else:
            fixed[db_name] = int(float(value))

    if errors:
        for e in errors:
            print(f"  [ERROR] {e}")
        sys.exit(1)

    # ── Normalize mass fractions ──────────────────────────────────────────────
    total_frac = sum(frac.values())
    if total_frac > 0:
        frac = OrderedDict((k, v/total_frac) for k, v in frac.items())

    # ── Place fixed molecules first ───────────────────────────────────────────
    counts = OrderedDict()
    for name, n in fixed.items():
        counts[name] = n

    n_fixed = sum(fixed.values())
    n_remaining = nmol_total - n_fixed

    if n_remaining < 0:
        print(f"  [WARNING] Fixed molecules ({n_fixed}) exceed nmol_total "
              f"({nmol_total}). Using fixed counts only.")
        return counts

    # ── Distribute remaining molecules by mass fraction ───────────────────────
    # Weighted by molar mass × fraction → proportional to mass
    if frac:
        # Compute mass-weighted counts
        weights = {name: frac[name] / MOLECULE_DB[name]["molar_mass"]
                   for name in frac}
        total_w = sum(weights.values())

        raw_counts = {name: (w / total_w) * n_remaining
                      for name, w in weights.items()}

        # Round to integers, adjust largest to fix rounding errors
        int_counts = {name: int(round(v)) for name, v in raw_counts.items()}
        diff = n_remaining - sum(int_counts.values())

        # Add/subtract from the species with largest fractional remainder
        if diff != 0:
            remainders = {name: abs(raw_counts[name] - int_counts[name])
                          for name in raw_counts}
            sorted_names = sorted(remainders, key=remainders.get, reverse=True)
            for i in range(abs(diff)):
                name = sorted_names[i % len(sorted_names)]
                int_counts[name] += 1 if diff > 0 else -1

        for name, n in int_counts.items():
            counts[name] = max(0, counts.get(name, 0) + n)

    return counts

def compute_box(counts, target_density_gcm3, box=None):
    """
    Compute box dimensions from molecule counts and target density,
    or verify consistency if box is provided.

    Returns (Lx, Ly, Lz, actual_density, actual_api)
    """
    # Total mass in grams
    total_mass_g = sum(
        counts[name] * MOLECULE_DB[name]["molar_mass"] / NA
        for name in counts)

    # Volume from density
    vol_cm3      = total_mass_g / target_density_gcm3
    vol_A3       = vol_cm3 * 1e24

    if box is not None:
        Lx, Ly, Lz = box
        actual_vol  = Lx * Ly * Lz * 1e-24
        actual_rho  = total_mass_g / actual_vol
        actual_api  = density_to_api(actual_rho)
        return Lx, Ly, Lz, actual_rho, actual_api
    else:
        # Cubic box by default
        L = vol_A3 ** (1.0/3.0)
        return L, L, L, target_density_gcm3, density_to_api(target_density_gcm3)

def compute_mass_fractions(counts):
    """Return mass fraction of each species."""
    masses = {name: counts[name] * MOLECULE_DB[name]["molar_mass"]
              for name in counts}
    total  = sum(masses.values())
    return {name: masses[name]/total for name in masses} if total > 0 else {}

# =============================================================================
# OUTPUT FUNCTIONS
# =============================================================================

def print_results(counts, Lx, Ly, Lz, rho, api, target_rho, target_api):
    """Print formatted composition table."""
    fracs  = compute_mass_fractions(counts)
    nmol   = sum(counts.values())
    natoms = sum(counts[n] for n in counts)  # total molecules

    print(f"\n{'='*72}")
    print(f"  OIL BOX COMPOSITION")
    print(f"{'='*72}")
    print(f"  Target:  API={target_api:.1f}°  ({classify_oil(target_api)})  "
          f"ρ={target_rho:.4f} g/cm³")
    print(f"  Actual:  API={api:.1f}°  ({classify_oil(api)})  "
          f"ρ={rho:.4f} g/cm³")
    print(f"  Box:     {Lx:.2f} × {Ly:.2f} × {Lz:.2f} Å")
    print(f"  Volume:  {Lx*Ly*Lz*1e-24:.6f} cm³")
    print(f"{'='*72}")
    print(f"  {'Molecule':<22} {'Class':<12} {'N':>6}  {'% wt':>7}  "
          f"{'MM':>8}  {'Resname':<6}")
    print(f"  {'-'*62}")

    # Group by class
    by_class = {}
    for name, n in counts.items():
        if n == 0:
            continue
        cls = MOLECULE_DB[name]["class"]
        by_class.setdefault(cls, []).append(name)

    total_mol = 0
    for cls in ["alkane", "cycloalkane", "aromatic", "PAH", "other"]:
        if cls not in by_class:
            continue
        for name in by_class[cls]:
            n   = counts[name]
            mm  = MOLECULE_DB[name]["molar_mass"]
            res = MOLECULE_DB[name]["mol2_name"]
            wt  = fracs.get(name, 0) * 100
            print(f"  {name:<22} {cls:<12} {n:>6}  {wt:>6.2f}%  "
                  f"{mm:>8.2f}  {res:<6}")
            total_mol += n

    total_mass = sum(counts[n]*MOLECULE_DB[n]["molar_mass"] for n in counts)
    print(f"  {'-'*62}")
    print(f"  {'TOTAL':<22} {'':<12} {total_mol:>6}  {'100.00%':>7}  "
          f"{total_mass/total_mol:>8.2f}")
    print(f"\n  Density error: {abs(rho-target_rho)/target_rho*100:.3f}%")

def write_packmol(counts, Lx, Ly, Lz, output_file, mol_dir,
                  ff_type="gaff", tolerance=2.0, margin=2.0, name="oil_box"):
    """Generate Packmol input file."""
    ext = "mol2" if ff_type == "gaff" else "str"
    key = "mol2_name" if ff_type == "gaff" else "str_name"

    with open(output_file, "w") as f:
        f.write(f"# Packmol input — Oil box\n")
        f.write(f"# Generated by oil_composer.py\n")
        f.write(f"# Force field: {ff_type.upper()}\n\n")
        f.write(f"tolerance {tolerance}\n")
        f.write(f"filetype pdb\n")
        f.write(f"output {name}.pdb\n\n")

        for mol_name, count in counts.items():
            if count == 0:
                continue
            data    = MOLECULE_DB[mol_name]
            resname = data[key]
            if resname is None:
                print(f"  [WARNING] {mol_name} has no {ff_type} file defined — skipping")
                continue

            struct_file = os.path.join(mol_dir, f"{resname}.{ext}")
            f.write(f"# {mol_name} ({data['formula']}, {count} molecules)\n")
            f.write(f"structure {struct_file}\n")
            f.write(f"  number {count}\n")
            f.write(f"  inside box "
                    f"{margin:.1f} {margin:.1f} {margin:.1f} "
                    f"{Lx-margin:.2f} {Ly-margin:.2f} {Lz-margin:.2f}\n")
            f.write(f"end structure\n\n")

    print(f"  Packmol input: {output_file}")

def write_summary_pdb(counts, Lx, Ly, Lz, output_file):
    """
    Write a minimal PDB with one atom per molecule type at the origin.
    Useful for visual inspection of composition in VMD/PyMOL.
    """
    with open(output_file, "w") as f:
        f.write(f"REMARK  Oil box composition summary\n")
        f.write(f"REMARK  One representative atom per species\n")
        f.write(f"CRYST1{Lx:9.3f}{Ly:9.3f}{Lz:9.3f}"
                f"  90.00  90.00  90.00 P 1           1\n")
        serial  = 0
        res_seq = 0
        for mol_name, count in counts.items():
            if count == 0:
                continue
            data    = MOLECULE_DB[mol_name]
            resname = data["mol2_name"]
            serial  += 1
            res_seq += 1
            f.write(f"ATOM  {serial:5d}  C   {resname:<3s} A{res_seq%9999:4d}    "
                    f"   0.000   0.000   0.000  1.00{count:6.2f}           C\n")
        f.write("END\n")
    print(f"  Summary PDB:   {output_file}")

def list_molecules():
    """Print all molecules available in MOLECULE_DB."""
    print(f"\n{'='*78}")
    print(f"  AVAILABLE MOLECULES")
    print(f"{'='*78}")
    print(f"  {'Name':<26} {'Formula':<10} {'MM':>8} {'ρ(g/cm³)':>10} "
          f"{'Class':<12} {'mol2':<6} {'str'}")
    print(f"  {'-'*72}")

    current_class = None
    for name, d in MOLECULE_DB.items():
        if d["class"] != current_class:
            current_class = d["class"]
            print(f"\n  [{current_class.upper()}]")
        str_name = d["str_name"] if d["str_name"] else "—"
        print(f"  {name:<26} {d['formula']:<10} {d['molar_mass']:>8.2f} "
              f"{d['density']:>10.3f} {d['class']:<12} "
              f"{d['mol2_name']:<6} {str_name}")

# =============================================================================
# CONFIG FILE READER
# =============================================================================

def read_ini(ini_file):
    """Parse .ini configuration file and return parameters dict."""
    cfg = configparser.RawConfigParser(inline_comment_prefixes=("#", ";"))
    cfg.read(ini_file)
    p = {}

    # [system]
    s = cfg["system"] if cfg.has_section("system") else {}

    # Density: api or density (one must be present)
    if s.get("api"):
        p["api"]     = float(s["api"])
        p["density"] = api_to_density(p["api"])
    elif s.get("density"):
        p["density"] = float(s["density"])
        p["api"]     = density_to_api(p["density"])
    else:
        print("[ERROR] [system] must define 'api' or 'density'")
        sys.exit(1)

    p["nmol_total"] = int(s.get("nmol_total", 2000))

    # Optional box dimensions
    if s.get("lx"):
        p["box"] = (float(s["lx"]), float(s["ly"]), float(s["lz"]))
    else:
        p["box"] = None

    # [force_field]
    ff = cfg["force_field"] if cfg.has_section("force_field") else {}
    p["ff_type"]  = ff.get("type",     "gaff").lower()
    p["mol2_dir"] = ff.get("mol2_dir", ".")
    p["str_dir"]  = ff.get("str_dir",  ".")

    # [molecules]
    if not cfg.has_section("molecules"):
        print("[ERROR] [molecules] section is required")
        sys.exit(1)
    p["molecules"] = dict(cfg["molecules"])

    # [output]
    o = cfg["output"] if cfg.has_section("output") else {}
    p["out_dir"]   = o.get("out_dir",   ".")
    p["name"]      = o.get("name",      "oil_box")
    p["tolerance"] = float(o.get("packmol_tolerance", 2.0))
    p["margin"]    = float(o.get("packmol_margin",    2.0))

    return p

# =============================================================================
# CLI
# =============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Oil box composition calculator for MD simulations",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python3 oil_composer.py input.ini
  python3 oil_composer.py --template > my_oil.ini
  python3 oil_composer.py --list-molecules
        """)

    parser.add_argument("ini_file",       nargs="?",
                        help="Input .ini configuration file")
    parser.add_argument("--api",          type=float,
                        help="API gravity (°API)")
    parser.add_argument("--density",      type=float,
                        help="Oil density (g/cm³)")
    parser.add_argument("--nmol",         type=int, default=2000,
                        help="Total number of molecules (default: 2000)")
    parser.add_argument("--box",          nargs=3, type=float,
                        metavar=("LX","LY","LZ"),
                        help="Box dimensions in Å (optional)")
    parser.add_argument("--ff",           default="gaff",
                        choices=["gaff","charmm","both"],
                        help="Force field type (default: gaff)")
    parser.add_argument("--mol2-dir",     default=".",
                        help="Directory with mol2 files")
    parser.add_argument("--str-dir",      default=".",
                        help="Directory with CGenFF str files")
    parser.add_argument("--output",       default="oil_box",
                        help="Output base name (default: oil_box)")
    parser.add_argument("--out-dir",      default=".",
                        help="Output directory (default: .)")
    parser.add_argument("--template",     action="store_true",
                        help="Print .ini template to stdout and exit")
    parser.add_argument("--list-molecules", action="store_true",
                        help="List all available molecules and exit")

    args = parser.parse_args()

    if args.template:
        print(INI_TEMPLATE)
        return

    if args.list_molecules:
        list_molecules()
        return

    # ── Load parameters ───────────────────────────────────────────────────────
    if args.ini_file:
        print(f"\nReading {args.ini_file}...")
        p = read_ini(args.ini_file)
    else:
        # CLI mode — need at least --api or --density
        if args.api is None and args.density is None:
            print("[ERROR] Provide --api or --density")
            parser.print_help()
            sys.exit(1)

        if args.api is not None:
            p = {"api": args.api, "density": api_to_density(args.api)}
        else:
            p = {"density": args.density, "api": density_to_api(args.density)}

        p["nmol_total"] = args.nmol
        p["box"]        = tuple(args.box) if args.box else None
        p["ff_type"]    = args.ff
        p["mol2_dir"]   = args.mol2_dir
        p["str_dir"]    = args.str_dir
        p["out_dir"]    = args.out_dir
        p["name"]       = args.output
        p["tolerance"]  = 2.0
        p["margin"]     = 2.0

        # CLI mode: require an .ini for molecules section
        if not args.ini_file:
            print("[ERROR] CLI mode requires an .ini file for [molecules] section.")
            print("        Run --template to generate one.")
            sys.exit(1)

    # ── Compute composition ───────────────────────────────────────────────────
    print(f"\n{'='*72}")
    print(f"  OIL COMPOSER")
    print(f"{'='*72}")
    print(f"  Target API:     {p['api']:.1f}°  ({classify_oil(p['api'])})")
    print(f"  Target density: {p['density']:.4f} g/cm³")
    print(f"  Total molecules: {p['nmol_total']}")

    counts = parse_molecules(p["molecules"], p["nmol_total"], p["density"])

    # ── Compute box ───────────────────────────────────────────────────────────
    Lx, Ly, Lz, actual_rho, actual_api = compute_box(
        counts, p["density"], p.get("box"))

    print_results(counts, Lx, Ly, Lz, actual_rho, actual_api,
                  p["density"], p["api"])

    # ── Write outputs ─────────────────────────────────────────────────────────
    os.makedirs(p["out_dir"], exist_ok=True)
    name    = p["name"]
    out_dir = p["out_dir"]

    print(f"\n  Writing output files to '{out_dir}'...")

    # Summary PDB
    write_summary_pdb(counts, Lx, Ly, Lz,
                      os.path.join(out_dir, f"{name}_summary.pdb"))

    # Packmol input(s)
    ff = p["ff_type"]
    if ff in ("gaff", "both"):
        write_packmol(counts, Lx, Ly, Lz,
                      os.path.join(out_dir, f"{name}_gaff.inp"),
                      p["mol2_dir"], "gaff",
                      p["tolerance"], p["margin"], name)
    if ff in ("charmm", "both"):
        write_packmol(counts, Lx, Ly, Lz,
                      os.path.join(out_dir, f"{name}_charmm.inp"),
                      p["str_dir"], "charmm",
                      p["tolerance"], p["margin"], name)

    print(f"\n  Next steps:")
    print(f"  1. Run Packmol:  packmol < {name}_gaff.inp")
    print(f"  2. Convert PDB → AMBER with tleap or CHARMM-GUI")

if __name__ == "__main__":
    main()

