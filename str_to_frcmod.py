#!/usr/bin/env python3
"""
str_to_frcmod.py
================
Convert CGenFF .str files to AMBER .frcmod format using ParmEd 4.3.0.

Tested API (ParmEd 4.3.0):
  - CharmmParameterSet(rtf, prm, str)  — load FF + molecule str
  - AmberParameterSet.from_structure(struct)  — convert to AMBER
  - AmberParameterSet.write(dest)  — write frcmod (positional arg)

Usage
-----
  # Convert all .str files in a directory
  python3 str_to_frcmod.py \\
      --toppar /home/ycelaschi/simulations/toppar \\
      --str-dir /home/ycelaschi/simulations/preparation/cgenff_ready \\
      --out-dir /home/ycelaschi/simulations/preparation/cgenff_ready

  # Convert a single molecule (test first)
  python3 str_to_frcmod.py --single BZP \\
      --toppar /home/ycelaschi/simulations/toppar \\
      --str-dir /home/ycelaschi/simulations/preparation/cgenff_ready \\
      --out-dir /home/ycelaschi/simulations/preparation/cgenff_ready

  # Check penalty scores before converting
  python3 str_to_frcmod.py --check-penalties \\
      --str-dir /home/ycelaschi/simulations/preparation/cgenff_ready

Requirements
------------
  ParmEd 4.3.0
  conda install -c conda-forge parmed

Penalty score guide (CGenFF)
-----------------------------
   0-10 : good analogy, ready to use
  10-50 : basic validation recommended
   >50  : poor analogy, QM optimization required
"""

import argparse
import glob
import os
import re
import sys
import time

# =============================================================================
# PENALTY SCORE READER
# =============================================================================

def get_max_penalty(str_file):
    """Extract the maximum penalty score from a CGenFF .str file."""
    max_penalty = None
    try:
        with open(str_file) as f:
            for line in f:
                matches = re.findall(r'penalty\s*=\s*([\d.]+)', line, re.I)
                for m in matches:
                    p = float(m)
                    if max_penalty is None or p > max_penalty:
                        max_penalty = p
    except Exception:
        pass
    return max_penalty

def check_penalties(str_dir):
    """Scan all .str files and report CGenFF penalty scores."""
    str_files = sorted(glob.glob(os.path.join(str_dir, "*.str")))
    if not str_files:
        print(f"No .str files found in {str_dir}")
        return

    print(f"\n{'='*58}")
    print(f"  CGENFF PENALTY SCORES — {len(str_files)} molecules")
    print(f"{'='*58}")
    print(f"  {'Molecule':<10} {'Max Penalty':>12}  Status")
    print(f"  {'-'*48}")

    needs_validation   = []
    needs_optimization = []

    for str_file in str_files:
        resname = os.path.basename(str_file).replace(".str", "")
        penalty = get_max_penalty(str_file)

        if penalty is None:
            status, flag = "no penalty info", " "
        elif penalty == 0:
            status, flag = "excellent",            "OK  "
        elif penalty <= 10:
            status, flag = "good",                 "OK  "
        elif penalty <= 50:
            status, flag = "validate recommended", "WARN"
            needs_validation.append(resname)
        else:
            status, flag = "OPTIMIZE REQUIRED",   "FAIL"
            needs_optimization.append(resname)

        pen_str = f"{penalty:.1f}" if penalty is not None else "  n/a"
        print(f"  {resname:<10} {pen_str:>12}  [{flag}] {status}")

    print(f"\n  Summary:")
    if needs_optimization:
        print(f"  [FAIL] Requires QM optimization : {', '.join(needs_optimization)}")
    if needs_validation:
        print(f"  [WARN] Needs validation         : {', '.join(needs_validation)}")
    if not needs_optimization and not needs_validation:
        print(f"  [OK]   All molecules have good analogy (penalty <= 10)")

# =============================================================================
# MAIN CONVERSION — ParmEd 4.3.0
# =============================================================================

def convert_all(toppar_dir, str_dir, out_dir, molecules=None, verbose=True):
    """
    Convert CGenFF .str files to AMBER .frcmod using ParmEd 4.3.0.

    Workflow per molecule:
      1. Load CharmmParameterSet(rtf, prm, str) — base FF + molecule str
      2. Load mol2 structure with parmed.load_file()
      3. Assign CHARMM atom types and charges from residue template
      4. AmberParameterSet.from_structure(struct) — convert to AMBER
      5. amber.write(frcmod_path) — write output

    Parameters
    ----------
    toppar_dir : path to CHARMM36 toppar directory
    str_dir    : directory containing .str and .mol2 files
    out_dir    : output directory for .frcmod files
    molecules  : list of resnames (None = all .str in str_dir)
    verbose    : print per-molecule progress
    """
    # ── Import ParmEd ─────────────────────────────────────────────────────────
    try:
        import parmed
        from parmed.charmm import CharmmParameterSet
        from parmed.amber import AmberParameterSet
    except ImportError:
        print("[ERROR] ParmEd not found.")
        print("        Install: conda install -c conda-forge parmed")
        sys.exit(1)

    os.makedirs(out_dir, exist_ok=True)

    # ── Locate base force field files ─────────────────────────────────────────
    rtf_file  = os.path.join(toppar_dir, "top_all36_cgenff.rtf")
    prm_file  = os.path.join(toppar_dir, "par_all36_cgenff.prm")

    for f in [rtf_file, prm_file]:
        if not os.path.exists(f):
            print(f"[ERROR] Base force field file not found: {f}")
            sys.exit(1)

    # ── Find .str files to process ────────────────────────────────────────────
    if molecules:
        str_files = {res: os.path.join(str_dir, f"{res}.str")
                     for res in molecules}
    else:
        str_files = {
            os.path.basename(f).replace(".str", ""): f
            for f in sorted(glob.glob(os.path.join(str_dir, "*.str")))
        }

    if not str_files:
        print(f"[ERROR] No .str files found in {str_dir}")
        sys.exit(1)

    n_total = len(str_files)
    print(f"\nConverting {n_total} str -> frcmod  (ParmEd {parmed.__version__})")
    print(f"  Source : {str_dir}")
    print(f"  Output : {out_dir}")
    print(f"  Toppar : {toppar_dir}\n")

    # ── Pre-warm OS filesystem cache ──────────────────────────────────────────
    # par_all36_cgenff.prm is large (~1M chars). After the first load,
    # the OS caches it in RAM and subsequent loads are 5-10x faster.
    print("Pre-loading base CHARMM36/CGenFF force field...")
    print("(This may take 1-3 minutes on first run)")
    t0 = time.time()
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _ = CharmmParameterSet(rtf_file, prm_file)
    t1 = time.time()
    print(f"  Base FF loaded in {t1-t0:.1f}s — subsequent loads will be faster\n")

    success = []
    failed  = []

    # ── Process each molecule ─────────────────────────────────────────────────
    for i, (resname, str_file) in enumerate(str_files.items(), start=1):

        t_mol       = time.time()
        frcmod_file = os.path.join(out_dir, f"{resname}.frcmod")
        mol2_file   = os.path.join(str_dir,  f"{resname}.mol2")

        # Check input files
        if not os.path.exists(str_file):
            print(f"  [{i:2d}/{n_total}] [SKIP] {resname:<6s} — .str not found")
            failed.append(resname)
            continue

        if not os.path.exists(mol2_file):
            print(f"  [{i:2d}/{n_total}] [SKIP] {resname:<6s} — .mol2 not found")
            failed.append(resname)
            continue

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")

                # Step 1: Load base FF + molecule-specific .str
                # CharmmParameterSet merges all files; the .str contributes
                # the residue topology (RESI block) and any extra parameters
                params = CharmmParameterSet(rtf_file, prm_file, str_file)

                # Step 2: Load 3D structure from mol2
                # Provides connectivity and coordinates
                struct = parmed.load_file(mol2_file, structure=True)

                # Step 3: Assign CHARMM atom types and charges
                # from the residue template in the CharmmParameterSet.
                # This is necessary because mol2 has element symbols (C, H)
                # but AMBER/tleap needs CHARMM types (CG2R61, HGR61, etc.)
                for residue in struct.residues:
                    if residue.name in params.residues:
                        template = params.residues[residue.name]
                        for atom, tatom in zip(residue.atoms, template.atoms):
                            atom.type   = tatom.type
                            atom.charge = tatom.charge

                # Step 4: Convert to AMBER parameter set
                # from_structure extracts only parameters used by this
                # molecule — avoids dumping the entire CGenFF database
                amber = AmberParameterSet.from_structure(struct)

                # Step 5: Write .frcmod (positional argument in ParmEd 4.3.0)
                amber.write(frcmod_file)

            # Report
            dt      = time.time() - t_mol
            penalty = get_max_penalty(str_file)
            pen_str = f"penalty={penalty:.1f}" if penalty is not None else ""
            warn    = ""
            if penalty is not None:
                if penalty > 50:
                    warn = "  [WARN] HIGH PENALTY — validate!"
                elif penalty > 10:
                    warn = "  [WARN] basic validation recommended"

            if verbose:
                print(f"  [{i:2d}/{n_total}] [OK]   {resname:<6s}  "
                      f"{dt:5.1f}s  {pen_str}{warn}")

            success.append(resname)

        except Exception as e:
            print(f"  [{i:2d}/{n_total}] [FAIL] {resname:<6s} — {e}")
            failed.append(resname)

    # ── Summary ───────────────────────────────────────────────────────────────
    t_total = time.time() - t1
    print(f"\n{'='*60}")
    print(f"  Converted : {len(success)}/{n_total}  in {t_total:.1f}s")
    if failed:
        print(f"  Failed    : {', '.join(failed)}")
    else:
        print(f"  All molecules converted successfully!")
    print(f"  Output    : {out_dir}")
    print(f"{'='*60}")

    return success, failed

# =============================================================================
# CLI
# =============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Convert CGenFF .str to AMBER .frcmod (ParmEd 4.3.0)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Convert all molecules
  python3 str_to_frcmod.py \\
      --toppar /home/ycelaschi/simulations/toppar \\
      --str-dir /home/ycelaschi/simulations/preparation/cgenff_ready \\
      --out-dir /home/ycelaschi/simulations/preparation/cgenff_ready

  # Convert a single molecule (test first)
  python3 str_to_frcmod.py --single BZP \\
      --toppar /home/ycelaschi/simulations/toppar \\
      --str-dir /home/ycelaschi/simulations/preparation/cgenff_ready \\
      --out-dir /home/ycelaschi/simulations/preparation/cgenff_ready

  # Check penalty scores
  python3 str_to_frcmod.py --check-penalties \\
      --str-dir /home/ycelaschi/simulations/preparation/cgenff_ready
        """)

    parser.add_argument("--toppar",
                        default="/home/ycelaschi/simulations/toppar",
                        help="CHARMM36 toppar directory")
    parser.add_argument("--str-dir",
                        default=".",
                        help="Directory with CGenFF .str and .mol2 files")
    parser.add_argument("--out-dir",
                        default=None,
                        help="Output directory for .frcmod files "
                             "(default: same as --str-dir)")
    parser.add_argument("--single",
                        type=str, metavar="RESNAME",
                        help="Convert only this residue (e.g. --single BZP)")
    parser.add_argument("--check-penalties",
                        action="store_true",
                        help="Report CGenFF penalty scores and exit")
    parser.add_argument("--quiet",
                        action="store_true",
                        help="Suppress per-molecule output")

    args    = parser.parse_args()
    out_dir = args.out_dir or args.str_dir

    if args.check_penalties:
        check_penalties(args.str_dir)
        return

    molecules = [args.single] if args.single else None

    success, failed = convert_all(
        toppar_dir = args.toppar,
        str_dir    = args.str_dir,
        out_dir    = out_dir,
        molecules  = molecules,
        verbose    = not args.quiet,
    )

    sys.exit(0 if not failed else 1)

if __name__ == "__main__":
    main()
