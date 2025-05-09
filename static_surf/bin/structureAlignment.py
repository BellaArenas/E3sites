#!/usr/bin/env python3
import argparse
from prody import parsePDB, writePDB, matchAlign, superpose

def align_structure(mobile_pdb, target_pdb, output_pdb, seqid=50, overlap=30):
    print(f"[INFO] Reading mobile: {mobile_pdb}")
    mobile = parsePDB(mobile_pdb)
    target = parsePDB(target_pdb)

    mobile_sel = mobile.select("protein and not element H")
    target_sel = target.select("protein and not element H")

    if mobile_sel is None or target_sel is None:
        raise ValueError("Selections failed.")

    print("[INFO] Aligning using matchAlign...")
    result = matchAlign(mobile_sel, target_sel, seqid=seqid, overlap=overlap, pwalign=True)

    if result is None:
        raise ValueError("Alignment failed.")

    # matchAlign applies the transform to `mobile` in-place!
    print(f"[INFO] Writing aligned structure to {output_pdb}")
    writePDB(output_pdb, mobile)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Align a PDB structure to a reference and output full aligned file for MaSIF/PeSTo.")
    parser.add_argument("--mobile", required=True, help="Mobile (to align) PDB file")
    parser.add_argument("--target", required=True, help="Target (reference) PDB file")
    parser.add_argument("--output", required=True, help="Output file (aligned PDB)")
    parser.add_argument("--seqid", type=float, default=50, help="Minimum sequence identity for matchAlign")
    parser.add_argument("--overlap", type=float, default=30, help="Minimum sequence overlap for matchAlign")
    args = parser.parse_args()

    align_structure(args.mobile, args.target, args.output, seqid=args.seqid, overlap=args.overlap)
