#!/usr/bin/python3

import argparse
from prody import parsePDB, writePDB
import shutil
import sys

def check_boundaries(pdb_file, boundaries):
    """
    Check if the given boundaries are within the length of the protein.

    :param pdb_file: Path to the PDB file.
    :param boundaries: Tuple of (start, end) boundaries to check.
    :return: True if boundaries are valid, False otherwise.
    """
    # Parse the PDB file
    structure = parsePDB(pdb_file)

    # Get the sequence length of the protein
    sequence_length = structure.numResidues()

    # Extract start and end boundaries
    start, end = boundaries

    # Check if boundaries are within the sequence length
    if 1 <= start <= sequence_length and 1 <= end <= sequence_length and start <= end:
        return True
    else:
        return False

def subset_protein(pdb_file, boundaries, output_file):
    """
    Subset the protein to the given boundaries and save to a new PDB file.

    :param pdb_file: Path to the PDB file.
    :param boundaries: Tuple of (start, end) boundaries to subset.
    :param output_file: Path to save the subsetted PDB file.
    """
    # Parse the PDB file
    structure = parsePDB(pdb_file)

    # Extract start and end boundaries
    start, end = boundaries

    # Select residues within the boundaries
    subset = structure.select(f"resnum {start} to {end}")

    if subset is None:
        raise ValueError(f"No residues found in the range {start}-{end}.")

    # Write the subset to a new PDB file
    writePDB(output_file, subset)

if __name__ == "__main__":
    # Parse command-line arguments
    parser = argparse.ArgumentParser(description="Check if boundaries are valid for a given protein and subset the protein.")
    parser.add_argument("--uniprot_id", required=True, help="Uniprot ID of the protein.")
    parser.add_argument("--AF_file", required=True, help="Path to the AlphaFold PDB file.")
    parser.add_argument("--boundaries", required=True, help="Boundaries to check in the format start-end or 'all'.")
    parser.add_argument("--output_file", required=True, help="Path to save the subsetted PDB file.")
    args = parser.parse_args()

    # Handle 'all' boundaries
    if args.boundaries.lower() == "all":
        try:
            # Copy the entire PDB file to the output file
            shutil.copy(args.AF_file, args.output_file)
            print(f"Entire protein copied to {args.output_file}.")
            sys.exit(0)
        except FileNotFoundError:
            print(f"Error: PDB file not found at {args.AF_file}.", file=sys.stderr)
            sys.exit(1)
        except Exception as e:
            print(f"Error: {e}", file=sys.stderr)
            sys.exit(1)

    # Parse boundaries
    try:
        start, end = map(int, args.boundaries.split("-"))
        boundaries = (start, end)
    except ValueError:
        print(f"Invalid boundaries format: {args.boundaries}. Expected format: start-end or 'all'.", file=sys.stderr)
        sys.exit(1)

    # Check boundaries
    try:
        if check_boundaries(args.AF_file, boundaries):
            print(f"Boundaries {boundaries} for {args.uniprot_id} are valid.")
            # Subset the protein
            subset_protein(args.AF_file, boundaries, args.output_file)
            print(f"Subsetted protein saved to {args.output_file}.")
        else:
            print(f"Boundaries {boundaries} for {args.uniprot_id} are invalid.", file=sys.stderr)
            sys.exit(1)
    except FileNotFoundError:
        print(f"Error: PDB file not found at {args.AF_file}.", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)