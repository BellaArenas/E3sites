# renumber the hotspot pdb file, so that each cosolvent molecule has a unique residue number

# this is preceded by a Schrodinger command converting hotspot.mae to hotspot.pdb
# $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae hotspot_0.mae -opdb hotspot_0.pdb

import os, glob
import numpy as np
from prody import *

resnames = ["ACN", "IPA", "PYR"]
mol_size = [10, 12, 11]

def count_solvent(pdb):
  mol = parsePDB(pdb)
  atom_resnames = mol.getResnames()
  atom_resnums = mol.getResnums()
  # start = 0
  count = []
  for i in range(len(resnames)):
    name, size = resnames[i], mol_size[i] 
    natoms = sum(atom_resnames==name)
    nres = int(natoms/size)
    # atom_resnums[atom_resnames==name] = np.ravel([[j+1]*size for j in range(start, start+int(natoms/size))])
    # start += natoms
    count.append(nres)
  with open(pdb.replace(".pdb", "_count.txt"), "w") as f:
    f.write("\n".join([resnames[i]+'\t'+str(count[i]) for i in range(len(count))]))
  
pdbs = sorted(glob.glob("hotspot_*.pdb"))

for pdb in pdbs:
  count_solvent(pdb)
  # print(f"Renumbered {pdb}")


