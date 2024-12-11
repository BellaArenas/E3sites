# run this in each pesto directory

from prody import *
import sys, glob

# refmol = parsePDB("frame_0.pdb")
refmol = parsePDB(sys.argv[1])

# alert: in frame_*.pdb, the "NMA" cap is under an Icode; whereas in *_i0.pdb (pesto output), it is just a number
# so we need to use both resnum and Icode to represent the structure
# also the pesto files do not have hydrogens
resnums = []
for r in refmol.getHierView().iterResidues():
  resnums.append((r.getResnum(), r.getIcode()))

pesto_files = sorted(glob.glob("*_i0.pdb"))
for f in pesto_files:
  outf = f.replace(".pdb", "_reindex.pdb")
  mol = parsePDB(f)
  hv = mol.getHierView()
  assert hv.numResidues() == refmol.numResidues()
  for i, r in enumerate(hv.iterResidues()):
    r.setResnum(resnums[i][0])
    r.setIcode(resnums[i][1])
  writePDB("reindexed/" + outf, mol)
  
