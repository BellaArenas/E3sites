# run this in each results directory in the MXMD folder

script=/home/fzheng/work/projects/aromatic_cage/nextflow/utils

for mae in hotspot_*.mae; do [ -f ${mae/.mae/.pdb} ] || $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae $mae -opdb ${mae/.mae/.pdb}; done
    
[ -f acetone.pdb ] || $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae acetone.mae -opdb acetone.pdb
[ -f isopropanol.pdb ] || $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae isopropanol.mae -opdb isopropanol.pdb
[ -f pyridine.pdb ] || $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae pyridine.mae -opdb pyridine.pdb

python3 $script/hotspot_count_solvent.py 2>/dev/null
python3 $script/hotspot_compatibility.py 2>/dev/null
