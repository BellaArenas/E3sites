mol new input.cms
mol addfile input.xtc waitfor -1
set cleaned [atomselect top "element C or element O or element N or element S"]
$cleaned writepdb cleaned.pdb
animate write dcd cleaned.dcd sel $cleaned
quit
