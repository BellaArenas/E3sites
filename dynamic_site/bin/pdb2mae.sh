#!/bin/bash

base=$1

$SCHRODINGER/jsc local-server-start

$SCHRODINGER/run split_structure.py -m pdb -many_files ${base}.pdb ${base}_split.mae 

$SCHRODINGER/utilities/prepwizard ${base}_split_receptor1.mae ${base}.mae \
  -fillsidechains -disulfides -captermini -nobondorders \
  -nohtreat -noepik -antibody_cdr_scheme Kabat -label_pkas -propka_pH 7.4 -noimpref \
  -preserve_st_titles -watdist 2 -mse \
  -HOST localhost -WAIT