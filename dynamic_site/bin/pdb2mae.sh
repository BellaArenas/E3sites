#!/bin/bash

pdb=$1

$SCHRODINGER/jsc local-server-start

$SCHRODINGER/run split_structue.py -m pdb -many_files ${pdb}_split.mae 

$SCHRODINGER/utilities/prepwizard ${pdb}_split_receptor1.mae ${pdb/.pdb/.mae} \
  -fillsidechains -disulfides -captermini -nobondorders \
  -nohtreat -noepik -antibody_cdr_scheme Kabat -label_pkas -propka_pH 7.4 -noimpref \
  -preserve_st_titles -watdist 2 -mse \
  -HOST localhost -WAIT