#!/bin/bash

pdb=$1

$SCHRODINGER/jsc local-server-start

$SCHRODINGER/utilities/prepwizard $pdb ${pdb/.pdb/.mae} \
  -fillsidechains -disulfides -captermini -nobondorders \
  -nohtreat -noepik -antibody_cdr_scheme Kabat -label_pkas -propka_pH 7.4 -noimpref \
  -preserve_st_titles -watdist 2 -mse \
  -HOST localhost -WAIT