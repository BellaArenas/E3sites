# Dynamic site

This is a subroutine of the main E3sites pipeline. This pipeline can be run independently of the pipeline in the main folder.

## Inputs
- `input`: an input list of 1.) Uniprot IDs + boundaries or 2.) PDB Structure IDs the respective Chain IDs of interest

## Outputs

The main outputs to expect include:
- `tmalign/*matrix.txt`: Report regarding the similarity of the input structure and the queried structure.
- `pesto/*.pdb`: PeSTo outputs. 
-  `masif/*/pointcloud.pdb`: MaSIF outputs.
