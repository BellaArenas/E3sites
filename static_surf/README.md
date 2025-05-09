# Static-Site

This is a subroutine of the main E3sites pipeline. This pipeline can be run independently of the pipeline in the main folder. The main goal of this workflow is to take a structure and run Masif and Pesto on that static structure.

## Inputs
- `input`: an input list of 1.) Uniprot IDs + boundaries or 2.) PDB Structure IDs the respective Chain IDs of interest. There is a template in this directory.

## Outputs

The main outputs to expect include:
- `tmalign/*matrix.txt`: Report regarding the similarity of the input structure and the queried structure.
- `pesto/*.pdb`: PeSTo outputs. 
-  `masif/*/pointcloud.pdb`: MaSIF outputs.
- `addPotentialtoPdb/*/*.add_masif.pdb`: The combined PeSTo and MaSIF outputs.

To visualize the color use this PyMol command:
```
spectrum b, blue_white_red, pdb_id.add_masif, 0,100
```