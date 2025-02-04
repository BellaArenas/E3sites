# Dynamic site

This is a subroutine of the main E3sites pipeline. This pipeline should be run before the pipeline in the main folder.

## Inputs

- `mxmd_path`: the path to the precomputed MxMD results. MxMD identifies the potential ligandable sites in protein structures.
- `input`: an input list of sites defining the scope of the analysis

## Outputs

The main outputs to expect include:
- `mxmd_score_aggregated.tsv`: a tsv file containing all the MxMD-based scores to evaluate the ligandabilities of the sites.
- `pesto_peaks_aggregated.tsv`: a tsv file containing all PeSTo-based scores to evaluate the PPI potential of the sites.

