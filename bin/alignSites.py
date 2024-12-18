import os, sys, argparse
import pandas as pd
import numpy as np
from prody import *
from scipy.spatial.distance import cdist
confProDy(verbosity="warning")

def convertResidueNumber(uniprot_resnum: list[int], af_segment_profile: str) -> list[int]:
    """
    when we use part of the uniprot sequence as the AF input, residues will be renumbered. Thus we have this problem to find the residues corresponding to a set of numbers according to the Uniprot coordinates.
    params: uniprot_number
    params: af_segment_profile: in a format like "start-end:gapLen:start-end"
    for example, CRBN: 47-427
    DCAF15 has a gap, 35-272:20:387-600
    """
    af_segs = af_segment_profile.split(":")
    residues = []
    for seg in af_segs:
        if "-" in seg:
            start, end = seg.split("-")
            residues.extend(list(range(int(start), int(end)+1)))
        else:
            residues.extend(["-"]*int(seg))
    # for each input uniprot number, find the corresponding residue number
    renumbered_resnum = []
    for num in uniprot_resnum:
        if num in residues:
            renumbered_resnum.append(residues.index(num)+1)
        else:
            renumbered_resnum.append("-")
    return renumbered_resnum


def readSiteMapPointCloud(mol):
    vpt = mol.select('resname vpt')
    arr_list = []
    if vpt == None:
        return arr_list
    
    for n in np.unique(vpt.getResnums()):
        vptres = vpt.select(f'resnum {n}')
        arr_list.append(vptres.getCoords())
    
    return np.vstack(arr_list)


def getSiteResidues(site: np.ndarray, refmol, distance = 5.0):
    """
    Get the residues around the site
    """
    refmol = refmol.select('protein')
    refresnums = refmol.select('name CA').getResnums()
    site_residues = []
    for i, res in enumerate(refresnums):
        res_coord= refmol.select(f"resnum {res}").getCoords()
        if np.min(cdist(site, res_coord)) < distance:
            site_residues.append(refresnums[i])
    return site_residues


def removeLinker(af_segment_profile):
    """
    locate the linker region in the AF sequence
    """
    af_segs = af_segment_profile.split(":")
    residues = []
    for seg in af_segs:
        if "-" in seg:
            start, end = seg.split("-")
            residues.extend(list(range(int(start), int(end)+1)))
        else:
            residues.extend(["-"]*int(seg))
    non_linker_pos = [i+1 for i, r in enumerate(residues) if r != "-"]
    return non_linker_pos

parser= argparse.ArgumentParser(description="Align structures around a site")
parser.add_argument("-s", "--site", required=True, help="Site to align around; it is a pdb file with vpt residues - output of sitemap")
parser.add_argument("-r", "--reference", required=True, help="Reference structure")
# parser.add_argument("-l", required=True, help="")
parser.add_argument("--ensemble", nargs="+", help="a list of structures to align")
parser.add_argument("--af_desc", required=True, type=str, help="a string describing how the input sequences were modified before AF multistate prediction")
parser.add_argument("-o", default="./", help="Output directory")
args = parser.parse_args()

site_coords = readSiteMapPointCloud(parsePDB(args.site))
refmol = parsePDB(args.reference).select('protein')
site_residues = getSiteResidues(site_coords, refmol)
site_residues_renumbered = convertResidueNumber(site_residues, args.af_desc)
site_residues_ref_used = [str(r) for i, r in enumerate(site_residues) if site_residues_renumbered[i] != "-"]
site_residues_renumbered = [str(r) for r in site_residues_renumbered if r != "-"]
non_linker_residues = [str(r) for r in removeLinker(args.af_desc)]

os.makedirs(args.o, exist_ok=True)

assert "_volpts.pdb" in args.site, "The site file should be the output of sitemap"
uniprot = os.path.basename(args.site).split("_")[1]
dom_id = os.path.basename(args.site).split(".")[1].replace("_volpts", "")

df_out = pd.DataFrame({"model_file": args.ensemble, "site_id": uniprot + "_" + dom_id, "rmsd_to_af_db": np.nan, "aligned_model_file": np.nan, "site_residue": ",".join(site_residues_renumbered)})

dic_rmsd = {}
dic_aln_models = {}
for i, p in enumerate(args.ensemble):
    mol = parsePDB(p)
    trans = calcTransformation(
        mol.select("backbone and resnum " + " ".join(site_residues_renumbered)),
        refmol.select("backbone and resnum " + " ".join(site_residues_ref_used))
    )
    mol1 = applyTransformation(trans, mol)
    rmsd = calcRMSD(
        mol1.select("heavy and resnum " + " ".join(site_residues_renumbered)),
        refmol.select("heavy and resnum " + " ".join(site_residues_ref_used))
        )
    dic_rmsd[i] = rmsd
    dic_aln_models[i] = f"{args.o}/model{i}.pdb"
    writePDB(f"{args.o}/model{i}.pdb", mol1.select("resnum " + " ".join(non_linker_residues))) # now the model is aligned to the reference structure

df_out["rmsd_to_af_db"] = pd.Series(dic_rmsd)
df_out["rmsd_to_af_db"] = df_out["rmsd_to_af_db"].round(2)
df_out["aligned_model_file"] = pd.Series(dic_aln_models)
df_out.to_csv(f"{args.o}/align_to_ref_results.tsv", index=False, sep="\t")