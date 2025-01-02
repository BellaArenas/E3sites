#!/home/docker-user/opt/schrodinger2023-2/run python3

import os, sys, glob, itertools
import numpy as np

domain = sys.argv[1]
odir = os.getcwd()

n_steps = 500
downsize_trj = 5 
downsize_pdb = 4 # 1/20 frames (1/4 stack with 1/5 above) will be extract for pesto

# remove solvent from each system

subdir = [sd for sd in glob.glob("*_5") if os.path.isdir(sd)]
for sd in subdir:
    os.chdir(sd)
    cmd_file = sd + "-in.cms"
    xtc_file = sd + ".xtc"
    cmd = f"$SCHRODINGER/run trj_extract_subsystem.py -t {xtc_file} -s 0:{n_steps}:{downsize_trj} -asl protein -whole {cmd_file} {sd}-prot"
    os.system(cmd)
    os.chdir(odir)

# concatenate the trajectory files across repeats, solvents into a single merged file

cms_files = sorted(glob.glob("*/*-prot-out.cms"))
xtc_files = sorted(glob.glob("*/*-prot.xtc"))
cmd = f"$SCHRODINGER/run trj_merge.py {cms_files[0]} {' '.join(xtc_files)} -o {domain} -concat 0 24 -output-trajectory-format xtc"
os.system(cmd)
os.system(f"mv {domain}-out.cms {domain}.cms")

# extract pdb (it looks like these pdb files are clean, no pseudo atoms)

n_concat_steps = int(len(subdir) * n_steps / downsize_trj) # err... but there are folders do not have 15 simulations...

os.makedirs("snapshots")
cmd = f'$SCHRODINGER/run trj2mae.py -s 0:{n_concat_steps}:{downsize_pdb} -extract-asl protein -align-asl protein -separate -out-format pdb {domain}.cms {domain}.xtc snapshots/{domain}.frame'
os.system(cmd)

# output a dataframe to store info of solvents and replicates (assume always the same for now)

# solvents, repeats = ['acetone', 'isopropanol', 'pyridine'], [0,1,2,3,4]
# combo = list(itertools.product(solvents, repeats))

cuts = np.linspace(0, n_concat_steps, len(subdir) + 1)
times = np.arange(cuts[1]) * 24

with open(f"{domain}.info.csv", "w") as fh:
    fh.write("Frame,Solvent,Replicate,Time(ps)\n")
    for i in range(len(cuts)-1):
        sol, rep = subdir[i].split("_")[-2].split("-")
        for f in np.arange(cuts[i], cuts[i+1]):
            fh.write(f"{int(f)},{sol},{rep},{times[int(f-cuts[i])]}\n")