# tested for AF

import os, glob

src_dir = './'
dest_dir = '/home/fzheng/work/projects/aromatic_cage/nextflow/inputs/structs/volpts'

fs = glob.glob('*/*_volpts.pdb')
fs.sort()

for f in fs:
    fbase = os.path.basename(f)
    uid, did, sid = fbase.split('-')[0], fbase.split('-')[1].split('_')[0], fbase.split('-')[1].split('_')[2]
    dest_f = f'AF_{uid}_F1.{did}_{sid}_volpts.pdb'
    os.system(f'cp {f} {dest_dir}/{dest_f}')