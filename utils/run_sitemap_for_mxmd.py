import os, glob
from time import sleep

fs_mae = glob.glob('*/hotspot*.mae')
fs_mae.sort()

odir = os.getcwd()

for f in fs_mae:
    os.chdir(odir)
    d = os.path.dirname(f)
    base = os.path.basename(f)
    os.chdir(d)
    
    uid = d.split('/')[-1].split('_')[0]
    job = uid + '_' + base.replace('.mae', '')
    if os.path.exists(job + '.log'):
      continue
    print(f)
    prot = uid + '-input.mae'
    cmd = f'$SCHRODINGER/sitemap -j {job} -prot {prot} -lig {base} -sitebox 0.5 -maxsites 1 -keepvolpts yes -cleanup yes -writestructs no -writevis no -writegrids no'
    os.system(cmd)
    sleep(1)

os.chdir(odir)
