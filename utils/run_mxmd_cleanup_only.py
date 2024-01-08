import os, sys, argparse, subprocess, glob, shutil

RUN = os.path.join(os.environ["SCHRODINGER"],"run")
MXMD_CLEANUP = os.path.join(os.environ["SCHRODINGER"], "internal/lib/python3.8/site-packages/schrodinger/application/desmond/mxmd/mxmd_cleanup.py")

odir = os.getcwd()

parser = argparse.ArgumentParser(description='Run MXMD cleanup (stage 4) only for a subset of failed jobs')
parser.add_argument('-i', '--input', nargs="+", help='Input mae files', required=True)
args = parser.parse_args()

for f in args.input:
    if f.startswith('#'):
      continue
    dirname, filename = os.path.dirname(f), os.path.basename(f)
    if os.path.exists(dirname + '/' + dirname + '_results'):
      continue
    os.chdir(dirname)
    print(f)
    
    if os.path.exists(dirname + '-multisim_checkpoint'):
      cmd = [
        RUN,
        MXMD_CLEANUP,
        dirname + '-multisim_checkpoint'
      ]
      subprocess.run(cmd)
    else:
      pass
    
    os.chdir(odir)
      
    
