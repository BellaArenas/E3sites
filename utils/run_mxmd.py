from schrodinger import structure
from schrodinger.job import jobcontrol
import os, sys, argparse, subprocess, glob, shutil

os.environ["USER"] = "docker-user"
os.system(os.environ["SCHRODINGER"] + "/jsc local-server-start")

MXMD = os.path.join(os.environ["SCHRODINGER"],"mxmd")
MULTISIM = os.path.join(os.environ["SCHRODINGER"],"utilities","multisim")

odir = os.getcwd()

parser = argparse.ArgumentParser(description='Run MXMD')
parser.add_argument('-i', '--input', nargs="+", help='Input mae files', required=True)
parser.add_argument('--maxjob', type=int, default=4, help='set equal to the number of GPU for best performance')
args = parser.parse_args()

gserv = "localhost"
nsim = "5"
eq_time = "10000"
snap_time = "2500"
solvent_list = "acetone,isopropanol,pyridine"
maxjob = str(args.maxjob)

for f in args.input:
    dirname, filename = os.path.dirname(f).split("/")[-1], os.path.basename(f)
    if os.path.exists(dirname + '/' + dirname + '_results'):
        continue
    os.chdir(dirname)
    print(f)

    # if no checkpoint to start with:
    if not os.path.exists(dirname + '-multisim_checkpoint'):
        cmd = [
            MXMD,
            "-prepare",
            "-probe",solvent_list,
            "-HOST",gserv,
            "-time-equilibrate",eq_time,"-time",snap_time,
            "-JOBNAME",dirname,
            "-nsim_per_probe",nsim,
            "-init-water-buffer","20",
            "-RETRIES", "3",
            filename
            ]
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        cmd = [
            MULTISIM,
            "-HOST",gserv,
            filename,
            "-JOBNAME",dirname,"-maxjob",maxjob,
            "-m", "{0}.msj".format(dirname),
            "-verbose"]
        job = jobcontrol.launch_job(cmd)
        job.wait() # comment out this line if using Schrodinger GCP
        os.chdir(odir)
        # break
    else:
        os.chdir(odir)
        # print("restart from checkpoint...") # NOT WORKING
        # cmd = [
        #     MXMD,
        #     "-prepare",
        #     "-probe",solvent_list,
        #     "-HOST",gserv,
        #     "-time-equilibrate",eq_time,"-time",snap_time,
        #     "-JOBNAME",dirname,
        #     "-nsim_per_probe",nsim,
        #     "-init-water-buffer","20",
        #     "-RESTART",
        #     "-RETRIES", "3",
        #     filename
        # ]
        # subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        # checkpoints = glob.glob('*-multisim_checkpoint*') + glob.glob('*/*-multisim_checkpoint')
        # cmd = [
        #     MULTISIM,
        #     "-HOST",gserv,
        #     "-JOBNAME",dirname,"-maxjob",maxjob,
        #     "-m", "{0}.msj".format(dirname),
        #     "-RESTART", ' '.join(checkpoints)
        #     # "-RESTART", dirname + '-multisim_checkpoint'
        #     ]
        # job = jobcontrol.launch_job(cmd)
        # os.chdir(odir)
