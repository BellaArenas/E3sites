#!/home/docker-user/opt/schrodinger2024-3/run python3

from schrodinger import structure
from schrodinger.structutils import analyze
from schrodinger.job import jobcontrol
import os, sys, re, argparse, time
import tempfile
from schrodinger.application.licensing.licserver import client

# Check if licenses are available and stall until they are
def check_licenses():
    with tempfile.NamedTemporaryFile() as temp_output:
        client.execute_lictool(["status", "-licsrv-hostport", "neomorph-odl-license.slm.schrodinger.com:53000"], temp_output)
        temp_output.seek(0)
        content = temp_output.read().decode()
        match = re.search(r'Users of DESMOND_GPGPU: \(Total of (\d+) licenses issued; Total of (\d+) licenses in use; Total of (\d+) licenses available\)', content)
        if match:
            total_licenses = int(match.group(1))
            licenses_in_use = int(match.group(2))
            licenses_available = int(match.group(3))
            print(f"Total licenses: {total_licenses}, licenses in use: {licenses_in_use}, licenses available: {licenses_available}")
            return licenses_available > 0
        else:
          print("Failed to parse license status output.")
    return False

os.environ["USER"] = "docker-user"
os.system("/home/docker-user/opt/schrodinger2024-3/jsc local-server-start")

parser = argparse.ArgumentParser(description='Run MXMD')
parser.add_argument('--inp', type=str, help='Input mae file, also defines the name of the job')
parser.add_argument('--n_sim', type=int, help='Number of simulations per probe')
parser.add_argument('--max_jobs', default=4, type=int, help='Number of simulations per probe')
parser.add_argument('--eq_time', type=int, help='Equilibration time')
parser.add_argument('--pr_time', type=int, help='Production time')
parser.add_argument('--solvent_list', type=str, help='List of solvents')
args = parser.parse_args()

MXMD = os.path.join(os.environ["SCHRODINGER"],"mxmd")

serv = "localhost"

job_name = args.inp.replace(".mae", "")

start_time = time.time()
while not check_licenses():
    if time.time() - start_time > 360:
        print("Failed to obtain a license within the maximum wait time.")
        sys.exit(1)
    print("No licenses available. Waiting and retrying...")
    time.sleep(60)

cmd = [
  MXMD,
  "-HOST",serv,
  "-probe", args.solvent_list,
  "-time-equilibrate", args.eq_time,
  "-time", args.pr_time,
  "-JOBNAME", job_name,
  "-nsim_per_probe", args.n_sim,
  "-init-water-buffer", 20,
  "-maxjob", args.max_jobs,
  args.inp
]
cmd = [str(x) for x in cmd]

job = jobcontrol.launch_job(cmd)
job.wait()

