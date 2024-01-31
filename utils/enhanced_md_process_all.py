import os, glob, multiprocessing, subprocess

def run_command(d):
    odir = os.getcwd()
    #print(f"Running: {d}")
    
    os.chdir(f"{d}/{d}_results")
    subprocess.run("/home/fzheng/work/projects/aromatic_cage/nextflow/utils/enhanced_md_process.sh", shell=True)
    os.chdir(odir)
    
    print(f"Finished: {d}")

# Define the maximum number of cores to use
max_cores = 7

dirnames = sorted([d for d in os.listdir(".") if os.path.isdir(d) and len(glob.glob(f"{d}/{d}_results/hotspot_*.mae"))])

# Create a pool of processes
with multiprocessing.Pool(max_cores) as pool:
    # Map the run_command function to the commands
    pool.map(run_command, dirnames)
