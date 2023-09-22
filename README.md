# E3sites_Pipeline

## Setup 

This pipeline must be run locally on an AWS EC2 instance (no support of AWS Batch). 
1. Download the Docker image:  `docker pull 811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/rstudio:nextflow-pdb`
2. Prepare the inputs; all the inputs are listed in the params section of the main script, `e3sites.nf`
    - Pipeline specific inputs: `aws s3 sync s3://neomorph-static/App_IO/input/E3sites $baseDir/inputs`. Here `$baseDir` is the root directory of the pipeline code.
    - Other precomputed data or resources
    - External programs

## Run pipeline

- Dry run for previewing the execution diagram: `nextflow -c nextflow-preview.config run e3sites.nf -preview`. The execution diagram is [dag_e3sites.svg](dag_e3sites.svg).
- Production run: `nextflow -c nextflow-local.config run e3sites.nf`

## Update the pipeline

1. Make changes in the scripts under `scripts`.
2. Start a container and remember the container ID: `container_id=$(docker run -it -d 811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/rstudio:nextflow-pdb bash)`
3. Run `update-docker.sh $container_id` to commit the new scripts to the Docker image.

## Recommended rules of naming scripts and processes

- For a process in `e3sites.nf`, if it mainly runs a script in `scripts`, then make the name of the process and the script consistent; recommend no special characters, words are marked by capital letters
- For a process containing some Bash scripts (i.e. not associated with a script), recommend using all lower case letters in their names, separating words by underscores ("_").
