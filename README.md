# E3sites_Pipeline

A Nextflow pipeline to generate surface annotations for E3 ligase structures, including aromatic cages, SiteMap, and MaSIF PPI potential.

The main script for this pipeline is `e3sites.nf`. See the [pipeline execution graph](e3sites.nf).

> **Note**
Schrodinger SiteMap software is required upstream to this pipeline. Because of its license, it is not easy to incorporate it into an end-to-end pipeline. There are several scripts related to that under `./utils`. More in the [SiteMap](#SiteMap) section below.

## Setup 

### Docker

This pipeline must be run locally on an AWS EC2 instance (no support of AWS Batch). 

Download the Docker image:  
```
docker pull 811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/rstudio:nextflow-pdb
```

## Input/Parameters

Prepare the inputs; all the inputs are listed in the params section of the main script, `e3sites.nf`

- Pipeline specific inputs. Copy them into the `inputs` folder of this repo:
    - `aws s3 sync s3://neomorph-static/App_IO/input/E3sites ./inputs`
- Other precomputed data or resources (TODO)
    - anything starts from `/home/fzheng/work/PDB`, see the repo [BioData2](https://github.com/NeomorphInc/BioData2)
    - *AlphaFold structure and DSSP files*
    - *Precomputed MASIF results in pointcloud formats*
- External programs
    - confind: download from [Public location](https://grigoryanlab.org/confind/) or *Neomorph location*.
    - PyMOL: install PyMOL locally
    - Set paths in the "outside tools" section in `e3sites.nf`

## Run

```
# dry-run
nextflow run e3sites.nf -preview -with-dag dag_e3sites.svg

# run
nextflow run e3sites.nf
```


## Update the pipeline

"nf" files can be edited directly. Scripts need to be commited to Docker after revision.
  
After making changes in the scripts under `scripts`.
```
container_id=$(docker run -it -d 811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/rstudio:nextflow-pdb bash)
./update-docker.sh $container_id
```

> **Note**
For a process in NF files, if it mainly runs a script in `scripts`, then make the name of the process and the script consistent; recommend no special characters, words are marked by capital letters
For a process containing some Bash scripts (i.e. not associated with a script), recommend using all lower case letters in their names, separating words by underscores ("_").

## SiteMap

## See also