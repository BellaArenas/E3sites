#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

process runMasif {
    container '811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/dmasif:nextflow'
    label 'gpu'

    input:
        tuple val(id), path(pdb) // single chain pdb file

    output:
        tuple val(id), path("output/*/pointcloud.pdb")

    publishDir "${params.outdir}/${params.runname}/masif/output/$tag" // change later

    script:
        if( pdb.simpleName =~ /AF/ ) {
            tag0 = pdb.simpleName.replace("AF-", "").replace("-V3-", "-")
            tag = "${tag0}_A"
            """
            python3 /root/masif_scripts/masif_site_single.py $pdb A ${tag0}
            """
        }
        else {
            pid = pdb.simpleName.substring(0, 4)
            cid = pdb.simpleName.substring(5, 6)
            tag = "${pid}${cid}_${cid}"
            """
            python3 /root/masif_scripts/masif_site_single.py $pdb $cid $pid$cid
            """
        }

}


process runPesto {
    container '811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/pesto'
    label 'gpu'

    input:
        tuple val(id), path(pdb)

    output:
        tuple val(id), path("*_i0.pdb")

    publishDir "${params.outdir}/${params.runname}/pesto" // change later

    shell: // TODO, maybe need a conda python3
    '''
    wd=`realpath $PWD`
    cd /home/fzheng/PeSTo
    /home/fzheng/mambaforge/envs/pesto/bin/python3 apply_model.py --data-path $wd
    cd $wd
    '''
}