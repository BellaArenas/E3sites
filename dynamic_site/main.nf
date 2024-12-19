#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

process cleanupTraj {
    // cleanup the trajectory files from Schrodinger MxMD
    // only keep protein atoms; subsample concatenate all trajs (different solvent, replicates) into one, and generate a dataframe to track this process
    
    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"
    memory '8 GB'

    input:
        tuple val(domain), path(mxmd_files)

    output:
        tuple path("${domain}.cms"), path("${domain}.xtc"), emit: trj
        path("${domain}.info.csv"), emit: info
        path "snapshots/${domain}*.pdb", emit: pdb // include merged cms, xtc, and dataframe; also the pdb files 

    // not publish since xtc files are quite big

    script:
    """
    for f in *.tgz; do tar -xvf \$f; done
    run_schrodinger.py $domain
    """
}

process convertInVMD {
    // convert the merged.cms and merged.xtc to pdb and dcd files in VMD for easier analysis in other programs

    input:
        tuple path(cms), path(xtc)
        path tcl

    output:
        tuple path("${domain}.dcd"), path("${domain}.pdb")

    publishDir "${params.outdir}/${params.runname}/${domain}", mode: 'copy'

    script:
    domain = xtc.simpleName
    """
    mv $cms input.cms
    mv $xtc input.xtc
    vmd -dispdev text -e $tcl
    mv cleaned.dcd ${domain}.dcd
    mv cleaned.pdb ${domain}.pdb
    """
}

process runPesto {
    // run PeSTo on the snapshots extracted from the trajectory

    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/pesto"
    label 'gpu'
    accelerator 1

    input:
        path pdbs

    output:
        path "*_i0.pdb"

    shell: // TODO, maybe need a conda python3
    '''
    wd=`realpath $PWD`
    cd /home/fzheng/PeSTo
    /home/fzheng/mambaforge/envs/pesto/bin/python3 apply_model.py --data-path $wd
    cd $wd
    '''
}

process reindexPesto {
    // pesto file always renumber from 1, also has another issues about the terminal caps, thus they need to be renumbered

    input:
        tuple path(refpdb), path(pdbs)

    output:
        path "${domain}.pesto_reindex.tar.gz"

    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    script:
    domain = refpdb.simpleName
    """
    pesto_file_reindex.py $refpdb
    tar -czf ${domain}.pesto_reindex.tar.gz -C reindexed .
    """

}

process calcSitePestoScore {
    // calculate the PeSTo score for each site; note there could be multiple sites for one protein
    // will output a dataframe with the distribution of the pesto score; will also do some summary statistics

    input:
        tuple val(domain), path(files1), path(files2), path(files3), path(files4) // order 1,2,3 does not matter

    output:
        path "${domain}.*pesto.tsv"// multiple files, one for each site
    
    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    script:
    """
    tar -xf ${domain}.pesto_reindex.tar.gz
    calcSitePestoScore.py 
    """
}

process calculateMode {
    // project MD structures to one axis that most explain the PeSTo score and calculate the collective motion to explain the PeSTo score
    input:
        tuple val(domain), path(files1), path(files2) // all other types of input files (order does not matter; figure out extension in script)
    
    output:
        path "*.nmd" // multiple sites

    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    script:
    """
    tar -xf ${domain}.pesto_reindex.tar.gz
    calculateMode.py
    """
}

process calculateMaxPeak {
    // apply Gaussian mixture model to fit the distribution and extract the center of the maximum peak

    input:
        tuple val(domain), path(files)
    
    output:
        path "${domain}.peaks.tsv"

    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    script:
    """
    calculateMaxPeak.py
    """
}

// THINK: should AFensemble be included here? Maybe as a separate pipeline?

workflow {

    // read input files, including mxmd (many per domain), sitemap (one per site), pesto (one per domain)
    lines = Channel.fromPath(params.input).splitCsv()
    
    mxmd_files = lines.map{ l -> file("${params.mxmd_path}/${l[0]}-D${l[1]}/*/*_5-out.tgz") }.unique().filter{ it.size() > 0 }
    sitemap_files = lines.map{ l -> [
        "${l[0]}-D${l[1]}".toString(), 
        file("${params.sitemap_path}/AF_${l[0]}_F1.D${l[1]}_${l[2]}_volpts.pdb")
        ] }.unique()
        .groupTuple()
        .map{ [it[0], it[1].flatten() ]}
        .filter{ it[1].size() > 0 }  // one domain can have many sites. This is made complicate, but because want to accept both types of defining inputs; see site_list.csv
    pesto_files = lines.map{ l -> [
        "${l[0]}-D${l[1]}".toString(), 
        file("${params.pesto_path}/${l[0]}/domain${l[1]}/AF-${l[0]}-V3-domain${l[1]}_pesto.pdb")
        ] }.unique().filter{ it[1].exists() }

    // mxmd_files.view()
    // pesto_files.view()
    // sitemap_files.view()

    mxmd_files.map{ [it[0].toString().split("/")[-3], it] }.set{ mxmd_files }
    sitemap_files.join(pesto_files).set{ ref_files } // join make sure only those keys exists in both array can proceed
    
    // ref_files.view()
    
    cleanupTraj(mxmd_files)
    convertInVMD(
        cleanupTraj.out.trj, params.tcl
        ).map{ [it[1].simpleName, it[1]] }
        .set{ ref_frame }
    runPesto(
        cleanupTraj.out.pdb
        ).map{ [it[0].simpleName, it] }
        .set{ pesto }
    reindexPesto(
        ref_frame.concat(pesto).groupTuple().map{ it[1] }  
        ).map{ [it.simpleName, it] }
        .set{ pesto_ri }
    
    // pair the pesto files with site files and the reference structure (here the reference structure is in AF)
    // pesto_ri.view()
    // ref_files.view()
    // pesto_ri.join(ref_files).join(
    //         cleanupTraj.out.info.map{ [it.simpleName, it] }
    //     ).view()
    calcSitePestoScore(
        pesto_ri.join(ref_files).join(
            cleanupTraj.out.info.map{ [it.simpleName, it] }
        )
    ).set{ pesto_info }
    
    // calculateMode

    calculateMode(
        pesto_info.flatten().map{ [it.simpleName, it] }.groupTuple().join(pesto_ri)
    )
    calculateMaxPeak(
        pesto_info.flatten().map{ [it.simpleName, it] }.groupTuple()
    )
}