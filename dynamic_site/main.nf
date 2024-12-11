#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

process cleanupTraj {
    // cleanup the trajectory files from Schrodinger MxMD
    // only keep protein atoms; subsample concatenate all trajs (different solvent, replicates) into one, and generate a dataframe to track this process
    
    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"

    input:
    val domain
    path mxmd_files

    output:
    path "${domain}.cms"
    path "${domain}.xtc"
    path "${domain}_info.csv"
    path("snapshots/${domain}*.pdb"), emit: pdb // include merged cms, xtc, and dataframe; also the pdb files 

    // not publish since xtc files are quite big

    script:
    """
    for f in *.tgz; do tar -xvf !{f}; done
    run_schrodinger.py $domain
    """
}

process convertInVMD {
    // convert the merged.cms and merged.xtc to pdb and dcd files in VMD for easier analysis in other programs
    container: // TODO

    input:
    tuple path(cms, stageAs: "input.cms"), path(xtc, stageAs: "input.xtc")

    output:
    path "${domain}.dcd"
    path "${domain}.pdb"

    publishDir: "${params.outdir}/${params.runname}/${domain}", mode: 'copy'

    script:
    domain = xtc.simpleName
    """
    vmd -dispdev text -e clean_trj.tcl
    mv cleaned.dcd ${domain}.dcd
    mv cleaned.pdb ${domain}.pdb
    """
}

process runPesto {
    // run PeSTo on the snapshots extracted from the trajectory

    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/pesto"
    queue 'queue-ds-seqera-gpu'
    accelerator 1

    input:
    path "*.pdb"

    output:
    path "*_i0.pdb"

    shell: // TODO, maybe need a conda python3
    '''
    wd=`realpath $PWD`
    cd /home/fzheng/PeSTo
    python3 apply_model.py --data-path $wd
    cd $wd
    '''
}

process reindexPesto {
    // pesto file always renumber from 1, also has another issues about the terminal caps, thus they need to be renumbered

    input:
    val domain
    path ref_mol
    path pesto_mols

    output:
    path "*_reindex.pdb"

    script:
    """
    pesto_file_reindex.py $ref_mol
    """

}

process calcSitePestoScore {
    // calculate the PeSTo score for each site; note there could be multiple sites for one protein
    // will output a dataframe with the distribution of the pesto score; will also do some summary statistics
    container: 

    input:

    output:

    script:
}

process calculateMode {
    // project MD structures to one axis that most explain the PeSTo score and calculate the collective motion to explain the PeSTo score

}

// THINK: should AFensemble be included here? Maybe as a separate pipeline?

workflow {

    mxmd_files = new File("${params.input_list}").readLines().collect{ line -> "${directory}/${line}/*/*_5-out.tgz" }
    Channel.fromPath(mxmd_files).map{ [it.toString().split("/")[-3], it] }.groupTuple().set { domain_mxmd }

    site_files = 

    cleanupTraj(domain_mxmd)
    convertInVMD(
        cleanupTraj.out.map{ [it[0], it[1]] } 
        ).map{ [it[1].simpleName, it[1]] }
        .set{ refmol_tagged }
    runPesto(
        cleanupTraj.out.pdb
        ).map{ [it[0].simpleName, it] }
        .set{ pesto_tagged }
    reindexPesto( refmol_tagged.concat(pesto_tagged).groupTuple() )
    
    // pair the pesto files with site files and the reference structure (here the reference structure is in AF)
    // calcSitePestoScore
    // calculateMode

}