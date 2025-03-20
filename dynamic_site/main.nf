#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2


process mxmd {
    publishDir "${params.outdir}/${params.runname}/mxmd_output", mode: 'copy'

    accelerator 4
    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"
    queue 'DS_DESMOND'
    memory '32 GB'

    // label 'schrodinger'
    errorStrategy 'finish'

    input:
    path mae
    val n_sim
    val eq_time
    val pr_time
    val solvent_list

    output:
    tuple val(label), path("${label}_3/${label}_mxmd_*_5-out.tgz"), emit: mxmd_files
    tuple val(label), path("*_multisim.log"), emit: mxmd_log_files
    tuple val(label), path("${label}_results/*.mae"), emit: mxmd_all_mae_files
    tuple val(label), path("${label}_results/hotspot_*.mae"), emit: mxmd_hotspot_mae_files
    path("*"), emit: mxmd_all_files

    script:
    label = mae.baseName
    """
    mxmd.py --inp $mae --n_sim $n_sim \
    --eq_time $eq_time --pr_time $pr_time --solvent_list $solvent_list --max_jobs 4
    cat *_multisim.log
    """
}

process mae2pdb {
    // convert the hotspot_*.mae files 
    publishDir "${params.outdir}/${domain}/${domain}_results", mode: 'copy'

    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"
    label 'schrodinger'

    input:
        tuple val(domain), path(mae_files)

    output:
        tuple val(domain), path("*.pdb") // sometimes files are already there, but cannot guarantee
    

    script:
    '''
    for f in *.mae; do $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae $f -opdb ${f/.mae/.pdb}; done
    '''

}

process mae2pdb2 {
    // convert the hotspot_*.mae files 
    publishDir "${params.outdir}/${domain}/${domain}_results", mode: 'copy'

    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"
    label 'schrodinger'

    input:
        tuple val(domain), path(mae_files)

    output:
        tuple val(domain), path("*.pdb") // sometimes files are already there, but cannot guarantee
    

    script:
    '''
    for f in *.mae; do $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae $f -opdb ${f/.mae/.pdb}; done
    '''

}

process mae2pdb_mxmd_receptor {
    // convert the hotspot_*.mae files 
    publishDir "${params.outdir}/${domain}/${domain}_results", mode: 'copy'

    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"
    label 'schrodinger'

    input:
        tuple val(domain), path(mae_files)

    output:
        tuple val(domain), path("*.pdb") // sometimes files are already there, but cannot guarantee
    

    script:
    '''
    for f in *.mae; do $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae $f -opdb ${f/.mae/.pdb}; done
    '''

}

process mae2pdb_mxmd_hotspot {
    // convert the hotspot_*.mae files 
    publishDir "${params.outdir}/${domain}/${domain}_results", mode: 'copy'

    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"
    label 'schrodinger'

    input:
        tuple val(domain), path(mae_files)

    output:
        tuple val(domain), path("*.pdb") // sometimes files are already there, but cannot guarantee
    

    script:
    '''
    for f in *.mae; do $SCHRODINGER/utilities/pdbconvert -no_renum -no_reorder -imae $f -opdb ${f/.mae/.pdb}; done
    '''

}


process hotspotCompatibility {
    // identify a model that is the most compatible with the solvent cluster, and carry it along to downstream analyses
    publishDir "${params.outdir}/${params.runname}/${domain}", mode: 'copy'

    
    input:
        tuple val(domain), path(hotspot_files), path(receptor_files)
    
    output:
        tuple val(domain), path("rec_*.pdb")
    
    
    script:
    """
    hotspot_compatibility.py
    """

}

process cleanupTraj {
    // cleanup the trajectory files from Schrodinger MxMD
    // only keep protein atoms; subsample concatenate all trajs (different solvent, replicates) into one, and generate a dataframe to track this process
    
    container "811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/schrodinger"
    memory '8 GB'
    label 'schrodinger'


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

    // publishDir "${params.outdir}/${params.runname}/${domain}", mode: 'copy'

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

    script: // TODO, maybe need a conda python3
    '''
    wd=`realpath $PWD`
    cd /home/fzheng/PeSTo
    /home/fzheng/mambaforge/envs/pesto/bin/python3 apply_model.py --data-path $wd
    cd $wd
    '''
}

process reindexPesto {
    // pesto file always renumber from 1, also has another issues about the terminal caps, thus they need to be renumbered
    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    input:
        tuple path(refpdb), path(pdbs)

    output:
        path "${domain}.pesto_reindex.tar.gz"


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
    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    input:
        tuple val(domain), path(f1), path(f2), path(f3), path(f4) // order does not matter

    output:
        path "${domain}.*pesto.tsv"// one for each site
    

    script:
    """
    tar -xf ${domain}.pesto_reindex.tar.gz
    calcSitePestoScore.py 
    """
}

process calculateMode {
    // project MD structures to one axis that most explain the PeSTo score and calculate the collective motion to explain the PeSTo score
    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"
    input:
        tuple val(domain), path(f1), path(f2) // all other types of input files (order does not matter; figure out extension in script)
    
    output:
        path "*.nmd" // multiple sites


    script:
    """
    tar -xf ${domain}.pesto_reindex.tar.gz
    calculateMode.py
    """
}

process calculateMaxPeak {
    // apply Gaussian mixture model to fit the distribution and extract the center of the maximum peak
    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    input:
        tuple val(domain), path(files)
    
    output:
        path "${domain}.peaks.tsv"


    script:
    """
    calculateMaxPeak.py
    """
}

process aggregatePestoPeaks {
    publishDir "${params.outdir}/${params.runname}", mode: "copy"
    
    input:
        path allPeakFiles
        path allNMDfiles

    output:
        path "pesto_peaks_aggregated.tsv"


    script:
    """
    aggregatePestoPeaks.py
    """
}

process extract_mxmd_score_from_log {
    // cache false
    publishDir "${params.outdir}/${params.runname}/${domain}", mode: "copy"

    input:
    tuple val(domain), path(file)

    output:
    path "*.mxmd_score.tsv"


    script:
    """
    extract_mxmd_score_from_log.py $file
    """
}

process concat_mxmd_score {
    publishDir "${params.outdir}/${params.runname}", mode: "copy"

    input:
        path files

    output:
        path "mxmd_score_aggregated.tsv"


    script:
    """
    lsTables=($files)
    header=`head -n 1 \$lsTables`
    sed -i '1d' $files
    cat $files | sort -t\$'\t' -k1,1 > tmp.tsv
    echo -e \"\$header\" | cat - tmp.tsv > mxmd_score_aggregated.tsv
    """
}



workflow {
    runmode = "standard"

    n_sim = params.n_sim ?: 100
    eq_time = params.eq_time ?: 100
    pr_time = params.pr_time ?: 100
    solvent_list = params.solvent_list ?: "acetone,isopropanol,pyridine"
    solvents = params.solvent_list.split(',') as List

    if (params.input.endsWith('.csv')) {
        input = file(params.input)
        runmode = "standard"
    } else if (params.input.endsWith('.mae')) {
        input = file(params.input)
        runmode = "mxmd"
    } else {
        throw new Exception("Input file must be a .csv or .mae file")
    }
   
    println "Running in $runmode mode"
    println "Input file: $input"

    if (runmode == "mxmd") {
    
        mxmd(
            input, 
            n_sim, 
            eq_time, 
            pr_time, 
            solvent_list
        )

        mxmd.out.mxmd_files.view{file -> "MxMD files: ${file}"}
        mxmd.out.mxmd_log_files.view{file -> "MxMD log files: ${file}"}
        mxmd.out.mxmd_hotspot_mae_files.view{file -> "MxMD hotspot mae files: ${file}"}
        mxmd.out.mxmd_all_mae_files.view{file -> "MxMD all mae files: ${file}"}
        println "Solvents: ${solvents}"

        extract_mxmd_score_from_log( mxmd.out.mxmd_log_files )
        concat_mxmd_score(extract_mxmd_score_from_log.out.toSortedList())

        mxmd.out.mxmd_all_mae_files
            .map { id, paths -> 
            tuple(id, paths.findAll { file -> 
                solvents.any { solvent -> file.baseName.contains(solvent) } 
                }) 
            }
            .view { file -> println "MxMD all mae files after filtering: ${file}" }
            .set { mxmd_receptor_mae_files }

        mxmd_receptor_mae_files.view { file -> println "MxMD receptor mae files after filtering: ${file}" }

        mae2pdb_mxmd_receptor(mxmd_receptor_mae_files).set { mxmd_receptor_files }

        mae2pdb_mxmd_hotspot(mxmd.out.mxmd_hotspot_mae_files).set { mxmd_hotspot_pdb_files }

        mxmd_hotspot_pdb_files.view { file -> println "MxMD hotspot pdb files: ${file}" }

        hotspotCompatibility(mxmd_hotspot_pdb_files.join(mxmd_receptor_files))

        cleanupTraj(mxmd.out.mxmd_files)
    }


    if (runmode == "standard") {
            
        // read input files, including mxmd (many per domain), sitemap (one per site), pesto (one per domain)
        lines = Channel.fromPath(input).splitCsv()
        
        lines.map{ l -> [
            "${l[0]}-D${l[1]}", 
            file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_multisim.log")
        ] }.unique()
        .filter{ it[1].exists() }
        .set{ mxmd_log_files }

        mxmd_log_files.view{file -> "MxMD log files: ${file}"}

        lines.map{ l -> file("${params.mxmd_path}/${l[0]}-D${l[1]}/*/*_5-out.tgz") }
            .unique().filter{ it.size() > 0 }
            .set{ mxmd_files }

        mxmd_files.view{file -> "MxMD files: ${file}"}

        lines.map{ l -> [
            "${l[0]}-D${l[1]}".toString(), 
            file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_results/hotspot_${l[2]}.mae")
        ] }.unique()
        .filter{ it[1].size() > 0 }
        .transpose().filter{ ! file(it[1].toString().replace(".mae", ".pdb")).exists() }
        .set{ mxmd_hotspot_mae_files }
        // one domain can have many sites. This is made complicate, but because want to accept both types of defining inputs; see site_list.csv
        mxmd_hotspot_mae_files.view{file -> "MxMD hotspot mae files: ${file}"}

        lines.map{ l -> [
            "${l[0]}-D${l[1]}".toString(), 
            file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_results/hotspot_${l[2]}.mae")
        ] }.unique()
        .filter{ it[1].size() > 0 }
        .transpose().filter{ file(it[1].toString().replace(".mae", ".pdb")).exists() }
        .set{ mxmd_hotspot_pdb_files2 }

        mxmd_hotspot_pdb_files2.view{file -> "MxMD hotspot pdb files2: ${file}"}

        lines.map{ l -> [
            "${l[0]}-D${l[1]}".toString(), 
            [ 
                file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_results/acetone.pdb"),
                file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_results/isopropanol.pdb"),
                file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_results/pyridine.pdb"),
            ]
        ] }.unique()
        .transpose().filter{ it[1].exists() }
        .set{ mxmd_receptor_files }

        mxmd_receptor_files.view{file -> "MxMD receptor files: ${file}"}

        lines.map{ l -> [
            "${l[0]}-D${l[1]}".toString(), 
            [ 
                file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_results/acetone.pdb"),
                file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_results/isopropanol.pdb"),
                file("${params.mxmd_path}/${l[0]}-D${l[1]}/${l[0]}-D${l[1]}_results/pyridine.pdb"),
            ]
        ] }.unique()
        .transpose().filter{ ! it[1].exists() }
        .map{ [it[0], file("${params.mxmd_path}/${it[0]}/${it[0]}_results/${it[1].baseName}.mae") ] } // somehow the params need to be kept; "file(it[1].toString().replace())"  does not work
        .filter{ it[1].exists() }
        .set{ mxmd_receptor_files2 }

        mxmd_receptor_files2.view{file -> "MxMD receptor files2: ${file}"}

        extract_mxmd_score_from_log( mxmd_log_files )
        concat_mxmd_score(extract_mxmd_score_from_log.out.toSortedList())

        mae2pdb(mxmd_hotspot_mae_files.groupTuple()).set{ mxmd_hotspot_pdb_files }
        mxmd_hotspot_pdb_files.transpose().concat(mxmd_hotspot_pdb_files2).groupTuple().set{ mxmd_hotspot_pdb_files }

        mae2pdb2(mxmd_receptor_files2.groupTuple()).set{ mxmd_receptor_files2 }
        mxmd_receptor_files2.transpose().concat(mxmd_receptor_files).groupTuple().set{ mxmd_receptor_files }
        
        hotspotCompatibility( mxmd_hotspot_pdb_files.join(mxmd_receptor_files) )

        mxmd_files.map{ [it[0].toString().split("/")[-3], it] }.set{ mxmd_files }
        
        cleanupTraj(mxmd_files)
    }   

    hotspotCompatibility.out.join(mxmd_hotspot_pdb_files)
                .transpose() // at this moment, each element [domain, [receptor_*], [hotspot_*]]; I want to make [domain, receptor_1, hotspot_1], [domain, receptor_2, hotspot_2]; I need the reverse of groupTuple, which is transpose
                .set{ ref_files } // join make sure only those keys exists in both array can proceed

            ref_files.view{file -> "Reference files: ${file}"}

    convertInVMD(
        cleanupTraj.out.trj, params.tcl
    ).map{ [it[1].simpleName, it[1]] }
    .set{ ref_frame }

    ref_frame.view{file -> "Reference frame: ${file}"}
    
    runPesto(
        cleanupTraj.out.pdb
    ).map{ [it[0].simpleName, it] }
    .set{ pesto }

    pesto.view{file -> "Pesto files: ${file}"}
    
    reindexPesto(
        ref_frame.concat(pesto).groupTuple().map{ it[1] }  
    ).map{ [it.simpleName, it] }
    .set{ pesto_ri }
    
    // pair the pesto files with site files and the reference structure (here the reference structure is in AF)
    pesto_ri.view{file -> "Pesto files: ${file}"}

    pesto_ri.join(
        cleanupTraj.out.info.map{ [it.simpleName, it] }
    ).cross(ref_files)
    .map{ [it[0][0], it[0][1], it[0][2], it[1][1], it[1][2] ] }
    .set{ calc_inputs } // easier for one site to be one job at this step, since if one domain is one site, although there are fewer jobs, but each job takes longer, and the running time will be imbalanced 

    calc_inputs.view{file -> "Calc inputs: ${file}"}

    calcSitePestoScore(calc_inputs)
    calcSitePestoScore.out.flatten().map{ [it.simpleName, it] }.groupTuple().set{ pesto_profile }
    
    calculateMode(pesto_profile.join(pesto_ri))
    calculateMaxPeak(pesto_profile)

    aggregatePestoPeaks(calculateMaxPeak.out.toSortedList(), calculateMode.out.flatten().toSortedList())

}