#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2
// include { transfer_af2pdb } from './transfer_af2pdb.nf'
// include { runMasif; runPesto } from './ppiscore.nf'
// //static pipeline

// inputs: .mae or .pdb , csv with info to use AF2 (uniroID and residue boundaries), csv with info to use pdb struct (pdb entry and chain ID - maybe even multiple chains)

// workflow: runMasif, runPesto, findStructures, runTMalign, addPotentialToPdb


process runMasif {
    container '811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/dmasif:nextflow'
    label 'gpu'
    publishDir "${params.outdir}/${params.runname}/masif/" , mode: 'copy'

    input:
        tuple val(id), path(pdb) // single chain pdb file

    output:
        tuple val(tag), path (pdb), path("output/*/pointcloud.pdb"), emit: masif


    script:
        if( pdb.simpleName =~ /AF/ ) {
            // Extract the UniProt ID
            def uniprot_id = pdb.simpleName.tokenize('-')[1]
            println "Extracted Masif UniProt ID: ${uniprot_id}"

            // Keep the rest of the file name for the tag
            tag0 = uniprot_id
            tag = "${tag0}_A"
            """
            python3 /root/masif_scripts/masif_site_single.py $pdb A ${tag0}
            """
        }
        else {
            pid = pdb.simpleName.substring(0, 4)
            cid = pdb.simpleName.substring(5, 6)
            tag = "${pid}_${cid}"
            """
            python3 /root/masif_scripts/masif_site_single.py $pdb $cid $pid$cid
            """
        }

}

process runPesto {
    container '811989901785.dkr.ecr.us-west-2.amazonaws.com/fzheng/pesto'
    label 'gpu'
    publishDir "${params.outdir}/${params.runname}/pesto" // change later

    input:
        tuple val(id), path(pdb)

    output:
        tuple val(id), path("*_i0.pdb"), emit: pesto

    shell:
    if( pdb.simpleName =~ /AF/ ) {
        def id = pdb.simpleName.tokenize('-')[1]
        println "Extracted Pesto UniProt ID: ${id}"
    }
    '''
    wd=`realpath $PWD`
    cd /home/fzheng/PeSTo
    /home/fzheng/mambaforge/envs/pesto/bin/python3 apply_model.py --data-path $wd
    cd $wd
    '''
}

process findStructures {
    debug true
    input:
        val uniprot_id
        path structAvailTable
    
    output:
        path "pdb_chain.txt", optional: true

    // publishDir "${params.outdir}/${params.runname}", mode: "copy"

    script:
    """
    findStructures.py --uid $uniprot_id --savail $structAvailTable
    """
}

process runTMalign {
    publishDir "${params.outdir}/${params.runname}/tmalign/${uniprot_id}", mode: 'copy', pattern: "*.txt"
    errorStrategy 'ignore'
    debug true
    input: 
        tuple val(uniprot_id), path(af_file), path(pdb_files)
        
    output:
        tuple val(uniprot_id), path(pdb_files), emit: tmalign
        path("*.txt"), emit: tmalign_output
    
    script:
    """
    runTMalign.py --af $af_file --pdb $pdb_files 

    # Extract TM1 and TM2 values from the TMalign.txt file
    TM1=\$(awk 'NR==2 {print \$3}' *TMalign.txt)
    TM2=\$(awk 'NR==2 {print \$4}' *TMalign.txt)

    # Define a threshold for alignment
    THRESHOLD=0.8

    # Check if either TM1 or TM2 is below the threshold
    if (( \$(awk "BEGIN {print (\$TM1 < \$THRESHOLD)}") )) && (( \$(awk "BEGIN {print (\$TM2 < \$THRESHOLD)}") )); then
        echo "Alignment is too low (TM1: \$TM1, TM2: \$TM2). Killing the process."
        exit 1
    fi
    """
}

process addPotentialToPdb {

    publishDir "${params.outdir}/${params.runname}/addPotentialToPdb/${model}", mode: 'copy'
    
    input:
        tuple val(model), path(original), path(masif), path(pesto)

    output:
        path("${model}.add_masif.pdb")
     
    script:
    """
    addPotentialToPdb.py --model $model --original $original --masif_path $masif --pesto_path $pesto
    """
}

process checkBoundaries {
    publishDir "${params.outdir}/${params.runname}/checkBoundaries/${uniprot_id}", mode: 'copy'//, pattern: "${uniprot_id}.pdb"
    debug true
    
    input:
        tuple val(uniprot_id), path(AF_file), val(boundaries)

    output:
        tuple val(uniprot_id), path("AF-${uniprot_id}-${boundaries}.pdb"), emit: subset_pdb
        //path("${uniprot_id}_${boundaries}.pdb"), emit: subset_pdb_boundaries

    script:
        """
        checkBoundaries.py --uniprot_id $uniprot_id --AF_file $AF_file --boundaries $boundaries --output_file AF-${uniprot_id}-${boundaries}.pdb
        """
}

// process checkBoundaries {
//     publishDir "${params.outdir}/${params.runname}/checkBoundaries/${uniprot_id}_${boundaries}", mode: 'copy', pattern: "${uniprot_id}_${boundaries}.pdb"
//     input:
//         tuple val(uniprot_id), path(AF_file), val(boundaries)

//     output:
//         tuple val(uniprot_id), path("${uniprot_id}.pdb"), emit: subset_pdb
//         path("${uniprot_id}_${boundaries}.pdb"), emit: subset_pdb_boundaries

//     script:
//         """
//         checkBoundaries.py --uniprot_id $uniprot_id --AF_file $AF_file --boundaries $boundaries --output_file ${uniprot_id}_${boundaries}.pdb
//         ln -s ${uniprot_id}_${boundaries}.pdb ${uniprot_id}.pdb
//         """
// }

def extractIdFromPath(path) {
    def basename = path.toString().tokenize('/')[-1]
    
    def matcher = (basename =~ /([OPQ][0-9][A-Z0-9]{3}[0-9]|A0A[A-Z0-9]{7})/)
    
    if (matcher) {
        return ["${matcher[0][1]}", true] 
    } else {
        // Fallback: extract something ID-like before the first underscore or dash
        matcher = (basename =~ /^([^-_]+)[-_]/)
        return [matcher ? matcher[0][1] : null, false]
    }
}

def isAF(id) {
    def matcher = (id =~ /([OPQ][0-9][A-Z0-9]{3}[0-9]|A0A[A-Z0-9]{7})/)
    
    if (matcher) {
        return ["${matcher[0][1]}", true] // It's a PDB id, not an AlphaFold ID
    } else if (id.startsWith('AF-')) {
        def parts = id.tokenize('-')
        return [parts[1], true] // It's AlphaFold
    } else {
        return [id, false] // fallback if needed
    }
}


workflow {
    DEBUG = true
    inputFile = file(params.input)
    println("Input file: ${inputFile}")
    structAvailTable = file(params.structAvailTable)
    println("Struct avail table: ${structAvailTable}")

   
    if (inputFile.name.endsWith('.pdb')) {
        def uniprot_id = null
        def AF = false // Initialize AF to avoid "No such variable" error

        (uniprot_id, AF) = extractIdFromPath(inputFile.toString())
        println("Extracted Workflow ID: ${uniprot_id}")
        println("Is AlphaFold: ${AF}")
    // Ensure AF is checked only if it has been defined
        if (AF) {
            findStructures(uniprot_id, params.structAvailTable)
                .splitCsv()
                //.view()
                .set{ pdb_id }

            if (DEBUG) {
                pdb_id.view{
                    println("PDB IDs: ${it}")
                }
            }
            
            pdb_id.map{ [
                    it[0], 
                    file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
                    ] 
                }.filter{ it[1].exists() }
                //.groupTuple()
            .set{ pdb_file }

            if (DEBUG) {
                pdb_file.view{
                    println("PDB files: ${it}")
                }
            }
            
            pdb_file.map{ [
                    it[0], 
                    file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
                    it[1] 
                    ] 
                }.filter{ it[1].exists() }
                .set{ tm_inputs }

                
            if (DEBUG) {
                tm_inputs.view{
                println("TMAlign inputs: ${it}")
                }
            }
                        
            runTMalign(tm_inputs)

            if (DEBUG) {
                runTMalign.out.tmalign.view{
                println("TMAlign results: ${it}")
                }
            }

            def af_uniprot_id = "AF-${uniprot_id}"

            Channel.of([af_uniprot_id, file("${params.AFpath}/AF-${uniprot_id}-F1-model_v3.pdb")])
                .concat(runTMalign.out.tmalign)
                .set { tmalign_results }

            if (DEBUG) {
                tmalign_results.view {
                println("Combined TMAlign results: ${it}")
                }
            }

            runMasif(tmalign_results)
                .set { masif_results }
            
            if (DEBUG) {
                masif_results.view{
                println("Masif results: ${it}")
                }
            }

            runPesto(tmalign_results)
                .map { result ->
                def pestoFile = result[1] // The file path
                def sampleID = pestoFile.name.substring(0, pestoFile.name.indexOf('_i0.pdb')) // Extract the part before '_i0.pdb'
                [
                    sampleID, // Extracted sample ID (e.g., 8cvp_B)
                    pestoFile // The corresponding file path
                ]
            }.set { pesto_results }
            
            if (DEBUG) {
                pesto_results.view {
                println("Pesto resilts: ${it}")
                }
            }

            masif_results
                .join(pesto_results)
                .set { add_potential_inputs }

            if (DEBUG) {
                add_potential_inputs.view {
                println("Add Potential inputs: ${it}")
                }
            }
            
            addPotentialToPdb(add_potential_inputs)
        }
    
    } else if (inputFile.name.endsWith('.csv')) {
        // def uniprot_id = null
        // def AF = false // Initialize AF to avoid "No such variable" error

        // (uniprot_id, AF) = isAF(inputFile.toString())
        // println("Extracted Workflow ID: ${uniprot_id}")
        // println("Is AlphaFold: ${AF}")
        // if (AF){
        //     Channel
        //     .fromPath(inputFile)
        //     .splitCsv(skip: 1)
        //     .map{
        //         [it[0], 
        //         file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
        //         it[1] ]
        //     }
        //     .set { csv_channel }

        Channel
            .fromPath(inputFile)
            .splitCsv(skip: 1) // Skip the header row
            .map { row ->
                def (uniprot_id, is_af) = isAF(row[0])
                [uniprot_id, row[1], is_af]
            }
            .set { csv_branches } // Assign the result of branch() to a variable
        
        csv_branches
            .branch {
                af: it[2] == true // AlphaFold entries
                pdb: it[2] != true  // Non-AlphaFold entries
            }
            .set { csv_branches } // Assign the result of branch() to a variable

        if (DEBUG) {
            csv_branches.af.view { println "AlphaFold entries 1: ${it}" }
            csv_branches.pdb.view { println "PDB entries 1: ${it}" }
        }

        // Handle AlphaFold entries by running findStructures process
        csv_branches.af
            .map { row ->
                def (uniprot_id, boundaries) = [row[0], row[1]]
                [
                    uniprot_id,
                    file("${params.AFpath}/AF-${uniprot_id}-F1-model_v3.pdb"), // AlphaFold structure
                    boundaries
                ]
            }
            .set { af_channel }

        // Handle non-AlphaFold entries
        csv_branches.pdb
            .map { row ->
                def (uniprot_id, chain) = [row[0], row[1]]
                [
                    uniprot_id,
                    file("${params.PDBpath}/${uniprot_id.substring(1, 3)}/${uniprot_id}.pdb"), // PDB structure
                    chain
                ]
            }
            .set { pdb_channel }

        // Debugging outputs
        if (DEBUG) {
            af_channel.view { println "AlphaFold entries 2: ${it}" }
            pdb_channel.view { println "Non-AlphaFold entries 2: ${it}" }
        }
           // Pass the combined channel to downstream processes
        checkBoundaries(af_channel)
            .set { boundaries_output }

        if (DEBUG) {
            boundaries_output.view { println "Boundaries Output: ${it}" }
        }

        boundaries_output
            .map { tuple -> 
                tuple[0] // Extract the UniProt ID
            }
            .set {extracted_uniprot_id }

        findStructures(extracted_uniprot_id, params.structAvailTable)
            .splitCsv()
            .set { af_pdb_id }

        if (DEBUG) {
            af_pdb_id.view { println "PDB IDs from AlphaFold: ${it}" }
        }

        boundaries_output
            .combine(af_pdb_id, by: 0)
            .map { tuple -> 
                [
                    tuple[0], // UniProt ID
                    tuple[1],
                    file("${params.PDBpath}/${tuple[2].substring(1, 3)}/${tuple[2]}.pdb") 
                ]
            }
            .set { af_tm_inputs }

        if (DEBUG) {
            af_tm_inputs.view { println "TM Inputs: ${it}" }
        }

        runTMalign(af_tm_inputs)

        if (DEBUG) {
            runTMalign.out.tmalign.view { println "TMAlign results from AlphaFold: ${it}" }
        }

        // // Combine AlphaFold and non-AlphaFold channels for further processing
        // af_channel.concat(pdb_channel)
        //     .set { combined_channel }

        // if (DEBUG) {
        //     combined_channel.view { println "Combined entries: ${it}" }
        // }

        
        



        //     if (DEBUG) {
        //         csv_channel.view{
        //             println("CSV channel: ${it}")
        //         }
        //     }
        
        //     checkBoundaries(csv_channel)

        //     checkBoundaries.out.subset_pdb
        //         .set { boundaries_output }

        //     if (DEBUG) {
        //         boundaries_output.view {
        //             println("Boundaries Output: ${it}")
        //         }
        //     }

        //     boundaries_output
        //         .map { tuple -> 
        //             tuple[0] // Extract the UniProt ID
        //         }
        //         .set { uniprot_id }

        //     if (DEBUG) {
        //         uniprot_id.view {
        //             println("UniProt ID: ${it}")
        //         }
        //     }

        //     findStructures(uniprot_id, params.structAvailTable)
        //         .splitCsv()
        //         .set { pdb_id }

        //     if (DEBUG) {
        //         pdb_id.view {
        //             println("PDB IDs: ${it}")
        //         }
        //     }

        //     pdb_id.map { [
        //             it[0], 
        //             file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
        //         ] }
        //         .filter { it[1].exists() }
        //         .set { pdb_file }

        //     if (DEBUG) {
        //         pdb_file.view {
        //             println("PDB files: ${it}")
        //         }
        //     }

        //     pdb_file
        //         .combine(boundaries_output, by: 0)
        //         .map { tuple -> 
        //             [tuple[0], tuple[2], tuple[1]] // Switch the second and third elements
        //         }
        //         .set { tm_inputs }
            
        //     if (DEBUG) {
        //         tm_inputs.view { println("TMAlign Inputs: ${it}") }
        //     }

        //     runTMalign(tm_inputs)

        //     if (DEBUG) {
        //         runTMalign.out.tmalign.view{
        //         println("TMAlign results: ${it}")
        //         }
        //     }

        //     boundaries_output
        //         .concat(runTMalign.out.tmalign)
        //         .set { tmalign_results }

        //     if (DEBUG) {
        //         tmalign_results.view {
        //         println("Combined TMAlign results: ${it}")
        //         }
        //     }

        //     runMasif(tmalign_results)
        //         .set { masif_results }
            
        //     if (DEBUG) {
        //         masif_results.view{
        //         println("Masif results: ${it}")
        //         }
        //     }

        //     runPesto(tmalign_results)
        //         .map { result ->
        //         def pestoFile = result[1] // The file path
        //         def sampleID = pestoFile.name.substring(0, pestoFile.name.indexOf('_i0.pdb')) // Extract the part before '_i0.pdb'
        //         [
        //             sampleID, // Extracted sample ID (e.g., 8cvp_B)
        //             pestoFile // The corresponding file path
        //         ]
        //     }.set { pesto_results }
            
        //     if (DEBUG) {
        //         pesto_results.view {
        //         println("Pesto results: ${it}")
        //         }
        //     }

        //     masif_results
        //         .join(pesto_results)
        //         .set { add_potential_inputs }

        //     if (DEBUG) {
        //         add_potential_inputs.view {
        //         println("Add Potential inputs: ${it}")
        //         }
        //     }
            
        //     addPotentialToPdb(add_potential_inputs)
        // }
        // else {
        //     Channel
        //     .fromPath(inputFile)
        //     .splitCsv(skip: 1)
        //     .set { csv_channel }
        //     if (DEBUG) {
        //         csv_channel.view{
        //             println("CSV channel: ${it}")
        //         }
        //     }

        //     csv_channel
        //         .map { tuple -> 
        //             def pdb_id = "${tuple[0]}_${tuple[1]}" // Combine [0] and [1] with an underscore
        //             [pdb_id] // Return the new format as a single-element tuple
        //         }
        //         .map { [
        //             it[0], 
        //             file("${params.PDBpath}/${it[0].substring(1,3)}/${it[0]}.pdb") // the PDB single chain structure
        //         ] }
        //         .view { println("Mapped PDB ID: ${it[1]}") }
        //         .set({ tmalign_results })

        //     if (DEBUG) {
        //         tmalign_results.view {
        //             println("PDB files: ${it}")
        //         }
        //     }

        //     runMasif(tmalign_results)
        //         .set { masif_results }
            
        //     if (DEBUG) {
        //         masif_results.view{
        //         println("Masif results: ${it}")
        //         }
        //     }

        //     runPesto(tmalign_results)
        //         .map { result ->
        //         def pestoFile = result[1] // The file path
        //         def sampleID = pestoFile.name.substring(0, pestoFile.name.indexOf('_i0.pdb')) // Extract the part before '_i0.pdb'
        //         [
        //             sampleID, // Extracted sample ID (e.g., 8cvp_B)
        //             pestoFile // The corresponding file path
        //         ]
        //     }.set { pesto_results }
            
        //     if (DEBUG) {
        //         pesto_results.view {
        //         println("Pesto results: ${it}")
        //         }
        //     }

        //     masif_results
        //         .join(pesto_results)
        //         .set { add_potential_inputs }

        //     if (DEBUG) {
        //         add_potential_inputs.view {
        //         println("Add Potential inputs: ${it}")
        //         }
        //     }
            
        //     addPotentialToPdb(add_potential_inputs)
        //}
    } else {
        println("Unsupported file type: ${inputFile.name}")
        exit 1
    }

    // addPotentialToPdb(AF, uniprot_id, runMasif.out.masif[1], runPesto.out.pesto[1])
    // addPotentialToPdb.out.view()
}
        
        // pdb_id.map{ [
        //         it[0], 
        //         file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
        //         ] 
        //     }.filter{ it[1].exists() }
        //     .groupTuple()
        //     .set{ pdb_file }
        
        // pdb_file.map{ [
        //         it[0], 
        //         file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
        //         it[1] 
        //         ] 
        //     }.filter{ it[1].exists() }
        //     .set{ tm_inputs }
        
        

    

    // runTMalign(tm_inputs)
    //     .map{ [it[0].simpleName.split("_")[0], it] }
    //     .set{ tm_results }

    // runMasif(Channel.of([uniprot_id, inputFile]))
    // runPesto(Channel.of([uniprot_id, inputFile]))

    // //join pesto and masif results to be used as input for addPotentialToPdb
    // // masif_pesto_files.view()
    // addPotentialToPdb(uniprot_id, runMasif.out, runPesto.out)
    // // addPotentialToPdb.out.view()

    // extract the Uniprot IDs from the input file
    


    // afDoms = Channel.fromPath(params.mxmdAttemptedDomain).splitCsv()

    // afDoms.map{ l -> [
    //     "${l[0]}-D${l[1]}".toString(),
    //      file("${params.AFpath}/AF-${l[0]}-F1-model_v3.pdb"),
    // ]}.set{ af_full_files }

    // af_full_files.view()



    // // get a list of PDB IDs based on transfer_af2pdb.nf
    // transfer_af2pdb()
    // transfer_af2pdb.out.set{ PDBtransferTable }


    // pdbIDs = PDBtransferTable.splitCsv(header: true, sep: '\t').map{ "${it.PDB_CHAIN}" }.unique()

    // // ** if any pdbIDs have no MaSIF or Pesto data, run them **
    // // now do not check that AF files always exists, need to ensure manually

    // pdbIDs.map{ [ it, it.substring(0, 4) + it.substring(5, 6) + "_" + it.substring(5, 6)] }
    //     .map{ [
    //         it[0], 
    //         file("${params.PDBpath}/${it[0].substring(1,3)}/${it[0]}.pdb"),
    //         file("${params.masifPath}/${it[1]}/pointcloud.pdb") 
    //         ] }.set{ pdb_masif_files }
    // afDoms.map{ l -> [ 
    //     "${l[0]}-D${l[1]}".toString(),
    //     file("${params.AFdompath}/AF-${l[0]}-V3-domain${l[1]}.pdb"),
    //     file("${params.masifPath}/${l[0]}-domain${l[1]}_A/pointcloud.pdb")
    //     ] }.set{ af_masif_files }

    // af_masif_files.concat(pdb_masif_files)
    //     .branch{ 
    //         exist: it[2].exists() 
    //         missing: !it[2].exists()
    //     }.set{ masif_files }

    // pdbIDs.map{ [
    //     it,
    //     file("${params.PDBpath}/${it.substring(1,3)}/${it}.pdb"), 
    //     file("${params.pestoPDBPath}/${it}_i0.pdb")
    //     ] }.set{ pdb_pesto_files }

    // afDoms.map{ l -> [
    //     "${l[0]}-D${l[1]}".toString(),
    //     file("${params.AFdompath}/AF-${l[0]}-V3-domain${l[1]}.pdb"),
    //     file("${params.pestoAFPath}/${l[0]}/domain${l[1]}/AF-${l[0]}-V3-domain${l[1]}_i0.pdb")
    // ] }.set{ af_pesto_files }

    // af_pesto_files.concat(pdb_pesto_files)
    //     .branch{
    //         exist: it[2].exists()
    //         missing: !it[2].exists()
    //     }.set{ pesto_files }

    // // debug
    // pesto_files.missing.view()
    // masif_files.missing.view()

    // runMasif( masif_files.missing.map{ [it[0], it[1]] } )
    // runPesto( pesto_files.missing.map{ [it[0], it[1]] } )

    // masif_files.exist.map{ [it[0], it[2]] }.concat(runMasif.out).set{ masif_files_complete }
    // pesto_files.exist.map{ [it[0], it[2]] }.concat(runPesto.out).set{ pesto_files_complete }
    
    // masif_files_complete.view()
    // pesto_files_complete.view()
    // af_full_files.view()

