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
    publishDir "${params.outdir}/${params.runname}/masif/output/$tag" // change later

    input:
        tuple val(id), path(pdb) // single chain pdb file

    output:
        tuple val(tag), path("output/*/pointcloud.pdb"), emit: masif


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
    publishDir "${params.outdir}/${params.runname}/pesto" // change later

    input:
        tuple val(id), path(pdb)

    output:
        tuple val(tag), path("${tag}_i0.pdb"), emit: pesto

    shell:
    '''
    wd=`realpath $PWD`
    cd /home/fzheng/PeSTo
    /home/fzheng/mambaforge/envs/pesto/bin/python3 apply_model.py --data-path $wd
    cd $wd
    '''
}

process findStructures {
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
    publishDir "${params.outdir}/${params.runname}/tmalign/${uniprot_id}"
        
    input: 
        tuple val(uniprot_id), path(af_file), path(pdb_files)
        
    output:
        tuple val(uniprot_id), path(pdb_files), emit: tmalign
    
    script:
    """
    runTMalign.py --af $af_file --pdb $pdb_files

    # Output the contents of the matrix file
    echo "Matrix file contents:"
    cat *matrix.txt

    # Extract and output the RMSD value
    echo "Extracted RMSD value:"
    grep "RMSD" *matrix.txt | cut -d' ' -f2
    """
}
process addPotentialToPdb {
    
    input:
        tuple val (AF), val (model), val (masif), val (pesto)

    output:
        path("${model}.add_masif.pdb")
     
    script:
    """
    addPotentialToPdb.py --isAF $AF --model $model --masif_path $masif --pesto_path $pesto
    """
}

def extractId(path) {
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

workflow {
    inputFile = file(params.input)
    println("Input file: ${inputFile}")
    structAvailTable = file(params.structAvailTable)
    println("Struct avail table: ${structAvailTable}")

    def uniprot_id = null
    def AF = false // Initialize AF to avoid "No such variable" error

    if (inputFile.name.endsWith('.pdb')) {
        (uniprot_id, AF) = extractId(inputFile.toString())
        println("Extracted ID: ${uniprot_id}")
        println("Is AlphaFold: ${AF}")
    // Ensure AF is checked only if it has been defined
        if (AF) {
            findStructures(uniprot_id, params.structAvailTable)
                .splitCsv()
                .view()
                .set{ pdb_id }

            pdb_id.view{
                println("PDB IDs: ${it}")
            }
            
            pdb_id.map{ [
                    it[0], 
                    file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
                    ] 
                }.filter{ it[1].exists() }
                .groupTuple()
            .set{ pdb_file }

            pdb_file.view{
                println("PDB files: ${it}")
            }
            
            // pdb_file.map{ [
            //         it[0], 
            //         file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
            //         it[1] 
            //         ] 
            //     }.filter{ it[1].exists() }
            //     .set{ tm_inputs }

            pdb_file.map{ [
                    it[0], 
                    file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
                    it[1] 
                ] 
            }
            .join(
                pdb_file.map{ [
                    it[0], 
                    file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb")
                ] }.filter{ it[1].exists() } // Ensure the AF file exists
            )
            .set{ tm_inputs }

            pdb_file.map { uid, pdb_list ->
                def af_file = file("${params.AFpath}/AF-${uid}-F1-model_v3.pdb")
                
                // Add AF file to the list *as a list* to avoid string concatenation errors
                def all_structures = pdb_list + [af_file]  // important: wrap in [ ] so it's a list append

                [ uid, af_file, all_structures ]
            }
            .filter { it[1].exists() && it[2].every { it instanceof Path && it.exists() } }
            .set { tm_inputs }


            // pdb_id.map { 
            //     [
            //         it[0], 
            //         file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
            //         file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
            //     ] 
            // }.filter { it[1].exists() && it[2].exists() }
            // .set { tm_inputs_pdb }

            // tm_inputs_pdb.view{
            //     println("TM inputs PDB: ${it}")
            // }

            // pdb_file.map{ [
            //         it[0], 
            //         file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
            //         file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb")
            //         ] 
            //     }.filter{ it[1].exists() }
            //     .set { tm_inputs_af }
            
            // tm_inputs_af.view{
            //     println("TM inputs AF: ${it}")
            // }

            // // Combine both inputs into a single channel
            // tm_inputs_pdb.join(tm_inputs_af).set { tm_inputs }

            tm_inputs.view{
                println("TM inputs: ${it}")
            }

                        
            runTMalign(tm_inputs).set { tm_results }



            // pdb_id.map { 
            //     [
            //         it[0], 
            //         file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb"), // the AF structure
            //         file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
            //     ] 
            // }.filter { it[1].exists() && it[2].exists() }
            // .set { tm_inputs }
    
            // tm_results_original.view{
            //     println("TM results: ${it}")
            // }

            // Channel
            //     .from(tm_results_original)
            //     .concat(
            //         tm_results_original.map {
            //             [it[0], file("${params.AFpath}/AF-${it[0]}-F1-model_v3.pdb")]
            //         }.filter { it[1].exists() }
            //     )
            //     .set { tm_results } 
            

            // Debug the combined channel
            tm_results.view {
                println("Combined TM results: ${it}")
            }
                        
            // tm_results.map { 
            //     [
            //         it[0], 
            //         file("${params.PDBpath}/${it[1].substring(1,3)}/${it[1]}.pdb") // the PDB single chain structure
            //     ] 
            // }.filter { it[1].exists() && it[2].exists() }
            // .set { tm_inputs }

            // tm_inputs.map { 
            //     [
            //         it[0], 
            //         file("${params.PDBpath}/${it[1][0].name.split('\\.')[1].substring(1,3)}/${it[1][0].name.split('\\.')[1]}.pdb") 
            // }.filter { it[1].exists() } // Ensure the PDB file exists
            // .set { mapped_results }

            // tm_results.view{
            //     println("Mapped results: ${it}")
            // }

            // runMasif(tm_results)


            runMasif(tm_results)
                .set { masif_results }
            
            masif_results.view{
                println("Masif results: ${it}")
            }

            runPesto(tm_results)
                .set { pesto_results }

            pesto_results.view{
                println("Pesto results: ${it}")
            }

            masif_results
                .combine(pesto_results)
                .map { [AF, uniprot_id, it[0], it[1]] }
                .set { add_potential_inputs }

            addPotentialToPdb(add_potential_inputs)
                .view()
        }
    
    } else if (inputFile.name.endsWith('.csv')) {

        Channel
            .fromPath(params.input)
            .toList()
            .then { list ->
                println("Uniprot IDs: ${list}")
            }


    } else {
        println("Unsupported file type: ${inputFile.name}")
        exit 1
    }
    // runPesto(tm_results)


    // addPotentialToPdb(AF, uniprot_id, runMasif.out.masif[1], runPesto.out.pesto[1])
    addPotentialToPdb.out.view()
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

