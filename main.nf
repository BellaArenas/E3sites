#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

include { transfer_af2pdb } from './transfer_af2pdb.nf'
include { runMasif; runPesto } from './ppiscore.nf'

process addPotentialToPdb {
    
    input:
        val model
        val structAFfull
        val structPDB
        val masifPath
        val pestoAFPath
        val pestoPDBPath
    output:
        path("${model}.add_masif.pdb")
     
    script:
    """
    addPotentialToPdb.py --model $model --original $structAFfull $structPDB --masif_path $masifPath --pesto_path $pestoAFPath $pestoPDBPath
    """
}


process addVolptsToPdb {
    
    input:
        tuple val(model), path(allstruct)
        path sitemapTable
    // allstruct contains the original structure and all volpts for this model
    
    output:
        tuple path("${model}.src_volpts_masif.pdb"), path("${model}.site_reindexed.tsv")
    
    publishDir "$launchDir/structs/$model", mode: 'copy' // I think subdirectory can be auto created
    
    script:

    """
    addVolptsToPdb.py --model $model --struct $allstruct --table $sitemapTable
    """
}


process generateGeometricFeatures {

    input:
        path structFile // add_masif_volpts.pdb
        path domainTable
        val masifPath
    
    output:
        path "*SiteGeometricFeatures_*.tsv"
    
    script:
    model = structFile.simpleName
    """
    generateGeometricFeatures.py --model $model --annot $domainTable --masif_path $masifPath
    """
    
}


process concat_sitemap_table {
    input:
        path allTables
    output:
        path "sitemap_aggregated.tsv"
    
    publishDir "$launchDir", mode: 'copy'
    script:
    """
    header=`cat $allTables | grep Model | head -n 1`
    sed -i '1d' $allTables
    echo -e \"\$header\" | cat - $allTables > sitemap_aggregated.tsv
    """
    
}


process concat_geo_features {

    input:
        path allGeoFiles
    
    output:
        path "siteGeoFeatures_aggregated.tsv"
    
    publishDir "$launchDir", mode: 'copy'
    script:
    """
    lsTables=($allGeoFiles)
    header=`head -n 1 \$lsTables`
    sed -i '1d' $allGeoFiles
    cat $allGeoFiles | sort -t\$'\t' -k1,1 -k9,9n > tmp.tsv
    echo -e \"\$header\" | cat - tmp.tsv > siteGeoFeatures_aggregated.tsv
    """
}

process makeGeneStructureTable {

    input:
        path E3uniprotTable
        path structAvailTable
        path sitemapTable
        path domainTable
        path mxmdAttempted
        path PDBtransferTable

    output:
        path("*.tsv")

    publishDir "$launchDir", mode: "copy"

    script:
    """
    makeGeneStructureTable.py \
        --uniprot $E3uniprotTable --savail $structAvailTable \
        --sm $sitemapTable --dom $domainTable \
        --md_attempt $mxmdAttempted --pdb_attempt $PDBtransferTable
    """
}

process makeSiteTable {

    input:
        path E3uniprotTable
        path structAvailTable
        path sitemapTable
        path geometricTable
        path domainDefTable
        path PDBtransferTable
        path pestoDynamicTable
        path mxmdScoreTable

    output:
        path "e3site_features.tsv"

    publishDir "$launchDir", mode: "copy"

    script:
    """
    makeSiteTable.py \
        --uniprot $E3uniprotTable --savail $structAvailTable --sm $sitemapTable \
        --geo $geometricTable --domdef $domainDefTable --pdb_attempt $PDBtransferTable \
        --pesto_md $pestoDynamicTable --mxmd_score $mxmdScoreTable
    """

}

process conservationPerStructure {
    
    input:
        path tsvFiles
        path siftTable
        path conservationFile
    
    output:
        path "e3site_conservation.tsv"
    
    publishDir "$launchDir", mode: 'copy'
    
    """
    conservationPerStructure.py --df e3site_structures.tsv --conservation $conservationFile --sift $siftTable
    """

}


process makePymolSession {
    
    input:
        path structFile
        path siteTable
        val pymolPath
        
    output:
        path "${model}.pse"
        
        
    publishDir "$launchDir/structs/$model", mode: 'copy'
    
    // TODO: how to write shebang for session_2
    script:
    model = structFile.simpleName
    """
    makePymolSession_1.py --pdb $structFile --df $siteTable
    ${pymolPath} -cq makePymolSession_2.py -- params.json
    """
    
}

workflow {
    
    // list uniprot IDs
    // TODO: I think this must be by domains
    afDoms = Channel.fromPath(params.mxmdAttemptedDomain).splitCsv()

    afDoms.map{ l -> [
        "${l[0]}-D${l[1]}".toString(),
         file("${params.AFpath}/AF-${l[0]}-F1-model_v3.pdb"),
    ]}.set{ af_full_files }

    // get a list of PDB IDs based on transfer_af2pdb.nf
    transfer_af2pdb()
    transfer_af2pdb.out.set{ PDBtransferTable }


    pdbIDs = PDBtransferTable.splitCsv(header: true, sep: '\t').map{ "${it.PDB_CHAIN}" }.unique()

    // ** if any pdbIDs have no MaSIF or Pesto data, run them **
    // now do not check that AF files always exists, need to ensure manually

    pdbIDs.map{ [ it, it.substring(0, 4) + it.substring(5, 6) + "_" + it.substring(5, 6)] }
        .map{ [
            it[0], 
            file("${params.PDBpath}/${it[0].substring(1,3)}/${it[0]}.pdb"),
            file("${params.masifPath}/${it[1]}/pointcloud.pdb") 
            ] }.set{ pdb_masif_files }
    afDoms.map{ l -> [ 
        "${l[0]}-D${l[1]}".toString(),
        file("${params.AFdompath}/AF-${l[0]}-V3-domain${l[1]}.pdb"),
        file("${params.masifPath}/${l[0]}-domain${l[1]}_A/pointcloud.pdb")
        ] }.set{ af_masif_files }

    af_masif_files.concat(pdb_masif_files)
        .branch{ 
            exist: it[2].exists() 
            missing: !it[2].exists()
        }.set{ masif_files }

    pdbIDs.map{ [
        it,
        file("${params.PDBpath}/${it.substring(1,3)}/${it}.pdb"), 
        file("${params.pestoPDBPath}/${it}_i0.pdb")
        ] }.set{ pdb_pesto_files }

    afDoms.map{ l -> [
        "${l[0]}-D${l[1]}".toString(),
        file("${params.AFdompath}/AF-${l[0]}-V3-domain${l[1]}.pdb"),
        file("${params.pestoAFPath}/${l[0]}/domain${l[1]}/AF-${l[0]}-V3-domain${l[1]}_i0.pdb")
    ] }.set{ af_pesto_files }

    af_pesto_files.concat(pdb_pesto_files)
        .branch{
            exist: it[2].exists()
            missing: !it[2].exists()
        }.set{ pesto_files }

    // debug
    // pesto_files.missing.view()
    // masif_files.missing.view()

    runMasif( masif_files.missing.map{ [it[0], it[1]] } )
    runPesto( pesto_files.missing.map{ [it[0], it[1]] } )

    masif_files.exist.map{ [it[0], it[2]] }.concat(runMasif.out).set{ masif_files_complete }
    pesto_files.exist.map{ [it[0], it[2]] }.concat(runPesto.out).set{ pesto_files_complete }
    
    // masif_files_complete.view()
    // pesto_files_complete.view()
    // af_full_files.view()
    
    // // af structures need a special "put together" step

    masif_files_complete.concat(pesto_files_complete).groupTuple()
        .branch{
            af: it[0] =~ '-D'
            pdb: !(it[0] =~ '-D')
        }.set{ potential_files }

    // potential_files.af.view()
    // potential_files.pdb.view()

    addPotentialToAF(
        af_full_files.join(potential_files.af).groupTuple(by: 1)
    )

    // ** run SiteMap **


    // runSiteMap()

    // how to make addPotentialToPdb depend on runMasif and runPesto?

    // modelIDs = afIDs.concat(pdbIDs)
    
    // addPotentialToPdb(modelIDs, params.AFpath, params.PDBpath, params.masifPath, params.pestoAFPath, params.pestoPDBPath) // also need a list of PDB
    
    // masifStruct = addPotentialToPdb.out.toSortedList().flatten() 
    // volptsStructs = Channel.fromPath( "${params.structDir}/volpts/*/*.pdb" )
    
    // allStructs = masifStruct.concat(volptsStructs).toSortedList().flatten().map{ [it.simpleName, it] }
     
    // addVolptsToPdb(allStructs.groupTuple(sort: true), params.sitemapTable)
    
    // addVolptsToPdb.out.toSortedList().flatten().branch {
    //     struct: it.toString() =~ 'src_volpts_masif'
    //     table: it.extension == 'tsv'
            
    // }
    // .set { processedSitemap }
    
    // concat_sitemap_table(processedSitemap.table.toSortedList())
    
    
    // put everything together
    
    // generateGeometricFeatures(processedSitemap.struct, params.domainTable, params.masifPath) // require local
    // concat_geo_features(generateGeometricFeatures.out.toSortedList())
    
    // makeSiteTable(
    //     params.E3uniprotTable,
    //     params.structAvailTable,
    //     concat_sitemap_table.out,
    //     concat_geo_features.out, 
    //     params.domainDefTable,
    //     params.PDBtransferTable,
    //     params.pestoDynamicTable,
    //     params.mxmdScoreTable
    // )

    // makeGeneStructureTable(
    //     params.E3uniprotTable,
    //     params.structAvailTable,
    //     makeSiteTable.out,
    //     params.domainTable,
    //     params.mxmdAttempted, 
    //     params.PDBtransferTable
    // )

    // conservationPerStructure(makeGeneStructureTable.out, params.siftTable, params.conservation)
    // makePymolSession(processedSitemap.struct, makeSiteTable.out, params.pymolPath)
}
