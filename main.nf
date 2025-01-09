#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

// change input parameters when needed
// require to run locally

params.E3uniprotTable = "$baseDir/inputs/E3_geneinfo.tsv"
params.domainTable = "$baseDir/inputs/UPS_struct_annot_20230420.tsv"
params.domainDefTable = "$baseDir/inputs/domain_types_definition.csv"
params.structAvailTable = "$baseDir/inputs/UPS_structure_avail_20230331.tsv"
params.sitemapTable = "$baseDir/inputs/sitemap_hotspots.tsv"
params.structDir = "$baseDir/inputs/structs/"
params.PDBtransferTable = "$baseDir/inputs/transformed_points_aggregated.tsv" // catalog of PDB files profiled in this analysis
params.mxmdAttempted = "$baseDir/inputs/MXMD_attempted.txt"
params.conservation = "$baseDir/inputs/ligase_conservation.tsv"
params.pestoDynamicTable = "$baseDir/inputs/pesto_peaks_aggregated.tsv"
params.mxmdScoreTable = "$baseDir/inputs/mxmd_score_aggregated.tsv"

// outside resource
params.siftTable = "/home/fzheng/work/PDB/external/SIFTS/uniprot_segments_observed.csv"
params.humanUniprotTable = "/home/fzheng/work/PDB/external/UniProt/uniprot-human-reviewed-sequence.tsv"

params.AFpath = "/home/fzheng/work/public_data/Alphafold/homo_sapiens_v3/pdb_cif"
params.AFdompath = "/home/fzheng/work/projects/degron_search/AF_domains_v2_cleaned/pdb"
params.PDBpath = "/home/fzheng/work/PDB/processed/pdb_single_chain"

params.masifPath = "/home/fzheng/work/projects/masif"
params.pestoAFPath = "/home/fzheng/work/projects/pesto/human_alphafold"
params.pestoPDBPath = "/home/fzheng/work/projects/aromatic_cage/transferPoints/pesto"

params.pymolPath = "/home/fzheng/work/tools/pymol/bin/pymol"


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
    python3 /home/fzheng/scripts/addPotentialToPdb.py --model $model --original $structAFfull $structPDB --masif_path $masifPath --pesto_path $pestoAFPath $pestoPDBPath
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
    python3 /home/fzheng/scripts/addVolptsToPdb.py --model $model --struct $allstruct --table $sitemapTable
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
    python3 /home/fzheng/scripts/generateGeometricFeatures.py --model $model --annot $domainTable --masif_path $masifPath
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


// process makeDisplayTables {

//     input:
//         path sitemapTable
//         path geometricTable
//         path E3uniprotTable
//         path structAvailTable
//         path domainTable
//         path domainDefTable
//         path mxmdAttempt
//         path PDBtransferTable
        
//     output:
//         path('*.tsv')

//     publishDir "$launchDir", mode: 'copy'
//     script:
    
//     """
//     python3 /home/fzheng/scripts/makeDisplayTables.py --uniprot $E3uniprotTable --savail $structAvailTable --dom $domainTable --domdef $domainDefTable --sm $sitemapTable --geo $geometricTable --md_attempt $mxmdAttempt --pdb_attempt $PDBtransferTable
//     """
    
// }

process makeGeneStructureTable {

    input:
        path E3uniprotTable
        path structAvailTable
        path sitemapTable
        path domainTable
        path mxmdAttempt
        path PDBtransferTable

    output:
        path('*.tsv')

    publishDir "$launchDir", mode: 'copy'

    """
    makeGeneStructureTable.py \
        --uniprot $E3uniprotTable --savail $structAvailTable
        --sm $sitemapTable --dom $domainTable --md_attempt $mxmdAttempt --pdb_attempt $PDBtransferTable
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
        path('*.tsv')

    publishDir "$launchDir", mode: 'copy'

    """
    makeSiteTable.py \
        --uniprot $E3uniprotTable --savail $structAvailTable \
        --sm $sitemapTable --geo $geometricTable \
        --domdef $domainDefTable  --pdb_attempt $PDBtransferTable \
        --pesto_dynamic $pestoDynamicTable --mxmd_score $mxmdScoreTable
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
    python3 /home/fzheng/scripts/conservationPerStructure.py --df e3site_structures.tsv --conservation $conservationFile --sift $siftTable
    """

}


process makePymolSession {
    
    input:
        path structFile
        path tsvFiles
        val pymolPath
        
    output:
        path "${model}.pse"
        
        
    publishDir "$launchDir/structs/$model", mode: 'copy'
    
    script:
    model = structFile.simpleName
    """
    python3 /home/fzheng/scripts/makePymolSession_1.py --pdb $structFile --df e3site_features.tsv
    ${pymolPath} -cq /home/fzheng/scripts/makePymolSession_2.py -- params.json
    """
    
}

workflow {
    
    
    // list uniprot IDs
    // uniprotIDs = Channel.fromPath(params.E3uniprotTable).splitCsv(header: true, sep: '\t').map{ "${it.Uniprot}" }
    
    // site map
    
    afIDs = Channel.fromPath(params.mxmdAttempted).splitCsv().map{ "${it[0]}" }
    pdbIDs = Channel.fromPath(params.PDBtransferTable).splitCsv(header: true, sep: '\t').map{ "${it.PDB_CHAIN}" }.unique()
    modelIDs = afIDs.concat(pdbIDs)
    
    addPotentialToPdb(modelIDs, params.AFpath, params.PDBpath, params.masifPath, params.pestoAFPath, params.pestoPDBPath) // also need a list of PDB
    
    masifStruct = addPotentialToPdb.out.toSortedList().flatten() 
    volptsStructs = Channel.fromPath( "${params.structDir}/volpts/*/*.pdb" )
    
    allStructs = masifStruct.concat(volptsStructs).toSortedList().flatten().map{ [it.simpleName, it] }
     
    addVolptsToPdb(allStructs.groupTuple(sort: true), params.sitemapTable)
    
    addVolptsToPdb.out.toSortedList().flatten().branch {
        struct: it.toString() =~ 'src_volpts_masif'
        table: it.extension == 'tsv'
            
    }
    .set { processedSitemap }
    
    concat_sitemap_table(processedSitemap.table.toSortedList())
    
    
    // put everything together
    
    generateGeometricFeatures(processedSitemap.struct, params.domainTable, params.masifPath) // require local
    concat_geo_features(generateGeometricFeatures.out.toSortedList())
    
    makeGeneStructureTable(
        params.E3uniprotTable,
        params.structAvailTable,
        concat_sitemap_table.out,
        params.domainTable,
        params.mxmdAttempted,
        params.PDBtransferTable
    )
    makeSiteTable(
        params.E3uniprotTable,
        params.structAvailTable,
        concat_sitemap_table.out,
        concat_geo_features.out,
        params.domainDefTable,
        params.PDBtransferTable,
        params.pestoDynamicTable,
        params.mxmdScoreTable
    )

    // conservationPerStructure(makeDisplayTables.out, params.siftTable, params.conservation)
    // makePymolSession(processedSitemap.struct, makeDisplayTables.out, params.pymolPath)
}
