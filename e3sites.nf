#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2

// change input parameters when needed
// recommend to run locally

params.uniprotTable = "$baseDir/inputs/E3_geneinfo.tsv"
params.arocageTable = "$baseDir/inputs/bb_2_hits_cat.tsv"
params.domainTable = "$baseDir/inputs/UPS_struct_annot_20230420.tsv"
params.domainDefTable = "$baseDir/inputs/domain_types_definition.csv"
params.structAvailTable = "$baseDir/inputs/UPS_structure_avail_20230331.tsv"
params.sitemapTable = "$baseDir/inputs/sitemap_hotspots.tsv"
params.structDir = "$baseDir/inputs/structs"

processedArocageTable = "$baseDir/inputs/results_after_cavity_and_connectivity_analysis.tsv"


process mapArocageResidue {
    input: 
        path table
    output:
        path "arocageProcessed_1.tsv"
    
    script:
    """
    """
}


process filterBuriedArocage {
    input: 
        path table
    output:
        path "arocageProcessed_2.tsv"
    
    script:
    """
    """
}



process filterOccupiedArocage {
    input: 
        path table
    output:
        path "arocageProcessed_3.tsv"
    
    script:
    """
    """
}


process concatOverlappingAroCage {
    input: 
        path table
    output:
        path "arocageProcessedFinal.tsv"
    
    script:
    """
    """
}


process addVolptsToPdb {
    
    containerOptions '--volume /home/fzheng/work:/home/fzheng/work' // also need path to masif files

    input:
        tuple val(model), path(allstruct)
        path(sitemapTable)
    // allstruct contains the original structure and all volpts for this model
    
    output:
        tuple path("${model}.src_volpts_only.pdb"), path("${model}.src_volpts_masif.pdb"), path("${model}.site_reindexed.tsv")
    
    publishDir "$launchDir/structs", mode: 'copy'
    script:
    """
    python3 /home/fzheng/bin/e3sites/addVolptsToPdb.py --model $model --struct $allstruct --table $sitemapTable
    """
}


process generateGeometricFeatures {
    
    containerOptions '--volume /home/fzheng/work:/home/fzheng/work' // also need path to masif files
    
    input:
        path structFile // src_volpts.pdb
        path arocageTable
        path domainTable
    
    output:
        path "*SiteGeometricFeatures_*.tsv"
    
    script:
    model = structFile.simpleName
    """
    python3 /home/fzheng/bin/e3sites/generateGeometricFeatures.py --model $model --annot $domTable --arocage $arocageTable
    """
    
}

process concat_sitemap_table {
    input:
        path allTables
    output:
        path "sitemap_aggregated.tsv"
    
    script:
    """
    lsTables=($allTables)
    header=`head -n 1 \$lsTables`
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
    echo -e \"\$header\" | cat - $allGeoFiles > siteGeoFeatures_aggregated.tsv
    """
}


process makeDisplayTables {
    containerOptions '--volume /home/fzheng/work:/home/fzheng/work'
    
    input:
        path sitemapTable
        path geometricTable
        path uniprotTable
        path structAvailTable
        path arocageTable
        path domainTable
        path domainDefTable
    output:
        path('*.tsv')
    cache false

    publishDir "$launchDir", mode: 'copy'
    script:
    
    """
    python3 /home/fzheng/bin/e3sites/makeDisplayTables.py --uniprot $uniprotTable --savail $structAvailTable --aro $arocageTable --dom $domainTable --domdef $domainDefTable --sm $sitemapTable --geo $geometricTable
    """
    
}


process prepareTMalign {
    input: 
        path structAvailTable
        path sitemapTable
        
    output:
        path "*.txt"
    
    script:
    """
    """
}


process transferPointsAf2Pdb {
    input: 
        path sitemapTable
        tuple val(model), path(TMresults)
    
    output:
        "transformed_points_AF_2_PDB.tsv"
    script:
    """
    """
}


workflow {
    
    // aromatic cage
    
    processedArocageTable = mapArocageResidue(params.arocageTable) | filterBuriedArocage | filterOccupiedArocage | concatOverlappingAroCage
    
    
    originalStructs = Channel.fromPath( "${params.structDir}/original/*.pdb" )
    volptsStructs = Channel.fromPath( "${params.structDir}/volpts/*.pdb" )
    structs = originalStructs.concat(volptsStructs).map{ [it.simpleName, it] } //simpleName is the string before the first dot in filename, should name input files carefully
    
    
    addVolptsToPdb(structs.groupTuple(), params.sitemapTable)
    addVolptsToPdb.out.flatten().branch {
        struct: it.toString() =~ 'src_volpts_only'
        table: it.extension == 'tsv'
            
    }
    .set { processedSitemap }
    
    concat_sitemap_table(processedSitemap.table.collect())
    
    allGeoFiles = generateGeometricFeatures(processedSitemap.struct, processedArocageTable, params.domainTable).flatten() // require local
    concat_geo_features(allGeoFiles.collect())
    
    makeDisplayTables(concat_sitemap_table.out, concat_geo_features.out, params.uniprotTable, params.structAvailTable, processedArocageTable, params.domainTable, params.domainDefTable)
    
    prepareTMalign(params.structAvailTable, params.sitemapTable)
    TMresults = prepareTMalign.out.flatten().map{ [it.simpleName, it] }
    
    transferPointsAf2Pdb(params.sitemapTable, TMresults.groupTuple())
}