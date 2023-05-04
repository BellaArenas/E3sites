#!/usr/bin/env nextflow 
nextflow.enable.dsl = 2


// Input: _structureAvailability_, _listUniprotID_, _InterProAnnotations_, _knownLigandSites_atInterfaces_
// Functions:
// _structureAvailability_, _listUniprotID_ -> listPDBChains
// _listUniprotID_ -> listAFstructures
// listPDBChains, AFstructures -> MASIF_results
// listPDBChains, AFstructures -> AroCage_results
// AFstructures -> AF_SiteMap_results*
// listPDBChains, AFstructures -> PDB_SiteMap_results*
// AF_SiteMap_results, PDB_SiteMap_results -> SiteMap_results
// listPDBChains, AFstructures, _InterProAnnotations_ -> DomainAnnotations
// generateFeatures:: MASIF_results, AroCage_results, SiteMap_results -> SiteFeatures
// SiteFeatures, _knownLigandSites_atInterfaces_ -> SiteScores
// SiteScores, DomainAnnotations -> FinalSiteScores

params.arocageSummary = '/home/fzheng/work/projects/aromatic_cage/output/bb2_hits_v2/cavity_methods/3/results_after_cavity_and_connectivity_analysis.tsv'

params.sitemapSummary_af = '/home/fzheng/work/projects/aromatic_cage/output/compchem_hotspots_v2/compchem_hotspots_indexed.tsv'
params.sitemapSummary_pdb = '/home/fzheng/work/projects/aromatic_cage/output/compchem_hotspots_pdb/compchem_hotspots_indexed.tsv'

params.domainAnnotation_af = '/home/fzheng/work/projects/aromatic_cage/output/bb2_hits_v2/cavity_methods/3/UPS_AF_struct_annot_20230420_haslong.tsv'
params.domainAnnotation_pdb = '/home/fzheng/work/projects/aromatic_cage/output/bb2_hits_v2/cavity_methods/3/UPS_struct_annot_20230420.tsv'
params.domainDefinition = ''



// process {
//     input:
        
//     output:
    
//     script:
//     """
//     """
    
// }


// process transferPointsAF2Pdb {
//     input:
//         path sitemapSummaryTable
//         path tmAlignFiles
//         path tmAlignMatrixFiles
    
//     output:
//         path "transferredPoints.tsv" // to compchem
    
//     script:
//     """
//     """
    
// }


process addVolptsToPdb {
    input:
        tuple val(model), path(allstruct)
    // allstruct contains the original structure and all volpts for this model
    
    output:
        tuple path("${model}_src_volpts.pdb"), path("${model}_site_reindexed.tsv")
    
    script:
    """
    """
}


process generateGeometricFeatures {
    input:
        path struct
        path arocageTable
    // also need path to masif files
    
    output:
        path "*_SiteGeometricFeatures_*.tsv"
    
    script:
    """
    """
    
}

process concatSiteMapTable {
    input:
        path allTables
    output:
        path "sitemap_aggregated.tsv"
    
    script:
    """
    """
    
}

process concatGeoFeatures {
    input:
        path allGeoFiles
    
    output:
        path "*_agg_siteGeoFeatures.tsv"
    
    script:
    """
    """
}


process makeDisplayTables {
    input:
        path sitemapTable_reindexed
        path geometricTable
        path arocageTable
        path domainTableAF
        path domainTablePdb
    output:
        tuple path(geneTable), path(modelTable), path(featureTable)
    
    script:
    
    publishDir "$launchDir", mode: 'copy'
    """
    python3 /home/fzheng/bin/e3sites/makeDisplayTables.py --aro $arocage --sm $sm_af $sm_pdb --dom $dom_af $dom_pdb
    """
    
}


workflow {
    
    
    originalStructs = Channel.fromPath( "$launchDir/input_structures/original/*.pdb" )
    volptsStructs = Channel.fromPath( "$launchDir/input_structures/compchem/*.pdb" )
    structs = originalStructs.concat(volptsStructs).map{ [it.simpleName, it] } //simpleName is the string before the first dot in filename, should name input files carefully
    
    
    addVolptsToPdb(structs.groupTuple())
    addVolptsToPdb.out.flatten().branch {
        struct: it.extension == 'pdb'
        table: it.extension == 'tsv'
            
    }
    .set { processedSitemap }
    
    concatSiteMapTable(processedSitemap.table)
    
    allGeoFiles = generateGeometricFeatures(processedSitemap.struct, params.arocageSummary).flatten() // require local
    concatGeoFeatures(allGeoFiles)
    
    makeDisplayTables(concatSiteMapTable.out, concatGeoFeatures.out, params.arocageSummary, params.domainAnnotation_af, params.domainAnnotation_pdb)
    
}