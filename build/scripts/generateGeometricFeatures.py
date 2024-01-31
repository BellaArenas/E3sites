import os, sys, glob, argparse
import numpy as np
import pandas as pd
from prody import *
import open3d as o3d
from scipy.spatial.distance import cdist
            
        
def readMasifSitePointCloud(xyz_file, embed_file, cutoff, min_patch_size = 500):
    p_xyz = np.load(xyz_file)
    p_desc = np.load(embed_file)[:, -2]
    p_xyz = p_xyz[p_desc > cutoff, :]
    pcd = o3d.geometry.PointCloud()
    pcd.points = o3d.utility.Vector3dVector(p_xyz)
    
    arr_list = []
    labels =np.array(pcd.cluster_dbscan(eps=2, min_points=30, print_progress=False))
    for l in range(labels.max()+1):
        if (labels==l).sum() < min_patch_size:
            labels[labels==l] = -1
    if labels.max() >= 0:
        # create a PDB file for testing
        # createTestingPDBVisualization(p_xyz, labels)
        for l in range(labels.max()+1):
            idx = np.where(labels == l)[0]
            if len(idx) > min_patch_size:
                p_xyz_patch = p_xyz[idx, :]
                arr_list.append(p_xyz_patch)
            
    return arr_list


def readSiteMapPointCloud(mol):
    vpt = mol.select('resname vpt')
    arr_list = []
    if vpt == None:
        return arr_list
    
    for n in np.unique(vpt.getResnums()):
        vptres = vpt.select(f'resnum {n}')
        arr_list.append(vptres.getCoords())
    
    return arr_list


def readAroCagePointCloud(mol, reslists): # reslist separated 
    
    arr_list = []
    for resls in reslists:
        arr_list_sub = []
        for x in resls.split(','):
            selstr = f'(resnum `{x}`)'
            cageres = mol.select(f'{selstr} and protein and sidechain')
            coords = cageres.getCoords()
        # selstr = ' or '.join([f'(resnum {x})' for x in resls.split(',')])
        # cage = mol.select(f'{selstr} and protein and sidechain')
        # coords = cage.getCoords()
            arr_list_sub.append(coords)
        arr_list.append(arr_list_sub)
    
    return arr_list


def residuesNearPointCloud(arr_list, mol, df_annot_sub, n_res = 15):
    
    prot = mol.select('protein and ca')
    
    best_annots = []
    
    for coord in arr_list:
        dist = cdist(coord, prot.getCoords())
        near_resindex = np.argsort(dist.mean(axis=0))[:n_res]
        near_resnum = prot.getResnums()[near_resindex]
        
        best_annot = (None, None)
        max_overlap = 3
        size_annot = np.Inf
        
        for _, row in df_annot_sub.iterrows():
            # print(row['Annotation start/end in structure (PDB index)'])
            try:
                resnums_range = [np.arange(int(x.strip('-').split('-')[0]), int(x.strip('-').split('-')[1])) for x in row['Annotation start/end in structure (PDB index)'].split(',')]
            except:
                continue
                    
            resnums = np.concatenate(resnums_range)
            n_overlap = np.intersect1d(near_resnum, resnums).size
            
            if max_overlap < 0.5 * n_res:
                if n_overlap > max_overlap:
                    best_annot = (row['name'], row['InterPro acc'])
                    max_overlap = n_overlap
                    size_annot = resnums.size
            else:
                if (n_overlap > 0.5 * n_res) and (resnums.size < size_annot):
                    best_annot = (row['name'], row['InterPro acc'])
                    max_overlap = n_overlap
                    size_annot = resnums.size
                
        best_annots.append(best_annot)
    return best_annots
    
    

if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--model', required=True) # a model ID
    parser.add_argument('--annot', required=True) # in this file, add domain good/bad
    parser.add_argument('--arocage', required=True)
    parser.add_argument('--masif_path', default='/home/fzheng/work/projects/masif')
    args = parser.parse_args()
    
    model = args.model
    Path_masif = args.masif_path + '/preds'
    radius = 8.0
    masif_cut = 0.6
    
    df_annot = pd.read_csv(args.annot, sep='\t')
    df_annot_sub = df_annot[df_annot['Model ID'] == model]
    
    df_arocage = pd.read_csv(args.arocage, sep='\t')
    
    f_sitemap = model + '.src_volpts_masif.pdb' # use this file without MASIF
    
    if model.startswith('AF'):
        uniprot = model.split('_')[1]
        masif_xyz = glob.glob(Path_masif + f'/{uniprot}-domain*_A_predcoords.npy')
        masif_xyz.sort()
        masif_embed = [f.replace('predcoords.npy', 'predfeatures_emb1.npy') for f in masif_xyz]
    else:
        pdb, chain = model.split('_')
        masif_xyz = [Path_masif + f'/{pdb}{chain}_{chain}_predcoords.npy']
        masif_embed = [Path_masif + f'/{pdb}{chain}_{chain}_predfeatures_emb1.npy']
    
    masif_xyz = [f for f in masif_xyz if os.path.isfile(f)]
    masif_embed = [f for f in masif_embed if os.path.isfile(f)]
    assert len(masif_xyz) == len(masif_embed)
        
    # for sitemap, read from a merged file
    mol = parsePDB(f_sitemap)
    sitemap_coords = readSiteMapPointCloud(mol)

    # for Arocage, read from an original file (TODO)
    df_arocage_sub = df_arocage[df_arocage['Model ID'] == model]
    
    if df_arocage_sub.shape[0]:    
        auth_res_sets = df_arocage_sub['Auth residue numbers ordered'].tolist()
        arocage_coords = readAroCagePointCloud(mol, auth_res_sets)
    else:
        arocage_coords = []
    
    # for masif, given a cutoff, find patches above a certain PPI propensity score cutoff (this step may require open3d), generate point sets
    masif_coords = []
    
    for i in range(len(masif_xyz)):
        masif_coords.extend(readMasifSitePointCloud(masif_xyz[i], masif_embed[i], masif_cut))

    
    # measure the distance between each point sets (feature engineering)
    site_coords = sitemap_coords.copy()
    site_coords.extend([np.vstack(x) for x in arocage_coords])
    Nmasif, Nsitemap, Narocage = len(masif_coords), len(sitemap_coords), len(arocage_coords)
    Nsite = Nsitemap + Narocage
    
    if Nsitemap == 0: # write an empty dataframe
        df_out = pd.DataFrame.from_records([],
                                      columns = ['Model ID', 'SiteType', 'InterPro_Name', 'InterPro_Accession',
                                                 'MinDist_Arocage', 'MinMedianDist_Arocage', 'MinDist_Arocage_perRes', 'MinDist_Arocage_perRes_first3_variance', 'MinDist_Arocage_index', # specific to SiteMap
                                                 f'MinDist_Masif_{masif_cut}up', f'MinMedianDist_Masif_{masif_cut}up',
                                                'FeatureIndex'])
        f_out = f'{model}.SiteGeometricFeatures_{masif_cut}_{radius}.tsv'
        df_out.to_csv(f_out, sep='\t', index=False)
        exit(0)
        
    
    annots = residuesNearPointCloud(site_coords, mol, df_annot_sub)
    
    # dist_between_two_sites_min = np.zeros((Nsite, Nsite))
    # dist_between_two_sites_median = np.zeros((Nsite, Nsite))
    
    if Narocage > 0:
        dist_between_sites_and_aro_min = np.ones((Nsitemap, Narocage)) * np.Inf
        dist_between_sites_and_aro_median = np.ones((Nsitemap, Narocage)) * np.Inf
        
        for i in range(Nsitemap):
            for j in range(Narocage):
                pcd_i = sitemap_coords[i]
                pcd_j = arocage_coords[j]
                pcd_j = np.vstack(pcd_j)
                dist_ij = cdist(pcd_i, pcd_j)
                dist_between_sites_and_aro_min[i, j] = dist_ij.min()
                dist_between_sites_and_aro_median[i, j] = np.median(np.min(dist_ij, axis=1))
            
        # now I know which arocage is the closest
        
    
    dist_between_sites_and_masif_min = np.ones((Nsite, Nmasif)) * np.Inf
    dist_between_sites_and_masif_median = np.ones((Nsite, Nmasif))
                                            
    
    for i in range(Nsite):
        for j in range(Nmasif):
            pcd_i, pcd_j = site_coords[i], masif_coords[j]
            dist_ij = cdist(pcd_i, pcd_j)
            dist_between_sites_and_masif_min[i, j] = dist_ij.min()
            dist_between_sites_and_masif_median[i, j] = np.median(np.min(dist_ij, axis=1))
    
    
    records = []
    for i in range(Nsitemap):
        siteType = 'SiteMap'

        if Narocage > 0:
            min_distance_2_arocage = dist_between_sites_and_aro_min[i, :].min()
            min_median_distance_2_arocage = dist_between_sites_and_aro_median[i, :].min()
            min_distance_arocage_id = dist_between_sites_and_aro_min[i, :].argmin()
            used_arocage_index = int(min_distance_arocage_id + 1)
            
            pcd_i = sitemap_coords[i]
            pcd_j_s = arocage_coords[min_distance_arocage_id]
            min_distance_perRes = [cdist(pcd_i, pcd_j).min() for pcd_j in pcd_j_s]
            min_distance_perRes_best_3 = np.argsort(min_distance_perRes)[:3]
            min_distance_perRes_variance = np.var(np.sort(min_distance_perRes)[:3])
            
            # figure out the names of these aromatic residues
            used_arocage_residues = np.array(auth_res_sets[min_distance_arocage_id].split(','))[min_distance_perRes_best_3]
            used_arocage_residues = ','.join(used_arocage_residues)
        else:
            min_distance_2_arocage = None
            min_median_distance_2_arocage = None
            min_distance_perRes_variance = None
            used_arocage_residues = None
            used_arocage_index = None
            
        
        if len(annots) > 0:
            site_annot = annots[i]
        else:
            site_annot = (None, None)
        
        
        if Nmasif > 0:
            min_distance_2_masif = dist_between_sites_and_masif_min[i, :].min()
            min_median_distance_2_masif = dist_between_sites_and_masif_median[i, :].min()
        else:
            min_distance_2_masif = np.Inf
            min_median_distance_2_masif = np.Inf
        
        records.append((model, siteType, site_annot[0], site_annot[1], 
                        min_distance_2_arocage, min_median_distance_2_arocage, used_arocage_residues, min_distance_perRes_variance, used_arocage_index,
                        min_distance_2_masif, min_median_distance_2_masif))
    
    
    for j in range(Narocage):
        siteType = 'AroCage'
        
        if len(annots) > 0:
            site_annot = annots[j+Nsitemap]
        else:
            site_annot = (None, None)
            
        
        if Nmasif > 0:
            min_distance_2_masif = dist_between_sites_and_masif_min[j+Nsitemap, :].min()
            min_median_distance_2_masif = dist_between_sites_and_masif_median[j+Nsitemap, :].min()
        else:
            min_distance_2_masif = np.Inf
            min_median_distance_2_masif = np.Inf
        
        records.append((model, siteType, site_annot[0], site_annot[1], 
                        None, None, None, None, -1,
                        min_distance_2_masif, min_median_distance_2_masif))
            
        

    # for each site, calculate features
    df_out = pd.DataFrame.from_records(records,
                                      columns = ['Model ID', 'SiteType', 'InterPro_Name', 'InterPro_Accession',
                                                 'MinDist_Arocage', 'MinMedianDist_Arocage', 'MinDist_Arocage_perRes', 'MinDist_Arocage_perRes_first3_variance', 'MinDist_Arocage_index',
                                                 f'MinDist_Masif_{masif_cut}up', f'MinMedianDist_Masif_{masif_cut}up'])
    
    df_out['FeatureIndex'] = np.array(df_out.index) +1
    df_out.loc[df_out['SiteType'] != 'SiteMap', 'FeatureIndex'] -= Nsitemap
        
    for c in df_out.columns.tolist()[4:]:
        if df_out[c].dtype == 'float': 
            df_out[c] = round(df_out[c], 2)
    
    # output, one row per site
    f_out = f'{model}.SiteGeometricFeatures_{masif_cut}_{radius}.tsv'
    df_out.to_csv(f_out, sep='\t', index=False)
    
    
    
