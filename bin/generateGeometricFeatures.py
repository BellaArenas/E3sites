#!/usr/bin/python3

import os, sys, glob, argparse, itertools
import numpy as np
import pandas as pd
from prody import *
import open3d as o3d
import networkx as nx
from scipy.spatial.distance import cdist
            
def calculate_normal_vector(p1, p2, p3):
    v1 = np.array(p2) - np.array(p1)
    v2 = np.array(p3) - np.array(p1)
    normal_vector = np.cross(v1, v2)
    # Normalize the normal vector
    normal_vector /= np.linalg.norm(normal_vector)
    return normal_vector
  
  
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


def annotateSite(arr_list, mol, df_annot_sub, n_res = 15):
    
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
    

def sitePestoScore(arr_list, mol, dist1_SiteCA = 15.0, dist2_SiteCA=35.0, maxDist_CACA = 8.0, minBonusScore=0.35):
    # for each site, extend a residue network satisfy minScore, and see the size and magnitude of the patch
    
    # construct a residue network
    res_ca_atoms = mol.select("protein and ca")
    
    G = nx.Graph()
    for i in range(len(res_ca_atoms)-1):
        for j in range(i+1, len(res_ca_atoms)):
            at1, at2 = res_ca_atoms[i], res_ca_atoms[j]
            if calcDistance(at1, at2) < maxDist_CACA:
                if (at1.getOccupancy() > minBonusScore) and (at2.getOccupancy() > minBonusScore):
                    G.add_edge(i, j)
    patches = list(nx.connected_components(G))
    
    # select seed residues, which are the closest to the site
    all_site_pesto_scores = []
    
    for arr in arr_list:
        site_res = []
        for i in range(len(res_ca_atoms)):
            res = mol.select(f"resindex {i}")
            if np.median(cdist(arr, res.getCoords())) < dist1_SiteCA:
                site_res.append(i)
        
        local_score = np.mean([res_ca_atoms[k].getOccupancy() for k in site_res])
        
        # print(site_res)
        # find all patches that contain the seed residues

        bonus_score_best = 0
        bonus_score_best_mean = 0
        for p in patches:
            bonus_score = 0
            p_res = np.array(list(p))
            for pi in p_res:
                res = mol.select(f"resindex {pi}")
                if np.median(cdist(arr, res.getCoords())) < dist2_SiteCA:
                    if res_ca_atoms[pi].getOccupancy() > minBonusScore:
                        bonus_score += (res_ca_atoms[pi].getOccupancy() - minBonusScore)
            
            if bonus_score > bonus_score_best:
                bonus_score_best = bonus_score
                bonus_score_best_mean = bonus_score / p_res.size
        
        all_site_pesto_scores.append(local_score + bonus_score_best_mean)
        
    return all_site_pesto_scores


def arocageDetection(arr_list, mol, 
      minDist=5.0, # minimum distance between the residue to the sitepoint cloud
      # maxDist=15.0, # maximum distance between two residues (centroid), to be considered as the same aromatic cage
      nn_vpt=20,
      tolerance=0.4 # dot product tolerance; highly is more likely to have pi-stack
      ):
    
    aromatic_res = mol.select('resname PHE TYR TRP HIS')
    aromatic_res_atom_coord = aromatic_res.getCoords()
    
    all_arocage = []
    
    for arr in arr_list:
        pcd = o3d.geometry.PointCloud()
        pcd.points = o3d.utility.Vector3dVector(arr)
        pcd.estimate_normals(search_param=o3d.geometry.KDTreeSearchParamHybrid(radius=1.0, max_nn=20))
        pcd.orient_normals_consistent_tangent_plane(10)

        # 
        dist_to_aro = cdist(arr, aromatic_res_atom_coord)
        candidate_aro_resnum = np.unique(aromatic_res.getResnums()[dist_to_aro.min(axis=0) < minDist])

        # for each candidate aromatic residue, determine the normal
        # print(candidate_aro_resnum)
        arocage = []
        res_obj = []
        for resnum in candidate_aro_resnum:
            res = aromatic_res.select(f"resnum `{resnum}` and sidechain")
            if res == None:
                continue
            aa = res.getResnames()[0]
            if aa in ['HIS', "PHE", "TYR"]:
                atoms = ["CG", "CD2", "CE1"]
            else: #TRP
                atoms = ["CG", "CD2", "CE2"]
            coord = res.getCoords()[np.isin(res.getNames(), atoms)]
            if not coord.shape == (3, 3):
                continue
            # normal
            aro_normal = calculate_normal_vector(coord[0], coord[1], coord[2])
            
            # determine the nearest vpt to this residue
            dist_to_this_aro = cdist(arr, coord).min(axis=1)
            vpt_nn_idx = np.argsort(dist_to_this_aro)[:nn_vpt]
            
            # for each vpt, determine the normal
            dot_products = []
            for vpt_idx in vpt_nn_idx:
                point_normal = np.array(pcd.normals)[vpt_idx]
                point_normal = point_normal / np.linalg.norm(point_normal)
                dot_products.append(np.dot(point_normal, aro_normal))
            
            dot_products = np.abs(dot_products)
            # print(resnum, dist_to_this_aro[vpt_nn_idx[-1]], np.median(dot_products))
            if dist_to_this_aro[vpt_nn_idx[-1]] > minDist: # not enough points close enough to the aromatic plane
                continue
            if np.median(dot_products) > tolerance:
                arocage.append((resnum, aa))
                res_obj.append(res)
        
        # check if there is at least one plane defined by aromatic residues that intersect with the sitepoint cloud
        
        if len(arocage) > 2:
            AllonOneSide = True
            center = [calcCenter(res_obj[i]) for i in range(len(arocage))]
            
            for i1, i2, i3 in itertools.combinations(np.arange(len(arocage)), 3):
                c1, c2, c3 = center[i1], center[i2], center[i3]
                # define a normal vector
                tri_normal = calculate_normal_vector(c1, c2, c3)
                d = -np.multiply(tri_normal, c1)
                # calculate all point signed distance to the plane
                dist_to_plane = np.multiply(arr, tri_normal) + d
                dist_north, dist_south = dist_to_plane.max(), dist_to_plane.min()
                if (dist_north * dist_south < 0) and (min(abs(dist_north), abs(dist_south)) > minDist/2):
                    AllonOneSide = False
                    break
                  
            if (not AllonOneSide):
                print(arocage, AllonOneSide)
                all_arocage.append(arocage)
            else:
                print(arocage, AllonOneSide)
                all_arocage.append([])
        else:
            all_arocage.append([])
                
    return all_arocage

# mol = parsePDB()
# sitemap_coords = readSiteMapPointCloud(mol)
# arocageDetection([sitemap_coords[3]], mol) 

if __name__ == '__main__':
    
    parser = argparse.ArgumentParser()
    parser.add_argument('--model', required=True) # a model ID
    parser.add_argument('--annot', required=True) # in this file, add domain good/bad
    parser.add_argument('--masif_path', default='/home/fzheng/work/projects/masif')
    args = parser.parse_args()
    
    model = args.model
    Path_masif = args.masif_path + '/preds'
    masif_cut = 0.6
    
    df_annot = pd.read_csv(args.annot, sep='\t')
    df_annot_sub = df_annot[df_annot['Model ID'] == model]
    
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

    
    # for masif, given a cutoff, find patches above a certain PPI propensity score cutoff (this step may require open3d), generate point sets
    masif_coords = []
    for i in range(len(masif_xyz)):
        masif_coords.extend(readMasifSitePointCloud(masif_xyz[i], masif_embed[i], masif_cut))

    # measure the distance between each point sets (feature engineering)
    Nmasif, Nsitemap = len(masif_coords), len(sitemap_coords)

    if Nsitemap == 0: # write an empty dataframe
        df_out = pd.DataFrame.from_records([],
                                      columns = ['Model ID', 'InterPro_Name', 'InterPro_Accession',
                                                'Has aromatic cage', 'Aromatic cage residues', 'Pesto PPI score',
                                                 f'MinDist_Masif_{masif_cut}up', f'MinMedianDist_Masif_{masif_cut}up',
                                                'FeatureIndex'])
        f_out = f'{model}.SiteGeometricFeatures_{masif_cut}.tsv'
        df_out.to_csv(f_out, sep='\t', index=False)
        exit(0)
        
    
    annots = annotateSite(sitemap_coords, mol, df_annot_sub)

    dist_between_sites_and_masif_min = np.ones((Nsitemap, Nmasif)) * np.Inf
    dist_between_sites_and_masif_median = np.ones((Nsitemap, Nmasif))
                                            
    
    for i in range(Nsitemap):
        for j in range(Nmasif):
            pcd_i, pcd_j = sitemap_coords[i], masif_coords[j]
            dist_ij = cdist(pcd_i, pcd_j)
            dist_between_sites_and_masif_min[i, j] = dist_ij.min()
            dist_between_sites_and_masif_median[i, j] = np.median(np.min(dist_ij, axis=1))
    
    # arocage
    all_arocages = arocageDetection(sitemap_coords, mol)
    
    # pesto
    all_pesto_scores = sitePestoScore(sitemap_coords, mol)
    
    records = []
    for i in range(Nsitemap):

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
        
        if len(all_arocages[i]) > 2: # need 3 aromatic residues to call an arocage
            records.append((model, site_annot[0], site_annot[1], 
                            True, ','.join([str(x[0]) for x in all_arocages[i]]), all_pesto_scores[i],
                            min_distance_2_masif, min_median_distance_2_masif))
        else:
            records.append((model, site_annot[0], site_annot[1], 
                            False, None, all_pesto_scores[i],
                            min_distance_2_masif, min_median_distance_2_masif))

    # for each site, calculate features
    df_out = pd.DataFrame.from_records(records,
                                      columns = ['Model ID', 'InterPro_Name', 'InterPro_Accession',
                                                 'Has aromatic cage', 'Aromatic cage residues', 'Pesto PPI score',
                                                 f'MinDist_Masif_{masif_cut}up', f'MinMedianDist_Masif_{masif_cut}up'])
    
    df_out['FeatureIndex'] = np.array(df_out.index) +1

    for c in df_out.columns.tolist()[5:]:
        if df_out[c].dtype == 'float': 
            df_out[c] = round(df_out[c], 2)
    
    # output, one row per site
    f_out = f'{model}.SiteGeometricFeatures_{masif_cut}.tsv'
    df_out.to_csv(f_out, sep='\t', index=False)
    
    
    
