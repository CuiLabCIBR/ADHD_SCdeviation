clc;
clear;

atlasLpath = 'D:\xuxiaoyu\Atlas\CBIG-stable_projects-brain_parcellation-Schaefer2018_LocalGlobal\Yeo17_schaefer376_merge_L.nii.gz';
atlasRpath = 'D:\xuxiaoyu\Atlas\CBIG-stable_projects-brain_parcellation-Schaefer2018_LocalGlobal\Yeo17_schaefer376_merge_R.nii.gz';
% load data
info_L = niftiinfo(atlasLpath);
info_R = niftiinfo(atlasRpath);
V_L = niftiread(info_L);
V_R = niftiread(info_R);

% Transform matrix
T_L = info_L.Transform.T; 
T_R = info_R.Transform.T; 

all_labels_L = unique(V_L);
all_labels_L(all_labels_L == 0) = [];
all_labels_R = unique(V_R);
all_labels_R(all_labels_R == 0) = [];
num_regions = length(all_labels_L);

% Centroid coordinate [RegionID, X, Y, Z]
centroids_mni_L = zeros(num_regions, 3); centroids_mni_R = centroids_mni_L;
region_ids_L = zeros(num_regions, 1); region_ids_R = region_ids_L;

for i = 1:num_regions
    label_val = all_labels_L(i);

    % get the index of all voxels of each label
    % L
    [row_L, col_L, slice_L] = ind2sub(size(V_L), find(V_L == label_val));
    % R
    [row_R, col_R, slice_R] = ind2sub(size(V_R), find(V_R == label_val));

    % get centroids
    mean_vox_L = [mean(row_L), mean(col_L), mean(slice_L)];
    mean_vox_R = [mean(row_R), mean(col_R), mean(slice_R)];

    % Convert voxel index to MNI coordinates
    temp_coord_L = [mean_vox_L, 1] * T_L;
    temp_coord_R = [mean_vox_R, 1] * T_R;

    centroids_mni_L(i, :) = temp_coord_L(1:3);
    centroids_mni_R(i, :) = temp_coord_R(1:3);

    region_ids_L(i) = label_val;
    region_ids_R(i) = label_val;
end

dist_matrix_L = squareform(pdist(centroids_mni_L));
dist_matrix_R = squareform(pdist(centroids_mni_R));

dist_matrix_avg = (dist_matrix_L + dist_matrix_R) / 2;

save('D:\xuxiaoyu\Atlas\CBIG-stable_projects-brain_parcellation-Schaefer2018_LocalGlobal\S376Yeo17_SArank_distance.mat', 'dist_matrix_avg');

