function run_all_matlab()
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'matlab'));
source = {fullfile(root,'data','original_water_dataset.csv'), fullfile(root,'Results','sql_reconstructed_dataset.csv')};
assert(isfile(source{2}), 'Run python run_all.py --prepare-only first.');
names = {'CSV','SQL'};
for k=1:2
    for mad=[true false]
        if mad, suffix='_MAD'; else, suffix='_NO_MAD'; end
        reference_shape_reconstruction(source{k},fullfile(root,'Results_MATLAB',[names{k} suffix]),false,mad);
    end
end
end
