function run_all
% RUN_ALL  Reproduce the results of the STAT681 write-up from the files in this package.
%   Step 1  rebuilds data/model/Main_Data_2005.mat from data/clean and data/model
%   Step 2  calibrates and validates the model; saves output/Main_Calib.mat
%   Step 3  draws the figures in output/ and prints the fit statistics
% Each script clears its own workspace, so the console shows only the last step:
% run the steps one at a time to read every printout.
root = fileparts(mfilename('fullpath'));
step(root, fullfile('code', '1_data', 'Data_construction.m'));
step(root, fullfile('code', '2_model', 'Main.m'));
step(root, fullfile('code', '3_results', 'PoU_analysis.m'));
step(root, fullfile('code', '3_results', 'model_fit.m'));
end

function step(root, rel)
fprintf('\n===== %s =====\n', rel);
run(fullfile(root, rel));
end
