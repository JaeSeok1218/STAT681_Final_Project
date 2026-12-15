function run_all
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
