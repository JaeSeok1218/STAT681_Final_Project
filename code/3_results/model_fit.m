%% model_fit.m — Fit of the model: untargeted moments
%   Part A: agricultural employment share, model vs data
%   Part B: food-insecure share FI_i vs FAO prevalence of undernourishment (PoU)
% Inputs : FoodSecurity_Data/data/model/Main_Data_2005.mat, Main_Model/Main_Calib.mat
% Outputs: results printed to the console; fig_fit_agemp.pdf, fig_fit_FI.pdf
% Model moments are evaluated at the calibrated equilibrium (exact tau).
clear; clc;

%% 0. Load ---------------------------------------------------------------------
ROOT   = fullfile(fileparts(mfilename('fullpath')), '..', '..');   % [replication package] package root
outdir = fullfile(ROOT, 'output');
data   = load(fullfile(ROOT, 'data', 'model', 'Main_Data_2005.mat'));
calib  = load(fullfile(outdir, 'Main_Calib.mat'));
assert(isfield(calib, 'pia_cal') && isfield(calib, 'FI_cal'), ...
    'Add ''pia_cal'', sol.pi_ik(:,1) to calib in Main.m and save again.');
assert(isequal(string(calib.country(:)), string(data.country(:))), 'Country order differs.');

names = string(data.country(:));
lny   = -log(data.incr_i(:));                 % log real GDP per worker, rel. to USA

% income quartiles over all sample countries (1 = poorest)
[~, o] = sort(lny);  q = zeros(size(lny));
q(o) = ceil(4 * (1:numel(lny))' / numel(lny));
qlab = {'Q1 (poorest)', 'Q2', 'Q3', 'Q4 (richest)'};

orange = [0.80 0.33 0.10];  gray = [0.45 0.45 0.45];
sp = @(a, b) corr(a, b, 'Type', 'Spearman');

%% =========================== Part A: agricultural employment ===================
pm  = calib.pia_cal(:);                       % model
pd  = data.pi_ia(:);                          % data
okE = ~isnan(pm) & ~isnan(pd);

fprintf('\n=== A. Agricultural employment share ===\n');
fprintf('N          %d\n', sum(okE));
fprintf('Median     model %.3f | data %.3f\n', median(pm(okE)), median(pd(okE)));
fprintf('Pearson    %.2f\n', corr(pm(okE), pd(okE)));
fprintf('Spearman   %.2f\n', sp(pm(okE), pd(okE)));
fprintf('By income quartile (mean):\n');
for j = 1:4
    e = okE & q == j;
    fprintf('  %-13s model %.3f | data %.3f | ratio %.2f | n %d\n', ...
            qlab{j}, mean(pm(e)), mean(pd(e)), mean(pm(e)) / mean(pd(e)), sum(e));
end

figure('Color', 'w', 'Position', [100 100 1100 450]);
subplot(1, 2, 1); hold on; box on;
plot([0 1], [0 1], 'k:', 'LineWidth', 1);
scatter(pd(okE), pm(okE), 28, orange, 'filled', 'MarkerFaceAlpha', 0.75);
xlabel('Agricultural employment share, data');  ylabel('Agricultural employment share, model');
title(sprintf('(a) Model vs data   Pearson = %.2f, Spearman = %.2f', corr(pm(okE), pd(okE)), sp(pm(okE), pd(okE))));
xlim([0 1]); ylim([0 1]); axis square;
legend({'45-degree line', 'country'}, 'Location', 'northwest', 'Box', 'off');

subplot(1, 2, 2); hold on; box on;
scatter(lny(okE), pd(okE), 24, gray,   'filled', 'MarkerFaceAlpha', 0.55);
scatter(lny(okE), pm(okE), 24, orange, 'filled', 'MarkerFaceAlpha', 0.75);
xlabel('log real GDP per worker, relative to the USA');  ylabel('Agricultural employment share');
title('(b) Data and model by income');
legend({'Data', 'Model'}, 'Location', 'northeast', 'Box', 'off');  ylim([0 1]);
exportgraphics(gcf, fullfile(outdir, 'fig_fit_agemp.pdf'), 'ContentType', 'vector');

%% =========================== Part B: food insecurity vs PoU =====================
fi  = calib.FI_cal(:);                        % model
pou = data.FI_i(:);                           % PoU (share)
flr = logical(data.FI_floor(:));              % PoU censored at the 2.5% floor
okF = ~isnan(pou) & ~isnan(fi);
inn = okF & ~flr;

fprintf('\n=== B. Food-insecure share vs PoU ===\n');
fprintf('N          %d with PoU (%d above the 2.5%% floor, %d at the floor)\n', sum(okF), sum(inn), sum(okF & flr));
fprintf('No PoU     %s\n', strjoin(names(isnan(pou))', ' '));
fprintf('Median     model %.3f | PoU %.3f\n', median(fi(okF)), median(pou(okF)));
fprintf('Pearson    %.2f (above the floor, N = %d)\n', corr(fi(inn), pou(inn)), sum(inn));
fprintf('Spearman   %.2f (all with PoU, N = %d)\n', sp(fi(okF), pou(okF)), sum(okF));
fprintf('Model FI < 0.01: %d of %d\n', sum(fi(okF) < 0.01), sum(okF));
fprintf('By income quartile (mean):\n');
for j = 1:4
    f = okF & q == j;
    fprintf('  %-13s model %.3f | PoU %.3f | n %d\n', qlab{j}, mean(fi(f)), mean(pou(f)), sum(f));
end

rf = tiedrank(fi(okF));  rp = tiedrank(pou(okF));  nF = sum(okF);
figure('Color', 'w', 'Position', [100 100 1100 450]);
subplot(1, 2, 1); hold on; box on;
plot([0 nF], [0 nF], 'k:', 'LineWidth', 1);
scatter(rp, rf, 28, orange, 'filled', 'MarkerFaceAlpha', 0.75);
xlabel('Rank of PoU (1 = least undernourished)');  ylabel('Rank of model food insecurity');
title(sprintf('(a) Rank vs rank   Spearman = %.2f', sp(fi(okF), pou(okF))));
xlim([0 nF]); ylim([0 nF]); axis square;
legend({'45-degree line', 'country'}, 'Location', 'northwest', 'Box', 'off');

subplot(1, 2, 2); hold on; box on;
mF = arrayfun(@(j) mean(fi(okF & q == j)),  1:4);
mP = arrayfun(@(j) mean(pou(okF & q == j)), 1:4);
bh = bar(1:4, [mP' mF'], 0.8, 'EdgeColor', 'none');
bh(1).FaceColor = gray;  bh(2).FaceColor = orange;
set(gca, 'XTick', 1:4, 'XTickLabel', qlab);
xlabel('Income quartile');  ylabel('Mean share of population');
title('(b) PoU and model FI by income quartile');
legend({'PoU (data)', 'Model FI'}, 'Location', 'northeast', 'Box', 'off');
exportgraphics(gcf, fullfile(outdir, 'fig_fit_FI.pdf'), 'ContentType', 'vector');

fprintf('\nSaved fig_fit_agemp.pdf and fig_fit_FI.pdf in %s\n', outdir);
