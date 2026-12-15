%% fig_FI_vs_PoU.m — model food insecurity vs FAO PoU (2005 calibration)
% Inputs : data/model/Main_Data_2005.mat   (data matrix)
%          Main_Calib.mat                  (calibration output from Main.m)
% Output : fig_FI_vs_PoU.pdf in Main_Model
clear; clc;

%% 0. Paths and loading --------------------------------------------------------
here = fileparts(mfilename('fullpath'));
assert(~isempty(here) && ~contains(here, tempdir), ...
    'Save this script in notebooks/Main_Model before running it.');
ROOT  = fullfile(here, '..', '..');                 % [replication package] package root
MODEL = fullfile(ROOT, 'data', 'model');

data = load(fullfile(MODEL, 'Main_Data_2005.mat'));

% Main_Calib.mat: look in data/model first, then next to this script
cands = {fullfile(ROOT, 'output', 'Main_Calib.mat')};
f = cands(cellfun(@isfile, cands));
assert(~isempty(f), 'Main_Calib.mat not found. Run Main.m first.');
calib = load(f{1});
if isfield(calib, 'calib'), calib = calib.calib; end   % saved as one struct, or as fields
assert(isfield(calib, 'FI_base'), ...
    'FI_base is not in Main_Calib.mat. Add ''FI_base'', FI_base to calib in Main.m and rerun it.');

% Same country order in both files
assert(isequal(string(calib.country(:)), string(data.country(:))), ...
    'Country order differs between Main_Data_2005.mat and Main_Calib.mat.');

%% 1. Series ------------------------------------------------------------------
pou   = data.FI_i(:);                    % PoU as a share (NaN where FAO publishes none)
flr   = logical(data.FI_floor(:));       % PoU at the 2.5% floor (censored)
fi    = calib.FI_base(:);                % model FI, baseline equilibrium (floored tau)
lny   = -log(data.incr_i(:));            % log real GDP per worker relative to the USA
names = string(data.country(:));

ok  = ~isnan(pou);
inn = ok & ~flr;                         % above the floor
cen = ok &  flr;                         % censored at 2.5%

fprintf('Countries with PoU: %d (above floor %d, at floor %d)\n', sum(ok), sum(inn), sum(cen));
fprintf('corr(FI, PoU), above floor: %.2f\n', corr(fi(inn), pou(inn)));
fprintf('Median PoU %.3f | median model FI %.3f\n', median(pou(ok)), median(fi(ok)));

%% 2. Figure ------------------------------------------------------------------
orange = [0.80 0.33 0.10];  gray = [0.35 0.35 0.35];
figure('Color', 'w', 'Position', [100 100 1100 450]);

% (a) model FI against PoU, with the 45-degree line
subplot(1, 2, 1); hold on; box on;
plot([0 0.8], [0 0.8], 'k:', 'LineWidth', 1);
scatter(pou(inn), fi(inn), 28, orange, 'filled', 'MarkerFaceAlpha', 0.75);
scatter(pou(cen), fi(cen), 28, orange, 'LineWidth', 1);              % open = censored
ii = find(inn);
[~, o] = sort(abs(fi(ii) - pou(ii)), 'descend');                      % 10 largest misses
ii = ii(o(1:min(10, numel(o))));
text(pou(ii) + 0.008, fi(ii), names(ii), 'FontSize', 8);
xlabel('Prevalence of undernourishment, 2004-06 (FAO)');
ylabel('Model food insecurity (share below the floor)');
title(sprintf('(a) Model vs data   corr = %.2f, n = %d', corr(fi(inn), pou(inn)), sum(inn)));
xlim([0 0.8]); ylim([0 0.8]); axis square;
legend({'45-degree line', 'PoU above 2.5%', 'PoU at the 2.5% floor'}, ...
    'Location', 'northwest', 'Box', 'off');

% (b) both against income
subplot(1, 2, 2); hold on; box on;
scatter(lny(ok), pou(ok), 24, gray,   'filled', 'MarkerFaceAlpha', 0.55);
scatter(lny,     fi,      24, orange, 'filled', 'MarkerFaceAlpha', 0.75);
xlabel('log real GDP per worker, relative to the USA');
ylabel('Share of population');
title('(b) PoU (data) and model FI by income');
legend({'PoU (data)', 'Model FI'}, 'Location', 'northeast', 'Box', 'off');
ylim([0 0.8]);

exportgraphics(gcf, fullfile(ROOT, 'output', 'fig_FI_vs_PoU.pdf'), 'ContentType', 'vector');
fprintf('Saved %s\n', fullfile(ROOT, 'output', 'fig_FI_vs_PoU.pdf'));

%% 3. Diagnostics: ranking vs level, mass at zero, role of kappa --------------
kap  = calib.kappa_i(:);
capd = false(size(kap));
if isfield(data, 'kappa_capped'), capd = logical(data.kappa_capped(:)); end

% (i) Ranking vs level ---------------------------------------------------------
rs_in  = corr(fi(inn), pou(inn), 'Type', 'Spearman');
rs_all = corr(fi(ok),  pou(ok),  'Type', 'Spearman');      % censored PoU enter as ties at 0.025
rs_inc = corr(lny(ok), pou(ok),  'Type', 'Spearman');      % benchmark: income alone
fprintf('\nSpearman(FI, PoU): above floor %.2f | all with PoU %.2f\n', rs_in, rs_all);
fprintf('Spearman(log income, PoU), benchmark: %.2f\n', rs_inc);
fprintf('FI < 0.01: %d of %d countries (%d of them have PoU > 0.10)\n', ...
        sum(fi(ok) < 0.01), sum(ok), sum(fi(ok) < 0.01 & pou(ok) > 0.10));

% (ii) Income relative to the floor cost, backed out of FI ---------------------
%   FI = exp(-x^kappa),  x = Phi/(P_a*abar)  =>  x = (-log FI)^(1/kappa)
pos = fi > 0;
x   = nan(size(fi));
x(pos)  = (-log(fi(pos))).^(1 ./ kap(pos));
x(~pos) = (-log(realmin)).^(1 ./ kap(~pos));               % lower bound where FI underflows to 0
fprintf('FI exactly 0 (underflow, x is a lower bound): %d countries\n', sum(~pos & ok));

% (iii) Counterfactual: same x, but one common kappa for everyone ---------------
kmed = median(kap(~capd));
FI_c = exp(-(x .* gamma(1 - 1./kap) ./ gamma(1 - 1/kmed)).^kmed);   % same mean income, common kappa
rs_c = corr(FI_c(inn), pou(inn), 'Type', 'Spearman');
fprintf('Common kappa = %.2f: Spearman(FI, PoU) above floor %.2f (vs %.2f with kappa_i)\n', ...
        kmed, rs_c, rs_in);

% (iv) Overshooters ------------------------------------------------------------
over = find(ok & fi - pou > 0.20);
[~, o] = sort(fi(over) - pou(over), 'descend');  over = over(o);
disp(table(names(over), kap(over), capd(over), lny(over), x(over), fi(over), pou(over), FI_c(over), ...
     'VariableNames', {'ISO3', 'kappa', 'capped', 'log_y', 'x_floor', 'FI_model', 'PoU', 'FI_common_kappa'}));

%% 4. Diagnostic figure ---------------------------------------------------------
ramp = interp1([0 1], [0.85 0.90 0.97; 0.05 0.25 0.55], linspace(0, 1, 256));   % light = poor, dark = rich

figure('Color', 'w', 'Position', [100 100 1100 450]);

% (a) FI against kappa, colored by income
subplot(1, 2, 1); hold on; box on;
scatter(kap(ok), fi(ok), 30, lny(ok), 'filled', 'MarkerEdgeColor', [0.5 0.5 0.5]);
scatter(kap(ok & capd), fi(ok & capd), 60, 'k', 'LineWidth', 1.2);          % ring = capped kappa
lab = find(ok & fi > 0.30);
text(kap(lab) + 0.03, fi(lab), names(lab), 'FontSize', 8);
colormap(gca, ramp);  cb = colorbar;  cb.Label.String = 'log real GDP per worker, rel. to USA';
xlabel('\kappa_i (Fréchet shape)');  ylabel('Model food insecurity');
title('(a) Model FI against \kappa_i');
legend({'country', '\kappa capped at 1.25 sd'}, 'Location', 'northeast', 'Box', 'off');
ylim([0 0.8]);

% (b) FI with a common kappa against PoU
subplot(1, 2, 2); hold on; box on;
plot([0 0.8], [0 0.8], 'k:', 'LineWidth', 1);
scatter(pou(inn), fi(inn),   24, [0.75 0.75 0.75], 'filled');
scatter(pou(inn), FI_c(inn), 28, [0.80 0.33 0.10], 'filled', 'MarkerFaceAlpha', 0.8);
xlabel('Prevalence of undernourishment, 2004-06 (FAO)');
ylabel('Model food insecurity');
title(sprintf('(b) Common \\kappa = %.2f   Spearman %.2f (\\kappa_i: %.2f)', kmed, rs_c, rs_in));
legend({'45-degree line', 'model, \kappa_i', 'model, common \kappa'}, 'Location', 'northwest', 'Box', 'off');
xlim([0 0.8]); ylim([0 0.8]); axis square;

exportgraphics(gcf, fullfile(ROOT, 'output', 'fig_FI_diagnostics.pdf'), 'ContentType', 'vector');
fprintf('Saved %s\n', fullfile(ROOT, 'output', 'fig_FI_diagnostics.pdf'));