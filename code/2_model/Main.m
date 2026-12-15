%% Main Toy Model - Roy Selection and an EK Economy with Stone-Geary Preference
%
% Combining Roy selection and EK trade
%   We are going to solve the model with closed form
%   trade and employment share blocks, given wages.
%
% =============================================================================

clear; clc;

% [replication package] paths relative to the package root
ROOT = fullfile(fileparts(mfilename('fullpath')), '..', '..');

%data = load("Main_Data.mat");
data = load(fullfile(ROOT, 'data', 'model', 'Main_Data_2005.mat'));

% pre-calculation
% kappa_i = pi ./ (sqrt(6) * sdlnW_i);

% Parameters from data and initial guesses
Z_a   = ones(data.N,1);   abar = 0;
w_ik = repmat(1 ./ data.incr_i, 1, data.K);   % income per worker relative to the USA

%% Quick look: kappa on |latitude| (2005 real data) -------------------------
here = fileparts(mfilename('fullpath'));
R = load(fullfile(ROOT, 'data', 'model', 'Main_Data_2005.mat'));
use = ~isnan(R.lat_i) & ~R.kappa_imputed & ~R.kappa_capped;   % measured kappa only
y   = R.kappa_i(use);
lat = R.lat_i(use);
lny = -log(R.incr_i(use));            % log real GDP per worker relative to the US

fprintf('\nkappa on |latitude|, n = %d (imputed, capped and missing-latitude excluded)\n', sum(use));
specs = {'|lat|',           [lat];
    '|lat| + |lat|^2', [lat, lat.^2];
    '|lat| + log y',   [lat, lny]};
for s = 1:size(specs, 1)
    [bhat, se, r2] = ols_hc1(y, specs{s, 2});
    fprintf('\n(%d) %s   R2 = %.3f\n', s, specs{s, 1}, r2);
    for j = 1:numel(bhat)
        fprintf('    b%d = %8.4f   (HC1 se %.4f, p = %.3f)\n', j-1, bhat(j), se(j), erfc(abs(bhat(j)/se(j))/sqrt(2)));
    end
    if s == 2
        fprintf('    turning point: |lat| = %.1f\n', -bhat(2) / (2*bhat(3)));
    end
end

% --- regional dummies ----------------------------------------------------
RG = readtable(fullfile(ROOT, 'data', 'model', 'regions.csv'), 'TextType', 'string');
[tf, loc] = ismember(string(R.country), RG.ISO3);
assert(all(tf), 'Sample country missing from regions.csv.');
region = RG.region(loc);
reg_u  = region(use);                                  % same sample as specs (1)-(3)

LAC = double(reg_u == "LCN");
SSA = double(reg_u == "SSF");
fprintf('\nIn the regression sample: %d Latin America & Caribbean, %d sub-Saharan Africa\n', ...
    sum(LAC), sum(SSA));

% (4) latitude + LAC + SSA
[bhat, se, r2] = ols_hc1(y, [lat, LAC, SSA]);
fprintf('\n(4) |lat| + LAC + SSA   R2 = %.3f\n', r2);
nm = {'const', '|lat|', 'LAC', 'SSA'};
for j = 1:numel(bhat)
    fprintf('    %-6s %8.4f   (HC1 se %.4f, p = %.3f)\n', nm{j}, bhat(j), se(j), erfc(abs(bhat(j)/se(j))/sqrt(2)));
end

% (5) latitude + a dummy for every region (Europe & Central Asia omitted)
cats = setdiff(unique(reg_u), "ECS");
Dm   = double(reg_u == cats');                         % n x (number of regions - 1)
[bhat, se, r2] = ols_hc1(y, [lat, Dm]);
fprintf('\n(5) |lat| + all region dummies (base ECS)   R2 = %.3f\n', r2);
fprintf('    |lat|  %8.4f   (HC1 se %.4f, p = %.3f)\n', bhat(2), se(2), erfc(abs(bhat(2)/se(2))/sqrt(2)));

% --- kappa on climate variables -------------------------------------------
CL = readtable(fullfile(ROOT, 'data', 'clean', 'climate_panel.csv'), 'TextType', 'string');
[tf, loc] = ismember(string(R.country), CL.ISO3);
vars = ["tmean", "hot30_level", "hot30_disp", "hot30_temporal", "gdd_a"];

kap_all = R.kappa_i;
reg_all = region;                                      % from the regional-dummy block above
okk     = ~R.kappa_imputed & ~R.kappa_capped;           % measured kappa only

fprintf('\nkappa on each climate variable (standardized: effect of +1 sd)\n');
fprintf('%-15s %5s %9s %7s %9s %7s\n', 'variable', 'n', 'alone', 'p', '+regions', 'p');
for v = vars
    x = NaN(numel(kap_all), 1);
    x(tf) = CL.(v)(loc(tf));
    s  = okk & ~isnan(x);
    xs = (x(s) - mean(x(s))) / std(x(s));              % z-score within the sample
    yk = kap_all(s);

    [b1, se1] = ols_hc1(yk, xs);                       % alone
    rg = reg_all(s);
    cs = setdiff(unique(rg), "ECS");
    [b2, se2] = ols_hc1(yk, [xs, double(rg == cs')]);  % + all region dummies

    p1 = erfc(abs(b1(2)/se1(2))/sqrt(2));  p2 = erfc(abs(b2(2)/se2(2))/sqrt(2));
    fprintf('%-15s %5d %9.3f %7.3f %9.3f %7.3f\n', v, sum(s), b1(2), p1, b2(2), p2);
end

% --- survey type: income vs consumption Gini -------------------------------
GW = readtable(fullfile(ROOT, 'data', 'model', 'gini_welfare_2005.csv'), 'TextType', 'string');
[tf2, loc2] = ismember(string(R.country), GW.ISO3);
wt = strings(numel(R.kappa_i), 1);  wt(tf2) = GW.welfare_type(loc2(tf2));
INC = double(wt(use) == "income");
fprintf('\nIncome-based Gini in the regression sample: %d of %d\n', sum(INC), numel(INC));

% (6) latitude + income-survey dummy
[bh, se] = ols_hc1(y, [lat, INC]);
fprintf('(6) |lat| %.4f (p %.3f) | INC %.3f (p %.3f)\n', bh(2), erfc(abs(bh(2)/se(2))/sqrt(2)), ...
    bh(3), erfc(abs(bh(3)/se(3))/sqrt(2)));

% (7) latitude + income-survey dummy + LAC + SSA
[bh, se] = ols_hc1(y, [lat, INC, LAC, SSA]);
nm = {'|lat|', 'INC', 'LAC', 'SSA'};
fprintf('(7)');
for j = 2:numel(bh)
    fprintf(' %s %.3f (p %.3f) |', nm{j-1}, bh(j), erfc(abs(bh(j)/se(j))/sqrt(2)));
end
fprintf('\n');

%% Solve model

eta_out = 0.2;                                    % try 0.1-0.3
for ell = 1:500
    sol  = solve_wages(@(w) inner_solver(Z_a, abar, w, data), w_ik);
    w_ik = sol.w_ik;
    sup  = sol.Yout.Y - sol.P_ia.*abar.*data.L_i;
    if any(sup <= 0) || sol.err > 1e-6
        disp(data.country(sup <= 0)')
        warning('Stopping at outer %d: inner loop failed or subsistence infeasible.', ell); break
    end

    [Z_new, abar_new] = update_params(sol, data);

    % damped updates (in logs); abar starts at 0, so take its first value directly
    Z_a  = exp((1-eta_out)*log(Z_a) + eta_out*log(Z_new));
    if abar == 0
        abar = eta_out*abar_new;
    else
        abar = exp((1-eta_out)*log(abar) + eta_out*log(abar_new));
    end

    dZ = max(abs(log(Z_new./Z_a)));  da = abs(log(abar_new/abar));
    %fprintf('outer %3d: dZ %.2e  dabar %.2e  R %.2f  P_S/P_N %.3f\n', ell, dZ, da, ...
            %(sol.Gamma_i(1)*sol.Phi_i(1))/(sol.Gamma_i(2)*sol.Phi_i(2)), sol.P_ia(2)/sol.P_ia(1));
    fprintf('outer %3d: dZ %.2e  dabar %.2e  abar %.4g  inner iter %d  min (Y - P_a*abar*L)/Y %.3f\n', ...
             ell, dZ, da, abar, sol.iter, min(sup ./ sol.Yout.Y));
    if dZ < 1e-9 && da < 1e-9, break; end
end

%% Post-convergence: Z_n, trade costs, FI
fprintf('New');
b = data.b;  N = data.N;  K = data.K;  th = data.theta_k;
lam = data.lamda_ink_3D;  GP = sol.Gamma_i.*sol.Phi_i;

% Z_{i,n} (closed form, sector 2)
lam_iin = diag(lam(:,:,2));
Z_n = ((GP(b)./GP) .* (sol.w_ik(:,2)./sol.w_ik(b,2)) ...
    .* (lam_iin./lam_iin(b)).^(1/th(2)) ./ data.g_ik(:,2)).^th(2);
Z_n(b) = 1;
Z_ik = [Z_a, Z_n];

% trade costs: tilde-tau_{ni,k} = (w_ik/w_nk)(Z_nk/Z_ik)^(1/th)(lam_ii/lam_ni)^(1/th), then remove taxes
%   tau(n,i,k): exporter n -> importer i. A zero flow (lam = 0) gives tau = Inf.
tau = ones(N,N,K);
for k = 1:K, for n = 1:N, for i = 1:N
            if n ~= i
                tt = (sol.w_ik(i,k)/sol.w_ik(n,k)) * (Z_ik(n,k)/Z_ik(i,k))^(1/th(k)) ...
                    * (lam(i,i,k)/lam(n,i,k))^(1/th(k));
                tau(n,i,k) = tt / ((1+data.tX_ink_3D(n,i,k))*(1+data.tM_ink_3D(n,i,k)));
            end
end, end, end

% --- tau: zero flows and the tau >= 1 floor  [O2, D19] ---------------------
offd  = repmat(~eye(N), 1, 1, K);
isInf = isinf(tau) & offd;
below = tau < 1 & offd;
fprintf('\ntau = Inf (zero flows): food %d, non-food %d pairs\n', ...
        nnz(isInf(:,:,1)), nnz(isInf(:,:,2)));
fprintf('tau < 1 before the floor: food %d, non-food %d pairs\n', ...
        nnz(below(:,:,1)), nnz(below(:,:,2)));
if any(below(:))
    idx = find(below);
    [~, o] = sort(tau(idx));                       % most severe first
    idx = idx(o(1:min(10, numel(o))));
    [ex, im, kk] = ind2sub(size(tau), idx);
    disp(table(string(data.country(ex)), string(data.country(im)), kk, tau(idx), ...
         'VariableNames', {'exporter', 'importer', 'sector', 'tau'}));
end
tau_raw = tau;                                     % keep the unfloored tau (for the code check in C3)
tau(below) = 1;

cntI = squeeze(sum(below, 1));      % N x K: pairs below 1, by IMPORTER
cntE = squeeze(sum(below, 2));      % N x K: by EXPORTER
[~, oI] = sort(sum(cntI, 2), 'descend');
[~, oE] = sort(sum(cntE, 2), 'descend');
disp(table(string(data.country(oI(1:15))), cntI(oI(1:15),1), cntI(oI(1:15),2), ...
    'VariableNames', {'importer', 'below_food', 'below_nonfood'}))
disp(table(string(data.country(oE(1:10))), cntE(oE(1:10),1), cntE(oE(1:10),2), ...
    'VariableNames', {'exporter', 'below_food', 'below_nonfood'}))

fin = isfinite(tau) & offd;
for k = 1:K
    t = tau(:,:,k);  f = fin(:,:,k);
    fprintf('tau (sector %d, finite pairs): median %.2f, 10th %.2f, 90th %.2f\n', ...
            k, median(t(f)), prctile_(t(f), 0.1), prctile_(t(f), 0.9));
end

% --- food insecurity --------------------------------------------------------
FI_cal = exp(-(sol.Phi_i ./ (sol.P_ia*abar)).^data.kappa_i);

% --- summaries ---------------------------------------------------------------
fprintf('\n=== Calibration (N = %d) ===\n', N);
fprintf('abar = %.4g\n', abar);
iIND = find(strcmp(data.country, 'IND'));
fprintf('abar cost / income per worker, India: %.1f%%  (Lagakos-Waugh: 27%%)\n', ...
        100 * sol.P_ia(iIND) * abar / (sol.Yout.Y(iIND) / data.L_i(iIND)));

pi_m = sol.pi_ik(:,1);
fprintf('ag employment: model median %.3f vs data %.3f; corr %.2f\n', ...
        median(pi_m), median(data.pi_ia), corr(pi_m, data.pi_ia));
fs = sol.Yout.X_ik(:,1) ./ sol.Yout.Y;
fprintf('food expenditure share: model median %.3f (US %.4f)\n', median(fs), fs(b));
m = ~isnan(data.FI_i) & ~data.FI_floor;
fprintf('FI vs PoU (%d countries above the floor): model median %.3f vs data %.3f; corr %.2f\n', ...
        sum(m), median(FI_cal(m)), median(data.FI_i(m)), corr(FI_cal(m), data.FI_i(m)));

show = {'USA', 'CHN', 'IND', 'BRA', 'ETH', 'MWI', 'NER', 'COD'};
[~, ix] = ismember(show, data.country);
disp(table(string(show'), Z_ik(ix,1), Z_ik(ix,2), 100*pi_m(ix), 100*data.pi_ia(ix), ...
     fs(ix), FI_cal(ix), data.FI_i(ix), ...
     'VariableNames', {'ISO3','Z_a','Z_n','ag_emp_model','ag_emp_data','food_share','FI_model','PoU'}));

% [replication package] the early return that stood here was removed so validation and the save run

%% Model Validation

lam_model = @(tau_) model_shares(Z_ik, sol.w_ik, tau_, data);

% (1) round trip
Lraw = lam_model(tau_raw);   Lflr = lam_model(tau);
affected = squeeze(any(below, 1));                    % N x K: importer has a floored pair
gap_raw = abs(Lraw - data.lamda_ink_3D);
gap_flr = abs(Lflr - data.lamda_ink_3D);
clean   = repmat(reshape(~affected, 1, N, K), N, 1, 1);
fprintf('\nRound trip, unfloored tau: max gap %.1e\n', max(gap_raw, [], 'all'));
fprintf('Round trip, floored tau:   max gap %.1e (unaffected importers %.1e, affected %.3f)\n', ...
        max(gap_flr, [], 'all'), max(gap_flr(clean), [], 'all'), max(gap_flr(~clean), [], 'all'));
z = data.lamda_ink_3D == 0;
fprintf('Zero flows reproduced exactly: %d\n', all(Lflr(z) == 0));

% (2a) code check: forward solve with unfloored tau must return the calibrated wages
sol_raw = solve_wages(@(w) inner_solver_fwd(Z_ik, tau_raw, abar, w, data), sol.w_ik);
fprintf('Forward solve, unfloored tau: max |w/w_cal - 1| = %.1e\n', max(abs(sol_raw.w_ik ./ sol.w_ik - 1), [], 'all'));

% (2b) baseline: forward solve with floored tau
base = solve_wages(@(w) inner_solver_fwd(Z_ik, tau, abar, w, data), sol.w_ik);
dw  = base.w_ik ./ sol.w_ik - 1;
dh  = [diag(base.lam(:,:,1)) - diag(data.lamda_ink_3D(:,:,1)), ...
       diag(base.lam(:,:,2)) - diag(data.lamda_ink_3D(:,:,2))];
FI_base = exp(-(base.Phi_i ./ (base.P_ia*abar)).^data.kappa_i);
fprintf('Baseline (floored tau) vs calibration: max |dw| %.3f, max |d home share| food %.3f non-food %.3f, max |dFI| %.3f\n', ...
        max(abs(dw), [], 'all'), max(abs(dh(:,1))), max(abs(dh(:,2))), max(abs(FI_base - FI_cal)));

dwc = max(abs(dw), [], 2);                       % largest wage change per country
fprintf('wage change: median %.3f, 90th %.3f, countries above 10%%: %d\n', ...
    median(dwc), prctile_(dwc, 0.9), sum(dwc > 0.10));
[~, o] = sort(dwc, 'descend');
disp(table(string(data.country(o(1:10))), dwc(o(1:10)), dh(o(1:10),1), dh(o(1:10),2), ...
    sum(below(:, o(1:10), 1), 1)', sum(below(:, o(1:10), 2), 1)', ...
    'VariableNames', {'ISO3', 'max_dw', 'd_home_food', 'd_home_nonfood', 'floored_food', 'floored_nonfood'}))

% save
calib = struct('Z_ik', Z_ik, 'tau', tau, 'tau_raw', tau_raw, 'abar', abar, ...
               'kappa_i', data.kappa_i, 'D_i', data.D_i, 'w_ik', base.w_ik, ...
               'FI_cal', FI_cal, 'FI_base', FI_base, 'pia_cal', sol.pi_ik(:,1), ...
               'country', {data.country});
outdir = fullfile(ROOT, 'output');
save(fullfile(outdir, 'Main_Calib.mat'), '-struct', 'calib');
fprintf('Saved %s (w_ik = baseline wages with floored tau)\n', fullfile(outdir, 'Main_Calib.mat'));

%% Baseline for counterfactuals
base = solve_wages(@(w) inner_solver_fwd(calib.Z_ik, calib.tau, calib.abar, w, data), calib.w_ik);
a0 = calib.abar;  nu = data.nu;  p0 = base.P_ik;
FI  = @(s) exp(-(s.Phi_i ./ (s.P_ia*a0)).^data.kappa_i);
yeq = @(s) p0(:,1)*a0 + (s.Yout.Y - s.P_ia*a0) ...
    .* (p0(:,1)./s.P_ik(:,1)).^(1/(1+nu)) .* (p0(:,2)./s.P_ik(:,2)).^(nu/(1+nu));
ok  = @(s) s.err < 1e-8 && all(s.Yout.Y - s.P_ia*a0.*data.L_i > 0);

%% Counterfactual(1) Climate shock on agricultural productivity on South
%   we have abar, tau, Z
shockS = 0.8;
Z_cf = Z_ik;
Z_cf(2,1) = shockS^data.theta_k(1) * Z_cf(2,1);

cf = solve_wages(@(w) inner_solver_fwd(Z_cf, calib.tau, a0, w, data), calib.w_ik);
if ok(cf), report(sprintf('(1) South ag TFP %+d%%', round(100*(shockS-1))), base, cf, FI, yeq);
else,      warning('(1) infeasible or not converged'); end

%% Counterfactual (2): North export BAN on food to the South
% (a) continuation: raise the export tax step by step to approach the ban
w_prev = calib.w_ik;
for tX = [0.5 1 2 5 10 20 50]
    dcf = data;  dcf.tX_ink_3D(1,2,1) = tX;
    s = solve_wages(@(w) inner_solver_fwd(calib.Z_ik, calib.tau, a0, w, dcf), w_prev);
    if ~ok(s), fprintf('continuation stopped at tX = %g (infeasible or no convergence)\n', tX); break; end
    w_prev = s.w_ik;
end

% (b) the ban: close the North -> South food route (tau = Inf => lambda_NS,a = 0)
tau_ban = calib.tau;  tau_ban(1,2,1) = Inf;
ban = solve_wages(@(w) inner_solver_fwd(calib.Z_ik, tau_ban, a0, w, data), w_prev);

% report
if ~ok(ban)
    fprintf('\n=== (2) North export ban ===\nNo feasible equilibrium: average South income cannot cover the food floor.\n');
else
    report('(2) North export ban (route closed)', base, ban, FI, yeq);
    fprintf('%-26s %.1e (should be 0)\n', 'check lambda_NS,a', ban.lam(1,2,1));
end
%% Counterfactual (3): Extreme heat shock hits North
shockN = 0.8;
Z_cf3 = calib.Z_ik;
Z_cf3(1,1) = shockN^data.theta_k(1) * Z_cf3(1,1);

% (3)-1: No response
cf1 = solve_wages(@(w) inner_solver_fwd(Z_cf3, calib.tau, calib.abar, w, data), calib.w_ik);
report(sprintf('(3)-1 North ag TFP %+d%%, no response', round(100*(shockN-1))), base, cf1, FI, yeq);

% (3)-2: North imposes a 20% export tax on food to the South (pro-consumer response to own shock)
d2 = data;
d2.tX_ink_3D(1,2,1) = 0.20;                        % (exporter North, importer South, food)
cf2 = solve_wages(@(w) inner_solver_fwd(Z_cf3, calib.tau, calib.abar, w, d2), cf1.w_ik);
report('(3)-2 + North export tax 20%',     base, cf2, FI, yeq);

% (3)-3: + South 20% import tariff on North food (pro-producer response to foreign shock)
d3 = d2;
d3.tM_ink_3D(1,2,1) = 0.20;                        % same route, now also taxed by the importer
cf3 = solve_wages(@(w) inner_solver_fwd(Z_cf3, calib.tau, calib.abar, w, d3), cf2.w_ik);
if ~ok(cf3), warning('(3)-3 infeasible or not converged'); else,
report('(3)-3 + South import tariff 20%',  base, cf3, FI, yeq);
end

%% Helper functions

function sol = solve_wages(excess_fun, w_ik)
    maxiter = 1e5;  tol = 1e-10;  eta = 0.1;
    for it = 1:maxiter
        [obj, LS, w_ik, out] = excess_fun(w_ik);
        err = max(abs(obj./LS), [], 'all');
        if err < tol, break; end
        step = max(min(eta .* obj ./ LS, 0.2), -0.2);    % at most +/-20% per iteration
        w_ik = w_ik .* (1 + step);
    end
    if err >= tol, warning('solve_wages: no convergence (max|f/L| = %.2e)', err); end
    sol = out;  sol.w_ik = w_ik;  sol.L_ik = LS;  sol.iter = it;  sol.err = err;
end

function report(name, base, cf, FI, yeq)
    fprintf('\n=== %s ===\n', name);
    fprintf('%-26s %15s %15s\n', '', 'North', 'South');
    fprintf('%-26s %+14.1f%% %+14.1f%%\n', 'food price change', 100*(cf.P_ia./base.P_ia - 1));
    fprintf('%-26s %6.3f->%6.3f  %6.3f->%6.3f\n', 'food home share', ...
            [diag(base.lam(:,:,1)) diag(cf.lam(:,:,1))]');
    fprintf('%-26s %6.1f->%6.1f  %6.1f->%6.1f\n', 'ag employment (%)', ...
            100*[base.pi_ik(:,1) cf.pi_ik(:,1)]');
    fprintf('%-26s %6.3f->%6.3f  %6.3f->%6.3f\n', 'food exp. share', ...
            [base.Yout.X_ik(:,1)./base.Yout.Y  cf.Yout.X_ik(:,1)./cf.Yout.Y]');
    fprintf('%-26s %6.3f->%6.3f  %6.3f->%6.3f\n', 'FI', [FI(base) FI(cf)]');
    fprintf('%-26s %+14.1f%% %+14.1f%%\n', 'nominal income Y', 100*(cf.Yout.Y./base.Yout.Y - 1));
    fprintf('%-26s %+14.2f%% %+14.2f%%\n', 'welfare (money-metric)', 100*(yeq(cf)./yeq(base) - 1));
end

function [b, se, r2] = ols_hc1(y, X)
% OLS with a constant and HC1 (robust) standard errors; no toolbox needed.
n = numel(y);  X = [ones(n, 1), X];  k = size(X, 2);
b  = X \ y;
e  = y - X * b;
XX = inv(X' * X);
V  = XX * (X' * (e.^2 .* X)) * XX * n / (n - k);
se = sqrt(diag(V));
r2 = 1 - sum(e.^2) / sum((y - mean(y)).^2);
end

function q = prctile_(x, p)
x = sort(x(:));
q = interp1(linspace(0, 1, numel(x)), x, p);
end

function lam = model_shares(Z_ik, w_ik, tau, data)
% Model trade shares lambda(i,n,k) = Z_i (tt_in w_i)^(-theta) / sum_j (...), exporter i, importer n
N = data.N;  K = data.K;
Z3  = reshape(Z_ik, N, 1, K);   w3 = reshape(w_ik, N, 1, K);
th3 = reshape(data.theta_k, 1, 1, K);
tt  = tau .* (1 + data.tX_ink_3D) .* (1 + data.tM_ink_3D);
num = Z3 .* (tt .* w3).^(-th3);
lam = num ./ sum(num, 1);
end