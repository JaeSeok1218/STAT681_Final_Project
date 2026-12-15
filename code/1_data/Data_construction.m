% DATA_CONSTRUCTION  Assemble the 2005 all-country data set for the main model,
% in the same layout as build_fake_data.m. Inputs: FoodSecurity_Data/data/clean/*.csv
clear; clc;

%% 0. Paths and year -------------------------------------------------------
here  = fileparts(mfilename('fullpath'));             % folder of this script
ROOT  = fullfile(here, '..', '..');                   % FoodSecurity_Data
CLEAN = fullfile(ROOT, 'data', 'clean');              % Build outputs (read only)
MODEL = fullfile(ROOT, 'data', 'model');              % m1 outputs
YEAR  = 2005;
rd    = @(f) readtable(fullfile(CLEAN, f), 'TextType', 'string');
rdm   = @(f) readtable(fullfile(MODEL, f), 'TextType', 'string');

%% 1. Country universe = every country in BACI 2005 -----------------------
bil = rdm('bilateral_2005.csv');                 % HS 89 excluded (m1)
iso = unique([bil.exp; bil.imp]);                % sorted ISO3 codes
n   = numel(iso);
fprintf('Countries in BACI 2005: %d\n', n);

%% 2. Load each input (2005 rows only) -------------------------------------
inc = rd('income_panel.csv');       inc = inc(inc.year == YEAR, :);
agi = rd('ag_import_panel.csv');    agi = agi(agi.year == YEAR, :);
stc = rd('structural_panel.csv');   stc = stc(stc.year == YEAR, :);
sap = rd('sa_panel.csv');                                    % one row per country
pou = rd('analysis_panel.csv');     pou = pou(pou.year == YEAR, :);

for T = {inc, agi, stc, sap, pou}                            % one row per country
    assert(numel(unique(T{1}.ISO3)) == height(T{1}), 'Duplicate ISO3 rows.');
end

emp       = attach(iso, inc, 'emp');
log_gdppw = attach(iso, inc, 'log_gdppw');
ag_import = attach(iso, agi, 'ag_import');   % usable only where absorption > 0
la        = attach(iso, stc, 'la_wdi');
ashare    = attach(iso, stc, 'ashare_wdi');
sa        = attach(iso, sap, 'sa_2005');
pou_i     = attach(iso, pou, 'pou');

%% 3. Logical coverage matrix ----------------------------------------------
names  = {'L', 'gdp', 'Y_a', 'la', 'ashare', 'sa', 'pou'};
M      = ~isnan([emp, log_gdppw, ag_import, la, ashare, sa, pou_i]);   % n x 7
req    = 1:5;                       % sa (6) and pou (7) are checks, not required  [D6]
sample = all(M(:, req), 2);

%% 4. Summaries ------------------------------------------------------------
fprintf('\n(1) Countries with every required input: %d of %d\n', sum(sample), n);
fprintf('\n(2) Missing, by input (of %d):\n', n);
for j = 1:numel(names)
    fprintf('    %-7s %4d\n', names{j}, sum(~M(:, j)));
end
fprintf('\n(3) Share of 2005 world trade kept (both partners in the sample):\n');
S    = iso(sample);
kept = ismember(bil.exp, S) & ismember(bil.imp, S);
fprintf('    ag: %.3f\n', sum(bil.ag(kept)) / sum(bil.ag));
fprintf('    mf: %.3f\n', sum(bil.mf(kept)) / sum(bil.mf));
fprintf('\nFailing countries: %d\n', sum(~sample));
for i = find(~sample)'
    fprintf('    %s  missing: %s\n', iso(i), strjoin(names(req(~M(i, req))), ', '));
end

%% =======================================================================
%  STEP 2. Trade-share matrices lamda_ink_3D(i, n, k)
%          i = exporter, n = importer, k = 1 food (a), 2 non-food (n)
%  Units: everything in THOUSAND US$ (BACI's unit)
%  ======================================================================
S = iso(sample);                 % the 151 sample countries, sorted
N = numel(S);   K = 2;

% --- 2a. Output by sector, thousand US$ ---------------------------------
gdpT = rd('gdp_usd_panel.csv');  gdpT = gdpT(gdpT.year == YEAR, :);
gdp_usd = attach(iso, gdpT, 'gdp_usd');           % US$
Y_ag    = attach(iso, agi,  'Y_ag');              % thousand US$ (FAOSTAT / WDI fallback)

Y_a = Y_ag(sample);                                    % food: gross output
% non-food GROSS output = manuf VA / 0.35 + other non-food VA / 0.59  (Tombe 2015 VA/GO ratios)
wdiT = rdm('wdi_model_2005.csv');
manf = attach(iso, wdiT, 'manf_share');
mS   = manf(sample);
fprintf('\nSample countries without a manufacturing share: %d\n', sum(isnan(mS)));
if any(isnan(mS))
    disp(S(isnan(mS))');
    mS(isnan(mS)) = median(mS, 'omitnan');            % fallback: sample median (flagged above)
end
rentT = rdm('rents_2005.csv');
rent  = attach(iso, rentT, 'rent_share');
rS    = rent(sample);
fprintf('Sample countries without rent data (set to 0): %d\n', sum(isnan(rS)));
rS(isnan(rS)) = 0;
other = 1 - ashare(sample) - mS - rS;                 % services, construction, utilities (no mining/oil)assert(all(other > 0), 'Manufacturing + agriculture exceed GDP for some country.');
Y_n = gdp_usd(sample) .* (mS / 0.35 + other / 0.59) / 1e3;   % US$ -> thousand US$
assert(all(~isnan(Y_a)) && all(~isnan(Y_n)), 'Missing output for a sample country.');
Y_ik = [Y_a, Y_n];                                     % N x K

% --- 2b. Bilateral flows among sample countries -------------------------
inS  = ismember(bil.exp, S) & ismember(bil.imp, S);
[~, ie] = ismember(bil.exp(inS), S);              % exporter index 1..N
[~, in] = ismember(bil.imp(inS), S);              % importer index 1..N
X3 = zeros(N, N, K);
X3(:, :, 1) = accumarray([ie in], bil.ag(inS), [N N]);
X3(:, :, 2) = accumarray([ie in], bil.mf(inS), [N N]);

% --- 2c. Home sales = output - exports to the WHOLE world ----------------
[tf, ie_all] = ismember(bil.exp, S);              % sample exporters, all destinations
Xw = [accumarray(ie_all(tf), bil.ag(tf), [N 1]), ...
    accumarray(ie_all(tf), bil.mf(tf), [N 1])];  % N x K, world exports
D  = Y_ik - Xw;                                    % home sales, N x K
fprintf('\nNon-positive home sales: food %d, non-food %d\n', sum(D(:,1) <= 0), sum(D(:,2) <= 0));

% --- 2d. Spending matrix and shares (rescaled over sample suppliers) ----
E = X3;
for k = 1:K
    E(:, :, k) = E(:, :, k) + diag(D(:, k));       % home sales on the diagonal
end
lamda_ink_3D = E ./ sum(E, 1);                     % each column sums to one

% --- 2e. Checks ---------------------------------------------------------
fprintf('Max |column sum - 1|: %.2e\n', max(abs(sum(lamda_ink_3D, 1) - 1), [], 'all'));
sec = {'food', 'non-food'};
offd = ~eye(N);
for k = 1:K
    h = diag(lamda_ink_3D(:, :, k));
    Lk = lamda_ink_3D(:, :, k);
    fprintf('\n%s: home share min %.3f, median %.3f, max %.3f\n', sec{k}, min(h), median(h), max(h));
    fprintf('      zero off-diagonal flows: %d of %d pairs (%.1f%%)\n', ...
        sum(Lk(offd) == 0), N*(N-1), 100*mean(Lk(offd) == 0));
end

% food home share vs the Python panel (1 - ag_import uses world imports)
h_a   = diag(lamda_ink_3D(:, :, 1));
h_ref = 1 - ag_import(sample);
fprintf('\nFood home share minus (1 - ag_import): median %.4f, max %.4f\n', ...
    median(h_a - h_ref), max(h_a - h_ref));

% a few countries to eyeball
show = ["USA", "CHN", "IND", "ETH", "DEU", "JPN"];
[~, ix] = ismember(show, S);
disp(table(show', diag(lamda_ink_3D(ix, ix, 1)), diag(lamda_ink_3D(ix, ix, 2)), ...
    'VariableNames', {'ISO3', 'home_food', 'home_nonfood'}));

bad = find(D(:,2) <= 0);
disp(table(S(bad), Y_n(bad)/1e6, Xw(bad,2)/1e6, ...
    'VariableNames', {'ISO3', 'Y_n_bn', 'exports_mf_bn'}))     % billions of US$

%% =======================================================================
%  STEP 3. Productivity gaps g_ik = (real output per worker, USA) / (same, i)
%          k = 1 agriculture (FAO, constant 2014-16 I$), 2 non-agriculture (PWT)
%  ======================================================================
fprintf('Step 3. Productivity gaps g_ik =================================');
b = find(S == "USA");   r = b;                       % baseline and reference  [O5]

% --- 3a. Real output by sector -----------------------------------------
intlT    = rdm('fao_intl_2005.csv');
Yag_intl = attach(iso, intlT, 'Y_ag_intl');          % thousand I$ (2014-16)
cgdpo    = attach(iso, inc,   'cgdpo');              % PWT real GDP, million 2021 US$ (PPP)

Yr_a = Yag_intl(sample);                             % real ag output
Yr_n = cgdpo(sample) .* (1 - ashare(sample) - rS);   % real non-ag output, excluding resource rentsfprintf('\nSample countries without FAO output at international prices: %d\n', sum(isnan(Yr_a)));
if any(isnan(Yr_a)), disp(S(isnan(Yr_a))'); end

% --- 3b. Workers by sector (emp in millions; la is a fraction) ------------
L_i  = emp(sample);
L_ik = [L_i .* la(sample), L_i .* (1 - la(sample))];

% --- 3c. Output per worker and gaps relative to the USA -----------------
y_ik = [Yr_a, Yr_n] ./ L_ik;                         % N x K (units cancel in the ratio)
g_ik = y_ik(b, :) ./ y_ik;                           % row b equals [1 1]

% --- 3d. Checks ---------------------------------------------------------
pct = @(x, q) interp1(linspace(0, 1, sum(~isnan(x))), sort(x(~isnan(x))), q);   % no toolbox needed
fprintf('\n90th/10th percentile ratio of output per worker:\n');
fprintf('    agriculture (real, FAO I$)      : %6.1f\n', pct(y_ik(:,1), 0.9) / pct(y_ik(:,1), 0.1));
fprintf('    non-agriculture (real, PWT)     : %6.1f\n', pct(y_ik(:,2), 0.9) / pct(y_ik(:,2), 0.1));
ya_nom = gdp_usd(sample) .* ashare(sample) ./ L_ik(:,1);          % ag VA per worker, market rates
fprintf('    agriculture (nominal, market US$): %6.1f   <- price effect, for comparison\n', ...
    pct(ya_nom, 0.9) / pct(ya_nom, 0.1));

fprintf('\nGap to the USA, median across countries: g_a %.1f, g_n %.1f\n', ...
    median(g_ik(:,1), 'omitnan'), median(g_ik(:,2), 'omitnan'));

show = ["USA", "CHN", "IND", "BRA", "ETH", "MWI"];
[~, ix] = ismember(show, S);
disp(table(show', g_ik(ix,1), g_ik(ix,2), g_ik(ix,1)./g_ik(ix,2), ...
    'VariableNames', {'ISO3', 'g_a', 'g_n', 'g_a_over_g_n'}));

%% =======================================================================
%  STEP 4. Workers, income dispersion (-> kappa), food share
%  ======================================================================
fprintf('Step 4. Workers, income dispersion, food share ==================');
% --- 4a. Workers ---------------------------------------------------------
% L_i was built in step 3 (PWT employment, millions).

% --- 4b. Income dispersion and kappa -------------------------------------
ginT    = rdm('gini_2005.csv');
sdlnW   = attach(iso, ginT, 'sdlnW');
sdlnW_i = sdlnW(sample);

lim = pi / sqrt(6);                                   % kappa > 1 requires sdlnW < lim

% fallback: sample median for countries with no survey in 1995-2015
miss = isnan(sdlnW_i);
kappa_imputed = miss;                 % add right after:  miss = isnan(sdlnW_i);

fprintf('Sample countries still without a Gini (1995-2015): %d\n', sum(miss));
if any(miss), disp(S(miss)'); end
sdlnW_i(miss) = median(sdlnW_i, 'omitnan');

% cap: keep kappa above 1 (finite mean income)
CAP  = 1.25;
over = find(sdlnW_i > CAP);
if ~isempty(over)
    disp(table(S(over), sdlnW_i(over), 'VariableNames', {'ISO3', 'sdlnW_before_cap'}));
end
kappa_capped  = sdlnW_i > CAP;        % add right before: sdlnW_i = min(sdlnW_i, CAP);
sdlnW_i = min(sdlnW_i, CAP);

kappa_i = pi ./ (sqrt(6) * sdlnW_i);
fprintf('kappa: min %.2f, median %.2f, max %.2f\n', min(kappa_i), median(kappa_i), max(kappa_i));

% --- 4c. Food share (all countries; only the US value pins abar) ---------
phi_i = sa(sample) * 0.15;     % farm-gate: retail food share x USDA farm share of the food dollar (~15%)
fprintf('\nUS food share (retail, ICP 2005): %.4f\n', phi_i(r));
fprintf('Sample countries without sa_2005: %d (check only)\n', sum(isnan(phi_i)));

%% =======================================================================
%  STEP 5. Untargeted moments (checks) and latitude
%  ======================================================================
fprintf('Step 5. Untargeted ==================');
% --- 5a. Agricultural employment share --------------------------------------
pi_ia = la(sample);                                   % WDI, fraction

% --- 5b. Income ratio per worker: USA / country i (PWT, real) ---------------
gdppw_i = exp(log_gdppw(sample));
incr_i  = gdppw_i(b) ./ gdppw_i;                      % row b equals 1

% --- 5c. Food insecurity: PoU as a share ------------------------------------
FI_i     = pou_i(sample) / 100;                       % WDI PoU, 3-year average 2004-06
FI_floor = FI_i <= 0.025;                             % censored: "at most 2.5%"

% --- 5d. Latitude (for the later kappa-latitude link) ------------------------
latT  = rd('latitude_panel.csv');
lat_i = attach(iso, latT, 'abslat');
lat_i = lat_i(sample);

% --- 5e. Summaries -----------------------------------------------------------
fprintf('\nAg employment share: min %.3f, median %.3f, max %.3f\n', ...
    min(pi_ia), median(pi_ia), max(pi_ia));
fprintf('Income ratio USA/i: median %.1f, max %.1f (%s)\n', ...
    median(incr_i), max(incr_i), S(incr_i == max(incr_i)));
fprintf('PoU: %d with data, %d at the 2.5%% floor, %d missing\n', ...
    sum(~isnan(FI_i)), sum(FI_floor), sum(isnan(FI_i)));
if any(isnan(FI_i)), disp(S(isnan(FI_i))'); end
fprintf('Latitude: %d missing\n', sum(isnan(lat_i)));
if any(isnan(lat_i)), disp(S(isnan(lat_i))'); end

%% =======================================================================
%  STEP 6. Fixed parameters, consistency checks, save
%          Same variable names and layout as build_fake_data.m
%  ======================================================================
fprintf('Step 6. Last Step ==================');
% --- 6a. Labels and fixed (borrowed) parameters ---------------------------
country = cellstr(S);                 % N x 1, ISO3 codes
sector  = {'a', 'n'};
theta_k = [4.06, 4.63];               % trade elasticities (Tombe)
sigma_k = [2.00, 2.00];               % within-sector CES (only enters gamma_k)
rho     = 0.24;                       % Gumbel copula correlation
nu      = 199;                        % Stone-Geary weight on non-food
assert(all(sigma_k < 1 + theta_k), 'Need sigma_k < 1 + theta_k.');

theta_k_3D = repmat(reshape(theta_k, 1, 1, K), N, N, 1);
sigma_k_3D = repmat(reshape(sigma_k, 1, 1, K), N, N, 1);
gamma_k    = gamma(1 - (sigma_k - 1) ./ theta_k) .^ (1 ./ (1 - sigma_k));

tX_ink_3D = zeros(N, N, K);           % border taxes: zero in the first pass  [O6]
tM_ink_3D = zeros(N, N, K);

% --- 6b. Hard checks: stop if any of these fail ---------------------------
tol = 1e-12;
assert(all(abs(sum(lamda_ink_3D, 1) - 1) < tol, 'all'), 'Shares must sum to one over exporters.');
assert(all(lamda_ink_3D >= 0, 'all'), 'Negative trade share.');
assert(all(g_ik(b, :) == 1), 'Gaps of the baseline country must equal 1.');
assert(phi_i(r) > 1/(1+nu), 'Food share of r must exceed 1/(1+nu).');
assert(all(sdlnW_i < pi/sqrt(6)), 'sd(ln W) too large: kappa <= 1.');
assert(~any(isnan([L_i; g_ik(:); sdlnW_i; kappa_i])), 'Missing value in a calibration input.');

% --- 6c. Zero flows: reported, not fixed (decision O2) ----------------------
for k = 1:K
    Lk = lamda_ink_3D(:, :, k);
    fprintf('\n%s: zero off-diagonal shares %d of %d (%.1f%%)', ...
        sector{k}, sum(Lk(offd) == 0), N*(N-1), 100*mean(Lk(offd) == 0));
end
fprintf('\n');

% --- 6d. Feasibility of the gap ratio against the USA (as in the fake data) --
%   omega_bi (lam_bi/lam_bb)^(1/theta) <= P_ik/P_bk <= (lam_ii/lam_ib)^(1/theta)/omega_ib
%   => g_ia/g_in must lie in [lo_a/up_n, up_a/lo_n]
feasible = true;
Pbnd_ik  = nan(N, K, 2);              % (:,:,1) lower, (:,:,2) upper bound on P_ik/P_bk
ok_i     = true(N, 1);
for i = setdiff(1:N, b)
    lo = zeros(1, K);  up = zeros(1, K);
    for k = 1:K
        om_bi = (1 + tX_ink_3D(b,i,k)) * (1 + tM_ink_3D(b,i,k));
        om_ib = (1 + tX_ink_3D(i,b,k)) * (1 + tM_ink_3D(i,b,k));
        lo(k) = om_bi * (lamda_ink_3D(b,i,k) / lamda_ink_3D(b,b,k))^(1/theta_k(k));
        up(k) = (lamda_ink_3D(i,i,k) / lamda_ink_3D(i,b,k))^(1/theta_k(k)) / om_ib;
    end
    Pbnd_ik(i, :, 1) = lo;  Pbnd_ik(i, :, 2) = up;
    ratio = g_ik(i,1) / g_ik(i,2);
    ok_i(i) = ratio >= lo(1)/up(2) && ratio <= up(1)/lo(2);  % a zero US flow gives Inf/0: never binds
end
feasible = all(ok_i);
fprintf('\nGap-ratio feasibility vs USA: %d of %d countries outside the bound\n', sum(~ok_i), N-1);
if any(~ok_i)
    bad = find(~ok_i);
    disp(table(S(bad), g_ik(bad,1)./g_ik(bad,2), ...
        'VariableNames', {'ISO3', 'g_a_over_g_n'}));
end

for i = find(~ok_i)'
    lo = Pbnd_ik(i,:,1);  up = Pbnd_ik(i,:,2);
    fprintf('%s: g_a/g_n %6.2f   bound [%6.2f, %6.2f]\n', S(i), g_ik(i,1)/g_ik(i,2), lo(1)/up(2), up(1)/lo(2));
end

% --- 6e. Data trade balance (the model's trade is balanced) ----------------
Ex = reshape(sum(X3, 2), N, K);       % N x K: exports to sample partners (sum over importers)
Im = reshape(sum(X3, 1), N, K);       % N x K: imports from sample partners (sum over exporters)
NX = sum(Ex - Im, 2) ./ (gdp_usd(sample) / 1e3);             % net exports / GDP
fprintf('Net exports / GDP (sample flows): median %.3f, 10th %.3f, 90th %.3f\n', ...
    median(NX), pct(NX, 0.1), pct(NX, 0.9));

% --- 6e'. Trade deficits for the model (Dekle-Eaton-Kortum) ---------------
%   Data income  = home sales + exports to sample partners (what the model calls Y_i)
%   Data spending = home sales + imports from sample partners
%   D_i = spending - income = imports - exports (sample flows, both sectors)
Hs    = [diag(E(:,:,1)), diag(E(:,:,2))];             % N x K home sales (E from step 2d)
Inc_i = sum(Hs + Ex, 2);                              % N x 1 data income
Spd_i = sum(Hs + Im, 2);                              % N x 1 data spending
D_lvl = Spd_i - Inc_i;                                % thousand US$; sums to 0 over the sample
assert(abs(sum(D_lvl)) < 1e-6 * sum(Inc_i), 'Deficits must sum to zero over the sample.');

D_i = D_lvl / sum(Inc_i);                             % model units: share of world income
fprintf('\nDeficit / own income: median %.3f, 10th %.3f, 90th %.3f\n', ...
    median(D_lvl./Inc_i), pct(D_lvl./Inc_i, 0.1), pct(D_lvl./Inc_i, 0.9));
[~, od] = sort(D_lvl ./ Inc_i, 'descend');
disp(table(S(od(1:10)), D_lvl(od(1:10)) ./ Inc_i(od(1:10)), ...
    'VariableNames', {'ISO3', 'deficit_over_income'}))

% --- 6f. Save ---------------------------------------------------------------
OUT = fullfile(MODEL, 'Main_Data_2005.mat');
save(OUT, ...
    'N', 'K', 'b', 'r', 'country', 'sector', ...
    'theta_k', 'sigma_k', 'gamma_k', 'rho', 'nu', 'lat_i', ...
    'theta_k_3D', 'sigma_k_3D', ...
    'L_i', 'sdlnW_i', 'g_ik', 'phi_i', ...
    'lamda_ink_3D', 'tX_ink_3D', 'tM_ink_3D', ...
    'pi_ia', 'incr_i', 'FI_i', 'kappa_i', 'feasible', 'Pbnd_ik', ...
        'FI_floor', 'L_ik', 'Y_ik', 'kappa_imputed', 'kappa_capped', 'D_i');
fprintf('\nSaved %s  (N = %d, feasible = %d)\n', OUT, N, feasible);

%% Local function ----------------------------------------------------------
function x = attach(iso, T, var)
% Look up T.(var) for each code in iso; NaN where the code is not in T.
    x = NaN(numel(iso), 1);
    [tf, loc] = ismember(iso, T.ISO3);
    x(tf) = T.(var)(loc(tf));
end