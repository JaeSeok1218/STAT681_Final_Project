function [obj, LS, w_ik, out] = inner_solver_fwd(Z_ik, tau, abar, w0_ik, data)
N  = data.N;  K = data.K;
tX = data.tX_ink_3D;  tM = data.tM_ink_3D;
kappa_i = data.kappa_i(:);  rho = data.rho;  L_i = data.L_i(:);

% pre-calculation
Gamma_i = gamma((data.kappa_i-1)./data.kappa_i);

% Normalization
Phi_i = compute_Phi(w0_ik,data);
c     = sum(Gamma_i .* Phi_i .* L_i);
w_ik  = w0_ik/c;
Phi_i = compute_Phi(w_ik,data);

% Trade shares
Z3  = reshape(Z_ik, N,1,K);                           % exporter x 1 x sector
w3  = reshape(w_ik, N,1,K);                           % exporter's wage
th3 = reshape(data.theta_k, 1,1,K);
tt  = tau .* (1+tX) .* (1+tM);                        % tilde-tau incl. border taxes

num = Z3 .* (tt .* w3).^(-th3);                       % N x N x K : Z_n (tt_ni w_n)^(-theta)
Psi = sum(num, 1);                                    % 1 x N x K : importer denominators
lam = num ./ Psi;                                     % N x N x K : trade shares

P_ik = reshape(data.gamma_k, 1,1,K) .* Psi.^(-1./th3);      % 1 x N x K price indices
P_ik = reshape(P_ik, N, K);                                  % N x K
P_ia = P_ik(:,1);       

% Employment share
a     = (w_ik.^kappa_i).^(1/(1-rho));                 % N x K  (T = 1)
pi_ik = a ./ sum(a,2);                                % N x K

% Labor supply
L_ik  = Gamma_i .* pi_ik.^(1 - (1-rho)./kappa_i) .* L_i;    % N x K

% Labor income
I_i   = Gamma_i .* Phi_i .* L_i;    

Yout = Y_solver(data, I_i, P_ia, abar, lam);

% excess demand for labor
rev_ik = reshape( sum( lam ./ ((1+tX).*(1+tM)) .* reshape(Yout.X_ik,1,N,K), 2 ), N, K );  % N x K
obj_ik = (rev_ik - w_ik .* L_ik) ./ w_ik;

obj = obj_ik;
LS  = L_ik;
out = struct('Phi_i',Phi_i, 'Gamma_i',Gamma_i, 'P_ik',P_ik, 'P_ia',P_ia, ...
             'pi_ik',pi_ik, 'L_ik',L_ik, 'I_i',I_i, 'Yout',Yout, ...
             'lam',lam);

end

%% Helper
function Phi_i = compute_Phi(w_ik,data)
    a     = ((w_ik.^data.kappa_i)).^(1/(1-data.rho)); % N x K
    Phi_i = sum(a,2).^((1-data.rho)./data.kappa_i);                % N x 1
end