function [obj, LS, w_ik, out] = inner_solver(Z_a, abar, w0_ik, data)
N = data.N; K = data.K;
lam  = data.lamda_ink_3D;  tX = data.tX_ink_3D;  tM = data.tM_ink_3D;

% pre-calculation
Gamma_i = gamma((data.kappa_i-1)./data.kappa_i);

% Normalization
Phi_i = compute_Phi(w0_ik,data);
c     = sum(Gamma_i .* Phi_i .* data.L_i);
w_ik  = w0_ik/c;
Phi_i = compute_Phi(w_ik,data);

% Price of ag goods
lamda_ii_a = diag(lam(:,:,1));                   % N x 1
P_ia        = data.gamma_k(1) .* Z_a.^(-1/data.theta_k(1)) ...
             .* w_ik(:,1) .* lamda_ii_a.^(1/data.theta_k(1));  % N x 1

% Employment share
a     = ((w_ik.^(data.kappa_i)).^(1/(1-data.rho))); % N x K
pi_ik = a ./ sum(a,2);                         % N x K

% Labor supply
L_ik = Gamma_i.*(pi_ik.^(1-((1-data.rho)./data.kappa_i))) .* data.L_i; % N x K

% Labor income
I_i = Gamma_i .* Phi_i .* data.L_i;     % N x 1

Yout = Y_solver(data, I_i, P_ia, abar, lam);

% excess demand for labor
rev_ik = reshape( sum( lam ./ ((1+tX).*(1+tM)) .* reshape(Yout.X_ik,1,N,K), 2 ), N, K );  % N x K
obj_ik = (rev_ik - w_ik .* L_ik) ./ w_ik;

obj = obj_ik;
LS  = L_ik;
out = struct('Phi_i',Phi_i,'Gamma_i',Gamma_i,'P_ia',P_ia,'pi_ik',pi_ik,'I_i',I_i,'Yout',Yout);
end

%% Helper
function Phi_i = compute_Phi(w_ik,data)
    a     = ((w_ik.^data.kappa_i)).^(1/(1-data.rho)); % N x K
    Phi_i = sum(a,2).^((1-data.rho)./data.kappa_i);                % N x 1
end