function [Z_ia, abar] = update_params(sol, data)
b = data.b;  r = data.r;  nu = data.nu;
theta_a = data.theta_k(1);
    g_ia    = data.g_ik(:,1);
    lam_iia = diag(data.lamda_ink_3D(:,:,1));
    GP      = sol.Gamma_i .* sol.Phi_i;
    w_ia    = sol.w_ik(:,1);

Z_ia    = ( (GP(b)./GP) .* (w_ia./w_ia(b)) ...
    .* (lam_iia./lam_iia(b)).^(1/theta_a) ./ g_ia ).^theta_a;
Z_ia(b) = 1;

abar = ((1+nu)*data.phi_i(r) - 1)/nu * sol.Yout.Y(r) / (sol.P_ia(r)*data.L_i(r));

end
