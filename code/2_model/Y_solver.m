function out = Y_solver(data, I_i, P_ia, abar, lam)

N = data.N;  K = data.K;  nu = data.nu;
tX = data.tX_ink_3D;  tM = data.tM_ink_3D;

% tax terms
a_ink = tX ./ ((1+tX).*(1+tM)) .* lam;  % N x N x K
b     = sum(lam .* tM ./(1+tM),1); % sum over exporters
b_ik  = reshape(b,N,K);            % N x K

% demand coefficients
s    = [1/(1+nu), nu/(1+nu)];                   % 1 x K
c_ia = nu*abar(1) .* P_ia(:) .* data.L_i(:) / (1+nu);    % N x 1
c_ik = [c_ia, -c_ia];                           % N x K

% R_in
R = sum(a_ink .* reshape(s,1,1,K),3) + diag(b_ik*s'); % N x N

% d_i
ac = reshape(sum(a_ink .* reshape(c_ik,1,N,K),2),N,K);
d  = sum(ac + b_ik .* c_ik,2);

% deficits (Dekle-Eaton-Kortum): spending = income + D_i, D_i in model units
if isfield(data, 'D_i'), D = data.D_i(:); else, D = zeros(N, 1); end

% solve
Y    = (eye(N) - R) \ (I_i(:) + R*D + d);
E    = Y + D;                                      % spending
X_ik = E .* s + c_ik;

out = struct('Y',Y,'E',E,'X_ik',X_ik,'R',R,'d',d,'D',D);

end