%--------------------------------------------------------------------------
% Metodi Numerici per Equazioni alle Derivate Parziali - Progetto 3
% Davide Andrea Pivetti, Edoardo Venturoli
%
% Punti 2/3: convergenza FEM P1 e P2 su 9 mesh uniformi
% (a partire da 4 elementi, raddoppiando), per alpha = 4/3 e alpha = 10.
%--------------------------------------------------------------------------
clear all; close all; clc;

alphas   = [4/3, 10];
n_levels = 9;
n_el0    = 4;

results = struct();

for ia = 1:length(alphas)
    alpha = alphas(ia);
    [u_ex,du_ex,f_rhs] = exact_data(alpha);

    hs   = zeros(n_levels,1);
    dofP1 = zeros(n_levels,1); dofP2 = zeros(n_levels,1);
    errP1 = zeros(n_levels,1); errP2 = zeros(n_levels,1);

    for lev = 1:n_levels
        n_el = n_el0*2^(lev-1);
        meshP1 = mesh1D_uniform(n_el);
        hs(lev) = 1/n_el;
		% P1
        [uhP1,~,~,~,H1err_P1]= solve_FEM_1D(meshP1,f_rhs,du_ex);
        errP1(lev) = H1err_P1;
        dofP1(lev) = length(meshP1.ind_node);
		% P2
        x_ext = build_extended_mesh_P2(meshP1.xn);
        [~,~,~,~,H1err_P2] = FEM1D_P2_Middlepoint_byElements(u_ex, du_ex, f_rhs, x_ext);
        errP2(lev) = H1err_P2;
        dofP2(lev) = n_el - 1 + n_el;   % vertici interni + punti medi
    end

    fld = sprintf('a%d', ia);
    results.(fld).alpha = alpha;
    results.(fld).hs = hs; results.(fld).dofP1 = dofP1; results.(fld).dofP2 = dofP2;
    results.(fld).errP1 = errP1; results.(fld).errP2 = errP2;

    slopeP1 = log(errP1(end)/errP1(1)) / log(hs(end)/hs(1));
    slopeP2 = log(errP2(end)/errP2(1)) / log(hs(end)/hs(1));
    fprintf('alpha=%.4f | pendenza P1 ~ %.3f | pendenza P2 ~ %.3f\n', alpha, slopeP1, slopeP2);
end

%--------------------------------------------------------------------------
% Grafico: errore vs h in scala log-log, P1 e P2, per ciascun alpha
%--------------------------------------------------------------------------
figure('Position',[100 100 1100 420]);
for ia = 1:length(alphas)
    fld = sprintf('a%d', ia);
    r = results.(fld);
    subplot(1,2,ia);
    loglog(r.hs, r.errP1, 'o-', 'LineWidth',1.3, 'DisplayName','P1 (uniforme)'); hold on;
    loglog(r.hs, r.errP2, 's-', 'LineWidth',1.3, 'DisplayName','P2 (uniforme)');
    loglog(r.hs, r.errP1(1)*(r.hs/r.hs(1)).^1, 'k--', 'DisplayName','pendenza 1');
    loglog(r.hs, r.errP2(1)*(r.hs/r.hs(1)).^2, 'k:',  'DisplayName','pendenza 2');
    xlabel('h'); ylabel('|u-u_h|_{1,\Omega}');
    title(sprintf('\\alpha = %.3g: convergenza uniforme', r.alpha));
    legend('Location','southeast'); grid on;
end
print(gcf,'fig1_convergenza_uniforme_matlab.png','-dpng','-r150');

save('risultati_convergenza_uniforme.mat','results');
