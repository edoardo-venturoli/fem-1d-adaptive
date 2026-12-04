%--------------------------------------------------------------------------
% Metodi Numerici per Equazioni alle Derivate Parziali - Progetto 3
% Davide Andrea Pivetti, Edoardo Venturoli

% Punti 4/5 - parte 2: algoritmo adattivo SOLVE -> ESTIMATE -> MARK -> REFINE 
% per elementi P2 e confronto globale con la convergenza uniforme in funzione
% dei gradi di liberta' 
%
% Mark & refine lavorano sulla mesh dei vertici (refine_mesh_1D.m), da cui si
% ricostruisce la mesh estesa a ogni iterazione con build_extended_mesh_P2.m.
%--------------------------------------------------------------------------
clear all; close all; clc;

alphas = [4/3, 10];
n_iter = 9;
n_el0  = 4;
mark_fraction = 0.25;

adaptive_results_P2 = struct();

for ia = 1:length(alphas)
    alpha = alphas(ia);
    [u_ex,du_ex,f_rhs] = exact_data(alpha);

    mesh = mesh1D_uniform(n_el0);
    dof_hist = zeros(n_iter,1);
    err_hist = zeros(n_iter,1);

    for it = 1:n_iter
        % ---- SOLVE ----
        x_ext = build_extended_mesh_P2(mesh.xn);
        [uh_ext,~,~,~,H1err] = FEM1D_P2_Middlepoint_byElements(u_ex, du_ex, f_rhs, x_ext);

        err_hist(it) = H1err;
        dof_hist(it) = length(x_ext) - 2;   % tutti i DoFP2 interni (vertici+medi)

        if it==n_iter, break; end

        % ---- ESTIMATE ----
        eta_K2 = estimator_1D_P2(mesh,x_ext,uh_ext,f_rhs);

        % ---- MARK + REFINE ----
        mesh = refine_mesh_1D(mesh,eta_K2,mark_fraction);
    end

    fld = sprintf('a%d', ia);
    adaptive_results_P2.(fld).alpha = alpha;
    adaptive_results_P2.(fld).dof = dof_hist;
    adaptive_results_P2.(fld).err = err_hist;
    adaptive_results_P2.(fld).final_mesh = mesh;

    slope = log(err_hist(end)/err_hist(1)) / log(dof_hist(1)/dof_hist(end));
    fprintf('alpha=%.4f | P2 adattivo: pendenza (vs DoF) ~ %.3f | DoF finali = %d\n', ...
            alpha, slope, dof_hist(end));
end

%--------------------------------------------------------------------------
% Confronto: P1 uniforme, P2 uniforme, P1 adattivo, P2 adattivo
%--------------------------------------------------------------------------
if exist('risultati_convergenza_uniforme.mat','file')
    load('risultati_convergenza_uniforme.mat','results');
else
    error('Eseguire prima main_convergenza_uniforme.m');
end
if exist('risultati_adattivo.mat','file')
    load('risultati_adattivo.mat','adaptive_results');
else
    error('Eseguire prima main_adaptive.m');
end

figure('Position',[100 100 1100 420]);
for ia = 1:length(alphas)
    fld = sprintf('a%d', ia);
    ru  = results.(fld);
    ra1 = adaptive_results.(fld);
    ra2 = adaptive_results_P2.(fld);
    subplot(1,2,ia);
    loglog(ru.dofP1, ru.errP1, 'o-',  'LineWidth',1.2, 'DisplayName','P1 uniforme'); hold on;
    loglog(ru.dofP2, ru.errP2, 's-',  'LineWidth',1.2, 'DisplayName','P2 uniforme');
    loglog(ra1.dof,  ra1.err,  '^-',  'LineWidth',1.2, 'DisplayName','P1 adattivo');
    loglog(ra2.dof,  ra2.err,  'd-',  'LineWidth',1.2, 'DisplayName','P2 adattivo');
    xlabel('gradi di liberta'' (DoF)'); ylabel('|u-u_h|_{1,\Omega}');
    title(sprintf('\\alpha = %.3g: confronto completo', ru.alpha));
    legend('Location','southwest'); grid on;
end
print(gcf,'fig4_confronto_completo_P1_P2.png','-dpng','-r150');

save('risultati_adattivo_P2.mat','adaptive_results_P2');
