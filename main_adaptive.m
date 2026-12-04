%--------------------------------------------------------------------------
% Metodi Numerici per Equazioni alle Derivate Parziali - Progetto 3
% Davide Andrea Pivetti, Edoardo Venturoli

% Punti 4/5 - parte 1: algoritmo adattivo SOLVE -> ESTIMATE -> MARK -> REFINE 
% per elementi P1 e confronto con la convergenza uniforme in funzione
% dei gradi di liberta' 
%--------------------------------------------------------------------------
clear all; close all; clc;

alphas = [4/3, 10];
n_iter = 9;
n_el0  = 4;
mark_fraction = 0.25;

adaptive_results = struct();

for ia = 1:length(alphas)
    alpha = alphas(ia);
    [u_ex,du_ex,f_rhs] = exact_data(alpha);

    mesh = mesh1D_uniform(n_el0);
    dof_hist = zeros(n_iter,1);
    err_hist = zeros(n_iter,1);
    eta_hist = zeros(n_iter,1);

    for it = 1:n_iter
        % ---- SOLVE ----
        [uh,~,~,~,H1err] = solve_FEM_1D(mesh,f_rhs,du_ex);

        % ---- errore per confronto finale ----
        err_hist(it) = H1err;
        dof_hist(it) = length(mesh.ind_node);

        % ---- ESTIMATE ----
        eta_K2 = estimator_1D(mesh,uh,f_rhs);
        eta_hist(it) = sqrt(sum(eta_K2));

        if it==n_iter, break; end

        % ---- MARK & REFINE ----
        mesh = refine_mesh_1D(mesh,eta_K2,mark_fraction);
    end

    fld = sprintf('a%d', ia);
    adaptive_results.(fld).alpha = alpha;
    adaptive_results.(fld).dof = dof_hist;
    adaptive_results.(fld).err = err_hist;
    adaptive_results.(fld).eta = eta_hist;
    adaptive_results.(fld).final_mesh = mesh;
	adaptive_results.(fld).final_uh = uh;

    slope = log(err_hist(end)/err_hist(1)) / log(dof_hist(1)/dof_hist(end));
    fprintf('alpha=%.4f | pendenza (vs DoF) adattivo ~ %.3f | DoF finali = %d\n', ...
            alpha, slope, dof_hist(end));
end

%--------------------------------------------------------------------------
% Confronto con la convergenza uniforme (!servono risultati salvati!)
%--------------------------------------------------------------------------
if exist('risultati_convergenza_uniforme.mat','file')
    load('risultati_convergenza_uniforme.mat','results');
else
    error('Eseguire prima main_convergenza_uniforme.m per generare i dati uniformi.');
end

figure('Position',[100 100 1100 420]);
for ia = 1:length(alphas)
    fld = sprintf('a%d', ia);
    ru = results.(fld);
    ra = adaptive_results.(fld);
    subplot(1,2,ia);
    loglog(ru.dofP1, ru.errP1, 'o-', 'LineWidth',1.3, 'DisplayName','P1 uniforme'); hold on;
    loglog(ra.dof,   ra.err,   '^-', 'LineWidth',1.3, 'DisplayName','P1 adattivo');
    loglog(ru.dofP1, ru.errP1(1)*(ru.dofP1/ru.dofP1(1)).^(-1), 'k--', ...
           'DisplayName','pendenza -1 (ottimale)');
    xlabel('gradi di liberta'' (DoF)'); ylabel('|u-u_h|_{1,\Omega}');
    title(sprintf('\\alpha = %.3g: uniforme vs adattivo', ra.alpha));
    legend('Location','southwest'); grid on;
end
print(gcf,'fig2_uniforme_vs_adattivo_matlab.png','-dpng','-r150');

%--------------------------------------------------------------------------
% Mesh finale adattiva per alpha=4/3 e soluzione discreta
%--------------------------------------------------------------------------
dispmesh = adaptive_results.a1.final_mesh;
uh_corretto = adaptive_results.a1.final_uh;

figure('Position', [100, 100, 700, 600]);
% Soluzione discreta
subplot(2, 1, 1);
[xs, idx] = sort(dispmesh.xn);
plot(xs, uh_corretto(idx), '.-', 'LineWidth', 1.3, 'MarkerSize', 10);
xlabel('x'); 
ylabel('u_h(x)');
title(sprintf('Soluzione discreta (\\alpha = 4/3)'));
grid on;
% Rappresentazione della Mesh
subplot(2, 1, 2);
hold on;
for k = 1:length(dispmesh.xn) 
    plot([dispmesh.xn(k) dispmesh.xn(k)], [-0.3 0.3], 'Color', [0.75 0.1 0.1], 'LineWidth', 1.2);
end
plot([0 1], [0 0], 'k-', 'LineWidth', 0.5);
ylim([-1 1]);
xlim([0 1]);
set(gca, 'YTick', []); 
xlabel('x');
title(sprintf('Mesh adattiva: %d elementi', dispmesh.nele));
box on;
hold off;

print(gcf,'fig3_subplot_soluzione_mesh.png','-dpng','-r150');

save('risultati_adattivo.mat','adaptive_results');
