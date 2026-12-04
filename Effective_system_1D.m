function [Ae,be] = Effective_system_1D(A,b,mesh,gD)
%--------------------------------------------------------------------------
% La funzione è simile a quella fatta ad esercitazione solo che siamo in 1D
% e il bordo è costituito da due nodi x=0 e x=1 invece che dai lati di una
% mesh triangolare.
%--------------------------------------------------------------------------

% Enforcing Dirichlet boundary conditions
for in = mesh.ind_nodes_D
    A(in,:) = 0;
    A(in,in) = 1;
    b(in) = gD(mesh.xn(in));
end

% Eliminazione algebrica delle incognite associate ai nodi di Dirichlet
for in = mesh.ind_nodes_D
    gn = gD(mesh.xn(in));
    b = b - A(:,in)*gn;
    A(:,in) = 0;
    A(in,in) = 1;
    b(in) = gn;
end

% Estrazione del sistema effettivo (solo nodi liberi)
Ae = A(mesh.ind_node,mesh.ind_node);
be = b(mesh.ind_node);
end
