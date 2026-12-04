function mesh = mesh1D_uniform(nele)
%--------------------------------------------------------------------------
% Costruzione di una mesh 1D uniforme su (0,1) con "nele" elementi P1
%--------------------------------------------------------------------------
	mesh.domain   = 'interval_uniform';
	mesh.nnode    = nele+1;
	mesh.xn       = linspace(0,1,nele+1)';          % nodi equispaziati
	mesh.nele     = nele;
	mesh.nodes_ele = [(1:nele)', (2:nele+1)'];      % connettivita' elemento -> [nodo sx, nodo dx]

	% Marcatura dei nodi di bordo (Dirichlet omogeneo in x=0 e x=1, flag = 1)
	mesh.nodemarker = zeros(mesh.nnode,1);
	mesh.nodemarker(1)   = 1;   % x = 0
	mesh.nodemarker(end) = 1;   % x = 1

	mesh.ind_nodes_D = find(mesh.nodemarker>0)';    % nodi di Dirichlet 
	mesh.ind_node    = find(mesh.nodemarker<=0);    % nodi effettivi 
end
