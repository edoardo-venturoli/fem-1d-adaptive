function mesh_new = refine_mesh_1D(mesh,eta_K2,mark_fraction)
%--------------------------------------------------------------------------
% Funzione per marcatura e raffinamento.
% - MARK: marca la frazione "mark_fraction" (25%) di elementi con lo
%       stimatore eta_K piu' grande 
% - REFINE: aggiunge un nodo al punto medio di ogni elemento marcato e
%         ricostruisce la mesh 
%--------------------------------------------------------------------------
	if nargin<3, mark_fraction = 0.25; end
	nele = mesh.nele;

	n_mark = max(1, ceil(mark_fraction*nele));
	[~,idx_sorted] = sort(eta_K2,'descend');
	marked = false(nele,1);
	marked(idx_sorted(1:n_mark)) = true;

	new_x = mesh.xn(1);   % parto dal primo nodo 
	for ie = 1:nele
		x1 = mesh.xn(mesh.nodes_ele(ie,1));
		x2 = mesh.xn(mesh.nodes_ele(ie,2));
		if marked(ie)
			new_x(end+1,1) = 0.5*(x1+x2);   % nodo aggiunto a meta' elemento
		end
		new_x(end+1,1) = x2;                 
	end
	new_x = unique(new_x);   % ordino e rimuovo eventuali duplicati

	nele_new = length(new_x)-1;
	mesh_new.domain = mesh.domain;
	mesh_new.nnode  = nele_new+1;
	mesh_new.xn     = new_x;
	mesh_new.nele   = nele_new;
	mesh_new.nodes_ele = [(1:nele_new)', (2:nele_new+1)'];

	mesh_new.nodemarker = zeros(mesh_new.nnode,1);
	mesh_new.nodemarker(1)   = 1;
	mesh_new.nodemarker(end) = 1;
	mesh_new.ind_nodes_D = find(mesh_new.nodemarker>0)';
	mesh_new.ind_node    = find(mesh_new.nodemarker<=0);
end
