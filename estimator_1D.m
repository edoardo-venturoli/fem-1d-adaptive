function eta_K2 = estimator_1D(mesh,uh,f_rhs)
%--------------------------------------------------------------------------
% Stimatore d'errore residuo (elemento per elemento)
%
%   eta_K^2 = h_K^2 ||f + u_h''||_{0,K}^2
%             + (1/2) h_K [ |[[u_h']](x_{n-1})|^2 + |[[u_h']](x_n)|^2 ]
%
% per elementi P1: in questo caso u_h'' = 0 elemento per elemento.
% Il salto della derivata e' nullo ai due estremi del dominio per def.
%
% Per la quadratura viene usato Gauss a punti fissi e non integral().
% Questo perché per alpha=4/3 si ha f~x^(-2/3) \not\in L^2(0,1) e dunque
% l'integrale esatto di f^2 sull'elemento che tocca x=0 è infinito.
% integral() infatti restituisce Inf, mentre la quadratura di Gauss
% fornisce un valore finito e utilizzabile per la strategia di mark,
% valutando f solo in punti interni all'elemento.
%--------------------------------------------------------------------------
	n_quad = 2;
	nele = mesh.nele;

	% Si assume mesh.nodes_ele ordinato da sinistra a destra, garantito da 
	% mesh1D_uniform.m e refine_mesh_1D.m
	slopes = zeros(nele,1);
	for ie = 1:nele
		ind = mesh.nodes_ele(ie,:);
		x1 = mesh.xn(ind(1)); x2 = mesh.xn(ind(2));
		slopes(ie) = (uh(ind(2))-uh(ind(1)))/(x2-x1);
	end
	
	% Calcolo i salti sui nodi
	% Il salto al nodo interno tra elemento ordinato k e k+1 e' slopes(k+1)-slopes(k)
	jump_right = zeros(nele,1);   % salto sul nodo destro 
	jump_left  = zeros(nele,1);   % salto sul nodo sinistro 
	
	for ie = 1:nele-1
		j = slopes(ie+1) - slopes(ie);
		jump_right(ie)   = j;
		jump_left(ie+1)  = j;
	end

	% ai bordi del dominio il salto e' 0 per definizione
	jump_left(1)     = 0;
	jump_right(end)  = 0;

	% Calcolo stimatore
	eta_K2 = zeros(nele,1);
	for ie = 1:nele
		ind = mesh.nodes_ele(ie,:);
		x1 = mesh.xn(ind(1)); x2 = mesh.xn(ind(2));
		hK = x2-x1;
		[xq,wq] = gauss_quad_1D(x1,x2,n_quad);
		res_norm2 = sum(wq.*f_rhs(xq).^2);        % ||f + u_h''||^2 = ||f||^2 su P1
		term_elem = hK^2 * res_norm2;
		term_jump = 0.5*hK*( jump_left(ie)^2 + jump_right(ie)^2 );
		eta_K2(ie) = term_elem + term_jump;
	end
end
