function eta_K2 = estimator_1D_P2(mesh,x_ext,uh_ext,f_rhs)
%--------------------------------------------------------------------------
% Stimatore d'errore residuo per elementi P2 
%
%   eta_K^2 = h_K^2 ||f + u_h''||_{0,K}^2
%             + (1/2) h_K [ |[[u_h']](x_{n-1})|^2 + |[[u_h']](x_n)|^2 ]
%
% "mesh"    = struct della mesh dei VERTICI (mesh1D_uniform.m / refine_mesh_1D.m)
% "x_ext"   = mesh estesa (vertici+punti medi intrecciati, build_extended_mesh_P2.m)
% "uh_ext"  = soluzione P2 sulla mesh estesa (da FEM1D_P2_Middlepoint_byElements.m)
%
% Per la quadratura viene usato Gauss a punti fissi e non integral().
% Questo perché per alpha=4/3 si ha f~x^(-2/3) \not\in L^2(0,1) e dunque
% l'integrale esatto di f^2 sull'elemento che tocca x=0 è infinito.
% integral() infatti restituisce Inf, mentre la quadratura di Gauss
% fornisce un valore finito e utilizzabile per la strategia di mark,
% valutando f solo in punti interni all'elemento.
% Aumentare il grado del polinomio non risolve questo problema strutturale 
% del dato f, quindi la regolarizzazione via Gauss resta necessaria 
% esattamente come per P1.
%--------------------------------------------------------------------------
	n_quad = 2;
	nele = mesh.nele;

	% derivate delle funzioni di forma quadratiche locali (t = x-x_left in [0,h])
	phi_der = {@(t,h) (4./h.^2.*t - 3./h), ...
           @(t,h) (-8./h.^2.*t + 4./h), ...
           @(t,h) (4./h.^2.*t - 1./h)};

	% u_h' calcolata da sinistra e da destra di ciascun elemento (per i salti),
	% e u_h'' costante sull'elemento
	uh_prime_left  = zeros(nele,1);   % u_h'(x_left)
	uh_prime_right = zeros(nele,1);   % u_h'(x_right)
	uh_second      = zeros(nele,1);   % u_h'' 

	for ie = 1:nele
		x1 = mesh.xn(mesh.nodes_ele(ie,1));
		x2 = mesh.xn(mesh.nodes_ele(ie,2));
		hK = x2-x1;
		u0 = uh_ext(2*ie-1); u1 = uh_ext(2*ie); u2 = uh_ext(2*ie+1);   % sx, medio, dx

		uh_prime_left(ie)  = u0*phi_der{1}(0,hK)  + u1*phi_der{2}(0,hK)  + u2*phi_der{3}(0,hK);
		uh_prime_right(ie) = u0*phi_der{1}(hK,hK) + u1*phi_der{2}(hK,hK) + u2*phi_der{3}(hK,hK);
		uh_second(ie)      = (4/hK^2)*(u0 - 2*u1 + u2);
	end

	% salto di u_h' nei nodi interni 
	jump_right = zeros(nele,1);
	jump_left  = zeros(nele,1);
	for ie = 1:nele-1
		j = uh_prime_left(ie+1) - uh_prime_right(ie);
		jump_right(ie)  = j;
		jump_left(ie+1) = j;
	end
	jump_left(1)    = 0;   
	jump_right(end) = 0;

	eta_K2 = zeros(nele,1);
	
	for ie = 1:nele
		x1 = mesh.xn(mesh.nodes_ele(ie,1));
		x2 = mesh.xn(mesh.nodes_ele(ie,2));
		hK = x2-x1;
		[xq,wq] = gauss_quad_1D(x1,x2,n_quad);
		residuo2 = sum(wq .* (f_rhs(xq) + uh_second(ie)).^2);   % ||f+u_h''||^2
		term_elem = hK^2 * residuo2;
		term_jump = 0.5*hK*( jump_left(ie)^2 + jump_right(ie)^2 );
		eta_K2(ie) = term_elem + term_jump;
	end
end
