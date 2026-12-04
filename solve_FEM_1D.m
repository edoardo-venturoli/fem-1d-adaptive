function [uh,A,b,mesh,H1err] = solve_FEM_1D(mesh,f_rhs, du_ex)
%--------------------------------------------------------------------------
% Pipeline vista a esercitazione: FEM_P1_1D -> Effective_system_1D
% -> backslash -> ricostruzione soluzione su tutti i nodi.
% gD = 0 (Dirichlet omogeneo su x=0 e x=1)
%--------------------------------------------------------------------------

%--------------------------------------------------------------------------
% Stessa logica di assemblaggio elemento-per-elemento vista a esercitazione
% (FEM_P1.m), con quadratura adattiva integral()
%--------------------------------------------------------------------------
	A = sparse(mesh.nnode,mesh.nnode); 
	b = zeros(mesh.nnode,1);
	h_ele = zeros(mesh.nele,1);

	for ie = 1:mesh.nele
		ind = mesh.nodes_ele(ie,:);         
		x1 = mesh.xn(ind(1));  x2 = mesh.xn(ind(2));
		h  = x2 - x1;
	    h_ele(ie) = h;
	
		% Matrice di rigidezza locale 
		AEdiff = (1/h) * [ 1 -1; -1  1 ];
    
		% Vettore dei termini noti locale con quadratura adattiva
		phi0 = @(xx) (x2 - xx) / h;   % funzione di forma nodo sx
		phi1 = @(xx) (xx - x1) / h;   % funzione di forma nodo dx
		bE = [ integral(@(xx) f_rhs(xx).*phi0(xx), x1, x2) ; ...
           integral(@(xx) f_rhs(xx).*phi1(xx), x1, x2) ];
    
		A(ind,ind) = A(ind,ind) + AEdiff;
		b(ind)     = b(ind)     + bE;
	end

%--------------------------------------------------------------------------
% Risoluzione del sistema
%--------------------------------------------------------------------------
	gD = @(x) 0*x;
	[Ae,be] = Effective_system_1D(A,b,mesh,gD);
	ue = Ae\be;

	uh = zeros(mesh.nnode,1);
	uh(mesh.ind_node)    = ue;
	uh(mesh.ind_nodes_D) = gD(mesh.xn(mesh.ind_nodes_D));

%--------------------------------------------------------------------------
% Calcolo dell'errore in norma H1
% |u - u_h|_{1,Omega} = ( sum_K int_K (u'(x) - u_h'(x))^2 dx )^(1/2)
% Quadratura adattiva con integral()
%--------------------------------------------------------------------------
	err = 0;
	for ie = 1:mesh.nele
		ind = mesh.nodes_ele(ie,:);
		x1 = mesh.xn(ind(1));  x2 = mesh.xn(ind(2));
		h  = x2-x1;

		uh_prime = (uh(ind(2)) - uh(ind(1)))/h;   % costante sull'elemento
		diff2 = @(xx) (du_ex(xx) - uh_prime).^2;

		err = err + integral(diff2,x1,x2);
	end
	H1err = sqrt(err);
end
