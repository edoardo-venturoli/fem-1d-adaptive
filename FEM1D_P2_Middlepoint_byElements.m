function [uh,A,b,x,H1err] = FEM1D_P2_Middlepoint_byElements(exactu, du_ex, effe,x)
%--------------------------------------------------------------------------
% FEM P2 1D
% x è la mesh estesa con 2N+1 nodi i cui vertici si trovano nelle posizioni
% dispari mentre i punti medi nelle posizioni pari:
%  x_left = x(2s-1)  x_min = x(2s)  x_right = x(2s+1)  h(s) = x(2s+1)-x(2s-1)
%
% Per la quadratura si utilizza integral() che è una quadratura adattiva ed
% è stato verificato che riproduce correttamente la singolarità di f in x=0
% per alpha<2
%--------------------------------------------------------------------------
	format long e

	num_nodes = length(x);                  % 2N+1 nodi (P2)
	num_intervals = (num_nodes - 1)/2;      % N sottointervalli

	ind = (1 : num_intervals)';
	h = x(2*ind + 1) - x(2*ind - 1);

	A = sparse(num_nodes, num_nodes); b = zeros(num_nodes, 1);

	% Funzioni di forma quadratiche locali sull'elemento; t = x - x_left, t in [0,h] 
	%   N0(t) = (2/h^2)(t-h/2)(t-h)   [nodo sinistro,  t=0]
	%   N1(t) = (-4/h^2) t (t-h)      [nodo centrale,  t=h/2]
	%   N2(t) = (2/h^2) t (t-h/2)     [nodo destro,    t=h]

	phi = {...
		@(t,h) (2./h.^2).*(t-h/2).*(t-h), ...
		@(t,h) (-4./h.^2).*t.*(t-h), ...
		@(t,h) (2./h.^2).*t.*(t-h/2) ...
		};

	phi_der = {...
		@(t,h) (4./(h.^2).*t - 3./h), ...
		@(t,h) (-8./(h.^2).*t + 4./h), ...
		@(t,h) (4./(h.^2).*t - 1./h) ...
		};

	% Assemblaggio
	for s = 1 : num_intervals
		hs = h(s);
		x_left  = x(2*s - 1);
		x_right = x(2*s + 1);
		loc = [2*s - 1, 2*s, 2*s + 1];

		for i = 1 : 3
			for j = 1 : 3
				a_ij = @(xx) phi_der{i}(xx-x_left,hs) .* phi_der{j}(xx-x_left,hs);
				A(loc(i),loc(j)) = A(loc(i),loc(j)) + integral(a_ij,x_left,x_right);
			end
			f_i = @(xx) effe(xx) .* phi{i}(xx-x_left,hs);
			b(loc(i)) = b(loc(i)) + integral(f_i,x_left,x_right);
		end
	end

	% Condizioni al bordo di Dirichlet e sistema effettivo
	%Ae = A(2:num_nodes-1, 2:num_nodes-1);
	%be = b(2:num_nodes-1);
	
	% Costruisco struttura mesh per EffectiveSystem a partire dal vettore
	% dei nodi x
	mesh_ext.xn = x;
	mesh_ext.ind_nodes_D = [1, num_nodes];
	mesh_ext.ind_node = (2:num_nodes-1)';
	gD = @(x) 0*x;
	[Ae,be] = Effective_system_1D(A,b,mesh_ext,gD);

	ue = Ae \ be;

	uh = zeros(num_nodes,1);
	uh(2:num_nodes-1) = ue;
	uh(1) = 0; uh(num_nodes) = 0;

	% Errore in seminorma H1: |u-u_h|_{1,Omega} dove u_h' è ricostruita
	% elemento per elemento con phi_der e i valori nei nodi
	err2 = 0;
	for s = 1 : num_intervals
		hs = h(s);
		x_left  = x(2*s - 1);
		x_right = x(2*s + 1);
		loc = [2*s - 1, 2*s, 2*s + 1];
		uh_prime = @(xx) uh(loc(1))*phi_der{1}(xx-x_left,hs) ...
                    + uh(loc(2))*phi_der{2}(xx-x_left,hs) ...
                    + uh(loc(3))*phi_der{3}(xx-x_left,hs);
		diff2 = @(xx) (du_ex(xx) - uh_prime(xx)).^2;
		err2 = err2 + integral(diff2,x_left,x_right);
	end
	H1err = sqrt(err2);
end
