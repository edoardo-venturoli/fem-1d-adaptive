function [xq,wq] = gauss_quad_1D(a,b,n)
%--------------------------------------------------------------------------
% n punti e pesi di Gauss-Legendre mappati da [-1,1] a [a,b].
% Usato al posto della formula del baricentro di FEM_P1.m (esatta solo per
% f costante) in quanto f_alpha(x) non e' polinomiale.
%--------------------------------------------------------------------------
	if nargin<3, n = 2; end
	% Nodi e pesi di Gauss-Legendre su [-1,1] 
	beta = (1:n-1)./sqrt(4*(1:n-1).^2-1);
	Jn = diag(beta,1) + diag(beta,-1);
	[V,D] = eig(Jn);
	xi = diag(D);
	[xi,idx] = sort(xi);
	wi = 2*(V(1,idx).^2)';

	xq = 0.5*(b-a)*xi + 0.5*(b+a);
	wq = 0.5*(b-a)*wi;
end
