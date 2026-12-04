function [u_ex, du_ex, f_rhs] = exact_data(alpha)
%--------------------------------------------------------------------------
% Soluzione esatta e sue derivate:  
%	u_alpha(x)   = x^alpha (1-x) = x^a - x^(a+1)
%   u_alpha'(x)  = a x^(a-1) - (a+1) x^a
%   u_alpha''(x) = a(a-1) x^(a-2) - a(a+1) x^(a-1)
%   f(x)         = -u''(x) = a(a+1) x^(a-1) - a(a-1) x^(a-2)
% Le funzioni vengono valutate solo nei punti di quadratura interni agli
% elementi (x>0), quindi il comportamento singolare in x=0 (per a<2) non
% causa mai una divisione per 0 o un NaN.
%--------------------------------------------------------------------------
	a = alpha;
	u_ex  = @(x) x.^a .* (1-x);
	du_ex = @(x) a.*x.^(a-1).*(1-x) - x.^a;
	f_rhs = @(x) a*(a+1).*x.^(a-1) - a*(a-1).*x.^(a-2);
end
