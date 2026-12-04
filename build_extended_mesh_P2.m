function x_ext = build_extended_mesh_P2(x_vertices)
%--------------------------------------------------------------------------
% Funzione che data una mesh con N+1 nodi e N elementi, costruisce
% l'estensione a 2N+1 nodi richiesta per FEM1D_P2_Middlepoint_byElements
% x_ext(2k-1) = x_vertices(k)                       (vertici, k=1..N+1)
% x_ext(2k)   = punto_medio(x_vertices(k),(k+1))  (k=1..N)
%--------------------------------------------------------------------------
	x_vertices = x_vertices(:);
	N = length(x_vertices) - 1;
	x_ext = zeros(2*N+1,1);
	x_ext(1:2:end) = x_vertices;
	x_ext(2:2:end) = 0.5*(x_vertices(1:end-1) + x_vertices(2:end));
end
