function [V, F] = canonical_mesh(kind, varargin)
%CANONICAL_MESH Closed, outward-oriented triangle meshes of canonical RCS targets.
%   [V, F] = canonical_mesh('plate', a, b)            a-by-b plate in the x-y plane, normal +z (2 triangles, open)
%   [V, F] = canonical_mesh('sphere', r, level)       icosphere, 20*4^level faces
%   [V, F] = canonical_mesh('cylinder', r, L, nphi)   capped circular cylinder, axis along x
%   [V, F] = canonical_mesh('almond', nx, nphi)       NASA almond benchmark (length 9.936 in = 0.2524 m), tip at +x
%   [V, F] = canonical_mesh('wedge', L, b, h)         faceted double wedge (diamond planform), nose at +x
switch lower(kind)
    case 'plate'
        a = varargin{1}; b = varargin{2};
        V = [-a/2 -b/2 0; a/2 -b/2 0; a/2 b/2 0; -a/2 b/2 0]; F = [1 2 3; 1 3 4];
    case 'sphere'
        r = varargin{1}; lev = varargin{2}; t = (1 + sqrt(5)) / 2;
        V = [-1 t 0; 1 t 0; -1 -t 0; 1 -t 0; 0 -1 t; 0 1 t; 0 -1 -t; 0 1 -t; t 0 -1; t 0 1; -t 0 -1; -t 0 1];
        F = [1 12 6; 1 6 2; 1 2 8; 1 8 11; 1 11 12; 2 6 10; 6 12 5; 12 11 3; 11 8 7; 8 2 9;
             4 10 5; 4 5 3; 4 3 7; 4 7 9; 4 9 10; 5 10 6; 3 5 12; 7 3 11; 9 7 8; 10 9 2];
        V = V ./ vecnorm(V, 2, 2);
        for l = 1:lev
            E = sort([F(:, [1 2]); F(:, [2 3]); F(:, [3 1])], 2); [E, ~, ie] = unique(E, 'rows');
            Vm = (V(E(:, 1), :) + V(E(:, 2), :)) / 2; Vm = Vm ./ vecnorm(Vm, 2, 2);
            m = size(F, 1); ie = reshape(ie, m, 3) + size(V, 1); V = [V; Vm]; %#ok<AGROW>
            F = [F(:, 1) ie(:, 1) ie(:, 3); F(:, 2) ie(:, 2) ie(:, 1); F(:, 3) ie(:, 3) ie(:, 2); ie];
        end
        V = r * V;
    case 'cylinder'
        r = varargin{1}; L = varargin{2}; np = varargin{3}; p = (0:np - 1)' / np * 2 * pi;
        ring = [r * cos(p), r * sin(p)];
        V = [[-L/2 * ones(np, 1), ring]; [L/2 * ones(np, 1), ring]; -L/2 0 0; L/2 0 0];
        i = (1:np)'; j = mod(i, np) + 1;
        F = [i j j + np; i j + np i + np; (2*np + 1) * ones(np, 1) j i; (2*np + 2) * ones(np, 1) i + np j + np];
    case 'almond'
        nx = varargin{1}; np = varargin{2}; d = 0.2524;                  % 9.936 in
        t = linspace(-0.416667, 0.583333, nx)'; t = t(2:end - 1);
        ry = zeros(size(t)); rz = ry;
        m = t < 0; s = sqrt(max(1 - (t(m) / 0.416667).^2, 0)); ry(m) = 0.193333 * d * s; rz(m) = 0.064444 * d * s;
        s = sqrt(max(1 - (t(~m) / 2.08335).^2, 0)) - 0.96; ry(~m) = 4.83345 * d * s; rz(~m) = 1.61115 * d * s;
        p = (0:np - 1) / np * 2 * pi; x = t * d;
        X = repmat(x, 1, np); Y = ry * cos(p); Z = rz * sin(p);
        V = [X(:), Y(:), Z(:); -0.416667 * d 0 0; 0.583333 * d 0 0]; n1 = numel(t);
        id = @(i, j) (j - 1) * n1 + i; F = zeros(0, 3);
        for j = 1:np
            jn = mod(j, np) + 1;
            for i = 1:n1 - 1
                F = [F; id(i, j) id(i + 1, j) id(i + 1, jn); id(i, j) id(i + 1, jn) id(i, jn)]; %#ok<AGROW>
            end
            F = [F; size(V, 1) - 1, id(1, j), id(1, jn); size(V, 1), id(n1, jn), id(n1, j)]; %#ok<AGROW>
        end
    case 'wedge'
        L = varargin{1}; b = varargin{2}; h = varargin{3};
        V = [L/2 0 0; 0 b/2 0; -L/2 0 0; 0 -b/2 0; 0 0 h/2; 0 0 -h/2];
        F = [1 2 5; 2 3 5; 3 4 5; 4 1 5; 2 1 6; 3 2 6; 4 3 6; 1 4 6];
    otherwise
        error('canonical_mesh: unknown kind %s', kind)
end
if ~strcmpi(kind, 'plate')                                           % make normals point outward
    c = mean(V, 1); nA = cross(V(F(:, 2), :) - V(F(:, 1), :), V(F(:, 3), :) - V(F(:, 1), :), 2);
    flip = sum(nA .* ((V(F(:, 1), :) + V(F(:, 2), :) + V(F(:, 3), :)) / 3 - c), 2) < 0;
    F(flip, :) = F(flip, [1 3 2]);
end
end
