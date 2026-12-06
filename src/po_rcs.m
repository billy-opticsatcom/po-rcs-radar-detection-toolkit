function [sigma, contrib] = po_rcs(V, F, f, az, el, gamma)
%PO_RCS Monostatic physical-optics RCS of a closed, outward-oriented triangle mesh (PEC or coated facets).
%   sigma = po_rcs(V, F, f, az, el)            V: N-by-3 vertices (m), F: M-by-3 faces, f: frequency (Hz)
%   sigma = po_rcs(V, F, f, az, el, gamma)     gamma: scalar or M-by-1 facet reflection coefficient (default 1)
%   [sigma, contrib] = po_rcs(...)             contrib: M-by-K complex facet contributions (for hot-spot plots)
%
%   az, el (deg) give the direction FROM the target TO the radar: u = [cos(el)cos(az), cos(el)sin(az), sin(el)].
%   They may be vectors of equal length (one look per element). Returns sigma in m^2.
%
%   Method: sigma = 4*pi/lambda^2 * | sum_lit gamma_f (n_f . u) I_f |^2,  I_f = integral over facet f of
%   exp(j 2k u . r) dA, evaluated EXACTLY for each triangle (Gordon-type closed form written as a divided
%   difference, with stable limits when the phase is equal at two or three vertices). Facets are lit when
%   n . u > 0 (back-face test; no self-shadowing, so use it for convex or mildly concave bodies).
%   No edge diffraction, creeping waves, cavities or multiple bounces: PO is a high-frequency, specular model.
if nargin < 6 || isempty(gamma), gamma = 1; end
az = az(:)'; el = el(:)'; K = numel(az); lam = 299792458 / f; k = 2 * pi / lam;
P1 = V(F(:, 1), :); P2 = V(F(:, 2), :); P3 = V(F(:, 3), :);
nA = 0.5 * cross(P2 - P1, P3 - P1, 2); A = vecnorm(nA, 2, 2); n = nA ./ max(A, eps);
U = [cosd(el) .* cosd(az); cosd(el) .* sind(az); sind(el)];          % 3-by-K
cosi = n * U;                                                        % M-by-K
w = 2 * k * U;
a1 = P1 * w; a2 = P2 * w; a3 = P3 * w;
I = -2 * A .* dd2(a1, a2, a3);                                       % exact facet integrals, M-by-K
contrib = (gamma(:) .* (cosi > 0) .* cosi) .* I;
sigma = 4 * pi / lam^2 * abs(sum(contrib, 1)).^2;
end

function d = dd2(x, y, z)
% second divided difference of g(t) = exp(j t) at (x, y, z), elementwise and stable
s = sort(cat(3, x, y, z), 3); x = s(:, :, 1); y = s(:, :, 2); z = s(:, :, 3);
spread = z - x; d = -exp(1j * (x + y + z) / 3) / 2;                  % confluent limit g''/2
big = spread > 1e-4;
d(big) = (dd1(y(big), z(big)) - dd1(x(big), y(big))) ./ spread(big);
end

function d = dd1(x, y)
% first divided difference (exp(j y) - exp(j x)) / (y - x), stable as y -> x
h = y - x; d = 1j * exp(1j * x) .* ones(size(h)); m = abs(h) > 1e-6;
d(m) = exp(1j * x(m)) .* (exp(1j * h(m)) - 1) ./ h(m);
d(~m) = exp(1j * x(~m)) .* (1j - h(~m) / 2);
end
