function tests = test_po_rcs
%TEST_PO_RCS Canonical checks for the PO solver.   Run:  results = runtests('tests')
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.root = fileparts(fileparts(mfilename('fullpath'))); addpath(fullfile(tc.TestData.root, 'src'));
end

function testPlateBroadside(tc)
f = 3e9; lam = 299792458 / f; [V, F] = canonical_mesh('plate', 1, 1);
tc.verifyEqual(po_rcs(V, F, f, 0, 90), 4 * pi / lam^2, 'RelTol', 1e-10);
end

function testPlateSincPattern(tc)
f = 3e9; lam = 299792458 / f; k = 2 * pi / lam; [V, F] = canonical_mesh('plate', 1, 1);
th = 1:0.5:60; s = po_rcs(V, F, f, zeros(size(th)), 90 - th); x = k * sind(th);
an = 4 * pi / lam^2 * (sin(x) ./ x).^2 .* cosd(th).^2; m = an > 1e-3;
tc.verifyLessThan(max(abs(10 * log10(s(m) ./ an(m)))), 0.01);
end

function testPlateBackIsDark(tc)
[V, F] = canonical_mesh('plate', 1, 1);
tc.verifyEqual(po_rcs(V, F, 3e9, 0, -90), 0);
end

function testSphereOpticalLimit(tc)
[V, F] = canonical_mesh('sphere', 1, 5);
s = po_rcs(V, F, 3e9, [0 45 120 200], [0 30 -45 70]);
tc.verifyEqual(s, pi * ones(1, 4), 'RelTol', 0.05);
end

function testCylinderBroadside(tc)
[V, F] = canonical_mesh('cylinder', 0.2, 1.5, 180); f = 6e9;
tc.verifyEqual(10 * log10(po_rcs(V, F, f, 90, 0)), 10 * log10(2 * pi * 0.2 * 1.5^2 / (299792458 / f)), 'AbsTol', 0.2);
end

function testFacetIntegralConfluent(tc)
% one triangle seen at normal incidence (all phases equal) and nearly so: no NaN, continuous
[V, F] = canonical_mesh('plate', 0.3, 0.2); f = 10e9;
s0 = po_rcs(V, F, f, 0, 90); s1 = po_rcs(V, F, f, 0, 90 - 1e-7);
tc.verifyFalse(any(isnan([s0 s1]))); tc.verifyEqual(s1, s0, 'RelTol', 1e-6);
end

function testFourthRootLaw(tc)
r = struct('Pt', 1e3, 'G', 30, 'f', 3e9, 'B', 1e6, 'NF', 3, 'L', 3, 'SNRmin', 13);
tc.verifyEqual(detection_range(16, r) / detection_range(1, r), 2, 'RelTol', 1e-12);
end
