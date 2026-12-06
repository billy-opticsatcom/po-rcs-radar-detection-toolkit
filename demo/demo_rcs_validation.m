%% demo_rcs_validation.m - physical-optics RCS against canonical results, then detection range
% 1. 1 m x 1 m plate at 3 GHz: PO cut vs the closed form 4 pi A^2/lambda^2 [sinc(ka sin th)]^2 cos^2 th
% 2. 1 m sphere: PO vs the optical limit pi a^2, for mesh refinement levels
% 3. capped cylinder broadside: PO vs 2 pi a L^2 / lambda
% 4. NASA almond (public EM benchmark) azimuth cut at 9.92 GHz
% 5. what a signature means: detection range of a generic radar vs RCS (fourth-root law)
% Base MATLAB only.  Run:  cd demo; demo_rcs_validation
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'src'));
c0 = 299792458; dB = @(x) 10 * log10(x);
figure('Color', 'w', 'Position', [60 60 1280 700]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% 1. plate
f = 3e9; lam = c0 / f; k = 2 * pi / lam; [V, F] = canonical_mesh('plate', 1, 1);
th = 0:0.25:80; s = po_rcs(V, F, f, zeros(size(th)), 90 - th);
x = k * sind(th); an = 4 * pi / lam^2 * (sin(x) ./ max(x, eps)).^2 .* cosd(th).^2; an(th == 0) = 4 * pi / lam^2;
nexttile; plot(th, dB(an), 'k-', 'LineWidth', 2.4); hold on; plot(th, dB(s), '--', 'Color', [0.9 0.5 0.13], 'LineWidth', 1.6)
grid on; ylim([-20 35]); xlabel('angle from normal (deg)'); ylabel('RCS (dBsm)'); title('1 m plate, 3 GHz')
legend({'closed form', 'PO (2 triangles)'}, 'Box', 'off')
fprintf('plate: broadside %.2f dBsm (closed form %.2f); max |error| to 60 deg %.3f dB\n', dB(s(1)), dB(an(1)), ...
    max(abs(dB(s(th <= 60 & an > 1e-3)) - dB(an(th <= 60 & an > 1e-3)))));

% 2. sphere
nexttile; hold on; grid on; box on
lev = 2:5; err = zeros(size(lev)); nf = err;
for i = 1:numel(lev)
    [V, F] = canonical_mesh('sphere', 1, lev(i)); nf(i) = size(F, 1);
    ss = po_rcs(V, F, 3e9, linspace(0, 330, 12), linspace(-60, 60, 12)); err(i) = mean(ss) / pi;
end
semilogx(nf, err, 'o-', 'LineWidth', 1.6, 'MarkerFaceColor', [0.235 0.459 0.808]); yline(1, 'k--', '\pi a^2')
xlabel('facets'); ylabel('\sigma / \pi a^2 (mean of 12 looks)'); title('1 m sphere, 3 GHz: mesh convergence'); ylim([0.6 1.4])
set(gca, 'XScale', 'log')

% 3. cylinder
nexttile; [V, F] = canonical_mesh('cylinder', 0.2, 1.5, 180); fr = linspace(1e9, 12e9, 23);
sc = arrayfun(@(ff) po_rcs(V, F, ff, 90, 0), fr); ca = 2 * pi * 0.2 * 1.5^2 ./ (c0 ./ fr);
plot(fr / 1e9, dB(ca), 'k-', 'LineWidth', 2.4); hold on; plot(fr / 1e9, dB(sc), 'o', 'Color', [0.9 0.5 0.13], 'MarkerFaceColor', [0.9 0.5 0.13])
grid on; xlabel('frequency (GHz)'); ylabel('RCS (dBsm)'); title('Cylinder a 0.2 m, L 1.5 m, broadside')
legend({'2\pi a L^2/\lambda', 'PO (720 facets)'}, 'Location', 'southeast', 'Box', 'off')

% 4. almond
[V, F] = canonical_mesh('almond', 120, 96); az = 0:0.5:180;
sa = po_rcs(V, F, 9.92e9, az, zeros(size(az)));
nexttile; plot(az, dB(sa), 'LineWidth', 1.6, 'Color', [0.235 0.459 0.808]); grid on
xlabel('azimuth from the tip (deg)'); ylabel('RCS (dBsm)'); title('NASA almond, 9.92 GHz, el 0° (PO)'); xlim([0 180])

% 5. detection range
radar = struct('Pt', 50e3, 'G', 35, 'f', 3e9, 'B', 1e6, 'NF', 3, 'L', 6, 'SNRmin', 13, 'Nint', 16);   % generic S-band search radar
sig = logspace(-4, 2, 200); R = detection_range(sig, radar);
nexttile([1 2]); semilogx(sig, R / 1e3, 'LineWidth', 2, 'Color', [0.235 0.459 0.808]); grid on; hold on
lv = [10 1 0.1 0.01 0.001]; Rl = detection_range(lv, radar) / 1e3;
plot(lv, Rl, 'o', 'MarkerFaceColor', [0.9 0.5 0.13], 'Color', 'k')
text(lv * 1.25, Rl, compose('%g m^2: %.0f km', lv', Rl'), 'VerticalAlignment', 'top')
xlabel('radar cross section (m^2)'); ylabel('detection range (km)')
title('Generic S-band radar: every 10 dB of RCS reduction buys only a factor 0.56 in range')
