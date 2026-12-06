function R = detection_range(sigma, radar)
%DETECTION_RANGE Free-space detection range from the radar range equation (single pulse or integrated).
%   R = detection_range(sigma, radar)    sigma in m^2 (any size), R in m
%   radar fields: Pt (W), G (dBi), f (Hz), B (Hz), NF (dB), L (dB, total losses), SNRmin (dB), Nint (pulses, coherent)
%   R = [ Pt G^2 lambda^2 sigma Nint / ((4 pi)^3 k T0 B F L SNRmin) ]^(1/4)
%   The fourth-root law is the point: 10 dB less RCS buys only a factor 0.56 in range.
lam = 299792458 / radar.f; kT0 = 1.380649e-23 * 290;
if ~isfield(radar, 'Nint'), radar.Nint = 1; end
num = radar.Pt * 10^(2 * radar.G / 10) * lam^2 * radar.Nint;
den = (4 * pi)^3 * kT0 * radar.B * 10^(radar.NF / 10) * 10^(radar.L / 10) * 10^(radar.SNRmin / 10);
R = (num .* sigma ./ den).^(1 / 4);
end
