function [prot, te0] = whiteMatter()
%WHITEMATTER  TEdDI protocol of Veraart et al. (NeuroImage 2018).
%
%   [prot, te0] = protocol.whiteMatter()
%
%   prot : diffusion-weighted shells, column vectors .b .Delta .delta .te
%   te0  : echo times of the 11 signals without diffusion weighting (ms)
%
%   The pulse timings are published for te = 69 and 150 ms only; for 90 and
%   120 ms they are interpolated linearly in te (an assumption).

te = [69 90 120 150];
b  = [0.5 1 2 3 4];

[B, TE] = ndgrid(b, te);
keep    = ~(B == 4 & TE == 69);                 % no b = 4 at the shortest te
prot.b  = B(keep);
prot.te = TE(keep);
prot.delta = interp1([69 150], [20 59], prot.te);
prot.Delta = interp1([69 150], [35 75], prot.te);

te0 = linspace(55, 145, 11)';
end
