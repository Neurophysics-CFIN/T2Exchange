%% Experiment 3: three compartments, direction dependence
% Tests whether ONE effective transition rate matrix predicts the apparent
% exchange rate for every gradient direction.
%
% Output: figs/fig3_three_pool.pdf (fig:three)

clear

%% Parameters
f  = ones(3,1)/3;
G  = 1./[40; 80; 120];                       % relaxation rates (1/ms)
te = 100;
r  = (5/3)*1e-3;                             % every off-diagonal rate, giving R_KM = 5 /s
R  = r*(ones(3) - 3*eye(3));                 % columns sum to zero

% Diffusivities along a gradient at angle theta (degrees)
Dtheta = @(th) [1.6*cosd(th)^2 + 0.4*sind(th)^2
                0.4*cosd(th)^2 + 1.6*sind(th)^2
                0.6];

%% Apparent mean exchange rate versus gradient angle
% (1) Effective fractions and rates: the same (p, Rh) for all angles
[p, Rh] = km.effective(R, f, G, te);

% (2) Matrix c*R*exp(te*Gamma) with T2-weighted fractions (Jensen 2026). The
%     constant c is fixed at theta = 0; Jensen recalibrates it for each direction
ftilde  = f.*exp(-te*G);   ftilde = ftilde/sum(ftilde);
Rjensen = R*diag(exp(te*G));
cScale  = km.meanRate(Rh, p, Dtheta(0)) / km.meanRate(Rjensen, ftilde, Dtheta(0));

theta = 0:0.5:90;
rateEff    = arrayfun(@(th) km.meanRate(Rh, p, Dtheta(th)), theta);
rateJensen = arrayfun(@(th) cScale*km.meanRate(Rjensen, ftilde, Dtheta(th)), theta);

% (3) Exact: initial slope of the kurtosis of the exact signal
thetaExact = 0:10:90;
rateExact  = arrayfun(@(th) km.initialRate(R, f, G, Dtheta(th), te), thetaExact);

%% Values quoted in the text
at = @(rate, th) 1e3*interp1(theta, rate, th);
fprintf('Three compartments\n')
util.checkValue('p', p, [0.12 0.36 0.52], 2);
util.checkValue('f-tilde', ftilde, [0.10 0.36 0.54], 2);
util.checkValue('effective KM at 0, 45, 90 deg (1/s)', at(rateEff, [0 45 90]), [7.1 4.6 4.9], 1);
util.checkValue('c*R*exp(te*Gamma) at 45, 90 deg (1/s)', at(rateJensen, [45 90]), [2.7 3.3], 1);
util.checkValue('true rate at 0, 45, 90 deg (1/s)', ...
    1e3*arrayfun(@(th) km.meanRate(R, f, Dtheta(th)), [0 45 90]), [5 5 5], 0);
fprintf('  effective KM vs exact slope: max relative difference %.1e\n', ...
    max(abs(1e3*rateExact./at(rateEff, thetaExact) - 1)))

%% Figure
col = plots.colors();
[fig, t] = plots.paperFig("Three compartments", [8 7.5], [1 1]);
ax = nexttile(t);
plot(ax, theta, 1e3*rateEff, 'Color',col.green, 'DisplayName','short-time effective KM')
plot(ax, thetaExact, 1e3*rateExact, 'o', 'Color',col.green, 'MarkerFaceColor','w', ...
    'LineWidth',1, 'DisplayName','exact kurtosis slope')
plot(ax, theta, 1e3*rateJensen, '--', 'Color',col.orange, ...
    'DisplayName','$c\,\mathbf{R}\,e^{t_e\Gamma}$, $c$ fixed at $0^\circ$')
plot(ax, [0 90], [5 5], ':', 'Color',col.gray, 'LineWidth',1, 'DisplayName','true rate (equal $T_2$)')
xlabel(ax, 'gradient angle (degrees)');              xlim(ax, [0 90]);   xticks(ax, 0:15:90)
ylabel(ax, 'mean exchange rate (s$^{-1}$)');         ylim(ax, [0 8])
lg = legend(ax, 'NumColumns',2);   lg.Layout.Tile = 'south';   lg.ItemTokenSize = [16 9];
plots.saveFig(fig, 'fig3_three_pool')
