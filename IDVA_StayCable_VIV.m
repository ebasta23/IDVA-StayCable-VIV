%% IDVA_StayCable_VIV.m
%  Inerter-based mitigation of vortex-induced vibration in a sagged stay cable near internal
%  resonance.  E. Basta and O. Barry, Department of Mechanical Engineering, Virginia Tech.
%
%  The file follows the paper: every part first does the calculation and then draws the figures
%  that come out of it.
%
%     Part 1   The cable: parameters, frequencies, mode shapes ............ Fig. 2
%     Part 2   Reduced-order model: coefficients, matrices, equations
%     Part 3   Optimal TMD and IDVA ....................................... Figs. 3, 4
%     Part 4   Normal form: modes, periodic responses, validation ......... Fig. 5
%     Part 5   Bifurcation analysis of the detuned IDVA ................... Figs. 6 to 11
%     Part 6   Parametric analysis ........................................ Figs. 12 to 15
%     Functions used by the parts above, in the same order
%
%  Run it from top to bottom, or section by section with Ctrl+Enter. Run Parts 1 to 4 first; the
%  sections of Parts 5 and 6 can then be run in any order (5.1 before the rest of Part 5).
%  Sections marked [slow] keep their results in "Figures/data" and load them the next time; set
%  S.recompute = true below to compute them again. Fig. 1 is a schematic and is not drawn here.
%  The normal form of Part 4 is derived in Section 4 and Appendix A of the paper.
%
%  MATLAB R2020a or later, no toolbox. Notation and equation numbers are those of the paper.

clear;  close all
S = setup();                                               % folders, colours, fonts
S.recompute = false;

%% PART 1   THE CABLE
%% 1.1  Parameters of the benchmark cable and of the wind (Table 1)
c.l = 350;                c.D = 0.119;                     % chord length and diameter, m
c.A = 0.011;              c.E = 1.95e11;                   % cross-section, m^2; Young's modulus, Pa
c.m0 = 87.31;             c.T0 = 2.45e6;                   % mass, kg/m; chord tension, N
c.bl = 0.0132;                                             % sag-to-span ratio b/l
c.rho = 1.225;            c.St = 0.2;                      % air density; Strouhal number
c.CL0 = 0.3;              c.CA = 1;                        % lift and added-mass coefficients
c.gam = 0.3;              c.N = 12;                        % wake oscillator (van der Pol)
c.zc = 0.0067;                                             % zeta_c = zeta_s + zeta_f, rounded

%% 1.2  Nondimensional groups, Eq. (15)
c.m     = c.m0 + c.CA*c.rho*pi*c.D^2/4;                    % mass with the added mass of the air
c.alpha = c.E*c.A*c.D^2/(c.T0*c.l^2);                      % elastic over geometric stiffness
c.bD    = c.bl*c.l/c.D;                                    % sag over diameter
c.M     = c.CL0/(16*pi^2*c.St^2*(c.m/(c.rho*c.D^2)));      % mass number of the vortex force
c.lam2  = 9.76;                                            % Irvine parameter, rounded from
fprintf('Irvine parameter: %.4f, used as %.2f\n', c.alpha*(8*c.bD)^2, c.lam2);     % this value

%% 1.3  First symmetric mode, Eqs. (19) and (20)
%  Frequency:  tan(w/2) = w/2 - (4/lambda^2)(w/2)^3
%  Shape:      phi = 1 - cos(w x) - tan(w/2) sin(w x), scaled so that int(phi^2) = 1
c.w1  = irvine_root(c.lam2, 1);
shape = @(x) 1 - cos(c.w1*x) - tan(c.w1/2)*sin(c.w1*x);
scale = sqrt(quadgk(@(x) shape(x).^2, 0, 1));
c.phi = @(x) shape(x)/scale;
fprintf('First natural frequency: %.4f\n', c.w1);

%% 1.4  Fig. 2: natural frequencies and mode shapes against the Irvine parameter
L = linspace(0.05, 175, 600);  W = zeros(2, numel(L));
for k = 1:2, W(k, :) = arrayfun(@(x) irvine_root(x, k), L); end
fig = newfig(17, 10.5);  ax = panel([0.08 0.12 0.89 0.85]);
plot(ax, [0 175], [2 2; 4 4]'*pi, 'Color', S.grey, 'LineWidth', 1);
plot(ax, L, W, 'k', 'LineWidth', 1.6);
plot(ax, 4*pi^2*[1 4], [2 4]*pi, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);
plot(ax, c.lam2*[1 1], [0 c.w1], ':', 'Color', S.red);
plot(ax, c.lam2, c.w1, 'o', 'Color', S.red, 'MarkerFaceColor', S.red, 'MarkerSize', 8);
set(ax, 'XLim', [0 175], 'YLim', [0 4.85*pi], 'YTick', (0:4)*pi, ...
    'YTickLabel', {'0', '$\pi$', '$2\pi$', '$3\pi$', '$4\pi$'});
xlabel(ax, '$\lambda^2$');  ylabel(ax, 'Natural frequencies');
text(ax, 37, 2.2*pi, '1', 'HorizontalAlignment', 'right');
text(ax, 155, 4.2*pi, '2', 'HorizontalAlignment', 'right');
text(ax, 115, 2.95*pi, '$\bar{\omega}_1$, 1st symmetric');
text(ax, 48, 3.5*pi, '$\bar{\omega}_3$, 2nd symmetric');
text(ax, 92, 2.17*pi, '1st antisymmetric', 'Color', S.dgrey);
text(ax, 42, 4.17*pi, '2nd antisymmetric', 'Color', S.dgrey);
text(ax, 12, 0.3*pi, 'present cable: $\lambda^2=9.76$, $\bar{\omega}_1=4.20$', 'Color', S.red);
x = linspace(0, 1, 200);
mode_sketch(ax,  14, 0.55*pi, x, sag_shape(0.05, 1, x),    'k');
mode_sketch(ax,  56, 1.50*pi, x, sag_shape(4*pi^2, 1, x),  'k');
mode_sketch(ax, 157, 2.25*pi, x, sag_shape(170, 1, x),     'k');
mode_sketch(ax,  32, 2.55*pi, x, sin(2*pi*x),              S.dgrey);
mode_sketch(ax,  32, 3.52*pi, x, sag_shape(0.05, 2, x),    'k');
mode_sketch(ax, 140, 3.55*pi, x, sag_shape(16*pi^2, 2, x), 'k');
mode_sketch(ax,  32, 4.55*pi, x, sin(4*pi*x),              S.dgrey);
mode_sketch(ax,  40, 1.02*pi, x, sag_shape(c.lam2, 1, x),  S.red);
savefigure(fig, S, 'fig_02');

%% PART 2   REDUCED-ORDER MODEL
%% 2.1  Coefficients of the single-mode projection, Eq. (28)
%  v = phi(x) q(t),  w = phi(x) z(t)
I1   = quadgk(c.phi, 0, 1);
Gam1 = 8*c.bD*I1;                                          % int(y' phi'),  after integration by parts
Gam2 = c.w1^2 - c.lam2*I1^2;                               % int(phi'^2),   from the mode equation
c.L2 = 1.5*c.alpha*Gam1*Gam2;                              % quadratic coefficient (sag)
c.L3 = 0.5*c.alpha*Gam2^2;                                 % cubic coefficient (stretching)
c.d1 = quadgk(@(x) c.phi(x).^4, 0, 1);                     % van der Pol term
fprintf('Lambda_2 = %.4f, Lambda_3 = %.5f, d_1 = %.4f\n', c.L2, c.L3, c.d1);

%% 2.2  The devices
%  A device is described by its mass ratio, its location and its tuning parameters:
%     TMD    (mu_a, x_a, beta, zeta_a)
%     IDVA   (mu_a, x_a, beta, eta, zeta_a, delta)
%  The cable feels the device only through the effective mass ratio, Eq. (34).
mua = 0.05;  xa = 0.05;                                    % baseline mass and location
mu_eff = mua*c.phi(xa)^2;
bare = device('bare');
fprintf('phi_1(x_a) = %.4f, effective mass ratio = %.4g\n', c.phi(xa), mu_eff);

%% 2.3  Equations of motion
%  With x = (q, v_a, u) the cable, the auxiliary mass and the stretch of the series spring,
%  Eqs. (24) to (27) are
%     M x'' + C x' + K x = e_1 (M_v r^2 w1^2 z - Lambda_2 q^2 - Lambda_3 q^3)
%     z'' + wf^2 z + gamma wf (d_1 z^2 - 1) z' = N q'',          wf = r w1
%  The matrices are built by the function matrices, the equations integrated in time by rom.
%  Example: an IDVA with beta = eta = 1, zeta_a = 0.02 and delta = 0.004
[M, C, K] = matrices(c, device('idva', mua, xa, 1, 1, 0.02, 0.004))    %#ok<NOPTS>

%% PART 3   OPTIMAL TMD AND IDVA
%% 3.1  Min-max designs from linear theory and from the nonlinear model (Table 2)   [half a minute]
%  Minimise over the device parameters the largest cable amplitude over the wind speeds.
%     linear theory    a = (2 M w1^2/sqrt(d_1)) r^2 |H(i r w1)|,  H the receptance, Eq. (52)
%     nonlinear model  a from the periodic responses of the normal form (Part 4)
X = cell(2, 2);
for k = 1:2
    theory = {'linear', 'normal form'};
    X{1, k} = optimise(c, 'tmd',  mu_eff, theory{k});
    X{2, k} = optimise(c, 'idva', mu_eff, theory{k});
end
fprintf('TMD    linear     beta %.5f                zeta_a %.5f\n', X{1,1}.beta, X{1,1}.za);
fprintf('       nonlinear  beta %.5f                zeta_a %.5f\n', X{1,2}.beta, X{1,2}.za);
fprintf('IDVA   linear     beta %.5f  eta %.5f   zeta_a %.5f  delta %.5f\n', X{2,1}.beta, X{2,1}.eta, X{2,1}.za, X{2,1}.delta);
fprintf('       nonlinear  beta %.5f  eta %.5f   zeta_a %.5f  delta %.5f\n', X{2,2}.beta, X{2,2}.eta, X{2,2}.za, X{2,2}.delta);

%% 3.2  Designs used in the rest of the paper
%  Nonlinear optima of Table 2, found by a search on direct integrations. The optimum is flat, so
%  that the values of 3.1 differ slightly from these while giving the same peak.
tmd  = device('tmd',  mua, xa, 0.99921, 0.02580);
idva = device('idva', mua, xa, 0.9997464567, 1.0007998999, 0.0228350689, 0.0041782024);

%% 3.3  Peak amplitudes from direct integration (Table 2)
pk = [integrated_peak(c, bare), integrated_peak(c, tmd), integrated_peak(c, idva)];
fprintf('Peak amplitude   bare cable    %.4g\n', pk(1));
fprintf('                 optimal TMD   %.4g   %.1f times lower\n', pk(2), pk(1)/pk(2));
fprintf('                 optimal IDVA  %.4g   %.1f times lower, %.1f %% below the TMD\n', ...
        pk(3), pk(1)/pk(3), 100*(1 - pk(3)/pk(2)));

%% 3.4  Fig. 3: responses of the bare cable and of the two optimal devices   [slow]
B = curve(c, bare, [0.94 1.07], 1500);  Bs = stability(c, bare, B);
T = curve(c, tmd,  [0.93 1.08]);        V = curve(c, idva, [0.93 1.08]);
W = cached(S, 'fig03_sweeps', @() sweep(c, bare, linspace(0.9645, 1.057, 18)));
fig = newfig(17, 7.4);
ax = panel([0.08 0.15 0.40 0.80], '(a)');  set(ax, 'YScale', 'log');
branch(ax, B, Bs, 1, 'k', 1.3);
h1 = plot(ax, W.r, W.up,   'k>', 'MarkerSize', 3.5, 'MarkerFaceColor', 'w');
h2 = plot(ax, W.r, W.down, 'k<', 'MarkerSize', 3.5, 'MarkerFaceColor', 'k');
plot(ax, T.r, T.a, 'Color', S.grey, 'LineWidth', 1.6);
plot(ax, V.r, V.a, 'Color', S.red,  'LineWidth', 1.8);
set(ax, 'XLim', [0.95 1.06], 'YLim', [1e-4 2.4e-2]);
xlabel(ax, '$r$');  ylabel(ax, 'Modal amplitude $a$');
text(ax, 1.026, 3.4e-3, 'bare cable');
text(ax, 1.006, 8.5e-4, {'optimal', 'TMD'},  'Color', S.dgrey, 'HorizontalAlignment', 'center');
text(ax, 1.004, 2.6e-4, 'optimal IDVA', 'Color', S.red,   'HorizontalAlignment', 'center');
lg = legend([h1 h2], {'forward sweep', 'backward sweep'}, 'Location', 'northwest');
set(lg, 'Box', 'off');
ax = panel([0.58 0.15 0.40 0.80], '(b)');
plot(ax, T.r, 1e4*T.a, 'Color', S.grey, 'LineWidth', 1.6);
plot(ax, V.r, 1e4*V.a, 'Color', S.red,  'LineWidth', 1.8);
plot(ax, [0.9 1.1], 1e4*max(T.a)*[1 1], ':', 'Color', S.grey);
plot(ax, [0.9 1.1], 1e4*max(V.a)*[1 1], ':', 'Color', S.red);
set(ax, 'XLim', [0.957 1.057], 'YLim', [3 5.6]);
xlabel(ax, '$r$');  ylabel(ax, 'Modal amplitude $a$ ($\times10^{-4}$)');
text(ax, 1.006, 5.3, 'optimal TMD, 2 equal peaks',  'Color', S.dgrey, 'HorizontalAlignment', 'center');
text(ax, 1.006, 3.45, 'optimal IDVA, 3 equal peaks', 'Color', S.red,  'HorizontalAlignment', 'center');
text(ax, 1.047, 4.5, sprintf('%.1f\\%%', 100*(1 - pk(3)/pk(2))), 'HorizontalAlignment', 'center');
savefigure(fig, S, 'fig_03');

%% 3.5  Fig. 4: optimal parameters against the effective mass ratio   [slow]
F = cached(S, 'family', @() design_family(c));
fig = newfig(17, 6.2);
name = {'(a) tuning', '(b) corner frequency', '(c) damping', '(d) inertance'};
lab  = {'$\beta_{\mathrm{opt}}$', '$\eta_{\mathrm{opt}}$', '$\zeta_{a,\mathrm{opt}}$', '$\delta_{\mathrm{opt}}$'};
fits = {'$1-0.19\,\mu_{\mathrm{eff}}$', '$1+0.50\,\mu_{\mathrm{eff}}$', ...
        '$0.89\sqrt{3\mu_{\mathrm{eff}}/8}$', '$2.43\,\mu_{\mathrm{eff}}$'};
for k = 1:4
    ax = panel([0.09 + 0.243*(k-1), 0.19, 0.155, 0.62]);  set(ax, 'XScale', 'log');
    m = logspace(log10(F.mu(1)), log10(F.mu(end)), 200);
    h1 = plot(ax, m, interp1(log(F.mu), F.lin(:, k), log(m), 'spline'), 'Color', S.red, 'LineWidth', 1.6);
    h2 = plot(ax, F.mu, F.nl(:, k), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 3.5);
    set(ax, 'XLim', [2e-4 0.1], 'XTick', [1e-3 1e-2]);
    title(ax, name{k});  xlabel(ax, '$\mu_{\mathrm{eff}}$');  ylabel(ax, lab{k});
    if k == 1, yf = 0.25; else, yf = 0.72; end
    yl = get(ax, 'YLim');  text(ax, 2.8e-4, yl(1) + yf*diff(yl), fits{k});
end
lg = legend([h1 h2], {'linear optimum', 'nonlinear optimum'}, 'Orientation', 'horizontal');
set(lg, 'Box', 'off', 'Units', 'normalized', 'Position', [0.3 0.94 0.4 0.05]);
savefigure(fig, S, 'fig_04');

%% PART 4   NORMAL FORM
%% 4.1  Modes of the cable-absorber structure, inertial coupling kept exact, Eqs. (36) to (38)
[M, C, K] = matrices(c, idva);  n = size(M, 1);
A = [zeros(n), eye(n); -M\K, -M\C];                        % first-order form
[V, J] = eig(A);  sk = diag(J);                            % eigenvectors and eigenvalues
Rk = V(1, :).' .* (V\[zeros(n, 1); M\[1; 0; 0]]);          % share R_k of the cable in each mode
up = imag(sk) > 0;  sk = sk(up);  Rk = Rk(up);             % one of each conjugate pair
[~, i] = sort(imag(sk));  sk = sk(i);  Rk = Rk(i);
fprintf('Mode   frequency/w1   damping ratio   |R_k|\n');
fprintf('%4d   %.4f         %.4f          %.4f\n', [1:n; imag(sk).'/c.w1; -real(sk).'./abs(sk).'; abs(Rk).']);
w = 1i*0.99*c.w1;                                          % check: Eq. (51) against the matrices
H = [1 0 0]*((w^2*M + w*C + K)\[1; 0; 0]);
fprintf('Receptance from the modes / from the matrices = %.6f\n', ...
        abs(sum(Rk./(w - sk) + conj(Rk)./(w - conj(sk)))/H));

%% 4.2  Periodic responses, Eqs. (44) to (48)
%  At a steady state all amplitudes rotate at nu = Om - wf. Each mode gives A_k = R_k F/(i nu - h_k),
%  their sum is the cable amplitude S = G(nu) F, and the wake equation leaves two real equations
%  for the wake amplitude a_w and the frequency. For a given response frequency Om, the frequency
%  ratio r is single valued, so that the whole curve, folds included, follows from a Newton
%  iteration at each Om (function steady). A fold is where dr/dOm = 0.
Om = c.w1*linspace(0.93, 1.08, 1200);
P  = steady(c, sk, Rk, Om);
fprintf('Optimal IDVA: peak amplitude %.4g, wake amplitude between %.3f and %.3f times the free one\n', ...
        max(P.a), min(P.aw)*sqrt(c.d1), max(P.aw)*sqrt(c.d1));

%% 4.3  Validation on a three-peak IDVA: exact and weak coupling against direct integration   [slow]
dv = device('idva', 0.05, 0.1041, 1, 1, 0.05, 0.015);
P  = curve(c, dv, [0.87 1.13], 3000);
D  = cached(S, 'fig05_integration', @() accurate_response(c, dv, linspace(0.90, 1.10, 101)));
ex = interp1(P.r, P.a, D.r, 'spline');  wk = weak_coupling(c, dv, D.r);
fprintf('Largest error: exact coupling %.2f %%, weak coupling %.1f %%\n', ...
        100*max(abs(ex./D.a - 1)), 100*max(abs(wk./D.a - 1)));

%% 4.4  Fig. 5: validation
fig = newfig(17, 7.4);
ax = panel([0.08 0.15 0.40 0.80], '(a)');
h1 = plot(ax, P.r, 1e4*P.a, 'Color', S.red, 'LineWidth', 1.8);
h2 = plot(ax, D.r, 1e4*wk, 'Color', S.grey, 'LineWidth', 1.4);
h3 = plot(ax, D.r(1:4:end), 1e4*D.a(1:4:end), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 4);
set(ax, 'XLim', [0.9 1.1], 'YLim', [0.6 2.15]);
xlabel(ax, '$r$');  ylabel(ax, 'Modal amplitude $a$ ($\times10^{-4}$)');
lg = legend([h1 h2 h3], {'exact coupling', 'weak coupling', 'direct integration'}, 'Location', 'south');
set(lg, 'Box', 'off');
ax = panel([0.58 0.15 0.40 0.80], '(b)');  set(ax, 'YScale', 'log');
plot(ax, D.r, 100*abs(wk./D.a - 1), 'Color', S.grey, 'LineWidth', 1.4);
plot(ax, D.r, 100*abs(ex./D.a - 1), 'Color', S.red,  'LineWidth', 1.6);
set(ax, 'XLim', [0.9 1.1], 'YLim', [5e-3 1e2]);
xlabel(ax, '$r$');  ylabel(ax, 'Relative error (\%)');
savefigure(fig, S, 'fig_05');

%% PART 5   BIFURCATION ANALYSIS OF THE DETUNED IDVA
%% 5.1  Cusps: detunings at which lock-in returns
%  The first folds appear where the smallest slope dr/dOm along the response curve reaches zero.
cb = cusps(c, idva, 'beta');  ce = cusps(c, idva, 'eta');
fprintf('Cusps at beta/beta_opt = %.4f and %.4f\n', cb);
fprintf('          eta/eta_opt  = %.4f and %.4f\n', ce);

%% 5.2  Fig. 6: response of the IDVA detuned in beta   [slow]
W1 = cached(S, 'fig06_low',  @() sweep(c, detune(idva, 'beta', 0.90), linspace(0.9645, 1.056, 18)));
W2 = cached(S, 'fig06_high', @() sweep(c, detune(idva, 'beta', 1.10), linspace(0.9625, 1.0555, 19)));
fig = newfig(17, 7.6);
detuning_panel(S, c, idva, 'beta', [0.93 0.97], 0.90, cb(1), W1, ...
    [0.08 0.14 0.40 0.77], '(a) $\beta<\beta_{\mathrm{opt}}$', [0.96 1.055], [1e-4 2.4e-2], ...
    [1.0145 4.9e-3; 1.0114 1.65e-3; 1.0137 7.2e-3; 1.0155 2.7e-4; 1.0305 1.85e-3]);
detuning_panel(S, c, idva, 'beta', [1.03 1.07], 1.10, cb(2), W2, ...
    [0.58 0.14 0.40 0.77], '(b) $\beta>\beta_{\mathrm{opt}}$', [0.96 1.055], [1e-4 2.4e-2], ...
    [1.0017 1.15e-3; 1.0005 4.8e-3; 1.0033 7.0e-3; 0.9960 2.7e-4; 1.0003 1.81e-3]);
savefigure(fig, S, 'fig_06');

%% 5.3  Fig. 7: response of the IDVA detuned in eta   [slow]
W1 = cached(S, 'fig07_low',  @() sweep(c, detune(idva, 'eta', 0.80), linspace(0.9635, 1.0485, 19)));
W2 = cached(S, 'fig07_high', @() sweep(c, detune(idva, 'eta', 1.40), linspace(0.9625, 1.0545, 20)));
fig = newfig(17, 9.2);
detuning_panel(S, c, idva, 'eta', [0.85 0.95], 0.80, ce(1), W1, ...
    [0.08 0.12 0.40 0.80], '(a) $\eta<\eta_{\mathrm{opt}}$', [0.96 1.055], [5e-6 2.4e-2], ...
    [1.0313 3.3e-3; 0.9888 7.6e-4; 1.0313 4.95e-3; 1.0095 6.0e-4; 1.0445 1.40e-3]);
detuning_panel(S, c, idva, 'eta', [1.10 1.25], 1.40, ce(2), W2, ...
    [0.58 0.12 0.40 0.80], '(b) $\eta>\eta_{\mathrm{opt}}$', [0.96 1.055], [5e-6 2.4e-2], ...
    [1.0231 1.36e-3; 0.9825 3.0e-3; 0.9826 6.7e-3; 1.0035 6.2e-4; 1.0415 1.60e-3]);
savefigure(fig, S, 'fig_07');

%% 5.4  Fig. 8: response frequency, following the wake or locked to the cable
dt = detune(idva, 'beta', 0.90);
V = curve(c, idva, [0.93 1.09], 2000);  D = curve(c, dt, [0.93 1.09], 3000);
sD = stability(c, dt, D);
fig = newfig(12, 9);  ax = panel([0.12 0.13 0.85 0.84]);
plot(ax, [0.9 1.1], [0.9 1.1], ':', 'Color', S.dgrey);
branch(ax, struct('r', D.r, 'a', D.Om), sD, 1, 'k', 1.2);
plot(ax, V.r, V.Om, 'Color', S.red, 'LineWidth', 1.8);
set(ax, 'XLim', [0.95 1.06], 'YLim', [0.95 1.06], 'XTick', 0.96:0.02:1.06, 'YTick', 0.96:0.02:1.06);
xlabel(ax, '$r$');  ylabel(ax, 'Response frequency $\Omega/\bar{\omega}_1$');
text(ax, 1.013, 1.024, 'Strouhal law, $\Omega=\omega_f$', 'Color', S.dgrey, 'Rotation', 40);
text(ax, 1.036, 1.003, {'$\beta=0.90\,\beta_{\mathrm{opt}}$:', 'locked'});
text(ax, 0.985, 0.964, {'optimal IDVA:', 'follows the wake'}, 'Color', S.red);
in = axes('Position', [0.18 0.66 0.22 0.18]);  hold(in, 'on');  set(in, 'YScale', 'log');
branch(in, D, sD, 1, 'k', 1);  plot(in, V.r, V.a, 'Color', S.red);
set(in, 'XLim', [0.95 1.06], 'YLim', [1e-4 2e-2], 'Visible', 'off');
text(ax, 0.9565, 1.0500, 'amplitude response', 'Color', S.dgrey, 'FontSize', 8);
savefigure(fig, S, 'fig_08');

%% 5.5  Fig. 9: fold curves
[rb, fb] = folds(c, idva, 'beta', [linspace(0.80, cb(1), 60), linspace(cb(2), 1.20, 60)], [0.94 1.07]);
[re, fe] = folds(c, idva, 'eta',  [linspace(0.70, ce(1), 60), linspace(ce(2), 1.30, 60)], [0.94 1.07]);
fig = newfig(17, 9.5);
ax = panel([0.075 0.58 0.27 0.38], '(a)');
plot(ax, rb, fb, 'k.', 'MarkerSize', 4);  plot(ax, [0.9 1.1], [1 1], 'Color', S.red, 'LineWidth', 1.4);
mark_cusps(S, c, idva, 'beta', cb, ax);
set(ax, 'XLim', [0.97 1.05], 'YLim', [0.8 1.2]);  ylabel(ax, '$\beta/\beta_{\mathrm{opt}}$');
ax = panel([0.075 0.12 0.27 0.38], '(b)');
plot(ax, re, fe, 'k.', 'MarkerSize', 4);  plot(ax, [0.9 1.1], [1 1], 'Color', S.red, 'LineWidth', 1.4);
mark_cusps(S, c, idva, 'eta', ce, ax);
set(ax, 'XLim', [0.97 1.05], 'YLim', [0.7 1.3]);
xlabel(ax, '$r$');  ylabel(ax, '$\eta/\eta_{\mathrm{opt}}$');
[rz, fz] = folds(c, idva, 'beta', cb(1) - linspace(0, sqrt(cb(1) - 0.82), 90).^2, [0.99 1.05]);
ax = panel([0.555 0.30 0.21 0.44], '(c)');
[~, ~, rcusp] = cusp_measure(c, detune(idva, 'beta', cb(1)));
i = rz > 1.013;  plot(ax, rz(i), fz(i), 'k.', 'MarkerSize', 4);
plot(ax, rcusp, cb(1), 'o', 'Color', S.red, 'MarkerFaceColor', 'w', 'MarkerSize', 5);
set(ax, 'XLim', [1.0125 1.0345], 'YLim', [0.82 0.975]);
xlabel(ax, '$r$');  ylabel(ax, '$\beta/\beta_{\mathrm{opt}}$');
text(ax, 1.0225, 0.865, 'B');  text(ax, 1.0145, 0.94, 'M');  text(ax, 1.0305, 0.94, 'M');
text(ax, 1.0145, 0.88, '$F_{\mathrm{L}}$');  text(ax, 1.0300, 0.88, '$F_{\mathrm{U}}$');
response_sketch([0.375 0.60 0.12 0.16], -0.75, 1, 'M');
response_sketch([0.375 0.24 0.12 0.16], -2/sqrt(27), 1, '$F_{\mathrm{L}}$');
response_sketch([0.600 0.82 0.12 0.13], 0, 0, 'cusp');
response_sketch([0.825 0.60 0.12 0.16],  2/sqrt(27), 1, '$F_{\mathrm{U}}$');
response_sketch([0.825 0.24 0.12 0.16],  0.02, 1, 'B');
savefigure(fig, S, 'fig_09');

%% 5.6  Fig. 10: detuning of both frequencies, fold-free region   [slow]
Q = cached(S, 'fig10_map', @() detuning_map(c, idva, linspace(0.8, 1.2, 61), linspace(0.8, 1.2, 61)));
fig = newfig(11, 9);  ax = panel([0.13 0.13 0.64 0.80]);
contourf(ax, Q.fe, Q.fb, min(log10(Q.a/peak(c, idva)), 1.4), 0:0.1:1.4, 'LineStyle', 'none');
colormap(ax, repmat(linspace(1, 0.45, 14)', 1, 3));  caxis(ax, [0 1.4]);
contour(ax, Q.fe, Q.fb, Q.g, [0 0], 'LineColor', S.red, 'LineWidth', 1.8);
set(ax, 'XLim', [0.8 1.2], 'YLim', [0.8 1.2]);
xlabel(ax, '$\eta/\eta_{\mathrm{opt}}$');  ylabel(ax, '$\beta/\beta_{\mathrm{opt}}$');
text(ax, 1.03, 0.975, {'fold-free', 'region'}, 'Color', S.red, 'HorizontalAlignment', 'center');
cbar = colorbar(ax);
ylabel(cbar, 'worst stable amplitude, $\log_{10}(a_{\max}/a_{\max,\mathrm{opt}})$', 'Interpreter', 'latex');
savefigure(fig, S, 'fig_10');

%% 5.7  Cusp scaling laws, Eq. (55):  window = K_r d^(3/2),  separation = K_a d^(1/2)
fc = cb(2);                                                % cusp above beta_opt
[~, ac, rc] = cusp_measure(c, detune(idva, 'beta', fc));
dd = 0.03*linspace(0.02, 1, 40).^2;  E = zeros(numel(dd), 4);
for i = 1:numel(dd), E(i, :) = fold_pair(c, detune(idva, 'beta', fc + dd(i)), rc); end
%  The constants are the values at d = 0 of quadratic fits in d. The points of the fit stay away
%  from the cusp, where a small error on its position would change the result.
dk = linspace(0.0005, 0.005, 15)';  Ek = zeros(numel(dk), 4);
for i = 1:numel(dk), Ek(i, :) = fold_pair(c, detune(idva, 'beta', fc + dk(i)), rc); end
kr = polyfit(dk, (Ek(:, 1) - Ek(:, 2))./dk.^1.5, 2);  Kr = kr(3);
ka = polyfit(dk, (Ek(:, 3) - Ek(:, 4))./dk.^0.5, 2);  Ka = ka(3);
fprintf('Cusp scaling constants: K_r = %.2f, K_a = %.4f\n', Kr, Ka);
n0 = dd < 0.002;
sl = mean((mean(E(n0, 1:2), 2) - rc)./dd(n0)');            % direction of the wedge

%% 5.8  Fig. 11: equilibrium surface and collapse onto the cusp normal form
fig = newfig(17, 9.8);
ax = axes('Position', [0.02 0.05 0.44 0.86]);  hold(ax, 'on');
px = @(r, f) (r - rc)*1e3 + (f - fc)*170;                  % oblique projection
py = @(r, f, a) (f - fc)*95 - (r - rc)*0.12e3 + a*1.15e3;  z0 = -5.2;
ends = zeros(2, 4);  fend = [fc, fc + dd(end)];  rend = [rc + 0.0015, E(end, 1)];
for j = 1:2                                                % sections at the cusp and at the largest d
    P = curve(c, detune(idva, 'beta', fend(j)), [0.985 1.02], 3000);
    i = find(P.r > rc - 0.0015 & P.r < rend(j) & P.Om > 0.992 & P.a > 1.05e-3);
    X = px(P.r(i), fend(j));  Y = py(P.r(i), fend(j), P.a(i));  plot(ax, X, Y, 'k', 'LineWidth', 1);
    ends(j, :) = [X(1) Y(1) X(end) Y(end)];
end
plot(ax, ends(:, 1), ends(:, 2), 'k', ends(:, 3), ends(:, 4), 'k', 'LineWidth', 1);
text(ax, mean(ends(:, 1)) + 1.2, mean(ends(:, 2)) + 0.8, '$\mathcal{M}$', 'FontSize', 12);
fd = fc + [0 dd];  U = [rc ac; E(:, [1 3])];  Lw = [rc ac; E(:, [2 4])];
plot(ax, px(U(:, 1)', fd),  py(U(:, 1)', fd, U(:, 2)'),   'k', 'LineWidth', 2.2);
plot(ax, px(Lw(:, 1)', fd), py(Lw(:, 1)', fd, Lw(:, 2)'), 'k', 'LineWidth', 2.2);
plot(ax, px(U(:, 1)', fd),  z0 + py(U(:, 1)', fd, 0),  'k', 'LineWidth', 2.2);
plot(ax, px(Lw(:, 1)', fd), z0 + py(Lw(:, 1)', fd, 0), 'k', 'LineWidth', 2.2);
rp = rc + sl*(fd - fc);
for sg = [-1 1]
    q = rp + sg*Kr*(fd - fc).^1.5/2;  plot(ax, px(q, fd), z0 + py(q, fd, 0), 'Color', S.red, 'LineWidth', 1.4);
end
for q = {U, Lw}
    r1 = q{1}(end, 1);  plot(ax, px(r1, fd(end))*[1 1], [py(r1, fd(end), q{1}(end, 2)), z0 + py(r1, fd(end), 0)], 'k--', 'LineWidth', 0.7);
end
plot(ax, [0 0], [py(rc, fc, ac), z0], ':', 'Color', S.red);
plot(ax, [0 0], [py(rc, fc, ac), z0], 'o', 'Color', S.red, 'MarkerFaceColor', 'w', 'MarkerSize', 5);
plot(ax, px(rc + [-0.002 0.012], fc), z0 + py(rc + [-0.002 0.012], fc, 0), 'k', 'LineWidth', 0.7);
plot(ax, px(rc, fc + [0 0.04]), z0 + py(rc, fc + [0 0.04], 0), 'k', 'LineWidth', 0.7);
text(ax, px(rc + 0.0125, fc), z0 + py(rc + 0.0125, fc, 0), '$r$');
text(ax, px(rc, fc + 0.042), z0 + py(rc, fc + 0.042, 0), '$\beta/\beta_{\mathrm{opt}}$');
text(ax, -0.4, z0 - 0.5, sprintf('cusp, %.3f', fc), 'Color', S.red, 'HorizontalAlignment', 'center');
text(ax, px(U(end, 1), fd(end)) + 0.2,  z0 + py(U(end, 1), fd(end), 0) + 0.3,  '$F_{\mathrm{U}}$');
text(ax, px(Lw(end, 1), fd(end)) + 0.2, z0 + py(Lw(end, 1), fd(end), 0) + 0.3, '$F_{\mathrm{L}}$');
axis(ax, 'tight');  set(ax, 'Visible', 'off');
annotation(fig, 'textbox', [0.02 0.93 0.4 0.06], 'String', '(a) computed equilibrium surface', ...
    'EdgeColor', 'none', 'Interpreter', 'latex', 'FontSize', S.fs);
ax = panel([0.56 0.12 0.41 0.79]);  title(ax, '(b) collapse onto the normal form');
ds = linspace(0.002, 0.03, 15);
for i = numel(ds):-1:1
    f = fc + ds(i);  e = fold_pair(c, detune(idva, 'beta', f), rc);
    P = curve(c, detune(idva, 'beta', f), [0.985 1.03], 4000);
    x = (P.r - mean(e(1:2)))/(3*sqrt(3)/4*Kr*ds(i)^1.5);  y = (P.a - mean(e(3:4)))/(sqrt(3)/2*Ka*ds(i)^0.5);
    col = 0.15 + 0.5*(i-1)/(numel(ds)-1);
    branch(ax, struct('r', x, 'a', y), P.drdO > 0, 1, col*[1 1 1], 0.8);
end
x = linspace(-1.6, 1.6, 400);  xs = 1/sqrt(3);
branch(ax, struct('r', x - x.^3, 'a', x), abs(x) > xs, 1, S.red, 1.8);
plot(ax, 2/sqrt(27)*[1 -1], xs*[1 -1], 'ko', 'MarkerFaceColor', S.grey, 'MarkerSize', 5);
set(ax, 'XLim', [-1.3 1.3], 'YLim', [-1.75 1.85]);
xlabel(ax, 'scaled wind speed, $c_1$');  ylabel(ax, 'scaled amplitude, $\chi$');
text(ax, 0.2, -0.5, '$c_1=\chi-\chi^3$', 'Color', S.red);
text(ax, 0.45, 1.3, 'increasing $d$', 'Color', S.dgrey);
savefigure(fig, S, 'fig_11');

%% PART 6   PARAMETRIC ANALYSIS
%% 6.1  Fig. 12: device tolerance, inertance and damping
fig = newfig(17, 7.4);
sets = {'delta', [0.25 0.35 0.5 2 4], '(a)', [0 13.5]; 'za', [0.25 0.35 0.5 2 3 4], '(b)', [-1 16.5]};
for k = 1:2
    ax = panel([0.08 + 0.5*(k-1), 0.15, 0.40, 0.80], sets{k, 3});
    for f = sets{k, 2}
        P = curve(c, detune(idva, sets{k, 1}, f), [0.92 1.10]);
        if f < 1, col = 0.2 + 0.8*f; lw = 0.8; else, col = 0.85 - 0.09*f; lw = 2.2; end
        plot(ax, P.r, 1e4*P.a, 'Color', col*[1 1 1], 'LineWidth', lw);
        if f < 1                                           % beside the right peak
            [am, i] = max(P.a.*(P.r > 1.02));  xt = P.r(i) + 0.0045 + 0.0015*k;  yt = 1e4*am + 0.3;
        elseif k == 1                                      % joined to the curve by a thin line
            xt = 1.0090 - 0.0025*f;  yt = 4.6 + 0.25*f;  x = xt - 0.006;
            plot(ax, [x, xt - 0.0008], [1e4*interp1(P.r, P.a, x), yt], 'Color', S.dgrey, 'LineWidth', 0.5);
        else                                               % under the middle peak
            [am, i] = max(P.a.*(P.r > 0.99 & P.r < 1.02));  xt = P.r(i) - 0.0008;  yt = 1e4*am - 1.1;
        end
        text(ax, xt, yt, sprintf('%g', f), 'FontSize', 8);
    end
    P = curve(c, idva, [0.92 1.10]);  plot(ax, P.r, 1e4*P.a, 'k', 'LineWidth', 1.6);
    set(ax, 'XLim', [0.94 1.075], 'YLim', sets{k, 4});
    xlabel(ax, '$r$');  ylabel(ax, 'Modal amplitude $a$ ($\times10^{-4}$)');
end
savefigure(fig, S, 'fig_12');

%% 6.2  Mass ratio and location: re-optimised designs and power law of the peak   [slow, shared with 3.5]
F = cached(S, 'family', @() design_family(c));
k1 = polyfit(log(F.mu), log(F.peak), 1);
fprintf('Peak of the optimal IDVA = %.3g * mu_eff^(%.3f); TMD/IDVA = %.3f\n', exp(k1(2)), k1(1), mean(F.peakT./F.peak));
best = @(m) exp(polyval(polyfit(log(F.mu), log(F.peak), 3), log(m)));

%% 6.3  Fig. 13: design map
fig = newfig(17, 7.8);
ax = panel([0.08 0.14 0.40 0.76]);  set(ax, 'YScale', 'log');
xa = linspace(0.02, 0.30, 120);  mu = logspace(log10(0.2), 1, 100);
Z = 1e4*best(mu'/100*c.phi(xa).^2);
[C1, h] = contour(ax, xa, mu, Z, [0.7 1 1.5 2 3 5 7 9 12], 'LineColor', S.dgrey);
clabel(C1, h, 'FontSize', 7);
mB = 0.05*c.phi(0.05)^2;  plot(ax, xa, 100*mB./c.phi(xa).^2, 'Color', S.red, 'LineWidth', 1.8);
muB = 100*mB/c.phi(0.20)^2;
plot(ax, 0.05, 5, 'o', 'Color', S.red, 'MarkerFaceColor', S.red, 'MarkerSize', 5);
plot(ax, 0.20, muB, 'o', 'Color', S.red, 'MarkerFaceColor', 'w', 'MarkerSize', 5);
text(ax, 0.058, 5.2, '$B$ (baseline)', 'Color', S.red, 'BackgroundColor', 'w', 'Margin', 1);  text(ax, 0.205, 1.2*muB, '$B^{\prime}$', 'Color', S.red);
set(ax, 'XLim', [0.02 0.30], 'YLim', [0.2 10], 'YTick', [0.2 0.5 1 2 5 10], 'YTickLabel', {'0.2', '0.5', '1', '2', '5', '10'});
xlabel(ax, '$x_a$');  ylabel(ax, '$\mu_a$ (\%)');  title(ax, '(a) contours of $a_{\max}$ ($\times10^{-4}$)');
ax = panel([0.58 0.14 0.40 0.76], '(b)');  set(ax, 'XScale', 'log', 'YScale', 'log');
plot(ax, F.mu, 1e4*F.peakT, 'Color', S.grey, 'LineWidth', 1.4);
plot(ax, F.mu, 1e4*F.peak,  'k', 'LineWidth', 1.4);
plot(ax, mB, 1e4*best(mB), 'd', 'Color', 'k', 'MarkerFaceColor', S.red, 'MarkerSize', 7);
set(ax, 'XLim', [2e-4 0.1], 'YLim', [0.4 20], 'YTick', [1 2 5 10], 'YTickLabel', {'1', '2', '5', '10'});
xlabel(ax, '$\mu_{\mathrm{eff}}=\mu_a\varphi_1^2(x_a)$');  ylabel(ax, '$a_{\max}$ ($\times10^{-4}$)');
text(ax, 1.6e-3, 8.5, 'optimal TMD', 'Color', S.dgrey);  text(ax, 3e-4, 2.6, 'optimal IDVA');
text(ax, 1.5e-3, 3.35, '$B$, $B^{\prime}$', 'Color', S.red, 'HorizontalAlignment', 'right');
savefigure(fig, S, 'fig_13');

%% 6.4  Fig. 14: sizing the inerter   [slow]
Q = cached(S, 'fig14_inertance', @() inertance_study(c, idva, tmd, [0.25 0.5 0.75 1 1.5 2 4 8]));
fig = newfig(11, 8);  ax = panel([0.13 0.14 0.84 0.83]);
t = linspace(0, 1, 300);  s0 = linspace(0, 1, numel(Q.f));  i1 = find(Q.f == 1);
patch('XData', [0 0 Q.tol(i1)*[1 1]], 'YData', [0 5 5 0], 'FaceColor', 0.96*[1 1 1], 'EdgeColor', 'none', 'Parent', ax);
plot(ax, interp1(s0, Q.tol, t, 'pchip'), interp1(s0, Q.peak, t, 'pchip'), 'k', 'LineWidth', 1.5);
plot(ax, Q.tol, Q.peak, 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 4.5);
plot(ax, Q.tol(i1), Q.peak(i1), 'o', 'Color', S.red, 'MarkerFaceColor', S.red, 'MarkerSize', 7);
plot(ax, Q.tolT, Q.peakT, 's', 'Color', S.dgrey, 'MarkerFaceColor', 'w', 'MarkerSize', 7, 'LineWidth', 1.3);
for i = 1:numel(Q.f)
    if i == i1, continue; end
    text(ax, Q.tol(i) + 0.08, Q.peak(i) - 0.07*sign(Q.f(i) - 1), sprintf('%g', Q.f(i)), 'Color', S.dgrey, 'FontSize', 8);
end
text(ax, Q.tol(i1), 0.9, '$\delta=\delta_{\mathrm{opt}}$', 'HorizontalAlignment', 'center');
text(ax, Q.tolT, Q.peakT + 0.13, 'optimal TMD', 'Color', S.dgrey, 'HorizontalAlignment', 'center');
text(ax, 7.0, 2.5, 'labels: $\delta/\delta_{\mathrm{opt}}$', 'Color', S.dgrey);
set(ax, 'XLim', [1.2 9.4], 'YLim', [0.7 2.75], 'Layer', 'top');
xlabel(ax, '$\beta$ tolerance (\%)');  ylabel(ax, '$a_{\max}/a_{\max,\mathrm{opt}}$');
savefigure(fig, S, 'fig_14');

%% 6.5  Higher cable modes: residual compliance and pre-tuning rule, Eqs. (57) to (59)   [slow]
[eh, pre] = higher_modes(c, idva);                         % pre-tuned device, Eq. (59)
V = curve(c, idva, [0.93 1.08]);                           % single-mode prediction
A = curve(c, equivalent(c, idva), [0.93 1.08]);            % device as designed, on the full cable
B = curve(c, equivalent(c, pre),  [0.93 1.08]);            % pre-tuned device, on the full cable
[~, p80] = higher_modes(c, idva, 80);                      % same, for the 80 modes of the integration
D = cached(S, 'fig15_80modes', @() full_cable(c, {idva, p80}, linspace(0.955, 1.055, 21), 80));
fprintf('eps_h = %.4f, beta raised by %.1f %%\n', eh, 100*(pre.beta/idva.beta - 1));

%% 6.6  Fig. 15: effect of the higher cable modes
fig = newfig(11, 8);  ax = panel([0.12 0.14 0.85 0.83]);
h1 = plot(ax, V.r, 1e4*V.a, 'Color', 0.82*[1 1 1], 'LineWidth', 6);
plot(ax, A.r, 1e4*A.a, 'k', 'LineWidth', 1.4);  plot(ax, B.r, 1e4*B.a, 'Color', S.red, 'LineWidth', 1.4);
h2 = plot(ax, D.r, 1e4*D.a(1, :), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 4);
h3 = plot(ax, D.r, 1e4*D.a(2, :), 'o', 'Color', S.red, 'MarkerFaceColor', 'w', 'MarkerSize', 4);
set(ax, 'XLim', [0.955 1.055], 'YLim', [0 10.5]);
xlabel(ax, '$r=\omega_f/\omega_1$');  ylabel(ax, '$a$ ($\times10^{-4}$)');
lg = legend([h1 h2 h3], {'single-mode prediction', 'full cable: as designed', 'full cable: pre-tuned'}, 'Location', 'northwest');
set(lg, 'Box', 'off');
text(ax, 1.004, 1.0, {'lines: analytical approximation', 'symbols: direct integration, 80 modes'}, 'Color', S.dgrey, 'FontSize', 8);
savefigure(fig, S, 'fig_15');

%% FUNCTIONS   CABLE AND DEVICES (Parts 1 and 2)
function w = irvine_root(l2, k)
% k-th symmetric root of tan(w/2) = w/2 - (4/lambda^2)(w/2)^3, Eq. (19)
F = @(x) sin(x/2) - (x/2 - 4/l2*(x/2).^3).*cos(x/2);
w = fzero(F, [(2*k-1)*pi + 1e-9, (2*k+1)*pi - 1e-9]);
end

function d = device(kind, mua, xa, varargin)
% device('tmd', mua, xa, beta, zeta_a)   or   device('idva', mua, xa, beta, eta, zeta_a, delta)
% device('bare')
d.kind = kind;
if strcmp(kind, 'bare'), return; end
d.mua = mua;  d.xa = xa;
if strcmp(kind, 'tmd')
    [d.beta, d.za] = varargin{:};
else
    [d.beta, d.eta, d.za, d.delta] = varargin{:};
end
end

function [M, C, K] = matrices(c, d)
% Mass, damping and stiffness matrices of the cable-absorber structure, Eq. (A.1)
w2 = c.w1^2;
if strcmp(d.kind, 'bare')
    M = 1;  C = c.zc;  K = w2;  return
end
p = c.phi(d.xa);  mu = d.mua;  b2 = d.beta^2*w2;
if strcmp(d.kind, 'tmd')
    M = eye(2);
    C = [c.zc 0; 0 0] + 2*d.za*d.beta*c.w1*[mu*p^2 -mu*p; -p 1];
    K = [w2 + mu*b2*p^2, -mu*b2*p; -b2*p, b2];
else
    eb = d.delta*d.eta^2;                                  % k_b/k_a
    M = [1 0 0; 0 1 0; p -1 1];
    C = diag([c.zc 0 kappa(c, d)]);
    K = [w2 + mu*b2*p^2, -mu*b2*p, -mu*b2*p*eb; -b2*p, b2, eb*b2; 0, 0, d.eta^2*b2];
end
end

function k = kappa(c, d)
k = d.delta*d.eta^2*d.beta*c.w1/(2*d.za);
end

function [s, R] = modes(c, d)
% Eigenvalues s_k (upper half plane) and residues R_k of the structure, coupling exact
[M, C, K] = matrices(c, d);
n = size(M, 1);  I = eye(n);  Z = zeros(n);
A = [Z I; -M\K, -M\C];
[V, D] = eig(A);  s = diag(D);
e = [zeros(n, 1); M\I(:, 1)];
R = V(1, :).' .* (V\e);
up = imag(s) > 0;  s = s(up);  R = R(up);
[~, i] = sort(imag(s));  s = s(i);  R = R(i);
end

%% FUNCTIONS   NORMAL FORM (Part 4)
function P = steady(c, s, R, Om)
% Periodic responses of the normal form. For a given response frequency Om the frequency
% ratio r is single valued, so that the whole response curve, folds included, is obtained
% by a Newton iteration on (omega_f, a_w) without continuation in r.
Om = Om(:).';  K = numel(s);
if size(R, 2) == 1, R = repmat(R, 1, numel(Om)); end
g  = R ./ (1i*repmat(Om, K, 1) - repmat(s, 1, numel(Om)));
wf = Om - 0.5*c.N*c.M*Om.^3.*real(sum(g, 1));              % leading-order starting point
aw = sqrt(max(1 - c.N*c.M*wf.^2.*imag(sum(g, 1))/c.gam, 0.05)/c.d1);
for it = 1:40
    f  = wake_residual(c, s, R, g, Om, wf, aw);
    hw = 1e-6;  ha = 1e-6;
    fw = (wake_residual(c, s, R, g, Om, wf+hw, aw) - wake_residual(c, s, R, g, Om, wf-hw, aw))/(2*hw);
    fa = (wake_residual(c, s, R, g, Om, wf, aw+ha) - wake_residual(c, s, R, g, Om, wf, aw-ha))/(2*ha);
    dt = real(fw).*imag(fa) - real(fa).*imag(fw);
    dw = -( real(f).*imag(fa) - real(fa).*imag(f))./dt;
    da = -(-real(f).*imag(fw) + real(fw).*imag(f))./dt;
    da = max(min(da, 0.3*aw), -0.3*aw);
    wf = wf + dw;  aw = aw + da;
    if max(abs(dw)) < 1e-11 && max(abs(da)) < 1e-10, break; end
end
[f, A, S] = wake_residual(c, s, R, g, Om, wf, aw);
P.r  = wf/c.w1;                                            % frequency ratio
P.Om = Om/c.w1;                                            % response frequency / omega_1
P.a  = 2*abs(S - 0.5i*c.M*wf.*aw.*sum(conj(R), 1));        % cable amplitude, Eq. (45)
P.aw = aw;  P.A = A;  P.err = max(abs(f));
P.drdO = gradient(P.r)./gradient(P.Om);                    % vanishes at the folds
end

function [f, A, S] = wake_residual(c, s, R, g, Om, wf, aw)
% Wake equation of the normal form at a steady state, divided by the wake amplitude
G  = sum(g, 1);
Gm = -3*c.L3 + 2i*c.L2^2./(3*wf).*sum(3*R - 7*conj(R), 1);
F0 = c.M*wf.^2.*aw;  S = G.*F0;
for i = 1:25, S = G.*F0./(1 - G.*Gm.*abs(S).^2); end
A  = g.*repmat(S./G, numel(s), 1);
f  = wake_rate(c, s, R, A, S, aw, wf)./aw - 1i*(Om - wf);
end

function dA = wake_rate(c, s, R, A, S, aw, wf)
% dA_w/dtau, first and second orders, Eqs. (44) and (A.9)
g = c.gam;  d1 = c.d1;  N = c.N;  ac = conj(aw);
h = repmat(s, 1, numel(wf)) - 1i*repmat(wf, numel(s), 1);
dA = 0.5*g*wf.*aw.*(1 - d1*aw.*ac) + 0.5i*N*wf.*S ...
   - 1i*g^2*wf/8.*aw + 1i*g^2*d1*wf/2.*aw.^2.*ac - 7i*g^2*d1^2*wf/16.*aw.^3.*ac.^2 ...
   + N*sum(0.75*h.*A, 1) + N*g*wf/8.*S + c.M*wf.^2*N/4.*sum(3*R + conj(R), 1).*aw ...
   + g*d1*wf*N/8.*aw.^2.*conj(S) - g*d1*wf*N/4.*aw.*ac.*S;
end

function a = weak_coupling(c, d, r)
% Cable amplitude of an IDVA when the coupling between the cable, the mass and the series
% branch is treated as weak: second-order multiple scales about the uncoupled frequencies
% (grey curve of Fig. 5). Unknowns: complex amplitudes of the cable, the mass and the series
% branch, real amplitude of the wake, and response frequency.
a = zeros(size(r));
x = [zeros(6, 1); 1/sqrt(c.d1); -c.gam^2*c.w1/16];
for j = 1:numel(r)
    for it = 1:60
        f = weak_flow(c, d, r(j), x);  J = zeros(8);
        for i = 1:8
            h = 1e-7*max(abs(x(i)), 1e-4);  e = zeros(8, 1);  e(i) = h;
            J(:, i) = (weak_flow(c, d, r(j), x+e) - weak_flow(c, d, r(j), x-e))/(2*h);
        end
        dx = -J\f;  x = x + dx;
        if norm(dx) < 1e-11, break; end
    end
    a(j) = 2*abs(x(1) + 1i*x(2));
end
end

function f = weak_flow(c, d, r, x)
A1 = x(1) + 1i*x(2);  A3 = x(3) + 1i*x(4);  A4 = x(5) + 1i*x(6);  A2 = x(7);  nu = x(8);
p  = c.phi(d.xa);  eb = d.delta*d.eta^2;
wc = c.w1*sqrt(1 + d.mua*d.beta^2*p^2);  wf = c.w1*r;  wa = d.beta*c.w1;  wz = d.eta*wa;
s1 = wf - wc;  s2 = wa - wc;  s3 = wz - wc;
b13 = c.L2;  b14 = c.L3;  b15 = d.mua*wa^2*p;  b16 = eb*b15;  b17 = c.M*wf^2;
b21 = -c.gam*wf;  b22 = c.gam*c.d1*wf;  b23 = c.N;  b32 = -wa^2*p;  b33 = eb*wa^2;
b41 = kappa(c, d);  b42 = -1;  b43 = p;
A2c = A2*A2;                                               % A_2 times its conjugate
D1 = [ (b15*A3 + b17*A2)/(2i*wc)                           % first solvability conditions
      -0.5*A2*(b21 + b22*A2c) + 1i*b23*wc^2/(2*wf)*A1
       1i*b32/(2*wa)*A1
      -0.5*b41*A4 - 1i/(2*wz)*(b43*wc^2*A1 + b42*wa^2*A3) ];
D2 = [ -(1i*c.zc*wc + b15*b32/(4*wa*wc) + b17*b23*wc/(4*wf))*A1 ...
       + (10*b13^2 - 9*b14*wc^2)/(3*wc^2)*A1*abs(A1)^2 - b17*(2*s1 + 1i*b21)/(4*wc)*A2 ...
       - 1i*b17*b22/(4*wc)*A2c*A2 - b15*s2/(2*wc)*A3 + b16*A4
       -b23*wc^2*(2*s1 + 1i*b21)/(4*wf)*A1 + (b21^2*wf + b17*b23*(4*wf - wc))/(4*wf)*A2 ...
       + b15*b23*(4*wf - wc)/(4*wf)*A3 + b21*b22*A2c*A2 - 1i*b22*b23*wc^2/(2*wf)*A1*A2c ...
       + b22^2*(27*wc^2 + 12*wc*wf - 11*wf^2)/(4*(9*wc^2 - wf^2))*A2c^2*A2 ...
       + 1i*b22*b23*wc^2/(4*wf)*A2^2*conj(A1)
       -b32*s2/(2*wa)*A1 - b17*b32/(4*wa*wc)*A2 - b15*b32/(4*wa*wc)*A3 - b33*A4
       (b32*b42*(4*wz - wa) + 1i*b41*b43*wc^2 + 2*b43*wc^2*s3)/(4*wz)*A1 ...
       + b17*b43*(wc - 4*wz)/(4*wz)*A2 + b41^2/4*A4 ...
       + (b15*b43*(wc - 4*wz) + 1i*b41*b42*wa^2 + 2*b42*wa^2*(s3 - s2))/(4*wz)*A3 ];
w  = [wc; wf; wa; wz];  A = [A1; A2; A3; A4];
z  = D1 + D2./(2i*w) + 1i*([0; s1; s2; s3] - s1 - nu).*A;  % steady in the rotating frame
f  = [real(z); imag(z)];
end

function st = stable(c, s, R, P)
% Stability from the eigenvalues of the Jacobian of the modulation equations; the zero
% eigenvalue due to the arbitrary phase is disregarded.
K = numel(s);  n = numel(P.r);  st = false(1, n);
for j = 1:n
    wf = P.r(j)*c.w1;  nu = P.Om(j)*c.w1 - wf;
    x0 = [P.A(:, j); P.aw(j)];  y0 = [real(x0); imag(x0)];
    J  = zeros(2*K + 2);
    for i = 1:2*K+2
        h = 1e-6*max(abs(y0(i)), 1e-4*max(abs(y0)) + 1e-9);
        e = zeros(2*K+2, 1);  e(i) = h;
        J(:, i) = (flow(c, s, R, wf, nu, y0+e) - flow(c, s, R, wf, nu, y0-e))/(2*h);
    end
    ev = eig(J);  [~, i0] = min(abs(ev));  ev(i0) = [];
    st(j) = all(real(ev) < 0);
end
end

function v = flow(c, s, R, wf, nu, y)
% Modulation equations, Eqs. (44), in the frame rotating at nu, in real form
K  = numel(s);
x  = y(1:K+1) + 1i*y(K+2:end);  A = x(1:K);  aw = x(K+1);  S = sum(A);
Gm = -3*c.L3 + 2i*c.L2^2/(3*wf)*sum(3*R - 7*conj(R));
dA = (s - 1i*wf).*A + R*(c.M*wf^2*aw + Gm*S^2*conj(S));
dx = [dA; wake_rate(c, s, R, A, S, aw, wf)] - 1i*nu*x;
v  = [real(dx); imag(dx)];
end

%% FUNCTIONS   RESPONSE CURVES, FOLDS AND CUSPS (Part 5)
function P = curve(c, d, rng, n)
% Response curve of a device over the band rng of response frequencies
if nargin < 4, n = 1200; end
[s, R] = modes(c, d);
P = steady(c, s, R, c.w1*linspace(rng(1), rng(2), n));
end

function st = stability(c, d, P)
% Stability of the points of a response curve
[s, R] = modes(c, d);  st = stable(c, s, R, P);
end

function a = peak(c, d, rng)
% Largest stable amplitude over the lock-in band
if nargin < 3, rng = [0.90 1.12]; end
P = curve(c, d, rng, 3000);  a = max(P.a(P.drdO > 0));
end

function d = detune(d, name, f)
% Multiply one parameter of the device by f. The damping coefficient of a detuned device is
% kept consistent with the definitions of Eq. (16), all other parameters being unchanged.
d.(name) = f*d.(name);
end

function [g, a, r] = cusp_measure(c, d, rng)
% Smallest slope dr/dOmega along the response curve: positive without folds, zero at a cusp
if nargin < 3, rng = [0.90 1.12]; end
P = curve(c, d, rng, 1800);  i = 3:numel(P.r)-2;  [~, k] = min(P.drdO(i));  k = i(k);
h = 4*(P.Om(2) - P.Om(1));
P = curve(c, d, P.Om(k) + [-h h], 81);  [g, k] = min(P.drdO(3:end-2));  k = k + 2;
a = P.a(k);  r = P.r(k);
end

function f = cusps(c, d, name)
% Detuning factors of one parameter at which the first folds appear, below and above one
rng = [0.90 1.12];
if ~strcmp(d.kind, 'bare')
    w = 1.7*sqrt(d.mua*c.phi(d.xa)^2);  rng = [min(0.90, 1 - w - 0.05), max(1.12, 1 + w + 0.07)];
end
f = nan(1, 2);  sg = [-1 1];
G = @(x) cusp_measure(c, detune(d, name, x), rng);
for j = 1:2
    x0 = 1;  h = 0.01;
    while abs(x0 - 1) < 0.8
        x1 = x0 + sg(j)*h;
        if G(x1) < 0, f(j) = fzero(G, sort([x0 x1]), optimset('TolX', 1e-7));  break; end
        x0 = x1;  h = min(1.25*h, 0.03);
    end
end
end

function [r, f] = folds(c, d, name, fs, rng)
% Frequency ratios of all the folds for the detuning factors fs
r = [];  f = [];
for x = fs
    P = curve(c, detune(d, name, x), rng, 5000);
    g = P.drdO;  i = find(g(1:end-1).*g(2:end) < 0);
    r = [r, P.r(i)];  f = [f, x*ones(1, numel(i))]; %#ok<AGROW>
end
end

function e = fold_pair(c, d, rc)
% [r_U r_L a_U a_L] of the pair of folds nearest to r = rc
P = curve(c, d, [0.98 1.035], 12000);
g = P.drdO;  i = find(g(1:end-1).*g(2:end) < 0);
[~, k] = sort(abs(P.r(i) - rc));  i = i(k(1:2));
[~, k] = sort(P.a(i), 'descend');  i = i(k);
e = [P.r(i), P.a(i)];
end

function Q = detuning_map(c, d, fe, fb)
% Fold measure and worst stable amplitude over the (eta, beta) plane
Q.fe = fe;  Q.fb = fb;  Q.g = zeros(numel(fb), numel(fe));  Q.a = Q.g;
for i = 1:numel(fb)
    for j = 1:numel(fe)
        P = curve(c, detune(detune(d, 'beta', fb(i)), 'eta', fe(j)), [0.90 1.12], 2500);
        Q.g(i, j) = min(P.drdO(3:end-2));  Q.a(i, j) = max(P.a(P.drdO > 0));
    end
end
end

%% FUNCTIONS   DIRECT INTEGRATION (Parts 3 to 5)
function dy = rom(~, y, c, Mi, C, K, wf)
% Reduced-order model, Eqs. (24) to (27) and (29)-(30); state [x; dx; z; dz]
n = numel(y)/2 - 1;  x = y(1:n);  v = y(n+1:2*n);  z = y(2*n+1);  dz = y(2*n+2);
f = -C*v - K*x;  f(1) = f(1) + c.M*wf^2*z - c.L2*x(1)^2 - c.L3*x(1)^3;
a = Mi*f;
dy = [v; a; dz; -wf^2*z - c.gam*wf*(c.d1*z^2 - 1)*dz + c.N*a(1)];
end

function [a, y] = settle(c, d, r, y, tol, nblock)
% Integrates until the amplitude drifts by less than tol over three successive blocks of 40 cycles
[M, C, K] = matrices(c, d);  Mi = inv(M);  wf = r*c.w1;  T = 2*pi/wf;
opt = odeset('RelTol', 1e-7, 'AbsTol', 1e-9);
if tol < 1e-4, opt = odeset('RelTol', 1e-10, 'AbsTol', 1e-13); end
a = 0;  ok = 0;
for b = 1:nblock
    [~, Y] = ode113(@(t, y) rom(t, y, c, Mi, C, K, wf), [0 32*T 36*T], y, opt);  y = Y(end, :)';
    [~, Y] = ode113(@(t, y) rom(t, y, c, Mi, C, K, wf), linspace(0, 4*T, 2401), y, opt);  y = Y(end, :)';
    a0 = a;  a = (max(Y(:, 1)) - min(Y(:, 1)))/2;
    ok = (ok + 1)*(abs(a - a0) < tol*a);
    if ok == 3, break; end
end
end

function a = integrated_peak(c, d)
% Peak amplitude from direct integration, started from the periodic response of the normal form
P = curve(c, d, [0.90 1.12], 3000);  P.a(P.drdO <= 0) = 0;  [~, k] = max(P.a);
[M, C, K] = matrices(c, d);  Om = P.Om(k)*c.w1;  n = size(M, 1);
x = (K - Om^2*M + 1i*Om*C)\[1; zeros(n-1, 1)];
x = x/x(1)*sum(P.A(:, k))*2;  z = 2*P.aw(k);                % the wake phase is the reference
y = [real(x); real(1i*Om*x); z; 0];
a = settle(c, d, P.r(k), y, 1e-5, 60);
end

function W = sweep(c, d, r)
% Forward and backward sweeps, each value of r starting from the state of the previous one
n = size(matrices(c, d), 1);  y = [zeros(2*n, 1); 2/sqrt(c.d1); 0];
W.r = r;  W.up = zeros(size(r));  W.down = W.up;
for i = 1:numel(r),       [W.up(i),   y] = settle(c, d, r(i), y, 5e-4, 80); end
for i = numel(r):-1:1,    [W.down(i), y] = settle(c, d, r(i), y, 5e-4, 80); end
end

function D = accurate_response(c, d, r)
% Tightly converged amplitudes for the validation of Fig. 5
n = size(matrices(c, d), 1);  y = [zeros(2*n, 1); 2/sqrt(c.d1); 0];
D.r = r;  D.a = zeros(size(r));
for i = 1:numel(r), [D.a(i), y] = settle(c, d, r(i), y, 1e-6, 40); end
end


%% FUNCTIONS   OPTIMAL DESIGN (Parts 3 and 6)
function [d, J] = optimise(c, kind, mu, model, delta)
% Min-max design for the effective mass ratio mu. model = 'linear' or 'normal form'.
% If delta is given, the inertance is fixed. The device is placed at x_a = 0.05.
xa = 0.05;  mua = mu/c.phi(xa)^2;  q = sqrt(mu);
if strcmp(kind, 'tmd')
    make = @(x) device('tmd', mua, xa, 1 - 0.5*mu + q*x(1), sqrt(3*mu/8)*exp(x(2)));   x = [0 0];
elseif nargin < 5
    make = @(x) device('idva', mua, xa, 1 - 0.19*mu + q*x(1), 1 + 0.5*mu + q*x(2), ...
                       0.89*sqrt(3*mu/8)*exp(x(3)), 2.43*mu*exp(x(4)));                x = [0 0 0 0];
else
    f = delta/(2.43*mu);
    make = @(x) device('idva', mua, xa, 1 - 0.19*mu + q*x(1), 1 + 0.5*mu + q*x(2), ...
                       0.89*sqrt(3*mu/8)*exp(x(3)), delta);                            x = [0 0 log(f)/2];
end
Om = linspace(1 - 1.9*q - 0.01, 1 + 2.1*q + 0.01, 400);
opt = optimset('TolX', 1e-7, 'TolFun', 1e-9, 'MaxFunEvals', 4000, 'MaxIter', 4000);
for p = [30 100 400 1600 1600]                             % smooth approximations of the maximum
    x = fminsearch(@(x) pnorm(amplitude(c, make(x), Om, model), p), x, opt);
end
d = make(x);  J = max(amplitude(c, d, linspace(Om(1), Om(end), 6000), model));
end

function v = pnorm(a, p)
m = max(a);  v = log(m) + log(mean((a/m).^p))/p;
end

function a = amplitude(c, d, Om, model)
if any(structfun(@(v) isnumeric(v) && v <= 0, d)), a = 1e3*ones(size(Om)); return; end
[s, R] = modes(c, d);
if strcmp(model, 'linear')                                 % lift of the free wake, Eq. (52)
    w = 1i*c.w1*Om;  H = zeros(size(w));
    for k = 1:numel(s), H = H + R(k)./(w - s(k)) + conj(R(k))./(w - conj(s(k))); end
    a = 2*c.M*c.w1^2/sqrt(c.d1)*Om.^2.*abs(H);
else
    P = steady(c, s, R, c.w1*Om);  a = P.a;
end
end

function F = design_family(c)
% Optimal designs over the range of effective mass ratios (Figs. 4 and 13)
F.mu = logspace(log10(2.6e-4), log10(0.068), 15);
n = numel(F.mu);  F.lin = zeros(n, 4);  F.nl = F.lin;  F.peak = zeros(1, n);  F.peakT = F.peak;
for i = 1:n
    d = optimise(c, 'idva', F.mu(i), 'linear');             F.lin(i, :) = [d.beta d.eta d.za d.delta];
    [d, F.peak(i)] = optimise(c, 'idva', F.mu(i), 'normal form');  F.nl(i, :) = [d.beta d.eta d.za d.delta];
    [~, F.peakT(i)] = optimise(c, 'tmd', F.mu(i), 'normal form');
    fprintf('design %d of %d\n', i, n);
end
end

function Q = inertance_study(c, o, t, f)
% Best design and beta tolerance for a fixed inertance (Fig. 14); o and t: optimal IDVA and TMD
mu = o.mua*c.phi(o.xa)^2;  a0 = peak(c, o);
Q.f = f;
for i = 1:numel(f)
    if f(i) == 1, d = o; J = a0; else, [d, J] = optimise(c, 'idva', mu, 'normal form', f(i)*o.delta); end
    Q.peak(i) = J/a0;  Q.tol(i) = 100*min(abs(cusps(c, d, 'beta') - 1));
end
Q.peakT = peak(c, t)/a0;  Q.tolT = 100*min(abs(cusps(c, t, 'beta') - 1));
end

%% FUNCTIONS   HIGHER CABLE MODES (Part 6)
function [w, ph, I] = cable_modes(c, xa, n)
% Frequencies, values at x_a and integrals of the first n modes, Eqs. (18) to (20)
w = zeros(n, 1);  ph = w;  I = w;
for k = 1:n
    if mod(k, 2) == 0
        w(k) = k*pi;  ph(k) = sqrt(2)*sin(k*pi*xa);
    else
        w(k) = irvine_root(c.lam2, (k + 1)/2);
        f = @(x) 1 - cos(w(k)*x) - tan(w(k)/2)*sin(w(k)*x);
        q = sqrt(quadgk(@(x) f(x).^2, 0, 1, 'MaxIntervalCount', 5000));
        ph(k) = f(xa)/q;  I(k) = quadgk(f, 0, 1, 'MaxIntervalCount', 5000)/q;
    end
end
s = sign(ph(1));  ph(1) = s*ph(1);  I(1) = s*I(1);
end

function cr = residual_compliance(c, xa, truncated)
% Compliance of the modes n >= 2 at the attachment, Eq. (57) at Omega = omega_1. Beyond the
% 80th mode the sag no longer matters and the modes of a taut string are used.
[w, ph] = cable_modes(c, xa, 80);  n = 81:20000;
cr = sum(ph(2:end).^2./(w(2:end).^2 - w(1)^2));
if nargin < 3, cr = cr + sum(2*sin(n*pi*xa).^2./((n*pi).^2 - w(1)^2)); end
end

function [eh, pre] = higher_modes(c, d, varargin)
% Parameter eps_h and pre-tuned device, Eq. (59); a third argument stops the sum at 80 modes
eh = d.mua*d.beta^2*c.w1^2*residual_compliance(c, d.xa, varargin{:});  q = 1 - eh;
pre = device('idva', d.mua, d.xa, d.beta/q^0.5, d.eta*q^0.5, d.za/q^1.5, d.delta/q^2);
end

function e = equivalent(c, d)
% Single-mode device equivalent to the device d on the full cable, Eq. (58)
q  = 1 + residual_compliance(c, d.xa)*d.mua*d.beta^2*c.w1^2;
b  = d.beta/sqrt(q);  eb = d.delta*d.eta^2/q;  et = d.eta*d.beta/b;
e  = device('idva', d.mua, d.xa, b, et, eb*b*c.w1/(2*kappa(c, d)), eb/et^2);
end

function D = full_cable(c, dev, r, n)
% Direct integration of the cable with n modes, the lift being distributed as the first mode.
% All the values of r and both devices are integrated together by a fixed-step Runge-Kutta scheme.
nr = numel(r);  nd = numel(dev);  D.r = r;  D.a = zeros(nd, nr);
[w, ph, I] = cable_modes(c, dev{1}.xa, n);
G1 = 8*c.bD*I;  k0 = 8*c.bD*c.alpha;                       % int(y' phi'); int(phi_m' phi_n') below
prm.wf = repmat(r*c.w1, 1, nd);  col = numel(prm.wf);
for v = {'mua', 'beta', 'eta', 'delta'}
    prm.(v{1}) = reshape(repmat(cellfun(@(d) d.(v{1}), dev), nr, 1), 1, []);
end
prm.kap = reshape(repmat(cellfun(@(d) kappa(c, d), dev), nr, 1), 1, []);
prm.b2 = prm.beta.^2*c.w1^2;  prm.eb = prm.delta.*prm.eta.^2;
y  = zeros(2*n + 6, col);                                  % q, dq, z, dz, v_a, dv_a, u, du
for j = 1:nd                                               % start close to the steady state
    P = curve(c, equivalent(c, dev{j}), [0.93 1.08]);  aw = interp1(P.r, P.aw, r);  Om = c.w1*interp1(P.r, P.Om, r);
    for i = 1:nr, y(:, (j-1)*nr + i) = linear_state(c, dev{j}, w, ph, Om(i), r(i), 2*aw(i)); end
end
h = 2.2/w(end);  T = 2*pi/c.w1;  N1 = ceil(400*T/h);  N2 = ceil(6*T/h);
hi = -inf(1, col);  lo = -hi;
f = @(y) full_rhs(c, prm, w, ph, G1, k0, I, n, y);
for i = 1:N1 + N2
    k1 = f(y);  k2 = f(y + h/2*k1);  k3 = f(y + h/2*k2);  k4 = f(y + h*k3);
    y = y + h/6*(k1 + 2*k2 + 2*k3 + k4);
    if i > N1, hi = max(hi, y(1, :));  lo = min(lo, y(1, :)); end
end
D.a = reshape((hi - lo)/2, nr, nd)';
end

function dy = full_rhs(c, p, w, ph, G1, k0, I, n, y)
q = y(1:n, :);  dq = y(n+1:2*n, :);  o = 2*n;
z = y(o+1, :);  dz = y(o+2, :);  va = y(o+3, :);  dva = y(o+4, :);  u = y(o+5, :);  du = y(o+6, :);
vx = ph'*q;  F = p.mua.*p.b2.*((va - vx) + p.eb.*u);       % device force, Eq. (14)
w2q = bsxfun(@times, w.^2, q);  t = I'*q;
Gq = w2q - c.lam2*I*t;                                     % matrix int(phi_m' phi_n') times q
s2 = sum(q.*Gq, 1);  s1 = G1'*q;
ddq = -c.zc*dq - w2q + ph*F - c.alpha*(bsxfun(@times, s1, Gq) + 0.5*bsxfun(@times, s2, bsxfun(@plus, G1, Gq)));
ddq(1, :) = ddq(1, :) + c.M*p.wf.^2.*z;
ddz = -p.wf.^2.*z - c.gam*p.wf.*(c.d1*z.^2 - 1).*dz + c.N*ddq(1, :);
ddv = -p.b2.*((va - vx) + p.eb.*u);
ddu = -p.kap.*du - p.eta.^2.*p.b2.*u + ddv - ph'*ddq;
dy = [dq; ddq; dz; ddz; dva; ddv; du; ddu];
end

function y = linear_state(c, d, w, ph, Om, r, za)
% State at time zero of the harmonic response to a wake of amplitude za
b2 = d.beta^2*c.w1^2;  eb = d.delta*d.eta^2;  k = kappa(c, d);
A = [b2 - Om^2, eb*b2; Om^2, d.eta^2*b2 - Om^2 + 1i*Om*k];
x = A\[b2; Om^2];  Z = d.mua*b2*((x(1) - 1) + eb*x(2));     % force per unit displacement
g = ph./(w.^2 - Om^2 + 1i*Om*c.zc);
f0 = c.M*(r*c.w1)^2*za/(w(1)^2 - Om^2 + 1i*Om*c.zc);
vx = ph(1)*f0/(1 - Z*(ph'*g));  q = g*Z*vx;  q(1) = q(1) + f0;
j = 1i*Om;  s = [q; j*q; za; j*za; x(1)*vx; j*x(1)*vx; x(2)*vx; j*x(2)*vx];
y = real(s);
end

%% FUNCTIONS   PLOTTING
function S = setup()
% Folders, colours and house style
root = '';
try
    root = fileparts(matlab.desktop.editor.getActiveFilename);
catch
end
if isempty(root), root = pwd; end
S.out = fullfile(root, 'Figures');  S.data = fullfile(S.out, 'data');
if ~exist(S.data, 'dir'), mkdir(S.data); end
S.red = [0.80 0.36 0.32];  S.grey = [0.60 0.60 0.60];  S.dgrey = [0.45 0.45 0.45];  S.fs = 9;
set(groot, 'defaultTextInterpreter', 'latex', 'defaultAxesTickLabelInterpreter', 'latex', ...
    'defaultLegendInterpreter', 'latex', 'defaultAxesFontSize', S.fs, 'defaultTextFontSize', S.fs, ...
    'defaultAxesLineWidth', 0.6, 'defaultLineLineWidth', 1.1);
end

function Q = cached(S, name, fun)
% Loads the results of a slow computation, or computes and saves them
file = fullfile(S.data, [name '.mat']);
if exist(file, 'file') && ~S.recompute
    L = load(file);  Q = L.Q;
else
    fprintf('Computing %s ...\n', name);  tic;  Q = fun();  save(file, 'Q');  fprintf('done in %.0f s\n', toc);
end
end

function fig = newfig(w, h)
fig = figure('Units', 'centimeters', 'Position', [2 2 w h], 'Color', 'w', ...
    'PaperUnits', 'centimeters', 'PaperSize', [w h], 'PaperPosition', [0 0 w h]);
end

function ax = panel(pos, label)
ax = axes('Position', pos, 'Box', 'on', 'TickDir', 'in', 'NextPlot', 'add');
if nargin > 1
    text(ax, 0.97, 0.95, label, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
end
end

function branch(ax, P, st, k, col, lw)
% Response curve with its stable parts solid and its unstable parts dashed
ys = k*P.a;  yu = ys;  ys(~st) = NaN;
in = st & [true, st(1:end-1)] & [st(2:end), true];  yu(in) = NaN;
plot(ax, P.r, ys, '-', 'Color', col, 'LineWidth', lw);
plot(ax, P.r, yu, '--', 'Color', col, 'LineWidth', lw);
end

function detuning_panel(S, c, d, name, mid, far, fc, W, pos, ttl, xl, yl, at)
% One panel of Figs. 6 and 7. The rows of at are the positions (r, a) of the labels of the two
% curves mid, of the curve far, of the optimum and of the cusp.
ax = panel(pos);  set(ax, 'YScale', 'log');  title(ax, ttl);  rng = [0.93 1.08];
b = device('bare');  P = curve(c, b, rng, 1500);  branch(ax, P, stability(c, b, P), 1, S.grey, 1);
for f = [1 mid far]
    x = detune(d, name, f);  j = find([mid far] == f);  P = curve(c, x, rng, 2000);
    branch(ax, P, stability(c, x, P), 1, 'k', 0.9 + 0.5*(f == far || f == 1));
    if f ~= 1, text(ax, at(j, 1), at(j, 2), sprintf('%.2f', f), 'FontSize', 7.5, 'HorizontalAlignment', 'center'); end
end
x = detune(d, name, fc);  P = curve(c, x, rng, 2000);  plot(ax, P.r, P.a, 'Color', S.red, 'LineWidth', 1.8);
[~, a, r] = cusp_measure(c, x);
plot(ax, r, a, 'o', 'Color', S.red, 'MarkerFaceColor', 'w', 'MarkerSize', 6);
text(ax, at(5, 1), at(5, 2), {'cusp', sprintf('%.3f', fc)}, 'Color', S.red, 'HorizontalAlignment', 'center', 'FontSize', 8);
plot(ax, W.r, W.up,   'k>', 'MarkerSize', 3, 'MarkerFaceColor', 'w');
plot(ax, W.r, W.down, 'k<', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
text(ax, at(4, 1), at(4, 2), 'optimum', 'HorizontalAlignment', 'center', 'FontSize', 8);
text(ax, 1.004, 1.55e-2, 'bare cable', 'Color', S.dgrey, 'HorizontalAlignment', 'center', 'FontSize', 8);
set(ax, 'XLim', xl, 'YLim', yl);  xlabel(ax, '$r$');
if pos(1) < 0.3, ylabel(ax, 'Modal amplitude $a$'); end
end

function mark_cusps(S, c, d, name, f, ax)
for x = f
    [~, ~, r] = cusp_measure(c, detune(d, name, x));
    plot(ax, r, x, 'o', 'Color', S.red, 'MarkerFaceColor', 'w', 'MarkerSize', 5);
    text(ax, r - 0.002, x + 0.03*(strcmp(name, 'eta') && x < 1), sprintf('%.3f', x), 'Color', S.red, 'HorizontalAlignment', 'right', 'FontSize', 8);
end
end

function y = sag_shape(l2, k, x)
w = irvine_root(l2, k);  y = 1 - cos(w*x) - tan(w/2)*sin(w*x);  [~, i] = max(abs(y));  y = y/y(i);
end

function mode_sketch(ax, x0, y0, x, y, col)
% Small mode shape centred at (x0, y0) of the axes ax
plot(ax, x0 + 15*(x - 0.5), y0 + 0*x, 'Color', [0.7 0.7 0.7], 'LineWidth', 0.5);
plot(ax, x0 + 15*(x - 0.5), y0 + 0.75*y, 'Color', col, 'LineWidth', 1);
end

function response_sketch(pos, c1, c2, label)
% Schematic response c1 = c2*x - x^3 with its equilibria at a given wind speed
a = axes('Position', pos, 'NextPlot', 'add', 'Visible', 'off');
x = linspace(-1.6, 1.6, 401);  st = 3*x.^2 >= c2;
branch(a, struct('r', c2*x - x.^3, 'a', x), st, 1, 'k', 1);
plot(a, c1*[1 1], [-1.7 1.7], ':', 'Color', [0.6 0.6 0.6]);
q = roots([1 0 -c2 c1]);  q = real(q(abs(imag(q)) < 1e-4));
if c2 == 0, q = 0; end
for v = q(:)'
    if abs(3*v^2 - c2) < 1e-2, f = [0.6 0.6 0.6]; elseif 3*v^2 > c2, f = 'k'; else, f = 'w'; end
    plot(a, c1, v, 'ko', 'MarkerFaceColor', f, 'MarkerSize', 3.5);
end
set(a, 'XLim', [-1.2 1.2], 'YLim', [-1.7 2.2]);
text(a, c1, 1.75, label, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end

function savefigure(fig, S, name)
savefig(fig, fullfile(S.out, [name '.fig']));
exportgraphics(fig, fullfile(S.out, [name '.png']), 'Resolution', 600);
fprintf('Saved %s in %s\n', name, S.out);
end
