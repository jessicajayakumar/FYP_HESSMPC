
clear;
clc;

p = HESS_Parameters();

dt = 0.01;

%% Initial battery SOC

SOC_init = p.SOC_init;

%% Initial battery OCV

Vbat_init = interp1( ...
    p.SOC_map, ...
    p.OCV_pack_map, ...
    SOC_init, 'linear');

%% Initial SC voltages

Vsc_init = ones(p.Ns,p.Np) ...
    * Vbat_init / p.Ns;

%% Initial state vector

x = [SOC_init; Vsc_init(:)];

%% Switching configuration

S = ones(p.Ns,p.Np);

%% Load demand

Iload = 2;

%% Call model

[x_next, y] = HESS_Model(x, S, Iload, p, dt);

%% Inspect results

disp('Initial battery SOC:');
disp(x(1));

disp('Updated battery SOC:');
disp(x_next(1));

disp('Bus voltage:');
disp(y.Vbus);

disp('Battery current:');
disp(y.Ibat);

disp('SC branch currents:');
disp(y.Ibranch);

disp('KCL residual:');
disp(y.KCLerr);

disp('Power balance residual:');
disp(y.PowerErr);

disp('Operating limit violation:');
disp(y.LimitViolation);

%% Basic validation

assert(numel(x_next) == p.nx);
assert(all(isfinite(x_next)));
assert(abs(y.KCLerr) < 1e-9);
assert(abs(y.PowerErr) < 1e-8);
