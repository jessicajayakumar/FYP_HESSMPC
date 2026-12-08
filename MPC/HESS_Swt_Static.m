
%% HESS Switching Validation - Static Response

clear;
clc;
close all;

% Load parameters

p = HESS_Parameters();

dt = 0.01;

% Initialise states

SOC_init = p.SOC_init;

Vbat_init = interp1( ...
    p.SOC_map, ...
    p.OCV_pack_map, ...
    SOC_init, 'linear');

Vsc_init = ones(p.Ns,p.Np) ...
    * Vbat_init / p.Ns;

x0 = [SOC_init; Vsc_init(:)];

%%Load demand

Iload = 2;

% Define switching test cases
% Columns represent bypassed modules in each branch

TestCases = [
    0 0;
    1 0;
    1 1;
    2 0;
    2 2;
    3 0;
    3 3
];

Ntests = size(TestCases,1);

% Preallocate results

Vbus = zeros(Ntests,1);
Ibat = zeros(Ntests,1);
Ibranch = zeros(Ntests,p.Np);

Vbranch = zeros(Ntests,p.Np);
Rbranch = zeros(Ntests,p.Np);

Ploss = zeros(Ntests,1);
Ploss_bat = zeros(Ntests,1);
Ploss_sc = zeros(Ntests,1);

KCLerr = zeros(Ntests,1);
PowerErr = zeros(Ntests,1);

Violation = false(Ntests,1);

% Evaluate switching configurations

for k = 1:Ntests

    % Start with all modules inserted

    S = ones(p.Ns,p.Np);

    % Apply bypass configuration

    for j = 1:p.Np

        Nbypass = TestCases(k,j);

        S(1:Nbypass,j) = 0;

    end

    % Evaluate model using identical initial states

    [~,y] = HESS_Model(x0,S,Iload,p,dt);

    % Store results

    Vbus(k) = y.Vbus;
    Ibat(k) = y.Ibat;
    Ibranch(k,:) = y.Ibranch.';

    Vbranch(k,:) = y.Vbranch.';
    Rbranch(k,:) = y.Rbranch.';

    Ploss(k) = y.Ploss;
    Ploss_bat(k) = y.Ploss_bat;
    Ploss_sc(k) = y.Ploss_sc;

    KCLerr(k) = y.KCLerr;
    PowerErr(k) = y.PowerErr;

    Violation(k) = y.LimitViolation;

end

%% Generate results table

Results = table( ...
    TestCases(:,1), ...
    TestCases(:,2), ...
    Vbus, ...
    Ibat, ...
    Ibranch(:,1), ...
    Ibranch(:,2), ...
    Ploss, ...
    Violation, ...
    'VariableNames',{ ...
    'Bypassed_B1', ...
    'Bypassed_B2', ...
    'Vbus_V', ...
    'Ibat_A', ...
    'Isc1_A', ...
    'Isc2_A', ...
    'Ploss_W', ...
    'LimitViolation'});

disp(Results);

% Model verification

fprintf('Maximum KCL error: %.3e A\n', ...
    max(abs(KCLerr)));

fprintf('Maximum power balance error: %.3e W\n', ...
    max(abs(PowerErr)));

% Plot results

Labels = compose('(%d,%d)', ...
    TestCases(:,1),TestCases(:,2));

figure('Name','Static Switching Response');

tiledlayout(2,2);

nexttile;
bar(Vbus);
yline(p.Vbus_min,'r--');
yline(p.Vbus_max,'r--');
xticks(1:Ntests);
xticklabels(Labels);
xlabel('Bypassed modules (B1,B2)');
ylabel('Voltage [V]');
title('DC Bus Voltage');
grid on;

nexttile;
bar([Ibat,Ibranch]);
yline(0,'k-');
xticks(1:Ntests);
xticklabels(Labels);
xlabel('Bypassed modules (B1,B2)');
ylabel('Current [A]');
legend('Battery','SC Branch 1','SC Branch 2');
title('Current Distribution');
grid on;

nexttile;
bar([Ploss_bat,Ploss_sc],'stacked');
xticks(1:Ntests);
xticklabels(Labels);
xlabel('Bypassed modules (B1,B2)');
ylabel('Power Loss [W]');
legend('Battery','SC Bank');
title('Resistive Power Losses');
grid on;

nexttile;
bar(double(Violation));
xticks(1:Ntests);
xticklabels(Labels);
xlabel('Bypassed modules (B1,B2)');
ylabel('Limit Violation');
yticks([0 1]);
ylim([0 1.2]);
title('Operating Feasibility');
grid on;
