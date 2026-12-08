
function [x_next, y] = HESS_Model(x, S, Iload, p, dt)

% Dynamic state info

SOC = x(1);

Vsc = reshape(x(2:end), p.Ns, p.Np);

% Battery characteristics

Vbat_oc = interp1( ...
    p.SOC_map, ...
    p.OCV_pack_map, ...
    SOC, 'linear');

Rbat = interp1( ...
    p.SOC_map, ...
    p.R0_pack_map, ...
    SOC, 'linear');

% 3. SC branch equivalent circuits

Vbranch = sum(S .* Vsc, 1).';

Rbranch = ( ...
    p.Ns * p.Rsw + ...
    p.RESR * sum(S,1)).';

% Calculate conductance

Gbat = 1 / Rbat;

Gbranch = 1 ./ Rbranch;

% Common DC bus voltage

Vbus = ( ...
    Vbat_oc * Gbat + ...
    sum(Vbranch .* Gbranch) ...
    - Iload) / ...
    (Gbat + sum(Gbranch));

% Current distribution

Ibat = (Vbat_oc - Vbus) / Rbat;

Ibranch = (Vbranch - Vbus) ./ Rbranch;

% Individual module currents

Imodule = S .* repmat(Ibranch.', p.Ns, 1);

% State propagation

SOC_next = SOC ...
    - Ibat * dt / (3600*p.Qbat);

Vsc_next = Vsc ...
    - Imodule * dt / p.Csc;

% Assemble updated state vector

x_next = [SOC_next; Vsc_next(:)];

% Electrical outputs

y.SOC = SOC;
y.Vsc = Vsc;

y.Vbat_oc = Vbat_oc;
y.Rbat = Rbat;

y.Vbranch = Vbranch;
y.Rbranch = Rbranch;

y.Vbus = Vbus;
y.Ibat = Ibat;
y.Ibranch = Ibranch;
y.Imodule = Imodule;

% Terminal power calculations

y.Pbat = Vbus * Ibat;

y.Psc = Vbus * sum(Ibranch);

y.Pload = Vbus * Iload;

% Resistive power losses

y.Ploss_bat = Rbat * Ibat^2;

y.Ploss_sc = sum( ...
    Rbranch .* Ibranch.^2);

y.Ploss = y.Ploss_bat + y.Ploss_sc;

% Stored SC energy

y.Esc = sum(0.5 * p.Csc * Vsc(:).^2);

% Model verification

y.KCLerr = Iload - Ibat - sum(Ibranch);

Psource = Vbat_oc * Ibat ...
    + sum(Vbranch .* Ibranch);

y.PowerErr = Psource ...
    - y.Pload - y.Ploss;

% Operating limit monitoring

y.LimitViolation = ...
    SOC < 0 || SOC > 1 || ...
    Vbus < p.Vbus_min || ...
    Vbus > p.Vbus_max || ...
    Ibat > p.Ibat_dis_max || ...
    Ibat < -p.Ibat_ch_max || ...
    any(Ibranch > p.Isc_dis_max) || ...
    any(Ibranch < -p.Isc_ch_max) || ...
    any(Vsc(:) > p.Vsc_max) || ...
    any(Vsc(:) < p.Vsc_min);

% Individual constraint monitoring

y.Limits.SOC = ...
    SOC < 0 || SOC > 1;

y.Limits.BusVoltage = ...
    Vbus < p.Vbus_min || ...
    Vbus > p.Vbus_max;

y.Limits.BatteryDischarge = ...
    Ibat > p.Ibat_dis_max;

y.Limits.BatteryCharge = ...
    Ibat < -p.Ibat_ch_max;

y.Limits.SCDischarge = ...
    any(Ibranch > p.Isc_dis_max);

y.Limits.SCCharge = ...
    any(Ibranch < -p.Isc_ch_max);

y.Limits.SCVoltage = ...
    any(Vsc(:) > p.Vsc_max) || ...
    any(Vsc(:) < p.Vsc_min);

y.Limits.SwitchConfiguration = ...
    any(sum(S,1) < 1) || ...
    any(S(:) ~= 0 & S(:) ~= 1);

end
