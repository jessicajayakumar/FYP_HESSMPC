
function p = HESS_Parameters()

% Load battery parameters

p = Battery_Parameters();

% Supercapacitor parameters

p.Ns = 21;          % Modules per branch
p.Np = 2;           % Parallel branches

p.Csc = 500;        % Module capacitance [F]
p.RESR = 0.005;     % Module ESR [Ohm]
p.Rsw = 0.001;      % Switch resistance [Ohm]

p.Vsc_min = 1.5;
p.Vsc_max = 2.7;

% Operating limits

p.Ibat_dis_max = p.Bat_Np * 6.06;
p.Ibat_ch_max = p.Bat_Np * 0.909;

p.Isc_dis_max = 20;
p.Isc_ch_max = 20;

p.Vbus_min = p.Vbat_min;
p.Vbus_max = p.Vbat_max;

% System dimensions

p.nx = 1 + p.Ns*p.Np;  % Number of states
p.nu = p.Ns*p.Np;      % Number of control inputs
p.nd = 1;              % Number of disturbances

end
