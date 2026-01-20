clear; clc;
%% CONSTANTS
k = 2.5;    
F = 10;                % kmol/s
T_F = 90+273;          % K
x_F = 0.25;
A = 1;                 % m2
VT = 5;                % m3
P_o = 101325;          %Pa 
C = 0.6;                
R = 8314;               %J/kmol K
M_W = 18;               %kg/kmol
LB = 5;                 %m
r = 2.5e-2;             %m
r1 = 0.4;               %m
kE = 0.01;              %kg/m^2 s Pa
P_G = 101325;           % Pa
%% INITIAL CONDITIONS
L0  = 133;              %kmol
G0  = 0.06;             %kmol    
TL0 = 90+273;           %K
TG0 = 90+273;           %K
VL0 = 2.5;              %m3
VG0 = 2.5;              %m3
x0  = 0.25;

X0 = [L0 G0 TL0 TG0 VL0 VG0 x0];
%% SOLVE ODE 
tspan = [0 100];

[t, X] = ode45(@systemODE, tspan, X0);

%% PLOTS 
figure;
plot(t, X(:,1)); ylabel('L (kmol)'); xlabel('Time (s)');
grid on;
figure;
plot(t, X(:,2)); ylabel('G (kmol)'); xlabel('Time (s)');
grid on;
figure;
plot(t, X(:,3)); ylabel('TL (K)'); xlabel('Time (s)');
grid on;
figure;
plot(t, X(:,4)); ylabel('TG (K)'); xlabel('Time (s)');
grid on;
figure;
plot(t, X(:,5)); ylabel('VL (m^3)'); xlabel('Time (s)');
grid on;
figure;
plot(t, X(:,6)); ylabel('VG (m^3)'); xlabel('Time (s)');
grid on;
figure;
plot(t, X(:,7)); ylabel('x'); xlabel('Time (s)');
grid on;

% ODE FUNCTION
function dXdt = systemODE(t,X)

    % State Variables
    L  = X(1); 
    G  = X(2);
    TL = X(3);
    TG = X(4);
    VL = X(5);
    VG = X(6);
    x  = X(7);
    %% Constants
    k = 2.5;    
    F = 10;                % kmol/s
    T_F = 90+273;          % K
    x_F = 0.25;
    A = 1;                 % m2
    VT = 5;                % m3
    P_o = 101325;          %Pa 
    C = 0.6;                
    R = 8314;               %J/kmol K
    M_W = 18;               %kg/kmol
    LB = 5;                 %m
    r = 2.5e-2;             %m
    r1 = 0.4;               %m
    kE = 0.001;              %kg/m^2 s Pa
    P_G = G*R*TG/VG;           % Pa
    %% Water properties
    Ps = Psat_water(TG)  % Pa (liquid Psat)
    PL = Psat_water(TL)
    [CpL, rhoL] = CpL_water(TL); % J/kmol-K , kmol/m3
    [CpG, CvG] = CpG_CvG_water(TG);
    Hvap = Hvap_water(TL);       % J/kmol
    Uvap = Hvap - R*TL;
    %% E, B, O calculations 
    % Evaporation
    E = kE*A*(Ps - P_G)/M_W

    % Bottoms flow
    muL = mu_water(TL);
    B_1 = pi*(r^4)*(PL + P_G - P_o)/(8*muL*LB) %Volumetric flow rate (m3/s)
    B = (B_1*rhoL); %Molar flow rate (kmol/s)

    % Overhead vapour flow
    rho_g = rho_vapor(TG); %kg/m3
    gamma = CpG/CvG;

    %O in kmol/m2 s
    if (P_G/P_o) > (0.5*(gamma+1))^(gamma/(gamma-1))
        O = C*pi*(r1^2)*sqrt(gamma*rho_g*P_G*(2/(gamma+1))^((gamma+1)/(gamma-1)))/M_W;
    else
        O = (C*pi*(r1^2)*sqrt(gamma*rho_g*P_G*gamma/(gamma-1)) ...
            *(P_o/P_G)^(2/gamma) - (P_o/P_G)^(1 + 1/gamma))/M_W;
    end
    O = O*A
    %% ODE SYSTEM 
    dLdt = F - E - B
    dGdt = E - O

    Q = k*Hvap;
    dTLdt = (F*CpL*(T_F - TL) - E*Hvap - E*CpG*(TG - TL) + Q) / (L*CpL)
    dTGdt = (E*(Hvap - Uvap - CvG*(TG - TL)) - O*R*TG) / (G*CvG)

    dVLdt = (dLdt) / (rhoL);   
    dVGdt = -dVLdt;

    dxdt = (F*x_F - B*x - x*dLdt)/L;

    dXdt = [dLdt; dGdt; dTLdt; dTGdt; dVLdt; dVGdt; dxdt];
end

%Functions for water property

function Ps = Psat_water(T)
    % Antoine (Pa) from Perry Table 2-8
    % Valid 273.16 – 647.096K
    A = 73.649; B = -7258.2; C = -7.3037; D = 4.165e-6; 
    Ps = exp(A + B/T + C*log(T) + D*(T^2));
end

function [CpL, rho] = CpL_water(T)
    % Cp_liquid: Perry Eqn J/kmol-K
    CpL = (75.3 + 0.0104*(T-298))*1000;
    % Density liquid (kmol/m3) Table 2-32 Perry
    C1 = 17.863; C2 = 58.606; C3 = -95.396; C4 = 213.89; C5 = -141.26;
    tau = 1 - T/647.096;
    rho = C1 + C2*(tau^0.35) + C3*(tau^(2/3)) + C4*tau + C5*(tau^(4/3));
end

function [CpG, CvG] = CpG_CvG_water(T)
    % Cp_vapor (J/kmol-K) Table 2-156
    C1 = 0.33363e5; C2 = 0.2679e5; C3 = 2.6105e3; C4 = 0.08896e5; C5 = 1169;
    CpG = C1 + C2*((C3/T)/sinh(C3/T))^2 + C4*((C5/T)/cosh(C5/T))^2;
    CvG = CpG - 8314;
end

function Hv = Hvap_water(T)
    % J/kmol table 2-150
    Tc = 647.1;
    C1 = 5.2053e7; C2 = 0.3199; C3 = -0.212; C4 = 0.25795;    
    TR = T/Tc;
    Hv = (C1*(1 - TR)^(C2+ C3*TR + C4*TR^2))
end

function mu = mu_water(T)
    % Dynamic viscosity (Pa·s) Table 2-313
    mu = exp(-52.843 + 3703.6/T + 5.866*log(T) - (5.879e-29)*(T^10));
end

function rho = rho_vapor(T)
    % kg/m3 ideal gas
    R = 8.314; M = 0.01;
    P = Psat_water(T);
    rho = P*M/(R*T);
end
