function [F, GWAs] = obj_fun3(x, theta)
% Stock-and-flow model of the Delta area: 360 monthly steps (30 years).
% Input:  x      1x10 decision vector: x(1) = recharge coefficient (fixed at 0.87),
%                x(2:10) = levers x1..x9 of the paper
%         theta  model parameters (see default_theta.m and sample_theta.m)
% Output: F      [-GWA, -SQ, -AAS], to be minimized
%         GWAs   groundwater storage at the end of each month

% Applied/recommended fertilizer ratio, capped at 1 (used in both SQ and AAS)
rate = min(theta.k22 .* (1 - 0.2*x(6) - 0.2*theta.k21 - 0.1*x(8)) ./ theta.k25, 1);

% Crop areas
aa = theta.k29;
a = sum(aa);

% Irrigation water use, by crop
scal_irr_wu = (theta.k9*(1-0.15*x(5)-0.05*theta.k15-0.15*x(6))*(2-x(7))*theta.k6);
irr_wu = scal_irr_wu*aa.*(1-x(3)*theta.k11-x(4)*theta.k12).*theta.k13.*(1-theta.k14);

% Capillary rise, by crop
capil = theta.k19 .* theta.k13 .* aa;

rapp = 1;                 % current/initial crop area (constant)
rapp2 = (rate .* aa)/a;   % area-weighted fertilizer ratio

% Initial conditions
GWa = theta.k0;
SE = theta.k23;
SQ = theta.k20;

% Monthly profiles: 1x12 (baseline) or 30x12 (sampled)
theta_k7  = theta.k7_month;
theta_k10 = theta.k10_month;
if size(theta_k7,1)  == 1, theta_k7  = repmat(theta_k7, 30, 1); end
if size(theta_k10,1) == 1, theta_k10 = repmat(theta_k10, 30, 1); end

T=360;
GWAs = zeros(1,T);
for t=1:T

    % Month- and year-dependent parameters
    mese = mod(t - 1, 12) + 1;           % month
    anno = floor((t - 1)/12) + 1;        % year
    theta.k7  = theta_k7(anno, mese);
    theta.k10 = theta_k10(anno, mese);

    %% Groundwater availability (GWA) - objective 1
    GWA_ir = x(1)*theta.k2*(1 + theta.C*theta.k3*t/12);   % recharge, with cumulative yearly trend
    % Depletion: drinking water, irrigation, industry, capillary rise
    GWA_dr = ((1+theta.kL*(1-x(2)))*theta.k4*theta.k5*theta.k6*theta.k7)*(1-theta.k8) ...
           + theta.k10*sum(irr_wu)*(1-theta.k16) ...
           + theta.k17*(1-theta.k18) ...
           + theta.k6*theta.k10*sum(capil);
    GWa     = GWa + GWA_ir - GWA_dr;
    outflow = max(GWa - theta.k1, 0);   % storage above the threshold k1
    GWa     = GWa - outflow;
    GWAs(t) = GWa;

    %% Soil erosion (SE)
    IR_SE = 0.001*(rapp + theta.C + (1-x(6)) + (1-x(8)))*(1/4);
    DR_SE = 0.001*(x(4) + x(8) + x(6))*(1/3);
    SE = SE + (SE<1)*IR_SE - (SE>0)*DR_SE;

    %% Soil quality (SQ) - objective 2
    NloadArea = (1-0.2*x(4)*t/360)*sum(rapp2);              % nitrogen load per unit area
    SOM = ((1-NloadArea) + (x(6)+x(4))*(t/360))*1/3;        % soil organic matter
    SQir = SQ*0.005 * (x(8)+SOM)/2;
    if SQ <1
        SQdr = SQ*0.001*(NloadArea + theta.C+(1-SOM) + SE/4)*rapp;
    else
        SQdr = 0;
    end
    SQ = SQ +SQir -SQdr;

    %% Average agricultural sustainability (AAS) - objective 3
    nload = rate;
    AP = theta.k26 * ((SOM + x(5) + x(6)*t/360 + SQ)/4);                % agricultural productivity
    CP = theta.k27 .*(1+ 0.2*theta.k28 - 0.4*(ones(1,10)-nload));       % crop profitability, by crop
    scal = 1+0.3*x(9)-0.12*(1-x(8))-0.5*(0.6*((1-theta.k16)*(1-GWa/theta.k1) + (1-x(7))-x(3))*(1/3) + 0.2*(1-x(10))+0.2*(1-x(6)))*(1/3);
    AS = 0.5*(AP + CP*scal);                                            % agricultural sustainability, by crop
    AAS = (1/10)*sum(AS);
end

f1 = -mean(GWAs(241:360));   % mean storage over the last 10 years
f2 = -(SQ);                  % value at the end of the horizon
f3 = -(AAS);                 % value at the end of the horizon
F = [f1,f2,f3];
end
