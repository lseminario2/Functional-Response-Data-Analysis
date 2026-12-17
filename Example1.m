%% EXAMPLE 1: TYPE II VS. TYPE III FUNCTIONAL RESPONSES
%
% AUTHORS:
%   Lawrence Seminario-Romero
%   Richard Rebarber
%   Brigitte Tenhumberg
%
% DESCRIPTION:
%   This script compares the population dynamics of a predator-prey
%   system under Type II and Type III functional responses.
%
%   The governing system is
%
%       dX/dt = r*X*(1 - X/K) - C(X)*Y
%       dY/dt = beta*C(X)*Y - q*Y - s*Y^2
%
%   where:
%       X = Prey population density
%       Y = Predator population density
%       C(X) = Functional response
%
%   The functional responses are defined as
%
%       Type II:   C(X) = (M*X)/(X + D)
%       Type III:  C(X) = (M*X^2)/(X^2 + D^2)
%
%   The value of D is estimated using Dataset2266.m.
%   The parameter M is fixed at M = 1.
%
%   For the Type III functional response, the condition
%
%       D < K <= sqrt(27)*D
%
%   is relevant to the local stability analysis under the
%   assumptions used in the corresponding mathematical model.
%
% ============================================================

clear;
clc;
close all;

%% 1. MODEL PARAMETERS

K    = 13;
M    = 1;
beta = 0.1;
q    = 0.01;
r    = 1;
s    = 0.01;

% Enter the estimated value of D from Dataset2266.m.
D = input('Enter the estimated D-value from Dataset2266.m: ');

% Validate the input.
if ~isscalar(D) || ~isreal(D) || ~isfinite(D) || D <= 0
    error('D must be a positive, finite real scalar.');
end

% Store model parameters.
params = [K, M, beta, D, q, r, s];

%% 2. INITIAL CONDITIONS AND TIME INTERVAL

X0 = 0.5;   % Initial prey population density
Y0 = 0.2;   % Initial predator population density

Z0 = [X0; Y0];

tspan = [0, 1000];

%% 3. SOLVE THE SYSTEM: TYPE III FUNCTIONAL RESPONSE
%
%   C(X) = (M*X^2)/(X^2 + D^2)

[t3, Z3] = ode45(@(t,Z) predatorPrey(t, Z, params, "typeIII"), ...
                 tspan, Z0);

%% 4. SOLVE THE SYSTEM: TYPE II FUNCTIONAL RESPONSE
%
%   C(X) = (M*X)/(X + D)

[t2, Z2] = ode45(@(t,Z) predatorPrey(t, Z, params, "typeII"), ...
                 tspan, Z0);

%% 5. FIGURE 1: TYPE III FUNCTIONAL RESPONSE

figure('Name', 'Type III Functional Response', ...
       'Color', 'w');

% Prey population density
subplot(2,1,1);

plot(t3, Z3(:,1), 'r-', 'LineWidth', 1.5);

xlabel('Time');
ylabel('Prey Density, X(t)');
title('Prey Population Dynamics: Type III');

ylim([0, 20]);
box on;

% Predator population density
subplot(2,1,2);

plot(t3, Z3(:,2), 'b-', 'LineWidth', 1.5);

xlabel('Time');
ylabel('Predator Density, Y(t)');
title('Predator Population Dynamics: Type III');

ylim([0, 20]);
box on;

%% 6. FIGURE 2: TYPE II FUNCTIONAL RESPONSE

figure('Name', 'Type II Functional Response', ...
       'Color', 'w');

% Prey population density
subplot(2,1,1);

plot(t2, Z2(:,1), 'r-', 'LineWidth', 1.5);

xlabel('Time');
ylabel('Prey Density, X(t)');
title('Prey Population Dynamics: Type II');

ylim([0, 20]);
box on;

% Predator population density
subplot(2,1,2);

plot(t2, Z2(:,2), 'b-', 'LineWidth', 1.5);

xlabel('Time');
ylabel('Predator Density, Y(t)');
title('Predator Population Dynamics: Type II');

ylim([0, 20]);
box on;

%% ============================================================
%  LOCAL FUNCTION: PREDATOR-PREY MODEL
% ============================================================

function dZdt = predatorPrey(~, Z, params, responseType)

    % Extract model parameters.
    K    = params(1);
    M    = params(2);
    beta = params(3);
    D    = params(4);
    q    = params(5);
    r    = params(6);
    s    = params(7);

    % Extract population densities.
    X = Z(1);
    Y = Z(2);

    %% Functional response

    switch responseType

        case "typeIII"

            C = (M*X^2)/(X^2 + D^2);

        case "typeII"

            C = (M*X)/(X + D);

        otherwise

            error('Unknown functional response type: %s', ...
                  responseType);

    end

    %% Predator-prey differential equations

    dXdt = r*X*(1 - X/K) - C*Y;

    dYdt = beta*C*Y - q*Y - s*Y^2;

    % Return the system of differential equations.
    dZdt = [dXdt; dYdt];

end