%% DATASET 2266 (TYPE II VS. TYPE III)
%
% AUTHORS: LAWRENCE SEMINARIO-ROMERO, RICHARD REBARBER,
%          BRIGITTE TENHUMBERG
%
% DESCRIPTION:
% This script analyzes a dataset collected from the FoRAGE database.
% The foraging data are filtered to retain observations with prey
% density measured in prey per square meter.
%
% Type II and Type III functional responses are fitted separately
% to each dataset to estimate the half-saturation constant D.
%
% DATA SOURCE:
% FoRAGE database:
% https://knb.ecoinformatics.org/view/doi%3A10.5063%2FF1RX99KB
%
% MATHEMATICAL MODELS:
%
% Type II:   V(U) = (M*U)/(U+D)
% Type III:  V(U) = (M*U^2)/(U^2+D^2)
%
% ASSUMPTIONS:
% Maximum consumption rate M is normalized to 1 separately
% for each dataset.
%
% U = Prey density (prey per square meter)
% V = Predator foraging rate
% D = Half-saturation prey density
%
% REQUIREMENTS:
% MATLAB Optimization Toolbox (lsqcurvefit).
%
% The input CSV file should be located in the same directory
% as this script.

clear
close all
clc


%% 1. IMPORT DATABASE

filename = 'FoRAGE_db_V2_08_18_2021_original_curves.csv';

T = readtable(filename,'VariableNamingRule','preserve');


%% 2. EXTRACT DATASET 2266

datasetID = 2266;

idx = T.("Data set") == datasetID & ...
      strip(string(T.("Units"))) == "prey per m2" & ...
      isfinite(T.("2D Prey density")) & ...
      isfinite(T.("Foraging rate"));

% Extract prey density and foraging rate

U = T.("2D Prey density")(idx);

V = T.("Foraging rate")(idx);

% Sort observations by prey density

[U,order] = sort(U);

V = V(order);


%% 3. NORMALIZE FORAGING RATE

V = V./max(V);


%% 4. DEFINE FUNCTIONAL RESPONSES

TypeII = @(D,U) U./(U+D);

TypeIII = @(D,U) U.^2./(U.^2+D.^2);


%% 5. FIT FUNCTIONAL RESPONSES

% Initial guesses

D0 = [1.01 2 3 10];

% Constraint D > 1

lb = 1 + 1e-8;

ub = Inf;

options = optimoptions('lsqcurvefit',...
    'Display','off');

% Multiple initial guesses

bestResnorm_II = Inf;
bestResnorm_III = Inf;

for k = 1:length(D0)

    % Type II

    [Dtemp,~,resnorm] = lsqcurvefit(...
        TypeII,D0(k),U,V,lb,ub,options);

    if resnorm < bestResnorm_II

        bestResnorm_II = resnorm;

        D_II = Dtemp;

    end

    % Type III

    [Dtemp,~,resnorm] = lsqcurvefit(...
        TypeIII,D0(k),U,V,lb,ub,options);

    if resnorm < bestResnorm_III

        bestResnorm_III = resnorm;

        D_III = Dtemp;

    end

end


%% 6. CALCULATE PREDICTIONS

V_II = TypeII(D_II,U);

V_III = TypeIII(D_III,U);


%% 7. CALCULATE R-SQUARED

R2_II = 1 - sum((V-V_II).^2)/sum((V-mean(V)).^2);

R2_III = 1 - sum((V-V_III).^2)/sum((V-mean(V)).^2);


%% 8. DISPLAY RESULTS

fprintf('\n====================================\n')
fprintf('         DATASET 2266\n')
fprintf('====================================\n')

fprintf('Number of observations: %d\n',length(U))

fprintf('\nTYPE II:\n')
fprintf('D = %.6f\n',D_II)
fprintf('R^2 = %.6f\n',R2_II)

fprintf('\nTYPE III:\n')
fprintf('D = %.6f\n',D_III)
fprintf('R^2 = %.6f\n',R2_III)


%% 9. PLOT FUNCTIONAL RESPONSES

figure(1)

plot(U,V,'ko',...
    'MarkerSize',7)

hold on

% Generate smooth prey density values

Ufine = linspace(0,max(U)*1.05,500);

% Plot Type II

plot(Ufine,TypeII(D_II,Ufine),'b-',...
    'LineWidth',2)

% Plot Type III

plot(Ufine,TypeIII(D_III,Ufine),'r-',...
    'LineWidth',2)

% Labels

xlabel('Prey Density (Prey per Square Meter)')

ylabel('Normalized Foraging Rate')

legend('Observed Data',...
    sprintf('Type II: D = %.2f, R^2 = %.4f',D_II,R2_II),...
    sprintf('Type III: D = %.2f, R^2 = %.4f',D_III,R2_III),...
    'Location','northwest')

xlim([0 max(Ufine)])

ylim([0 1.05])

hold off
