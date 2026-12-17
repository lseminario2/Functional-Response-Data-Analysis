%% HISTOGRAMS FOR ESTIMATED D-VALUES (TYPE II VS. TYPE III)
%
% AUTHORS: LAWRENCE SEMINARIO-ROMERO, RICHARD REBARBER,
%          BRIGITTE TENHUMBERG
%
% DESCRIPTION:
% This script analyzes data collected from the FoRAGE database.
% The foraging data are filtered to retain observations with prey
% density measured in prey per square meter.
%
% Type II and Type III functional responses are fitted separately
% to each dataset to estimate the half-saturation constant D.
%
% Histograms are then produced using log10(D) to compare the
% distributions of the estimated half-saturation constants.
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

% Extract relevant columns

DatasetID = T.("Data set");
Source    = string(T.("Source"));
Predator  = string(T.("Predator"));
Prey      = string(T.("Prey"));
FigureID  = string(T.("Figure"));

Uall      = T.("2D Prey density");
Vall      = T.("Foraging rate");
Units     = strip(string(T.("Units")));


%% 2. SELECT APPROPRIATE DATA

% Only use prey density measurements in prey per m2

validRows = Units == "prey per m2" & ...
            isfinite(Uall) & ...
            isfinite(Vall) & ...
            isfinite(DatasetID);

% Extract valid observations

Uall = Uall(validRows);
Vall = Vall(validRows);

DatasetID = DatasetID(validRows);
Source    = Source(validRows);
Predator  = Predator(validRows);
Prey      = Prey(validRows);
FigureID  = FigureID(validRows);

% Identify unique datasets

datasetIDs = unique(DatasetID);

nTotal = numel(datasetIDs);

fprintf('\n========================================\n')
fprintf('          DATABASE INFORMATION\n')
fprintf('========================================\n')

fprintf('Total datasets in original database: %d\n', numel(unique(T.("Data set"))))

fprintf('Datasets with 2D density (prey per m2): %d\n', nTotal)


%% 3. DEFINE FUNCTIONAL RESPONSES

TypeII = @(D,U) U./(U+D);

TypeIII = @(D,U) U.^2./(U.^2+D.^2);


%% 4. FIT EACH DATASET

% Constraints on D

D_lower = 1 + 1e-8;

D_upper = max(1e6,max(Uall)*1e3);

% Optimize q = log(D)

lb = log(D_lower);
ub = log(D_upper);

options = optimoptions('lsqcurvefit','Display','off');

% Initial guesses for D

Dguesses = [1.01 2 3 10];

% Storage

results = table();

nFitted = 0;
nSkipped = 0;

for k = 1:nTotal

    % Current dataset

    currentID = datasetIDs(k);

    idx = DatasetID == currentID;

    U = Uall(idx);
    V = Vall(idx);

    % Require at least 3 distinct prey densities

    if numel(unique(U)) < 3

        nSkipped = nSkipped + 1;
        continue

    end

    % Normalize foraging rate within this dataset

    if max(V) <= 0

        nSkipped = nSkipped + 1;
        continue

    end

    V = V./max(V);

    % Maximum observed prey density for this dataset

    currentMaxU = max(U);

    % Dataset information

    currentSource   = Source(find(idx,1));
    currentPredator = Predator(find(idx,1));
    currentPrey     = Prey(find(idx,1));
    currentFigure   = FigureID(find(idx,1));

    % Fit Type II

    [D_II,R2_II] = fitOneModel(U,V,"II",Dguesses,lb,ub,options);

    % Fit Type III

    [D_III,R2_III] = fitOneModel(U,V,"III",Dguesses,lb,ub,options);

    % Save results

    newRows = table([currentID; currentID],["Type II"; "Type III"],[D_II; D_III],...
        [R2_II; R2_III],...
        [numel(U); numel(U)],...
        [currentMaxU; currentMaxU],...
        [currentSource; currentSource],...
        [currentPredator; currentPredator],...
        [currentPrey; currentPrey],...
        [currentFigure; currentFigure],...
        'VariableNames',{...
        'DataSet','Model','D','R2','N','MaxObservedU',...
        'Source','Predator','Prey','Figure'});

    results = [results; newRows];

    nFitted = nFitted + 1;

end


%% 5. DISPLAY DATABASE COUNTS

fprintf('\n========================================\n')
fprintf('             FITTING SUMMARY\n')
fprintf('========================================\n')

fprintf('Datasets considered: %d\n',nTotal)

fprintf('Datasets successfully fitted: %d\n',nFitted)

fprintf('Datasets skipped: %d\n',nSkipped)

fprintf('Total functional response fits: %d\n',height(results))


%% 6. IDENTIFY BOUNDARY-CONSTRAINED ESTIMATES

% Numerical tolerance for identifying boundary estimates
% Comparison is performed on the natural logarithmic scale.

boundTol = 1e-6;

% Identify estimates at the lower and upper bounds

qEstimated = log(results.D);

atLowerBound = abs(qEstimated-lb) <= boundTol;

atUpperBound = abs(qEstimated-ub) <= boundTol;

% Assign a status to every fitted estimate

results.BoundStatus = repmat("Interior",height(results),1);

results.BoundStatus(atLowerBound) = "Lower bound";

results.BoundStatus(atUpperBound) = "Upper bound";


% Display optimization bounds

fprintf('\n========================================\n')
fprintf('       OPTIMIZATION BOUNDS\n')
fprintf('========================================\n')

fprintf('Lower bound on D: %.10f\n',D_lower)

fprintf('Upper bound on D: %.10g\n',D_upper)

fprintf('log10(Lower bound): %.10f\n',log10(D_lower))

fprintf('log10(Upper bound): %.10f\n',log10(D_upper))


% Count boundary estimates by functional response

fprintf('\n========================================\n')
fprintf('       BOUNDARY-CONSTRAINED FITS\n')
fprintf('========================================\n')

for model = ["Type II","Type III"]

    idx = results.Model == model;

    nLower = sum(results.BoundStatus(idx)=="Lower bound");

    nUpper = sum(results.BoundStatus(idx)=="Upper bound");

    nInterior = sum(results.BoundStatus(idx)=="Interior");

    fprintf('\n%s:\n',model)

    fprintf('Interior estimates: %d\n',nInterior)

    fprintf('Lower-bound estimates: %d\n',nLower)

    fprintf('Upper-bound estimates: %d\n',nUpper)

    fprintf('Total estimates: %d\n',sum(idx))

end


%% 7. IDENTIFY ESTIMATES BEYOND OBSERVED PREY DENSITY

% Compare each estimated half-saturation density with the
% maximum prey density observed in its corresponding dataset.

beyondObservedRange = results.D > results.MaxObservedU;

% Assign a status

results.ObservedRangeStatus = ...
    repmat("Within observed range",height(results),1);

results.ObservedRangeStatus(beyondObservedRange) = ...
    "Beyond observed range";


% Display results

fprintf('\n========================================\n')
fprintf('       OBSERVED DENSITY RANGE\n')
fprintf('========================================\n')

for model = ["Type II","Type III"]

    idx = results.Model == model;

    nBeyond = sum(idx & beyondObservedRange);

    nWithin = sum(idx & ~beyondObservedRange);

    fprintf('\n%s:\n',model)

    fprintf('Within observed range: %d\n',nWithin)

    fprintf('Beyond observed range: %d\n',nBeyond)

end


%% 8. DISPLAY FITTING RESULTS

fprintf('\n========================================\n')
fprintf('              FIT RESULTS\n')
fprintf('========================================\n')

for model = ["Type II","Type III"]

    idx = results.Model == model;

    fprintf('\n%s:\n',model)

    fprintf('Mean D = %.6f\n',mean(results.D(idx)))

    fprintf('Median D = %.6f\n',median(results.D(idx)))

    fprintf('Minimum D = %.6f\n',min(results.D(idx)))

    fprintf('Maximum D = %.6f\n',max(results.D(idx)))

    fprintf('Mean R2 = %.6f\n',mean(results.R2(idx), ...
        'omitnan'))

end


%% 9. IDENTIFY DATASETS WITH D APPROXIMATELY EQUAL TO 3

Dtarget = 3;

% Define tolerance

Dtol = 0.25;

nearResults = results(abs(results.D-Dtarget)<=Dtol,:);

fprintf('\n========================================\n')
fprintf('          DATASETS WITH D NEAR 3\n')
fprintf('========================================\n')

fprintf('Target D = %.2f\n',Dtarget)

fprintf('Tolerance = +/- %.2f\n',Dtol)

if isempty(nearResults)

    fprintf('\nNo datasets found within the specified tolerance.\n')

    % Find the 10 closest estimates

    results.Distance = abs(results.D-Dtarget);

    nearest = sortrows(results,'Distance');

    fprintf('\n10 closest estimates to D = 3:\n\n')

    disp(nearest(1:min(10,height(nearest)),:))

else

    fprintf('\nDatasets satisfying the condition:\n\n')

    disp(nearResults)

end


%% 10. DIAGNOSTIC: INVESTIGATE LARGE TYPE III ESTIMATES

% Extract all Type III estimates

idxIII = results.Model=="Type III";

DIII_all = results.D(idxIII);

% Sort estimates from largest to smallest

DIII_sorted = sort(DIII_all,'descend');

fprintf('\n========================================\n')
fprintf('       LARGEST TYPE III ESTIMATES\n')
fprintf('========================================\n')

fprintf('Upper optimization bound: %.10g\n',D_upper)

fprintf('Upper bound on log10 scale: %.6f\n',log10(D_upper))

% Display 20 largest Type III estimates and their
% corresponding maximum observed prey densities.

III_diagnostic = results(idxIII,:);

III_diagnostic = sortrows(III_diagnostic,'D','descend');

fprintf('\nLargest 20 Type III estimates:\n')

disp(III_diagnostic(1:min(20,height(III_diagnostic)),...
    {'DataSet','D','MaxObservedU','R2','BoundStatus',...
    'ObservedRangeStatus'}))


% Examine distance from upper bound

fprintf('\nDistance from upper bound (log10 scale):\n')

fprintf('Largest estimate: %.6f\n',log10(DIII_sorted(1)))

fprintf('Upper bound: %.6f\n',log10(D_upper))

fprintf('Difference: %.6f\n',...
    log10(D_upper)-log10(DIII_sorted(1)))


% Count estimates in the upper tail

fprintf('\nType III upper-tail estimates:\n')

for threshold = [8 9 10]

    fprintf('log10(D) >= %d: %d estimates\n',...
        threshold,sum(log10(DIII_all)>=threshold))

end


%% 11. DIAGNOSTIC: INVESTIGATE SMALL TYPE II ESTIMATES

% Extract all Type II estimates

idxII = results.Model=="Type II";

DII_all = results.D(idxII);

% Sort estimates from smallest to largest

DII_sorted = sort(DII_all,'ascend');

fprintf('\n========================================\n')
fprintf('       SMALLEST TYPE II ESTIMATES\n')
fprintf('========================================\n')

fprintf('Lower optimization bound: %.10f\n',D_lower)

fprintf('\nSmallest 20 Type II estimates:\n')

II_diagnostic = results(idxII,:);

II_diagnostic = sortrows(II_diagnostic,'D','ascend');

disp(II_diagnostic(1:min(20,height(II_diagnostic)),...
    {'DataSet','D','MaxObservedU','R2','BoundStatus'}))


% Count estimates close to the lower bound

fprintf('\nType II lower-tail estimates:\n')

for threshold = [1.01 1.05 1.1 1.25]

    fprintf('D <= %.2f: %d estimates\n',...
        threshold,sum(DII_all<=threshold))

end


%% 12. SAVE RESULTS

% Save ALL estimated D values, including boundary-constrained
% estimates and estimates beyond the observed prey-density range.

writetable(results,'Estimated_D_Results.csv');

fprintf('\nResults saved to Estimated_D_Results.csv\n')


%% 13. PLOT DISTRIBUTIONS OF D ESTIMATES

% TYPE II:
% Exclude only estimates reaching the numerical optimization bounds.
% Estimates close to D = 1 but not at the bound are retained.

plotII = idxII & results.BoundStatus=="Interior";

D_II = results.D(plotII);


% TYPE III:
% Exclude estimates reaching numerical optimization bounds
% and estimates whose half-saturation density exceeds the
% maximum observed prey density in their corresponding dataset.

plotIII = idxIII & ...
          results.BoundStatus=="Interior" & ...
          ~beyondObservedRange;

D_III = results.D(plotIII);


% Count excluded estimates

nLowerII = sum(idxII & results.BoundStatus=="Lower bound");

nUpperII = sum(idxII & results.BoundStatus=="Upper bound");

nBeyondIII = sum(idxIII & beyondObservedRange);

nLowerIII = sum(idxIII & results.BoundStatus=="Lower bound");

nUpperIII = sum(idxIII & results.BoundStatus=="Upper bound");


% Create figure

figure(1)
clf

set(gcf,'Color','w')


% TYPE II: LOG SCALE

subplot(1,2,1)

histogram(log10(D_II),30)

xlabel('log_{10}(D)')
ylabel('Frequency')

title(sprintf('Type II: Log Scale (n = %d)',numel(D_II)))

text(0.05,0.95,...
    sprintf('Lower bound: %d\nUpper bound: %d',...
    nLowerII,nUpperII),...
    'Units','normalized',...
    'VerticalAlignment','top',...
    'FontSize',10)


% TYPE III: LOG SCALE

subplot(1,2,2)

histogram(log10(D_III),30)

xlabel('log_{10}(D)')
ylabel('Frequency')

title(sprintf('Type III: Log Scale (n = %d)',numel(D_III)))

text(0.05,0.95,...
    sprintf(['Lower bound: %d\n' ...
             'Upper bound: %d\n' ...
             'Beyond observed range: %d'],...
    nLowerIII,nUpperIII,nBeyondIII),...
    'Units','normalized',...
    'VerticalAlignment','top',...
    'FontSize',10)


% Overall title

sgtitle('Distribution of D Estimates (Prey per Square Meter) Within Observed Density Range')


%% 14. DISPLAY FINAL HISTOGRAM INFORMATION

fprintf('\n========================================\n')
fprintf('          HISTOGRAM INFORMATION\n')
fprintf('========================================\n')

fprintf('\nType II:\n')

fprintf('Estimates plotted: %d\n',numel(D_II))

fprintf('Lower-bound estimates excluded: %d\n',nLowerII)

fprintf('Upper-bound estimates excluded: %d\n',nUpperII)

fprintf('\nType III:\n')

fprintf('Estimates plotted: %d\n',numel(D_III))

fprintf('Lower-bound estimates excluded: %d\n',nLowerIII)

fprintf('Upper-bound estimates excluded: %d\n',nUpperIII)

fprintf('Estimates beyond observed density range: %d\n',nBeyondIII)

fprintf('\nAll fitted estimates have been retained in the CSV file.\n')


%% LOCAL FUNCTION

function [Dhat,R2] = fitOneModel(...
    U,V,modelType,Dguesses,lb,ub,options)

    % Optimize log(D) to enforce D > 1

    bestResnorm = Inf;

    qhat = NaN;

    % Define model in terms of q = log(D)

    if modelType == "II"

        model = @(q,U) U./(U+exp(q));

    else

        model = @(q,U) U.^2./(U.^2+exp(q).^2);

    end

    % Multiple initial guesses

    guesses = unique([Dguesses,median(U),max(U)]);

    for j = 1:numel(guesses)

        q0 = log(max(guesses(j),1+1e-8));

        q0 = min(max(q0,lb),ub);

        [qtemp,~,resnorm] = lsqcurvefit(...
            model,q0,U,V,lb,ub,options);

        if resnorm < bestResnorm

            bestResnorm = resnorm;

            qhat = qtemp;

        end

    end

    % Estimated D

    Dhat = exp(qhat);

    % Calculate predictions

    Vpred = model(qhat,U);

    % Calculate R-squared

    SSres = sum((V-Vpred).^2);

    SStot = sum((V-mean(V)).^2);

    if SStot > 0

        R2 = 1-SSres/SStot;

    else

        R2 = NaN;

    end

end