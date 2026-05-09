clc
clear all
close all

% C-V2X Mode 4 Vehicular Communications
%
% Student clean implementation for reproducing the main validation plots:
% Fig. 8a, Fig. 8b, Fig. 8c, Fig. 8d, Fig. 9, Fig. 10a, Fig. 10b.
%
% IMPORTANT IMPLEMENTATION NOTE:
% The analytical equations are implemented in our own helper functions.
% The equations are taken from the paper:
% "Analytical Models of the Performance of C-V2X Mode 4 Vehicular Communications".
%
% What is reused from the authors' GitHub/reference implementation:
%   1) BLER vs SNR LUT values for QPSK r=0.7 and QPSK r=0.5.
%   2) The exact simulation .fig files can optionally be loaded only for
%      plotting simulation reference curves together with analytical curves.
%
% What is NOT used:
%   - The original CV2XMode4_common.m
%   - The original CV2XMode4_Step2.m
%   - The original CV2XMode4_Step3.m
%   - The original get_PL_SH.m
%   - The original get_SINRdistribution.m
%   - The original get_BLER.m
%   - The original automatic figure saving commands
%
% No figure is saved automatically. Figures are only displayed.

% Optional: select the official C-V2X repository folder only if you want to
% overlay the simulation curves stored as .fig files. If you press Cancel,
% only analytical curves will be plotted.
repoPath = uigetdir(pwd, 'Select the official C-V2X GitHub folder that contains the simulations folder');
if isequal(repoPath,0)
    error('You selected Cancel. To plot simulation curves, please select the official C-V2X folder.');
end
useSimulationCurves = true;

% Add this script folder to the MATLAB path so that our helper functions are found.
thisFolder = fileparts(mfilename('fullpath'));
addpath(thisFolder);

% General plotting parameters.
distance = 0:25:500;
betaList = [0.1 0.2 0.3];
colors = {'b','r','k'}; % beta=0.3 is black

% Figure configurations from the paper validation section.
% Columns: title, Pt [dBm], lambda [Hz], S [subchannels], packet size B [bytes]
figureConfigs = { ...
    'Fig. 8a - PDR, Pt=20 dBm, lambda=10 Hz, S=4', 20, 10, 4, 190; ...
    'Fig. 8b - PDR, Pt=23 dBm, lambda=10 Hz, S=4', 23, 10, 4, 190; ...
    'Fig. 8c - PDR, Pt=20 dBm, lambda=20 Hz, S=4', 20, 20, 4, 190; ...
    'Fig. 8d - PDR, Pt=20 dBm, lambda=10 Hz, S=2', 20, 10, 2, 190};

% ==============================================================
% Fig. 8a - Fig. 8d: PDR versus distance
% ==============================================================
for cfg = 1:size(figureConfigs,1)

    figTitle = figureConfigs{cfg,1};
    Pt      = figureConfigs{cfg,2};
    lambda  = figureConfigs{cfg,3};
    S       = figureConfigs{cfg,4};
    B       = figureConfigs{cfg,5};

    figure('Name', figTitle);
    hold on
    grid on
    box on

    legendEntries = {};

    for b = 1:length(betaList)

        beta = betaList(b);

        [PDR, deltaHD, deltaSEN, deltaPRO, deltaCOL, CBR] = ...
            my_calculate_cv2x_metrics(beta, lambda, Pt, S, B, distance);

        if useSimulationCurves
            sim = my_load_simulation_curves(repoPath, beta, lambda, Pt, S, B, distance);
            if sim.available
                plot(distance, sim.PDR, [colors{b} '-'], 'LineWidth', 2);
                legendEntries{end+1} = ['\beta=' num2str(beta) ' Simulation'];
            end
        end

        plot(distance, PDR, [colors{b} '--'], 'LineWidth', 2);
        legendEntries{end+1} = ['\beta=' num2str(beta) ' Analytical'];

        fprintf('%s | beta = %.1f | CBR = %.2f\n', figTitle, beta, CBR);
    end

    xlabel('Distance [m]');
    ylabel('PDR');
    ylim([0 1]);
    xlim([0 500]);
    legend(legendEntries, 'Location', 'southwest');
end

% ==============================================================
% Fig. 9: Collision error probability
% ==============================================================
Pt = 20;
lambda = 10;
S = 4;
B = 190;

figure('Name','Fig. 9 - Collision error probability');
hold on
grid on
box on
legendEntries = {};

for b = 1:length(betaList)

    beta = betaList(b);

    [PDR, deltaHD, deltaSEN, deltaPRO, deltaCOL, CBR] = ...
        my_calculate_cv2x_metrics(beta, lambda, Pt, S, B, distance);

    if useSimulationCurves
        sim = my_load_simulation_curves(repoPath, beta, lambda, Pt, S, B, distance);
        if sim.available
            plot(distance, sim.deltaCOL, [colors{b} '-'], 'LineWidth', 2);
            legendEntries{end+1} = ['\beta=' num2str(beta) ' Simulation'];
        end
    end

    plot(distance, deltaCOL, [colors{b} '--'], 'LineWidth', 2);
    legendEntries{end+1} = ['\beta=' num2str(beta) ' Analytical'];
end

xlabel('Distance [m]');
ylabel('Probability');
ylim([0 0.6]);
xlim([0 500]);
legend(legendEntries, 'Location', 'northwest');

% ==============================================================
% Fig. 10a: Half-duplex and propagation errors
% ==============================================================
figure('Name','Fig. 10a - HD and propagation errors');
hold on
grid on
box on

beta = 0.1; % representative density, because HD and PRO do not depend strongly on beta
[PDR, deltaHD, deltaSEN, deltaPRO, deltaCOL, CBR] = ...
    my_calculate_cv2x_metrics(beta, lambda, Pt, S, B, distance);

if useSimulationCurves
    sim = my_load_simulation_curves(repoPath, beta, lambda, Pt, S, B, distance);
else
    sim.available = false;
end

if sim.available
    plot(distance, sim.deltaHD, 'b-', 'LineWidth', 2);
    plot(distance, sim.deltaPRO, 'r-', 'LineWidth', 2);
    plot(distance, deltaHD, 'b--', 'LineWidth', 2);
    plot(distance, deltaPRO, 'r--', 'LineWidth', 2);
    legend('\delta_{HD} Simulation', '\delta_{PRO} Simulation', ...
           '\delta_{HD} Analytical', '\delta_{PRO} Analytical', ...
           'Location', 'northwest');
else
    plot(distance, deltaHD, 'b--', 'LineWidth', 2);
    plot(distance, deltaPRO, 'r--', 'LineWidth', 2);
    legend('\delta_{HD} Analytical', '\delta_{PRO} Analytical', ...
           'Location', 'northwest');
end

xlabel('Distance [m]');
ylabel('Probability');
ylim([0 0.05]);
xlim([0 500]);

% ==============================================================
% Fig. 10b: Sensing error probability
% ==============================================================
figure('Name','Fig. 10b - Sensing error probability');
hold on
grid on
box on

if sim.available
    plot(distance, sim.deltaSEN, 'b-', 'LineWidth', 2);
    plot(distance, deltaSEN, 'b--', 'LineWidth', 2);
    legend('\delta_{SEN} Simulation', '\delta_{SEN} Analytical', ...
           'Location', 'northwest');
else
    plot(distance, deltaSEN, 'b--', 'LineWidth', 2);
    legend('\delta_{SEN} Analytical', 'Location', 'northwest');
end

xlabel('Distance [m]');
ylabel('Probability');
ylim([0 1]);
xlim([0 500]);

disp('All figures have been generated. No figures were saved automatically.');
