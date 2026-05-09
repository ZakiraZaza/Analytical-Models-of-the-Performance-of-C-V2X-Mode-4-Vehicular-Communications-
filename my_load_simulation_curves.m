function sim = my_load_simulation_curves(repoPath, beta, lambda, Pt, S, B, targetDistance)
%MY_LOAD_SIMULATION_CURVES Loads optional simulation curves from official .fig files.
%
% This function DOES NOT calculate the analytical model.
% It only reads the authors' pre-generated simulation curves stored in .fig files
% so they can be plotted together with our analytical curves.
%
% Required GitHub content:
%   simulations/<S>subchannels/<Pt>dBm/FALLOS_LOS_D2D_...fig
%
% If targetDistance is provided, all simulation curves are interpolated to
% the same distance vector used by the analytical code.

    if nargin < 7
        targetDistance = [];
    end

    sim.available = false;
    sim.deltaHD = [];
    sim.deltaSEN = [];
    sim.deltaPRO = [];
    sim.deltaCOL = [];
    sim.PDR = [];
    sim.distance = [];

    simulationPath = fullfile(repoPath, 'simulations', [num2str(S) 'subchannels'], [num2str(Pt) 'dBm']);
    simFile = fullfile(simulationPath, ...
        ['FALLOS_LOS_D2D_' num2str(beta*1000) 'vehpkm_16Alg_' num2str(1/lambda) 's_' num2str(8*B) 'bit.fig']);

    if exist(simFile, 'file') ~= 2
        warning(['Simulation file not found: ' simFile]);
        return
    end

    figHandle = openfig(simFile, 'invisible');
    ax = findall(figHandle, 'type', 'axes');
    lineHandles = findall(ax(1), 'type', 'line');

    X = get(lineHandles, 'xdata');
    Y = get(lineHandles, 'ydata');

    if ~iscell(Y)
        close(figHandle);
        warning(['Unexpected line format in simulation file: ' simFile]);
        return
    end

    try
        % Same curve order as used by the official reference script.
        % These are simulation outputs in percent, so they are divided by 100.
        xHD  = X{5}; yHD  = Y{5}/100;
        xSEN = X{1}; ySEN = Y{1}/100;
        xPRO = X{4}; yPRO = Y{4}/100;
        xCOL = X{3}; yCOL = Y{3}/100;

        if isempty(targetDistance)
            sim.distance = xHD;
            sim.deltaHD  = yHD;
            sim.deltaSEN = interp1(xSEN, ySEN, xHD, 'linear', 'extrap');
            sim.deltaPRO = interp1(xPRO, yPRO, xHD, 'linear', 'extrap');
            sim.deltaCOL = interp1(xCOL, yCOL, xHD, 'linear', 'extrap');
        else
            sim.distance = targetDistance;
            sim.deltaHD  = interp1(xHD,  yHD,  targetDistance, 'linear', 'extrap');
            sim.deltaSEN = interp1(xSEN, ySEN, targetDistance, 'linear', 'extrap');
            sim.deltaPRO = interp1(xPRO, yPRO, targetDistance, 'linear', 'extrap');
            sim.deltaCOL = interp1(xCOL, yCOL, targetDistance, 'linear', 'extrap');
        end

        sim.PDR = 1 - sim.deltaHD - sim.deltaSEN - sim.deltaPRO - sim.deltaCOL;
        sim.available = true;
    catch ME
        warning(['Could not extract all simulation curves from: ' simFile]);
        warning(ME.message);
    end

    close(figHandle);
end
