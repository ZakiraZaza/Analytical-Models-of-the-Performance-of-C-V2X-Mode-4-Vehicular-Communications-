function [PDR, deltaHD, deltaSEN, deltaPRO, deltaCOL, CBR] = my_calculate_cv2x_metrics(beta, lambda, Pt, S, B, distance)
%MY_CALCULATE_CV2X_METRICS Calculates PDR and error components for C-V2X Mode 4.
%
% This is our main analytical calculation function. It connects all helper
% functions and follows the paper structure:
%   - Eq. (7): half-duplex error
%   - Eq. (10): sensing error
%   - Eq. (13): propagation error using BLER LUT
%   - Eq. (14)-(34): collision error
%   - Eq. (5)/(6): final PDR from normalized error components
%
% Input parameters:
%    beta: traffic density in veh/m. Values tested: 0.1, 0.2 and 0.3.
%    lambda: packet transmission frequency in Hz. Values tested: 10 and 20.
%    Pt: transmission power in dBm. Values tested: 20 and 23.
%    S: number of sub-channels. Values tested: 2 and 4.
%    B: packet size in bytes. Values tested: 190.
%
% Output metrics:
%    PDR: Packet Delivery Ratio for different Tx-Rx distances 
%    deltaHD: probability of packet loss due to half-duplex transmissions for different Tx-Rx distances
%    deltaSEN: probability of packet loss due to a received signal power below the sensing power threshold for different Tx-Rx distances
%    deltaPRO: probability of packet loss due to propagation effects for different Tx-Rx distances
%    deltaCOL: probability of packet loss due to packet collisions for different Tx-Rx distances
%    CBR: Channel Busy Ratio between 0 and 1
    Psen = -90.5;
    step_dB = 0.1;

    % Select the coding/LUT and resource block occupation.
    switch B
        case 190
            switch S
                case 4
                    coding = 1;  % 190 bytes, QPSK r=0.7, LUT from GitHub/reference
                    RBs = 10;
                case 2
                    coding = 2;  % 190 bytes, QPSK r=0.5, LUT from GitHub/reference
                    RBs = 12;
                otherwise
                    error('Unsupported number of sub-channels. Use S = 2 or S = 4.');
            end
        otherwise
            error('Unsupported packet size. This implementation is prepared for B = 190 bytes.');
    end

    % Noise in the data field. Same assumption as the reference model:
    % noise figure = 9 dB, 10 MHz channel, 50 RBs in 10 MHz.
    noise = -95 - 10*log10(50/RBs);

    [deltaHD_pre, deltaSEN_pre, deltaPRO_pre] = ...
        my_common_errors(lambda, Pt, distance, Psen, step_dB, noise, coding);

    [deltaCOL2_pre, CBR] = ...
        my_step2_collision(beta, lambda, Pt, S, distance, Psen, step_dB, noise, coding, deltaPRO_pre);

    % Eq. (22): weighting factor alpha as a function of CBR.
    if CBR < 0.2
        alpha = 0;
    elseif CBR <= 0.7
        alpha = 2*CBR - 0.4;
    else
        alpha = 1;
    end

    if alpha < 1
        deltaCOL3_pre = ...
            my_step3_collision(beta, lambda, Pt, S, distance, Psen, step_dB, noise, coding, deltaPRO_pre);
    else
        deltaCOL3_pre = zeros(size(distance));
    end

    % Eq. (6.1)-(6.4): normalized error contributions.
    deltaHD  = deltaHD_pre;
    deltaSEN = deltaSEN_pre .* (1 - deltaHD_pre);
    deltaPRO = deltaPRO_pre .* (1 - deltaHD_pre) .* (1 - deltaSEN_pre);

    deltaCOL2 = deltaCOL2_pre .* (1 - deltaHD_pre) .* (1 - deltaSEN_pre) .* (1 - deltaPRO_pre);
    deltaCOL3 = deltaCOL3_pre .* (1 - deltaHD_pre) .* (1 - deltaSEN_pre) .* (1 - deltaPRO_pre);
    deltaCOL = alpha*deltaCOL2 + (1-alpha)*deltaCOL3;

    % Eq. (6): PDR as one minus the normalized error contributions.
    PDR = 1 - deltaHD - deltaSEN - deltaPRO - deltaCOL;
end
