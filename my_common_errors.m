function [deltaHD, deltaSEN, deltaPRO] = my_common_errors(lambda, Pt, distance, Psen, step_dB, noise, coding)
%MY_COMMON_ERRORS Calculates HD, sensing and propagation errors.
%
% Formulas from the paper:
%   Eq. (7):  deltaHD = lambda/1000
%   Eq. (10): deltaSEN from received power distribution and sensing threshold
%   Eq. (13): deltaPRO from BLER(SNR) integrated over the SNR PDF
%
% This is our replacement for CV2XMode4_common.m.

    D = length(distance);

    % Eq. (7) from the paper: half-duplex error probability.
    deltaHD(1:D) = lambda/1000;

    % Winner+ B1 pathloss and shadowing model, as used in the paper.
    [PL, std_dev] = my_pathloss_shadowing(distance);

    % Eq. (10) from the paper: probability that received signal is below Psen.
    deltaSEN = 0.5 * (1 - erf((Pt - PL - Psen)./(std_dev*sqrt(2))));

    % Eq. (13) from the paper: propagation error using SNR distribution and BLER LUT.
    [SNR, PDF_SNR] = my_sinr_distribution(Pt - PL, -180, std_dev, 3, noise, Psen, step_dB);
    deltaPRO = my_bler_from_lut(SNR, PDF_SNR, coding, step_dB);
end
