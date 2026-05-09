function [PL, std_dev] = my_pathloss_shadowing(distance)
%MY_PATHLOSS_SHADOWING Winner+ B1 pathloss and shadowing model.
%
% This function is our replacement for get_PL_SH.m.
% It implements the same Winner+ B1 propagation model used in the paper.
% The formula itself is not a BLER LUT; it is a propagation model.

    fc = 5.91e9;                % Carrier frequency [Hz]
    hBS = 1.5;                  % Transmitter antenna height [m]
    hMS = 1.5;                  % Receiver antenna height [m]
    environmentHeight = 0;      % Average environmental height [m]
    distance = abs(distance);

    c = 3e8;
    dBP = 4*(hBS-environmentHeight)*(hMS-environmentHeight)*fc/c;

    % Avoid numerical problems for very small distances.
    distance(distance < 3) = 3;

    PL = zeros(size(distance));
    std_dev = zeros(size(distance));

    % Winner+ B1 model before breakpoint distance.
    idx = distance < dBP;
    PL(idx) = 22.7*log10(distance(idx)) + 27 + 20*log10(fc/1e9);
    std_dev(idx) = 3;

    % Winner+ B1 model after breakpoint distance.
    idx = distance >= dBP;
    PL(idx) = 40*log10(distance(idx)) + 7.56 ...
        - 17.3*log10(hBS-environmentHeight) ...
        - 17.3*log10(hMS-environmentHeight) ...
        + 2.7*log10(fc/1e9);
    std_dev(idx) = 3;

    % The model is bounded by free-space pathloss.
    PLfree = 20*log10(distance) + 46.4 + 20*log10(fc*1e-9/5);
    idx = PLfree > PL;
    PL(idx) = PLfree(idx);
end
