function avg_BLER = my_bler_from_lut(SINR, PDF, coding, step_dB)
%MY_BLER_FROM_LUT Calculates average BLER from SINR/SNR PDF.
%
% This function is our replacement for get_BLER.m.
%
% Formula from the paper:
%   Eq. (13): deltaPRO = integral/sum of BLER(SNR) * f_SNR(s)
%   Eq. (17): same idea for SINR when interference is present
%
% What is taken from the authors' GitHub/reference implementation:
%   The BLER vs SNR LUT points below. They correspond to link-level curves
%   for 190-byte packets and QPSK coding configurations.

    a = min(-3, SINR(1));
    b = max(21, SINR(end));

    switch coding
        case 1
            % LUT: 190 Bytes, QPSK r=0.7, Vr = 280 km/h.
            SNR_vec  = [a 0 2 4 6 8 10 12 14 16 18 20 20+1e-6 b];
            BLER_vec = [1 1 0.9 0.7 0.4 0.13 0.045 0.017 0.007 1e-3 1e-3 1e-3 1e-4 1e-4];

        case 2
            % LUT: 190 Bytes, QPSK r=0.5, Vr = 280 km/h.
            SNR_vec  = [a -2 0 2 4 6 8 10 12 14 16 18 20 20+1e-6 b];
            BLER_vec = [1 1 0.9 0.7 0.3 0.09 0.02 0.002 1e-3 1e-3 1e-3 1e-3 1e-3 1e-4 1e-4];

        otherwise
            error('Unsupported coding value. Use coding = 1 or coding = 2.');
    end

    avg_BLER = zeros(1, size(SINR,1));
    for i = 1:size(SINR,1)
        BLER_interp = interp1(SNR_vec, BLER_vec, SINR(i,:), 'linear');
        avg_BLER(i) = PDF(i,:) * BLER_interp' * step_dB;
    end
end
