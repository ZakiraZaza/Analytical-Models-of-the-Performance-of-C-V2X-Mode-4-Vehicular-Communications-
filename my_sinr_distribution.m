function [SINR, PDF_SINR] = my_sinr_distribution(Pr_dBm_avg, Pi_dBm_avg, std_dev_Pr, std_dev_Pi, noise_dBm, sensingThreshold, step_dB)
%MY_SINR_DISTRIBUTION Builds the PDF of SNR/SINR.
%
% This function is our replacement for get_SINRdistribution.m.
% It is based on the analytical treatment in the paper:
%   - received power and interference are random variables in dB
%   - values below sensing threshold are excluded
%   - the SINR PDF is obtained from cross-correlation of PDFs
%
% If Pi_dBm_avg is very low, this function effectively returns the SNR PDF.

    x = -200:step_dB:200;
    SINR = [];
    PDF_SINR = [];

    for i = 1:length(Pr_dBm_avg)

        % PDF of received signal power.
        distrib_Pr = normpdf(x, Pr_dBm_avg(i), std_dev_Pr(i));

        % Packets below the sensing threshold are already counted as deltaSEN.
        distrib_Pr(x < sensingThreshold) = 0;
        distrib_Pr = distrib_Pr / sum(distrib_Pr) / step_dB;

        if Pi_dBm_avg == -180 || Pi_dBm_avg == -inf
            % No interference: denominator is only noise.
            distrib_Pi_noise = zeros(1, length(x));
            noiseIndex = round((noise_dBm - x(1))/step_dB) + 1;
            distrib_Pi_noise(noiseIndex) = 1/step_dB;
        else
            % Interference + noise distribution.
            aux = length(find(x <= noise_dBm));
            noiseLinear = 10^(noise_dBm/10);
            y = x(aux+1:end);

            distrib_Pi_noise_tail = 10.^(y/10) ./ ...
                ((10.^(y/10)-noiseLinear)*std_dev_Pi*sqrt(2*pi)) .* ...
                exp(-(10*log10(10.^(y/10)-noiseLinear)-Pi_dBm_avg).^2/(2*std_dev_Pi^2));

            distrib_Pi_noise = [zeros(1, aux) distrib_Pi_noise_tail];
            distrib_Pi_noise = distrib_Pi_noise / sum(distrib_Pi_noise) / step_dB;
        end

        % Cross-correlation gives the PDF of Pr - (Pi + noise), i.e. SINR in dB.
        PDF_SINR(i,:) = xcorr(distrib_Pr, distrib_Pi_noise);
        PDF_SINR(i,:) = PDF_SINR(i,:) / sum(PDF_SINR(i,:)) / step_dB;
        SINR(i,:) = min(x)*2:step_dB:max(x)*2;
    end
end
