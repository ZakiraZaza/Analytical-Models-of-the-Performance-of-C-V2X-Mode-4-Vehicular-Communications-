function [deltaCOL, CBR] = my_step2_collision(beta, lambda, Pt, S, distance, Psen, step_dB, noise, coding, deltaPRO)
%MY_STEP2_COLLISION Collision probability considering only SPS Step 2.
%
% This function is our replacement for CV2XMode4_Step2.m.
% The implementation follows the collision model from the paper:
%   Eq. (14): total collision error from all interferers
%   Eq. (15): collision caused by one interfering vehicle
%   Eq. (18): interference probability normalization
%   Eq. (23): probability of same resource when Step 2 is considered
%   Eq. (24): probability that vehicles do not account for each other
%   Eq. (26)-(30): common candidate/available/excluded resources
%   Eq. (34): CBR

    N = S * 1000/lambda;  % Eq. (28): resources in the selection window
    Nc = 0.2*N;           % Candidate resources, 20% of N

    d_aux = -1500:1500;
    [PL, std_dev] = my_pathloss_shadowing(d_aux);

    % Eq. (11): Packet Sensing Ratio.
    PSR = 0.5 * (1 + erf((Pt - PL - Psen)./(std_dev*sqrt(2))));

    % Eq. (29.1): average number of vehicles sensed in the selection window.
    Spsr = beta * sum(PSR);

    % Eq. (29): number of excluded resources.
    Ne = Spsr/2 + sum(max(1 - (1:(Spsr/2))/(N-Spsr/2), 0));
    Na = N - Ne;

    % Eq. (34): Channel Busy Ratio.
    CBR = Ne/N;

    % Interfering vehicles around the receiver.
    Lint_max = round(1000*beta)/beta;
    distance_int_to_rx = -Lint_max : 1/beta : Lint_max;
    distance_int_to_rx((length(distance_int_to_rx)+1)/2) = [];

    % Eq. (30.2): autocorrelation of PSR.
    R_PSR = xcorr(PSR);
    R_PSR = R_PSR(2*max(d_aux)+1:end);
    R0 = R_PSR(1);

    % Eq. (30): common excluded resources.
    Ce = (R_PSR/R0) * (beta*Ne*R0/Spsr - Ne*Ne/N) + Ne*Ne/N;

    % Eq. (27): common available resources.
    Ca = N - 2*Ne + Ce;

    % Eq. (26): common candidate resources.
    Cc = Ca * (Nc/Na)^2;

    deltaCOL = zeros(size(distance));

    for d = 1:length(distance)

        [PL_E_R, std_dev_E_R] = my_pathloss_shadowing(distance(d));
        distance_int_to_tx = distance_int_to_rx + distance(d);

        p_int = zeros(1, length(distance_int_to_rx));
        p_sim_2 = zeros(1, length(distance_int_to_rx));

        for i = 1:length(distance_int_to_rx)

            [PL_I_R, std_dev_I_R] = my_pathloss_shadowing(distance_int_to_rx(i));
            [PL_I_E, std_dev_I_E] = my_pathloss_shadowing(distance_int_to_tx(i));

            Pi_dB = Pt - PL_I_R;

            if deltaPRO(d) == 1
                p_int(i) = 0;
            else
                % Eq. (17): probability of packet error due to low SINR.
                [SINR, PDF_SINR] = my_sinr_distribution(Pt-PL_E_R, Pi_dB, std_dev_E_R, std_dev_I_R, noise, Psen, step_dB);
                p_SINR = my_bler_from_lut(SINR, PDF_SINR, coding, step_dB);

                % Eq. (18): remove errors already counted as propagation errors.
                p_int(i) = (p_SINR - deltaPRO(d))/(1 - deltaPRO(d));
            end

            % Eq. (24): probability that transmitter and interferer do not
            % take into account each other's transmission.
            tau = lambda;
            pSensing_I_E = 0.5 * (1 + erf((Pt - PL_I_E - Psen)/(sqrt(2)*std_dev_I_E)));
            p_s = 1 - (1 - 1/tau)*pSensing_I_E;

            % Eq. (23): probability of simultaneous same-resource selection for Step 2.
            indexCc = round(abs(distance_int_to_tx(i))) + 1;
            indexCc = min(indexCc, length(Cc));
            p_sim_2(i) = p_s * Cc(indexCc)/(Nc*Nc);
        end

        % Eq. (15): collision probability caused by each interfering vehicle.
        p_col = p_sim_2 .* p_int;

        % Eq. (14): total collision error probability.
        deltaCOL(d) = 1 - prod(1 - p_col);
    end
end
