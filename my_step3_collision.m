function deltaCOL = my_step3_collision(beta, lambda, Pt, S, distance, Psen, step_dB, noise, coding, deltaPRO)
%MY_STEP3_COLLISION Collision probability considering only SPS Step 3.
%
% This function is our replacement for CV2XMode4_Step3.m.
% The implementation follows the collision model from the paper:
%   Eq. (31): probability of same resource when Step 3 is considered
%   Eq. (32)-(33): threshold increase and excluded resources for Step 3
%   Eq. (14), (15), (17), (18), (24), (26)-(30): same collision framework

    N = S * 1000/lambda; % Eq. (28)
    Nc = 0.2*N;

    Psen_Step3 = Psen - step_dB;
    Na = 0;

    d_aux = -1500:1500;
    [PL, std_dev] = my_pathloss_shadowing(d_aux);

    % Eq. (32)-(33): increase the threshold until enough resources are available.
    while Na < Nc
        Psen_Step3 = Psen_Step3 + step_dB;
        PSRn = 0.5 * (1 + erf((Pt - PL - Psen_Step3)./(std_dev*sqrt(2))));
        Spsr_n = 2 * beta * sum(PSRn); % Eq. (32.1)
        Ne = Spsr_n/2 + sum(max(1 - (1:(Spsr_n/2))/(N-Spsr_n/2), 0)); % Eq. (33)
        Na = N - Ne;
    end

    Lint_max = round(1000*beta)/beta;
    distance_int_to_rx = -Lint_max : 1/beta : Lint_max;
    distance_int_to_rx(abs(distance_int_to_rx) < 1e-6) = [];

    [PL, std_dev] = my_pathloss_shadowing(d_aux);
    PSR = 0.5 * (1 + erf((Pt - PL - Psen)./(std_dev*sqrt(2)))); % Eq. (11)

    R_PSR = xcorr(PSR); % Eq. (30.2)
    R_PSR = R_PSR(2*max(d_aux)+1:end);
    Spsr = beta * sum(PSR); % Eq. (29.1)
    R0 = R_PSR(1);

    % Eq. (30), (27), (26).
    Ce = (R_PSR/R0) * (beta*Ne*R0/Spsr - Ne*Ne/N) + Ne*Ne/N;
    Ca = N - 2*Ne + Ce;
    Cc = Ca * (Nc/Na)^2;

    deltaCOL = zeros(size(distance));

    for d = 1:length(distance)

        [PL_E_R, std_dev_E_R] = my_pathloss_shadowing(distance(d));
        distance_int_to_tx = distance_int_to_rx + distance(d);

        p_int = zeros(1, length(distance_int_to_rx));
        p_sim_3 = zeros(1, length(distance_int_to_rx));

        for i = 1:length(distance_int_to_rx)

            [PL_I_R, std_dev_I_R] = my_pathloss_shadowing(distance_int_to_rx(i));
            [PL_I_E, std_dev_I_E] = my_pathloss_shadowing(distance_int_to_tx(i));

            Pi_dB = Pt - PL_I_R;

            if deltaPRO(d) == 1
                p_int(i) = 0;
            else
                [SINR, PDF_SINR] = my_sinr_distribution(Pt-PL_E_R, Pi_dB, std_dev_E_R, std_dev_I_R, noise, Psen, step_dB);
                p_SINR = my_bler_from_lut(SINR, PDF_SINR, coding, step_dB); % Eq. (17)
                p_int(i) = (p_SINR - deltaPRO(d))/(1 - deltaPRO(d));       % Eq. (18)
            end

            tau = lambda;
            pSensing_I_E = 0.5 * (1 + erf((Pt - PL_I_E - Psen_Step3)/(sqrt(2)*std_dev_I_E)));
            p_s = 1 - (1 - 1/tau)*pSensing_I_E; % Eq. (24)

            % Eq. (31): simultaneous same-resource selection for Step 3.
            indexCc = round(abs(distance_int_to_tx(i))) + 1;
            indexCc = min(indexCc, length(Cc));
            p_sim_3(i) = p_s * Cc(indexCc)/(Nc*Nc);
        end

        p_col = p_sim_3 .* p_int;      % Eq. (15)
        deltaCOL(d) = 1 - prod(1 - p_col); % Eq. (14)
    end
end
