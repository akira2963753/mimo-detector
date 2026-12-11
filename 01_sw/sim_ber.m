% SIM_BER  Unified high-precision simulation (12..28 dB) for 4x4 16-PSK MIMO
%          Computes all curves with identical seed, H, and v:
%            - DF-SD (L2, ML) & DF-SD (L1)
%            - 4-best / 8-best SD (Standard QR, L2)
%            - 4-best / 8-best SD with sorted QR (L2)
%            - 8-best SD with sorted QR (L1)

clear; clc; close all;

c = psk16();

rng(42);
SNR_dB_list = 12:2:28;
% Use 10,000 channels for 12..24 dB and 30,000 channels for 26..28 dB for smooth tail
N_ch_list   = [10000, 10000, 10000, 10000, 10000, 10000, 10000, 30000, 30000];
n_snr       = length(SNR_dB_list);

ber_ml_l2   = zeros(1, n_snr);
ber_df_l1   = zeros(1, n_snr);
ber_qr4_l2  = zeros(1, n_snr);
ber_sq4_l2  = zeros(1, n_snr);
ber_qr8_l2  = zeros(1, n_snr);
ber_sq8_l2  = zeros(1, n_snr);
ber_sq8_l1  = zeros(1, n_snr);
nodes_ml    = zeros(1, n_snr);

fprintf('=== Unified BER Simulation (12..28 dB) ===\n');
fprintf('SNR |  ML (L2)  | DF-SD(L1) |  4b QR    | 4b SQRD   |  8b QR    | 8b SQRD   | 8b SQ(L1)\n');
fprintf('----+-----------+-----------+-----------+-----------+-----------+-----------+----------\n');

tic;
for s = 1:n_snr
    snr_db = SNR_dB_list(s);
    N_ch   = N_ch_list(s);
    sigma2 = 4 / (10^(snr_db / 10));

    e_ml2 = 0; e_df1 = 0;
    e_qr4 = 0; e_sq4 = 0;
    e_qr8 = 0; e_sq8 = 0; e_sq8_l1 = 0;
    tot_bits  = N_ch * 16;
    tot_nodes = 0;

    for n = 1:N_ch
        tx_idx  = randi(16, 4, 1);
        tx_bits = reshape(c.bits(tx_idx, :), [], 1);
        x_tx    = c.sym(tx_idx);

        H = (randn(4, 4) + 1j * randn(4, 4)) / sqrt(2);
        v = sqrt(sigma2 / 2) * (randn(4, 1) + 1j * randn(4, 1));
        y = H * x_tx + v;

        % Standard QR & Sorted QR
        [Q_qr, R_qr] = qr(H);
        yt_qr = Q_qr' * y;
        [Q_sq, R_sq, P] = sqrd(H);
        yt_sq = Q_sq' * y;

        % 1) ML (DF-SD, L2)
        [~, rx_p, ~, ~, nv] = ml_sd(R_sq, yt_sq, c, 'l2');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_ml2 = e_ml2 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));
        tot_nodes = tot_nodes + nv;

        % 2) DF-SD (L1)
        [~, rx_p] = ml_sd(R_sq, yt_sq, c, 'l1');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_df1 = e_df1 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));

        % 3) 4-best (QR & SQRD, L2)
        [~, rx_q] = kbest(R_qr, yt_qr, c, 4, 'l2');
        e_qr4 = e_qr4 + sum(tx_bits ~= reshape(c.bits(rx_q, :), [], 1));

        [~, rx_p] = kbest(R_sq, yt_sq, c, 4, 'l2');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_sq4 = e_sq4 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));

        % 4) 8-best (QR L2, SQRD L2, SQRD L1)
        [~, rx_q] = kbest(R_qr, yt_qr, c, 8, 'l2');
        e_qr8 = e_qr8 + sum(tx_bits ~= reshape(c.bits(rx_q, :), [], 1));

        [~, rx_p] = kbest(R_sq, yt_sq, c, 8, 'l2');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_sq8 = e_sq8 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));

        [~, rx_p] = kbest(R_sq, yt_sq, c, 8, 'l1');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_sq8_l1 = e_sq8_l1 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));
    end

    ber_ml_l2(s)  = e_ml2    / tot_bits;
    ber_df_l1(s)  = e_df1    / tot_bits;
    ber_qr4_l2(s) = e_qr4    / tot_bits;
    ber_sq4_l2(s) = e_sq4    / tot_bits;
    ber_qr8_l2(s) = e_qr8    / tot_bits;
    ber_sq8_l2(s) = e_sq8    / tot_bits;
    ber_sq8_l1(s) = e_sq8_l1 / tot_bits;
    nodes_ml(s)   = tot_nodes / N_ch;

    fprintf('%2d  | %.3e | %.3e | %.3e | %.3e | %.3e | %.3e | %.3e\n', ...
            snr_db, ber_ml_l2(s), ber_df_l1(s), ber_qr4_l2(s), ber_sq4_l2(s), ...
            ber_qr8_l2(s), ber_sq8_l2(s), ber_sq8_l1(s));
end
fprintf('Elapsed: %.1f s\n', toc);

%% Summary at BER = 3e-3
target_ber = 3e-3;
s_ml  = interp_snr_at_ber(SNR_dB_list, ber_ml_l2,  target_ber);
fprintf('\n=== SNR Gap vs. ML at BER = 3e-3 (ML = %.2f dB) ===\n', s_ml);
fprintf('DF-SD (L1)                    : +%.2f dB\n', interp_snr_at_ber(SNR_dB_list, ber_df_l1,  target_ber) - s_ml);
fprintf('4-best SD (L2)                : +%.2f dB\n', interp_snr_at_ber(SNR_dB_list, ber_qr4_l2, target_ber) - s_ml);
fprintf('4-best SD with sorted QR (L2) : +%.2f dB\n', interp_snr_at_ber(SNR_dB_list, ber_sq4_l2, target_ber) - s_ml);
fprintf('8-best SD (L2)                : +%.2f dB\n', interp_snr_at_ber(SNR_dB_list, ber_qr8_l2, target_ber) - s_ml);
fprintf('8-best SD with sorted QR (L2) : +%.2f dB\n', interp_snr_at_ber(SNR_dB_list, ber_sq8_l2, target_ber) - s_ml);
fprintf('8-best SD with sorted QR (L1) : +%.2f dB\n', interp_snr_at_ber(SNR_dB_list, ber_sq8_l1, target_ber) - s_ml);

save('ber_results.mat', 'SNR_dB_list', 'N_ch_list', 'ber_ml_l2', 'ber_df_l1', ...
     'ber_qr4_l2', 'ber_sq4_l2', 'ber_qr8_l2', 'ber_sq8_l2', 'ber_sq8_l1', 'nodes_ml');

plot_ber;

function snr_t = interp_snr_at_ber(snr_list, ber_list, target)
    snr_t = NaN;
    for i = 1:length(ber_list) - 1
        if ber_list(i) >= target && ber_list(i+1) <= target && ber_list(i+1) > 0
            y1 = log10(ber_list(i));
            y2 = log10(ber_list(i+1));
            yt = log10(target);
            snr_t = snr_list(i) + (yt - y1) / (y2 - y1) * (snr_list(i+1) - snr_list(i));
            return;
        end
    end
end
