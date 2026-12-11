% SIM_NORM  Evaluate l2-norm vs. l1-norm for 4x4 16-PSK MIMO (10,000 channels / SNR)
%           Compares:
%             1) ML (Exact DF-SD, L2)
%             2) DF-SD with sorted QR (L1)
%             3) 8-best SD with sorted QR (L2)
%             4) 8-best SD with sorted QR (L1)

clear; clc; close all;

c = psk16();

rng(42);
SNR_dB_list = 0:2:26;
N_ch        = 10000;
n_snr       = length(SNR_dB_list);

ber_ml_l2   = zeros(1, n_snr);
ber_df_l1   = zeros(1, n_snr);
ber_kb8_l2  = zeros(1, n_snr);
ber_kb8_l1  = zeros(1, n_snr);

fprintf('=== L2 vs. L1 Norm Evaluation (%d channels / SNR) ===\n', N_ch);
fprintf('SNR |  ML (L2)  | DF-SD(L1) | 8-best(L2)| 8-best(L1)\n');
fprintf('----+-----------+-----------+-----------+-----------\n');

tic;
for s = 1:n_snr
    snr_db = SNR_dB_list(s);
    sigma2 = 4 / (10^(snr_db / 10));

    e_ml2 = 0; e_df1 = 0; e_kb2 = 0; e_kb1 = 0;
    tot_bits = N_ch * 16;

    for n = 1:N_ch
        tx_idx  = randi(16, 4, 1);
        tx_bits = reshape(c.bits(tx_idx, :), [], 1);
        x_tx    = c.sym(tx_idx);

        H = (randn(4, 4) + 1j * randn(4, 4)) / sqrt(2);
        v = sqrt(sigma2 / 2) * (randn(4, 1) + 1j * randn(4, 1));
        y = H * x_tx + v;

        [Q_sq, R_sq, P] = sqrd(H);
        yt_sq = Q_sq' * y;

        % 1) ML (DF-SD, L2)
        [~, rx_p] = ml_sd(R_sq, yt_sq, c, 'l2');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_ml2 = e_ml2 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));

        % 2) DF-SD (L1)
        [~, rx_p] = ml_sd(R_sq, yt_sq, c, 'l1');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_df1 = e_df1 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));

        % 3) 8-best SD with sorted QR (L2)
        [~, rx_p] = kbest(R_sq, yt_sq, c, 8, 'l2');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_kb2 = e_kb2 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));

        % 4) 8-best SD with sorted QR (L1)
        [~, rx_p] = kbest(R_sq, yt_sq, c, 8, 'l1');
        rx = zeros(4, 1); rx(P) = rx_p;
        e_kb1 = e_kb1 + sum(tx_bits ~= reshape(c.bits(rx, :), [], 1));
    end

    ber_ml_l2(s)  = e_ml2 / tot_bits;
    ber_df_l1(s)  = e_df1 / tot_bits;
    ber_kb8_l2(s) = e_kb2 / tot_bits;
    ber_kb8_l1(s) = e_kb1 / tot_bits;

    fprintf('%2d  | %.3e | %.3e | %.3e | %.3e\n', ...
            snr_db, ber_ml_l2(s), ber_df_l1(s), ber_kb8_l2(s), ber_kb8_l1(s));
end
fprintf('Elapsed: %.1f s\n', toc);

%% Summary of SNR Gap at BER = 3e-3
target_ber = 3e-3;
s_ml  = interp_snr_at_ber(SNR_dB_list, ber_ml_l2,  target_ber);
s_df1 = interp_snr_at_ber(SNR_dB_list, ber_df_l1,  target_ber);
s_kb2 = interp_snr_at_ber(SNR_dB_list, ber_kb8_l2, target_ber);
s_kb1 = interp_snr_at_ber(SNR_dB_list, ber_kb8_l1, target_ber);

fprintf('\n=== SNR Gap vs. ML (L2) at BER = 3e-3 (ML = %.2f dB) ===\n', s_ml);
fprintf('DF-SD (L1)                   : %.2f dB (Gap = +%.2f dB)\n', s_df1, s_df1 - s_ml);
fprintf('8-best SD with sorted QR (L2): %.2f dB (Gap = +%.2f dB)\n', s_kb2, s_kb2 - s_ml);
fprintf('8-best SD with sorted QR (L1): %.2f dB (Gap = +%.2f dB)\n', s_kb1, s_kb1 - s_ml);

save('ber_norm_results.mat', 'SNR_dB_list', 'ber_ml_l2', 'ber_df_l1', ...
     'ber_kb8_l2', 'ber_kb8_l1', 'N_ch');

%% Plot using finalized IEEE style (1120x480, 2-dB ticks, 1.5pt black marker edges)
y_min = 1e-4; y_max = 1;
x_min = 0; x_lim_r = SNR_dB_list(end) + 0.8;
ax_col = [0.25, 0.25, 0.25];

c_ml   = [0.12, 0.14, 0.18];  % Ink Charcoal  (ML L2)
c_df1  = [0.18, 0.49, 0.82];  % Royal Blue    (DF-SD L1)
c_kb2  = [0.00, 0.63, 0.50];  % Emerald Teal  (8-best SQRD L2)
c_kb1  = [0.88, 0.25, 0.22];  % Crimson Red   (8-best SQRD L1)

fig = figure('Color', 'w', 'Position', [100, 100, 1120, 480]);
ax = axes(fig);
hold(ax, 'on');

yline(ax, target_ber, '--', 'Color', [0.46, 0.49, 0.52], 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(ax, 0.6, target_ber * 0.72, 'BER = 3\times10^{-3} reference', ...
     'FontName', 'Arial', 'FontSize', 10, 'Color', [0.38, 0.41, 0.45], 'VerticalAlignment', 'top');

p_kb1 = plot_crisp(ax, SNR_dB_list, ber_kb8_l1, c_kb1, 'o', 6.2, c_kb1, c_ml, '8-best SD with sorted QR (L1)');
p_kb2 = plot_crisp(ax, SNR_dB_list, ber_kb8_l2, c_kb2, '^', 6.4, c_kb2, c_ml, '8-best SD with sorted QR (L2)');
p_df1 = plot_crisp(ax, SNR_dB_list, ber_df_l1,  c_df1, 's', 6.2, c_df1, c_ml, 'DF-SD (L1)');
p_ml  = plot_crisp(ax, SNR_dB_list, ber_ml_l2,  c_ml,  'o', 6.8, 'w',   c_ml, 'DF-SD (L2, ML)');

set(ax, 'YScale', 'log', 'FontName', 'Arial', 'FontSize', 11, ...
        'LineWidth', 0.85, 'Box', 'off', 'TickDir', 'out', ...
        'TickLength', [0.008, 0.008], ...
        'XColor', ax_col, 'YColor', ax_col, ...
        'GridColor', [0.87, 0.88, 0.90], 'GridAlpha', 1.0, ...
        'XLim', [x_min, x_lim_r], 'YLim', [y_min, y_max], ...
        'XTick', 0:2:26, 'YTick', [1e-4, 1e-3, 1e-2, 1e-1, 1]);
grid(ax, 'on');
ax.YMinorGrid = 'off';
ax.YMinorTick = 'off';
ax.XMinorTick = 'off';

plot(ax, [x_min, x_lim_r], [y_max, y_max], '-', 'Color', ax_col, 'LineWidth', 0.85, 'HandleVisibility', 'off');
plot(ax, [x_lim_r, x_lim_r], [y_min, y_max], '-', 'Color', ax_col, 'LineWidth', 0.85, 'HandleVisibility', 'off');

xlabel(ax, 'SNR (dB)', 'FontName', 'Arial', 'FontSize', 12.5, 'Color', [0.15, 0.15, 0.15]);
ylabel(ax, 'Bit Error Rate (BER)', 'FontName', 'Arial', 'FontSize', 12.5, 'Color', [0.15, 0.15, 0.15]);
title(ax, '4\times4 16-PSK MIMO Detection: L1-Norm vs. L2-Norm Comparison', ...
      'FontName', 'Arial', 'FontSize', 13, 'FontWeight', 'normal', 'Color', [0.12, 0.12, 0.12]);

lgd = legend(ax, [p_ml, p_df1, p_kb2, p_kb1], 'Location', 'northeast', ...
             'FontName', 'Arial', 'FontSize', 10.2);
lgd.Box = 'on';
lgd.EdgeColor = [0.70, 0.73, 0.76];
lgd.Color = [0.95, 0.96, 0.97];
lgd.LineWidth = 0.85;
lgd.ItemTokenSize = [22, 12];
drawnow;
ax_pos = ax.Position;
lgd_pos = lgd.Position;
lgd.Position = [ax_pos(1) + ax_pos(3) - lgd_pos(3) - 0.018, ...
                ax_pos(2) + ax_pos(4) - lgd_pos(4) - 0.025, ...
                lgd_pos(3), lgd_pos(4)];

exportgraphics(fig, 'ber_l1_vs_l2.png', 'Resolution', 300);
fprintf('Saved 300-DPI plot to 01_sw/ber_l1_vs_l2.png\n');

function h_leg = plot_crisp(ax, x, y, line_col, mk, mk_sz, face_col, edge_col, disp_name)
    plot(ax, x, y, '-', 'Color', line_col, 'LineWidth', 2.0, 'HandleVisibility', 'off');
    plot(ax, x, y, 'LineStyle', 'none', 'Marker', mk, 'MarkerSize', mk_sz, ...
         'MarkerFaceColor', face_col, 'MarkerEdgeColor', edge_col, 'LineWidth', 1.5, ...
         'HandleVisibility', 'off');
    h_leg = plot(ax, NaN, NaN, '-', 'Color', line_col, 'LineWidth', 1.6, ...
                 'Marker', mk, 'MarkerSize', mk_sz, ...
                 'MarkerFaceColor', face_col, 'MarkerEdgeColor', edge_col, ...
                 'DisplayName', disp_name);
end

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
