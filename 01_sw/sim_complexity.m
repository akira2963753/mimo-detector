% SIM_COMPLEXITY  Average Visited Nodes vs. SNR (12..28 dB)
%                 Compares DF-SD and Best-First (Standard QR vs. Sorted QR)

clear; clc; close all;

% --- paths (relative to this file) ---
sw_dir  = fileparts(mfilename('fullpath'));
addpath(fullfile(sw_dir, 'algos'));
fig_dir = fullfile(sw_dir, '..', '00_report', 'figs');
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end

c = psk16();
rng(42);
SNR_dB_list = 12:2:28;
N_ch        = 2000;
n_snr       = length(SNR_dB_list);

nodes_df_qr = zeros(1, n_snr);
nodes_df_sq = zeros(1, n_snr);
nodes_bf_qr = zeros(1, n_snr);
nodes_bf_sq = zeros(1, n_snr);
maxq_bf_sq  = zeros(1, n_snr);

fprintf('=== Complexity (Avg Visited Nodes, %d channels / SNR) ===\n', N_ch);
fprintf('SNR | DF-SD(QR) | DF-SD(SQRD) | BF(QR) | BF(SQRD) | BF(SQRD) avg maxQ\n');
fprintf('----+-----------+-------------+--------+----------+------------------\n');

for s = 1:n_snr
    snr_db = SNR_dB_list(s);
    sigma2 = 4 / (10^(snr_db / 10));

    nd_q = 0; nd_s = 0; nb_q = 0; nb_s = 0; mq_s = 0;
    for n = 1:N_ch
        x_tx = c.sym(randi(16, 4, 1));
        H = (randn(4, 4) + 1j * randn(4, 4)) / sqrt(2);
        v = sqrt(sigma2 / 2) * (randn(4, 1) + 1j * randn(4, 1));
        y = H * x_tx + v;

        [Q_qr, R_qr] = qr(H);     yt_qr = Q_qr' * y;
        [Q_sq, R_sq, ~] = sqrd(H); yt_sq = Q_sq' * y;

        [~,~,~,~,v1]    = ml_sd(R_qr, yt_qr, c, 'l2');
        [~,~,~,~,v2]    = ml_sd(R_sq, yt_sq, c, 'l2');
        [~,~,~,~,v3,~]  = bestfirst(R_qr, yt_qr, c, 'l2');
        [~,~,~,~,v4,mq] = bestfirst(R_sq, yt_sq, c, 'l2');

        nd_q = nd_q + v1; nd_s = nd_s + v2;
        nb_q = nb_q + v3; nb_s = nb_s + v4;
        mq_s = mq_s + mq;
    end

    nodes_df_qr(s) = nd_q / N_ch;
    nodes_df_sq(s) = nd_s / N_ch;
    nodes_bf_qr(s) = nb_q / N_ch;
    nodes_bf_sq(s) = nb_s / N_ch;
    maxq_bf_sq(s)  = mq_s / N_ch;

    fprintf('%2d  | %9.1f | %11.1f | %6.1f | %8.1f | %17.1f\n', ...
            snr_db, nodes_df_qr(s), nodes_df_sq(s), nodes_bf_qr(s), nodes_bf_sq(s), maxq_bf_sq(s));
end

if ~exist(fullfile(sw_dir, 'src'), 'dir'), mkdir(fullfile(sw_dir, 'src')); end
save(fullfile(sw_dir, 'src', 'complexity_results.mat'), 'SNR_dB_list', 'nodes_df_qr', 'nodes_df_sq', ...
     'nodes_bf_qr', 'nodes_bf_sq', 'maxq_bf_sq', 'N_ch');

%% Plot using finalized IEEE style (1120x480, 2-dB ticks, 1.5pt black marker edges)
c_ml    = [0.12, 0.14, 0.18];
c_red   = [0.88, 0.25, 0.22];
c_amber = [0.95, 0.58, 0.10];
c_blue  = [0.18, 0.49, 0.82];
c_teal  = [0.00, 0.63, 0.50];
ax_col  = [0.25, 0.25, 0.25];

x_min = SNR_dB_list(1);
x_max = SNR_dB_list(end);
x_lim_r = x_max + 0.6;
y_min = 0;
y_max = ceil(max(nodes_df_qr) / 10) * 10 + 5;

fig = figure('Color', 'w', 'Position', [100, 100, 1120, 480]);
ax = axes(fig);
hold(ax, 'on');

p1 = plot_crisp(ax, SNR_dB_list, nodes_df_qr, c_red,   'o', 6.2, c_red,   c_ml, 'DF-SD');
p2 = plot_crisp(ax, SNR_dB_list, nodes_df_sq, c_amber, 'd', 6.2, c_amber, c_ml, 'DF-SD with sorted QR');
p3 = plot_crisp(ax, SNR_dB_list, nodes_bf_qr, c_blue,  's', 6.2, c_blue,  c_ml, 'Best-first SD');
p4 = plot_crisp(ax, SNR_dB_list, nodes_bf_sq, c_teal,  '^', 6.4, c_teal,  c_ml, 'Best-first SD with sorted QR');

set(ax, 'FontName', 'Arial', 'FontSize', 11, ...
        'LineWidth', 0.85, 'Box', 'off', 'TickDir', 'out', ...
        'TickLength', [0.008, 0.008], ...
        'XColor', ax_col, 'YColor', ax_col, ...
        'GridColor', [0.87, 0.88, 0.90], 'GridAlpha', 1.0, ...
        'XLim', [x_min, x_lim_r], 'YLim', [y_min, y_max], ...
        'XTick', x_min:2:x_max);
grid(ax, 'on');
ax.YMinorGrid = 'off';
ax.YMinorTick = 'off';
ax.XMinorTick = 'off';

plot(ax, [x_min, x_lim_r], [y_max, y_max], '-', 'Color', ax_col, 'LineWidth', 0.85, 'HandleVisibility', 'off');
plot(ax, [x_lim_r, x_lim_r], [y_min, y_max], '-', 'Color', ax_col, 'LineWidth', 0.85, 'HandleVisibility', 'off');

xlabel(ax, 'SNR (dB)', 'FontName', 'Arial', 'FontSize', 12.5, 'Color', [0.15, 0.15, 0.15]);
ylabel(ax, 'Average Visited Nodes per Vector', 'FontName', 'Arial', 'FontSize', 12.5, 'Color', [0.15, 0.15, 0.15]);
title(ax, '4\times4 16-PSK MIMO Detection: Complexity Comparison (DF-SD vs. Best-First)', ...
      'FontName', 'Arial', 'FontSize', 13, 'FontWeight', 'normal', 'Color', [0.12, 0.12, 0.12]);

lgd = legend(ax, [p1, p2, p3, p4], 'Location', 'northeast', ...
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

exportgraphics(fig, fullfile(fig_dir, 'complexity_vs_snr.png'), 'Resolution', 300);
fprintf('\nSaved 300-DPI complexity plot to 00_report/figs/complexity_vs_snr.png\n');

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
