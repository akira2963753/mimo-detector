% SIM_BER  Unified high-precision simulation (12..28 dB) for 4x4 16-PSK MIMO
%          Computes all curves with identical seed, H, and v:
%            - DF-SD (L2, ML) & DF-SD (L1)
%            - 4-best / 8-best SD (Standard QR, L2)
%            - 4-best / 8-best SD with sorted QR (L2)
%            - 8-best SD with sorted QR (L1)

clear; clc; close all;

% --- paths (relative to this file) ---
sw_dir = fileparts(mfilename('fullpath'));
addpath(fullfile(sw_dir, 'algos'));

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

if ~exist(fullfile(sw_dir, 'src'), 'dir'), mkdir(fullfile(sw_dir, 'src')); end
save(fullfile(sw_dir, 'src', 'ber_results.mat'), 'SNR_dB_list', 'N_ch_list', 'ber_ml_l2', 'ber_df_l1', ...
     'ber_qr4_l2', 'ber_sq4_l2', 'ber_qr8_l2', 'ber_sq8_l2', 'ber_sq8_l1', 'nodes_ml');

%% Plots (IEEE-style, 300 DPI -> 00_report/figs)
fig_dir = fullfile(sw_dir, '..', '00_report', 'figs');
if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
d   = load(fullfile(sw_dir, 'src', 'ber_results.mat'));
snr = d.SNR_dB_list;

% Palette
c_ml     = [0.12, 0.14, 0.18];  % Ink Charcoal
c_red    = [0.88, 0.25, 0.22];  % Crimson Red
c_amber  = [0.95, 0.58, 0.10];  % Warm Amber
c_blue   = [0.18, 0.49, 0.82];  % Royal Blue
c_teal   = [0.00, 0.63, 0.50];  % Emerald Teal
c_purple = [0.54, 0.34, 0.72];  % Royal Purple

%% Figure 1: Standard QR vs. Sorted QR with K-best (K = 4, 8) & Bounded Best-First (Q = 8)
if isfield(d, 'ber_bf_q8')
    curves_qr = {
        d.ber_qr4_l2, c_red,    'o', 6.2, c_red,    c_ml, '4-best SD';
        d.ber_sq4_l2, c_amber,  'd', 6.2, c_amber,  c_ml, '4-best SD with sorted QR';
        d.ber_qr8_l2, c_blue,   's', 6.2, c_blue,   c_ml, '8-best SD';
        d.ber_sq8_l2, c_teal,   '^', 6.4, c_teal,   c_ml, '8-best SD with sorted QR';
        d.ber_bf_q8,  c_purple, 'v', 6.4, c_purple, c_ml, 'Best-first (Q = 8) with sorted QR';
        d.ber_ml_l2,  c_ml,     'o', 6.8, 'w',      c_ml, 'ML (DF-SD / Best-first)';
    };
    leg_ord_qr = [6, 1, 2, 3, 4, 5];
else
    curves_qr = {
        d.ber_qr4_l2, c_red,   'o', 6.2, c_red,   c_ml, '4-best SD';
        d.ber_sq4_l2, c_amber, 'd', 6.2, c_amber, c_ml, '4-best SD with sorted QR';
        d.ber_qr8_l2, c_blue,  's', 6.2, c_blue,  c_ml, '8-best SD';
        d.ber_sq8_l2, c_teal,  '^', 6.4, c_teal,  c_ml, '8-best SD with sorted QR';
        d.ber_ml_l2,  c_ml,    'o', 6.8, 'w',     c_ml, 'ML (DF-SD / Best-first)';
    };
    leg_ord_qr = [5, 1, 2, 3, 4];
end
render_plot(snr, curves_qr, leg_ord_qr, ...
            '4\times4 16-PSK MIMO Detection: K-best & Best-First with Sorted QR', ...
            'ber_qr_vs_sqrd.png', false, fig_dir);

%% Figure 2: L1-Norm vs. L2-Norm Comparison (with Zoom-in Inset at BER = 3e-3)
curves_norm = {
    d.ber_sq8_l1, c_red,  'o', 6.2, c_red,  c_ml, '8-best SD with sorted QR (L1)';
    d.ber_sq8_l2, c_teal, '^', 6.4, c_teal, c_ml, '8-best SD with sorted QR (L2)';
    d.ber_df_l1,  c_blue, 's', 6.2, c_blue, c_ml, 'DF-SD / Best-first (L1)';
    d.ber_ml_l2,  c_ml,   'o', 6.8, 'w',    c_ml, 'DF-SD / Best-first (L2, ML)';
};
render_plot(snr, curves_norm, [4, 3, 2, 1], ...
            '4\times4 16-PSK MIMO Detection: L1-Norm vs. L2-Norm Comparison', ...
            'ber_l1_vs_l2.png', true, fig_dir);


function render_plot(snr_list, curves, leg_order, title_str, out_file, add_inset, fig_dir)
    target_ber = 3e-3;
    y_min = 1e-5;
    y_max = 1;
    x_min = snr_list(1);
    x_max = snr_list(end);
    x_lim_r = x_max + 0.6;
    ax_col = [0.25, 0.25, 0.25];

    fig = figure('Color', 'w', 'Position', [100, 100, 1120, 480]);
    ax = axes(fig);
    hold(ax, 'on');

    % Dashed reference line at BER = 3e-3
    yline(ax, target_ber, '--', 'Color', [0.46, 0.49, 0.52], 'LineWidth', 1.2, ...
          'HandleVisibility', 'off');
    if add_inset
        % Place reference label cleanly on the open right side above the dashed line
        text(ax, x_lim_r - 0.25, target_ber * 1.35, 'BER = 3\times10^{-3} reference', ...
             'FontName', 'Arial', 'FontSize', 10, ...
             'Color', [0.38, 0.41, 0.45], 'VerticalAlignment', 'bottom', ...
             'HorizontalAlignment', 'right');
    else
        text(ax, x_min + 0.4, target_ber * 0.68, 'BER = 3\times10^{-3} reference', ...
             'FontName', 'Arial', 'FontSize', 10, ...
             'Color', [0.38, 0.41, 0.45], 'VerticalAlignment', 'top');
    end

    n_c = size(curves, 1);
    h_leg = gobjects(1, n_c);
    for i = 1:n_c
        y = curves{i, 1}; lc = curves{i, 2}; mk = curves{i, 3};
        ms = curves{i, 4}; fc = curves{i, 5}; ec = curves{i, 6}; dn = curves{i, 7};
        plot(ax, snr_list, y, '-', 'Color', lc, 'LineWidth', 2.0, 'HandleVisibility', 'off');
        plot(ax, snr_list, y, 'LineStyle', 'none', 'Marker', mk, 'MarkerSize', ms, ...
             'MarkerFaceColor', fc, 'MarkerEdgeColor', ec, 'LineWidth', 1.5, ...
             'HandleVisibility', 'off');
        h_leg(i) = plot(ax, NaN, NaN, '-', 'Color', lc, 'LineWidth', 1.6, ...
                        'Marker', mk, 'MarkerSize', ms, ...
                        'MarkerFaceColor', fc, 'MarkerEdgeColor', ec, ...
                        'DisplayName', dn);
    end

    set(ax, 'YScale', 'log', 'FontName', 'Arial', 'FontSize', 11, ...
            'LineWidth', 0.85, 'Box', 'off', 'TickDir', 'out', ...
            'TickLength', [0.008, 0.008], ...
            'XColor', ax_col, 'YColor', ax_col, ...
            'GridColor', [0.87, 0.88, 0.90], 'GridAlpha', 1.0, ...
            'XLim', [x_min, x_lim_r], 'YLim', [y_min, y_max], ...
            'XTick', x_min:2:x_max, 'YTick', [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]);
    grid(ax, 'on');
    ax.YMinorGrid = 'off';
    ax.YMinorTick = 'off';
    ax.XMinorTick = 'off';

    plot(ax, [x_min, x_lim_r], [y_max, y_max], '-', 'Color', ax_col, 'LineWidth', 0.85, 'HandleVisibility', 'off');
    plot(ax, [x_lim_r, x_lim_r], [y_min, y_max], '-', 'Color', ax_col, 'LineWidth', 0.85, 'HandleVisibility', 'off');

    xlabel(ax, 'SNR (dB)', 'FontName', 'Arial', 'FontSize', 12.5, 'Color', [0.15, 0.15, 0.15]);
    ylabel(ax, 'Bit Error Rate (BER)', 'FontName', 'Arial', 'FontSize', 12.5, 'Color', [0.15, 0.15, 0.15]);
    title(ax, title_str, 'FontName', 'Arial', 'FontSize', 13, 'FontWeight', 'normal', 'Color', [0.12, 0.12, 0.12]);

    lgd = legend(ax, h_leg(leg_order), 'Location', 'northeast', ...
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

    %% Optional Zoom-in Inset around BER = 3e-3
    if add_inset
        zx = [22.3, 23.7];
        zy = [1.7e-3, 5.3e-3];

        % Highlight zoom region on main axes
        rectangle(ax, 'Position', [zx(1), zy(1), zx(2)-zx(1), zy(2)-zy(1)], ...
                  'EdgeColor', [0.18, 0.20, 0.24], 'LineStyle', '--', 'LineWidth', 1.4);

        % Create inset axes in open bottom-left area (clean breathing room below dashed line)
        in_pos = [ax_pos(1) + 0.065, ax_pos(2) + 0.068, 0.31, 0.34];
        ax_in = axes(fig, 'Position', in_pos, 'Color', [0.99, 0.995, 1.0]);
        hold(ax_in, 'on');

        % Reference line at BER = 3e-3 inside inset
        yline(ax_in, target_ber, '--', 'Color', [0.46, 0.49, 0.52], 'LineWidth', 1.1);

        % Plot curves inside inset + compute exact crossings at BER = 3e-3
        s_cross = zeros(1, n_c);
        for i = 1:n_c
            y = curves{i, 1}; lc = curves{i, 2}; mk = curves{i, 3};
            fc = curves{i, 5}; ec = curves{i, 6};
            plot(ax_in, snr_list, y, '-', 'Color', lc, 'LineWidth', 2.0);
            s_cross(i) = interp_snr_at_ber(snr_list, y, target_ber);
            % Mark crossing point right on BER = 3e-3
            plot(ax_in, s_cross(i), target_ber, 'LineStyle', 'none', ...
                 'Marker', mk, 'MarkerSize', 6.5, ...
                 'MarkerFaceColor', fc, 'MarkerEdgeColor', ec, 'LineWidth', 1.3);
        end

        % Annotate SNR gaps cleanly (index 4 = ML, 3 = DF-SD L1, 2 = 8b L2, 1 = 8b L1)
        s_ml  = s_cross(4);
        s_df1 = s_cross(3);
        s_kb1 = s_cross(1);

        % Drop vertical guide ticks from ML and 8-best(L1) crossings
        plot(ax_in, [s_ml,  s_ml],  [2.05e-3, target_ber], ':', 'Color', [0.35, 0.35, 0.35], 'LineWidth', 1.0);
        plot(ax_in, [s_df1, s_df1], [3.0e-3,  4.15e-3],    ':', 'Color', curves{3,2},        'LineWidth', 1.0);
        plot(ax_in, [s_kb1, s_kb1], [2.05e-3, target_ber], ':', 'Color', curves{1,2},        'LineWidth', 1.0);

        % Upper bracket: ML -> DF-SD(L1) / 8-best(L2) (+0.28 / +0.29 dB)
        y_up = 4.15e-3;
        plot(ax_in, [s_ml, s_ml], [target_ber, y_up], ':', 'Color', [0.35, 0.35, 0.35], 'LineWidth', 1.0);
        plot(ax_in, [s_ml, s_df1], [y_up, y_up], '-', 'Color', [0.18, 0.49, 0.82], 'LineWidth', 1.3);
        text(ax_in, (s_ml + s_df1)/2 + 0.04, y_up * 1.12, ...
             sprintf('+%.2f dB (DF/BF-L1 & 8b-L2)', s_df1 - s_ml), ...
             'FontName', 'Arial', 'FontSize', 8.5, 'FontWeight', 'bold', ...
             'Color', [0.12, 0.38, 0.65], 'HorizontalAlignment', 'center');

        % Lower bracket: ML -> 8-best(L1) (+0.55 dB)
        y_lo = 2.08e-3;
        plot(ax_in, [s_ml, s_kb1], [y_lo, y_lo], '-', 'Color', curves{1,2}, 'LineWidth', 1.3);
        text(ax_in, (s_ml + s_kb1)/2, y_lo * 0.89, ...
             sprintf('+%.2f dB (8b-L1)', s_kb1 - s_ml), ...
             'FontName', 'Arial', 'FontSize', 8.5, 'FontWeight', 'bold', ...
             'Color', curves{1,2}, 'HorizontalAlignment', 'center');

        set(ax_in, 'YScale', 'log', 'FontName', 'Arial', 'FontSize', 9, ...
                   'LineWidth', 1.8, 'Box', 'on', 'TickDir', 'in', ...
                   'XColor', [0.12, 0.14, 0.18], 'YColor', [0.12, 0.14, 0.18], ...
                   'GridColor', [0.88, 0.89, 0.91], 'GridAlpha', 1.0, ...
                   'XLim', zx, 'YLim', zy, ...
                   'XTick', [22.5, 23.0, 23.5], ...
                   'YTick', [2e-3, 3e-3, 5e-3], ...
                   'YTickLabel', {'2\times10^{-3}', '3\times10^{-3}', '5\times10^{-3}'});
        grid(ax_in, 'on');
        ax_in.YMinorGrid = 'off';
        ax_in.YMinorTick = 'off';
        title(ax_in, 'Zoom-in at BER = 3\times10^{-3}', ...
              'FontName', 'Arial', 'FontSize', 9.2, 'FontWeight', 'bold', 'Color', [0.15, 0.17, 0.20]);

        % Subtle connector line from zoom box left-bottom corner to inset right-top corner
        % Convert main axes data point (zx(1), zy(1)) to normalized figure coordinates
        nx = ax_pos(1) + (zx(1) - x_min) / (x_lim_r - x_min) * ax_pos(3);
        ny_bot = ax_pos(2) + (log10(zy(1)) - log10(y_min)) / (log10(y_max) - log10(y_min)) * ax_pos(4);
        ny_top = ax_pos(2) + (log10(zy(2)) - log10(y_min)) / (log10(y_max) - log10(y_min)) * ax_pos(4);
        annotation(fig, 'line', [in_pos(1) + in_pos(3), nx], [in_pos(2) + in_pos(4), ny_top], ...
                   'Color', [0.35, 0.38, 0.42], 'LineStyle', ':', 'LineWidth', 1.2);
        annotation(fig, 'line', [in_pos(1) + in_pos(3), nx], [in_pos(2), ny_bot], ...
                   'Color', [0.35, 0.38, 0.42], 'LineStyle', ':', 'LineWidth', 1.2);
    end


    if ~exist(fig_dir, 'dir'), mkdir(fig_dir); end
    exportgraphics(fig, fullfile(fig_dir, out_file), 'Resolution', 300);
    fprintf('Saved 300-DPI plot to 00_report/figs/%s\n', out_file);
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
