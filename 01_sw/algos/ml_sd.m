function [x_hat, idx_hat, ped_parent, ped_leaf, visited] = ml_sd(R, y_tilde, c, norm_type)
% ML_SD  Exact Depth-First Sphere Decoder for 4x4 16-PSK MIMO (l2 or l1 norm)
%
%   [x_hat, idx_hat, ped_parent, ped_leaf, visited] = ml_sd(R, y_tilde, c, norm_type)
%
%   Inputs:
%     R         : 4x4 upper-triangular matrix from H = Q*R
%     y_tilde   : 4x1 vector Q^H * y
%     c         : struct from psk16()
%     norm_type : 'l2' (default, squared Euclidean) or 'l1' (|Re| + |Im|)
%
%   Outputs:
%     x_hat      : 4x1 detected 16-PSK complex symbols
%     idx_hat    : 4x1 1-based indices into c.sym (1..16)
%     ped_parent : PED of the parent node (layer 2, T2) of the selected leaf
%     ped_leaf   : total distance (layer 1, T1)
%     visited    : number of tree nodes evaluated

    if nargin < 4 || isempty(norm_type)
        norm_type = 'l2';
    end
    use_l1 = strcmpi(norm_type, 'l1');

    sym = c.sym;

    % Zig-zag offset tables (length 16, exact for l2 norm)
    zig_pos = [0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7, 8];
    zig_neg = [0, -1, 1, -2, 2, -3, 3, -4, 4, -5, 5, -6, 6, -7, 7, 8];

    % Stack state per layer (layer 4 -> layer 1)
    order   = zeros(4, 16); % 1-based symbol indices sorted by branch metric
    bm_list = zeros(4, 16); % cached branch metrics when use_l1 is true
    ptr     = zeros(4, 1);  % current candidate pointer (1..16)
    z_layer = zeros(4, 1);  % interference-cancelled signal z_i
    T_par   = zeros(4, 1);  % parent PED T_{i+1}
    cur_idx = zeros(4, 1);  % current chosen 1-based symbol index
    cur_sym = zeros(4, 1);  % current chosen complex symbol

    best_r2    = inf;
    idx_hat    = ones(4, 1);
    ped_parent = inf;
    visited    = 0;

    % Initialize Layer 4
    layer = 4;
    T_par(4)   = 0;
    z_layer(4) = y_tilde(4);
    if use_l1
        res4 = z_layer(4) - R(4, 4) * sym;
        [bm_s, ord_s] = sort(abs(real(res4)) + abs(imag(res4)), 'ascend');
        bm_list(4, :) = bm_s.';
        order(4, :)   = ord_s.';
    else
        order(4, :) = se_order_16psk(z_layer(4) / R(4, 4), zig_pos, zig_neg);
    end
    ptr(4) = 1;

    while true
        if ptr(layer) > 16
            if layer == 4
                break;
            end
            layer = layer + 1;
            continue;
        end

        p_cur = ptr(layer);
        cand_idx = order(layer, p_cur);
        ptr(layer) = p_cur + 1;

        cand_sym = sym(cand_idx);
        if use_l1
            e_i = bm_list(layer, p_cur);
        else
            res = z_layer(layer) - R(layer, layer) * cand_sym;
            e_i = real(res)^2 + imag(res)^2;
        end
        T_i = T_par(layer) + e_i;
        visited = visited + 1;

        if T_i >= best_r2
            % Sorted order guarantees all remaining siblings have >= T_i -> prune layer
            if layer == 4
                break;
            end
            layer = layer + 1;
            continue;
        end

        % Node is inside sphere
        cur_idx(layer) = cand_idx;
        cur_sym(layer) = cand_sym;

        if layer == 1
            best_r2    = T_i;
            idx_hat    = cur_idx;
            ped_parent = T_par(1); % T2 (parent node PED)
            layer = 2;
        else
            next_layer = layer - 1;
            T_par(next_layer) = T_i;

            interf = 0;
            for j = layer:4
                interf = interf + R(next_layer, j) * cur_sym(j);
            end
            z_layer(next_layer) = y_tilde(next_layer) - interf;
            if use_l1
                res_n = z_layer(next_layer) - R(next_layer, next_layer) * sym;
                [bm_s, ord_s] = sort(abs(real(res_n)) + abs(imag(res_n)), 'ascend');
                bm_list(next_layer, :) = bm_s.';
                order(next_layer, :)   = ord_s.';
            else
                order(next_layer, :) = se_order_16psk(z_layer(next_layer) / R(next_layer, next_layer), zig_pos, zig_neg);
            end
            ptr(next_layer) = 1;
            layer = next_layer;
        end
    end

    x_hat    = sym(idx_hat);
    ped_leaf = best_r2;
end

function ord = se_order_16psk(z_norm, zig_pos, zig_neg)
% Return 1-based indices (1..16) of 16-PSK symbols sorted by distance to z_norm
    pos = mod(angle(z_norm) * (16 / (2 * pi)), 16); % in [0, 16)
    k0  = mod(round(pos), 16);                      % nearest 0-based index
    d   = mod(pos - k0 + 8, 16) - 8;                % signed offset in [-0.5, 0.5]
    if d >= 0
        ord = mod(k0 + zig_pos, 16) + 1;
    else
        ord = mod(k0 + zig_neg, 16) + 1;
    end
end
