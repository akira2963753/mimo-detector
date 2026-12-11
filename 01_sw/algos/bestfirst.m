function [x_hat, idx_hat, ped_parent, ped_leaf, visited, max_q] = bestfirst(R, y_tilde, c, norm_type, max_q_cap)
% BESTFIRST  Modified (Lazy) Best-First Search MIMO Detector for 4x4 16-PSK
%
%   [x_hat, idx_hat, ped_parent, ped_leaf, visited, max_q] = bestfirst(R, y_tilde, c, norm_type, max_q_cap)
%
%   Inputs:
%     R         : 4x4 upper-triangular matrix from H = Q*R
%     y_tilde   : 4x1 vector Q^H * y
%     c         : struct from psk16()
%     norm_type : 'l2' (default, Exact ML) or 'l1' (|Re| + |Im|)
%     max_q_cap : optional Priority Queue capacity limit (default inf = Exact)
%
%   Outputs:
%     x_hat      : 4x1 detected 16-PSK complex symbols
%     idx_hat    : 4x1 1-based indices into c.sym (1..16)
%     ped_parent : PED of the parent node (layer 2, T2) of the selected leaf
%     ped_leaf   : total metric (layer 1, T1)
%     visited    : total number of candidate nodes evaluated
%     max_q      : peak Priority Queue size during search

    if nargin < 4 || isempty(norm_type)
        norm_type = 'l2';
    end
    if nargin < 5 || isempty(max_q_cap)
        max_q_cap = inf;
    end
    use_l1 = strcmpi(norm_type, 'l1');

    sym = c.sym;
    zig_pos = [0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7, 8];
    zig_neg = [0, -1, 1, -2, 2, -3, 3, -4, 4, -5, 5, -6, 6, -7, 7, 8];

    % Preallocate Priority Queue arrays (auto-expands if needed)
    cap = 256;
    q_ped   = zeros(1, cap);     % total PED T_i
    q_tpar  = zeros(1, cap);     % parent PED T_{i+1}
    q_layer = zeros(1, cap);     % layer of this node (4..1)
    q_ptr   = zeros(1, cap);     % rank pointer in sibling order (1..16)
    q_z     = zeros(1, cap);     % interference-cancelled z_i at this layer
    q_path  = zeros(4, cap);     % partial symbol indices (1..16)
    q_ord   = zeros(16, cap);    % SE-ordered candidate indices at this layer
    q_bm    = zeros(16, cap);    % cached branch metrics (used for l1)
    q_size  = 0;

    visited = 0;
    max_q   = 0;

    % Helper: push node into queue (with optional max_q_cap eviction of worst PED)
    function push_node(ped, tpar, layer, ptr, z_val, path_vec, ord_vec, bm_vec)
        if q_size >= max_q_cap
            % Queue full: replace worst (largest PED) entry only if new node is better
            [worst_ped, worst_i] = max(q_ped(1:q_size));
            if ped >= worst_ped
                return;
            end
            q_ped(worst_i)     = ped;
            q_tpar(worst_i)    = tpar;
            q_layer(worst_i)   = layer;
            q_ptr(worst_i)     = ptr;
            q_z(worst_i)       = z_val;
            q_path(:, worst_i) = path_vec;
            q_ord(:, worst_i)  = ord_vec;
            q_bm(:, worst_i)   = bm_vec;
            return;
        end
        q_size = q_size + 1;
        if q_size > cap
            new_cap = cap * 2;
            q_ped(new_cap)       = 0;
            q_tpar(new_cap)      = 0;
            q_layer(new_cap)     = 0;
            q_ptr(new_cap)       = 0;
            q_z(new_cap)         = 0;
            q_path(:, new_cap)   = 0;
            q_ord(:, new_cap)    = 0;
            q_bm(:, new_cap)     = 0;
            cap = new_cap;
        end
        q_ped(q_size)     = ped;
        q_tpar(q_size)    = tpar;
        q_layer(q_size)   = layer;
        q_ptr(q_size)     = ptr;
        q_z(q_size)       = z_val;
        q_path(:, q_size) = path_vec;
        q_ord(:, q_size)  = ord_vec;
        q_bm(:, q_size)   = bm_vec;
        if q_size > max_q
            max_q = q_size;
        end
    end

    % Initialize Layer 4: push rank-1 candidate
    z4 = y_tilde(4);
    [ord4, bm4] = get_order(z4, R(4, 4), sym, use_l1, zig_pos, zig_neg);
    e4 = bm4(1);
    visited = visited + 1;
    p4 = zeros(4, 1);
    p4(4) = ord4(1);
    push_node(e4, 0, 4, 1, z4, p4, ord4, bm4);

    % Best-First main loop
    while q_size > 0
        % Pop minimum-PED entry
        [cur_ped, min_i] = min(q_ped(1:q_size));
        cur_tpar  = q_tpar(min_i);
        cur_layer = q_layer(min_i);
        cur_ptr   = q_ptr(min_i);
        cur_z     = q_z(min_i);
        cur_path  = q_path(:, min_i);
        cur_ord   = q_ord(:, min_i);
        cur_bm    = q_bm(:, min_i);

        % Remove min_i by swapping with last element
        if min_i ~= q_size
            q_ped(min_i)     = q_ped(q_size);
            q_tpar(min_i)    = q_tpar(q_size);
            q_layer(min_i)   = q_layer(q_size);
            q_ptr(min_i)     = q_ptr(q_size);
            q_z(min_i)       = q_z(q_size);
            q_path(:, min_i) = q_path(:, q_size);
            q_ord(:, min_i)  = q_ord(:, q_size);
            q_bm(:, min_i)   = q_bm(:, q_size);
        end
        q_size = q_size - 1;

        % Termination: first leaf popped is guaranteed globally optimal!
        if cur_layer == 1
            idx_hat    = cur_path;
            x_hat      = sym(idx_hat);
            ped_parent = cur_tpar; % Layer 2 PED (T2)
            ped_leaf   = cur_ped;
            return;
        end

        % 1) Lazy horizontal expansion: push next sibling at cur_layer (if any)
        if cur_ptr < 16
            next_ptr = cur_ptr + 1;
            sib_idx  = cur_ord(next_ptr);
            if use_l1
                e_sib = cur_bm(next_ptr);
            else
                res_s = cur_z - R(cur_layer, cur_layer) * sym(sib_idx);
                e_sib = real(res_s)^2 + imag(res_s)^2;
            end
            visited = visited + 1;
            sib_path = cur_path;
            sib_path(cur_layer) = sib_idx;
            push_node(cur_tpar + e_sib, cur_tpar, cur_layer, next_ptr, ...
                      cur_z, sib_path, cur_ord, cur_bm);
        end

        % 2) Vertical expansion: push rank-1 best child at cur_layer - 1
        next_layer = cur_layer - 1;
        interf = 0;
        for j = cur_layer:4
            interf = interf + R(next_layer, j) * sym(cur_path(j));
        end
        z_next = y_tilde(next_layer) - interf;
        [ord_n, bm_n] = get_order(z_next, R(next_layer, next_layer), sym, use_l1, zig_pos, zig_neg);
        e_child = bm_n(1);
        visited = visited + 1;
        child_path = cur_path;
        child_path(next_layer) = ord_n(1);
        push_node(cur_ped + e_child, cur_ped, next_layer, 1, ...
                  z_next, child_path, ord_n, bm_n);
    end
end

function [ord, bm] = get_order(z, R_ii, sym, use_l1, zig_pos, zig_neg)
    if use_l1
        res = z - R_ii * sym;
        [bm, ord] = sort(abs(real(res)) + abs(imag(res)), 'ascend');
    else
        z_norm = z / R_ii;
        pos = mod(angle(z_norm) * (16 / (2 * pi)), 16);
        k0  = mod(round(pos), 16);
        d   = mod(pos - k0 + 8, 16) - 8;
        if d >= 0
            ord = (mod(k0 + zig_pos, 16) + 1).';
        else
            ord = (mod(k0 + zig_neg, 16) + 1).';
        end
        % Only compute rank-1 metric immediately (others computed lazily)
        bm = zeros(16, 1);
        r1 = z - R_ii * sym(ord(1));
        bm(1) = real(r1)^2 + imag(r1)^2;
    end
end
