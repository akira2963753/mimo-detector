function [x_hat, idx_hat, ped_parent, ped_leaf, visited] = kbest(R, y_tilde, c, K, norm_type)
% KBEST_DET  Breadth-First K-best MIMO Detector for 4x4 16-PSK
%
%   [x_hat, idx_hat, ped_parent, ped_leaf, visited] = kbest_det(R, y_tilde, c, K, norm_type)
%
%   Inputs:
%     R         : 4x4 upper-triangular matrix from H = Q*R
%     y_tilde   : 4x1 vector Q^H * y
%     c         : struct from psk16()
%     K         : number of surviving paths kept per layer (e.g. 4, 8, 16)
%     norm_type : 'l2' (default, squared Euclidean) or 'l1' (|Re| + |Im|)
%
%   Outputs:
%     x_hat      : 4x1 detected 16-PSK complex symbols
%     idx_hat    : 4x1 1-based indices into c.sym (1..16)
%     ped_parent : PED of the parent node (layer 2, T2) of the selected leaf
%     ped_leaf   : total metric (layer 1, T1)
%     visited    : total number of candidate nodes evaluated

    if nargin < 5 || isempty(norm_type)
        norm_type = 'l2';
    end
    use_l1 = strcmpi(norm_type, 'l1');

    sym = c.sym; % 16x1 complex
    M   = c.M;   % 16
    visited = 0;

    %% Layer 4 (16 candidates -> keep min(K, 16))
    res4 = y_tilde(4) - R(4, 4) * sym; % 16x1
    if use_l1
        e4 = abs(real(res4)) + abs(imag(res4));
    else
        e4 = real(res4).^2 + imag(res4).^2;
    end
    visited = visited + M;

    [T_sorted, ord] = sort(e4, 'ascend');
    K_cur = min(K, M);
    T     = T_sorted(1:K_cur).';   % 1 x K_cur
    paths = zeros(4, K_cur);
    paths(4, :) = ord(1:K_cur).';

    %% Layers 3 and 2 (each survivor expands 16 candidates -> keep top K)
    for layer = [3, 2]
        % Interference from already chosen symbols (layer+1 .. 4): 1 x K_cur
        chosen_syms = sym(paths(layer+1:4, :)); % (4-layer) x K_cur
        if layer == 3
            chosen_syms = reshape(chosen_syms, 1, K_cur);
        end
        interf = R(layer, layer+1:4) * chosen_syms; % 1 x K_cur
        z = y_tilde(layer) - interf;                % 1 x K_cur

        % Residual matrix: M x K_cur
        res = bsxfun(@minus, z, R(layer, layer) * sym);
        if use_l1
            e = abs(real(res)) + abs(imag(res));
        else
            e = real(res).^2 + imag(res).^2;
        end
        T_all = bsxfun(@plus, T, e); % M x K_cur
        visited = visited + M * K_cur;

        % Sort all M*K_cur candidates and keep top K
        [T_flat, flat_ord] = sort(T_all(:), 'ascend');
        K_next = min(K, numel(T_flat));
        top_ord = flat_ord(1:K_next);

        [sym_idx, par_idx] = ind2sub([M, K_cur], top_ord);
        new_paths = paths(:, par_idx);
        new_paths(layer, :) = sym_idx.';

        paths = new_paths;
        T     = T_flat(1:K_next).';
        K_cur = K_next;
    end

    %% Layer 1 (leaf): find best x1 for each of the K_cur survivors
    chosen_syms = sym(paths(2:4, :)); % 3 x K_cur
    interf1 = R(1, 2:4) * chosen_syms; % 1 x K_cur
    z1 = y_tilde(1) - interf1;         % 1 x K_cur

    res1 = bsxfun(@minus, z1, R(1, 1) * sym); % M x K_cur
    if use_l1
        e1 = abs(real(res1)) + abs(imag(res1));
    else
        e1 = real(res1).^2 + imag(res1).^2;
    end
    visited = visited + M * K_cur;

    [e1_min, best_x1_idx] = min(e1, [], 1); % 1 x K_cur
    T1 = T + e1_min;

    [ped_leaf, best_p] = min(T1);
    idx_hat    = paths(:, best_p);
    idx_hat(1) = best_x1_idx(best_p);
    x_hat      = sym(idx_hat);
    ped_parent = T(best_p); % Layer 2 PED (T2)
end
