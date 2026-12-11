function [Q, R, P] = sqrd(H)
% SQRD  Sorted QR Decomposition (Wubben et al., 2001) via Modified Gram-Schmidt
%
%   [Q, R, P] = sqrd(H)
%
%   Decomposes H(:, P) = Q * R where:
%     Q : unitary matrix (Nr x Nt)
%     R : upper-triangular matrix (Nt x Nt) with real positive diagonal R(i,i) > 0
%     P : 1 x Nt permutation vector (x_perm = x(P), so un-permute via x_hat(P) = x_hat_perm)
%
%   At step i = 1..Nt, picks the remaining column with minimum norm so that
%   layer Nt (detected first) has the largest diagonal R(Nt, Nt), minimizing
%   error propagation in K-best and reducing node visits in Sphere Decoding.

    [~, Nt] = size(H);
    Q = H;
    R = zeros(Nt, Nt);
    P = 1:Nt;

    for i = 1:Nt
        % Find remaining column with minimum norm
        col_norms = sum(abs(Q(:, i:Nt)).^2, 1);
        [~, k_rel] = min(col_norms);
        k = i + k_rel - 1;

        % Swap columns i and k
        if k ~= i
            Q(:, [i, k]) = Q(:, [k, i]);
            P([i, k])    = P([k, i]);
            if i > 1
                R(1:i-1, [i, k]) = R(1:i-1, [k, i]);
            end
        end

        % Modified Gram-Schmidt orthogonalization
        R(i, i) = norm(Q(:, i));
        Q(:, i) = Q(:, i) / R(i, i);

        for j = i+1:Nt
            R(i, j) = Q(:, i)' * Q(:, j);
            Q(:, j) = Q(:, j) - R(i, j) * Q(:, i);
        end
    end
end
