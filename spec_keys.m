function S = spec_keys()
%SPEC_KEYS  The single specification: every demo/test takes its M, K from here. Changing a key = one line.
    % ---- messages (rows = message blocks); deterministic generator => identical on MATLAB/Octave
    S.M3   = [4 7 1; 2 5 9; 8 3 6];            % 3x3 INVERTIBLE (det = 398 != 0): known-plaintext attack applies
    S.Mbig = [S.M3; det_ints(17, 3, 12345, 26)]; % 20 blocks, first 3 rows = M3
    % ---- vulnerable key: integer, det = 1, dominant eigenvalue ~ 4.49, eigenvalues 4.49, 1.34, 0.166
    S.Kvul = [3 2 1; 1 1 1; 1 1 2];
    % ---- real-valued contrast key: all |lambda| < 1 (asymptotic decay, precision loss)
    S.Kdec = [0.5 0.2; 0.1 0.4];  S.Mdec = [3 1; 2 5];
    % ---- improved key, route 1 (integer): dense unimodular conjugate of a unipotent Jordan block
    Sg = [1 1 1; 0 1 1; 1 1 2]; U = [1 1 0; 0 1 1; 0 0 1];
    S.Kint = Sg * U * round(inv(Sg));
    % ---- improved key, route 2 (mod p): Singer-cycle-like key of order p^3-1, conjugated to be dense
    S.p = 251;
    f = [3 0 12];                                        % found once by find_primitive_cubic(251); re-verified below
    if ~is_primitive_cubic(f, S.p), f = find_primitive_cubic(S.p); end   % fallback search (slow, ~1 min)
    Comp = [0 1 0; 0 0 1; -f(1) -f(2) -f(3)];            % companion matrix, char poly irreducible
    T = [2 1 3; 1 4 1; 5 2 7];                           % any invertible mixing matrix mod p
    S.f = f; S.Kmod = mod(T * mod(Comp, S.p) * mod_inv(T, S.p), S.p);
    % ---- improved key, route 3 (real orthogonal): 4-D double rotation, two incommensurate angles
    th1 = 1; th2 = sqrt(2);
    R = @(t) [cos(t) -sin(t); sin(t) cos(t)];
    Q = orth_fixed();
    S.Krot = Q * blkdiag(R(th1), R(th2)) * Q.';
    S.theta = [th1 th2];
end

function Q = orth_fixed()
    A = [1 2 0 1; 0 1 3 1; 2 0 1 1; 1 1 1 4];            % fixed, full-rank => Gram-Schmidt via QR
    [Q, R] = qr(A); Q = Q * diag(sign(diag(R)));
end

function ok = is_primitive_cubic(f, p)
    N = p^3 - 1; K = mod([0 1 0; 0 0 1; -f(1) -f(2) -f(3)], p); ok = ~has_root(f(1), f(2), f(3), p) && isequal(mod_pow(K, N, p), eye(3));
    for q = unique(factor(N)), if isequal(mod_pow(K, N / q, p), eye(3)), ok = false; end, end
end

function f = find_primitive_cubic(p)
    % smallest (c0,c1,c2) such that x^3 + c2 x^2 + c1 x + c0 is primitive over GF(p), i.e. the
    % companion matrix has order p^3-1. Deterministic search, same on every machine.
    N = p^3 - 1; I = eye(3);
    for c0 = 1:p-1
        for c1 = 0:p-1
            for c2 = 0:p-1
                K = [0 1 0; 0 0 1; -c0 -c1 -c2]; K = mod(K, p);
                % no root in GF(p)  <=> irreducible (cubic)
                if has_root(c0, c1, c2, p), continue; end
                ok = isequal(mod_pow(K, N, p), I);
                if ~ok, continue; end
                for q = unique(factor(N))
                    if isequal(mod_pow(K, N / q, p), I), ok = false; break; end
                end
                if ok, f = [c0 c1 c2]; return; end
            end
        end
    end
    error('No primitive cubic found.');
end

function r = has_root(c0, c1, c2, p)
    x = (0:p-1).'; v = mod(mod(mod(x .* x, p) .* x, p) + c2 * mod(x .* x, p) + c1 * x + c0, p);
    r = any(v == 0);
end
