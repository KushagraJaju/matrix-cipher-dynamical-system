function res = attack_alignment(M, K, nmax)
%ATTACK_ALIGNMENT  Ciphertext-only power-method attack: measure how fast the rows of C_n = M K^n
%   align with the dominant LEFT eigendirection of K.
%   For each n=1..nmax returns
%     angle_rows(n) : largest angle (deg) between any row of C_n and the dominant left eigenvector w1
%     angle_est(n)  : angle (deg) between w1 and the attacker's ESTIMATE (top right-singular vector of C_n),
%                     which uses ciphertexts only
%     sv_ratio(n)   : sigma_2/sigma_1 of C_n -> 0  (numerical rank collapse = information loss)
%     lam_est(n)    : ||C_{n+1}||_F / ||C_n||_F -> |lambda_1|  (needs two rounds of the same message)
%     theory(n)     : (|lambda_2|/|lambda_1|)^n shape of the predicted decay (rate of convergence)
    [W, D] = eig(K.');                      % columns of W: left eigenvectors of K
    lam = diag(D); [~, ix] = sort(abs(lam), 'descend'); lam = lam(ix); W = W(:, ix);
    w1 = real(W(:, 1)); w1 = w1 / norm(w1); % dominant eigenvalue is real & simple for our keys
    res.lambda = lam; res.w1 = w1;
    % a dominant eigen-DIRECTION exists only if lambda_1 is real (a complex pair rotates rows inside a plane)
    res.has_dominant = abs(imag(lam(1))) < 1e-3 * abs(lam(1));
    res.angle_rows = zeros(nmax, 1); res.angle_est = res.angle_rows; res.sv_ratio = res.angle_rows;
    res.lam_est = res.angle_rows; res.theory = res.angle_rows;
    C = M; normprev = norm(M, 'fro');
    for n = 1:nmax
        C = C * K;                           % float: attacker only needs directions, not exact integers
        C = C / norm(C, 'fro'); normC = norm(C, 'fro');
        ang = zeros(size(C, 1), 1);
        for i = 1:size(C, 1)
            r = C(i, :).'; if norm(r) == 0, continue; end
            ang(i) = angle_deg(r, w1);
        end
        res.angle_rows(n) = max(ang);
        if ~res.has_dominant, res.angle_rows(n) = NaN; end
        [~, S, V] = svd(C, 'econ');
        v1 = V(:, 1); res.angle_est(n) = angle_deg(v1, w1);
        if ~res.has_dominant, res.angle_est(n) = NaN; end
        s = diag(S); res.sv_ratio(n) = s(min(2, numel(s))) / s(1);
        res.theory(n) = (abs(lam(2)) / abs(lam(1)))^n;
    end
    % eigenvalue estimate from exact (unnormalised) Frobenius norms of one fixed message
    Cp = M; res.lam_est(:) = NaN; prev = norm(M, 'fro');
    for n = 1:nmax
        Cp = Cp * K; cur = norm(Cp, 'fro');
        res.lam_est(n) = cur / prev; prev = cur;
        Cp = Cp / cur; prev = 1;             % renormalise to avoid overflow, ratio stays valid
    end
end

function a = angle_deg(r, w)
%ANGLE_DEG  Angle between the LINES spanned by r and w, accurate for tiny angles (atan2 instead of acos).
    w = w / norm(w); par = dot(r, w); perp = r - par * w;
    a = atan2d(norm(perp), abs(par));
end
