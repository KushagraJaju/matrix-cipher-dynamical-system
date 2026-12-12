function info = check_key(K, nlist, mmax)
%CHECK_KEY  Stability / conditioning / structure report for a real or integer key K.
%   info = check_key(K, nlist, mmax)
%   Fields: eigvals, rho, rho_min, detK, stability, condKn (for each n in nlist), period,
%           fixed_coord, mix_n (smallest n with all entries of K^n nonzero), growth_rate.
    if nargin < 2, nlist = [1 5 10 20]; end
    if nargin < 3, mmax = 200; end
    d = size(K, 1); TOL = 1e-6;
    BAND = 1e-3;   % eigenvalues of a Jordan block of size k are perturbed by ~eps^(1/k): use a wide band around |lambda|=1
    info.eigvals = eig(K);
    absl = abs(info.eigvals);
    info.rho = max(absl); info.rho_min = min(absl);
    info.detK = det(K);
    isint = isequal(K, round(K));
    if isint, info.detK = round(info.detK); end
    % --- stability class of x_{n+1}=Kx_n (eigenvalue test + Jordan growth test for |lambda|=1)
    if info.rho < 1 - BAND
        info.stability = 'asymptotically stable (rho<1)';
    elseif info.rho > 1 + BAND
        info.stability = 'unstable (rho>1)';
    else
        N = 240; nrm = zeros(N, 1); P = eye(d);
        for k = 1:N, P = P * K; nrm(k) = norm(P, 'fro'); end
        g = max(nrm(N/2+1:N)) / max(nrm(1:N/2));
        if g < 1.3
            info.stability = 'marginally stable (rho=1, bounded: no Jordan growth)';
        else
            info.stability = 'rho=1 but NOT bounded (Jordan block: polynomial growth)';
        end
    end
    % --- conditioning of K^n  (cond(K^n)^(1/n) -> max|lambda|/min|lambda|)
    info.nlist = nlist; info.condKn = zeros(size(nlist));
    for i = 1:numel(nlist), info.condKn(i) = cond_power(K, nlist(i)); end
    info.growth_rate = info.rho / info.rho_min;
    % --- exact period (integer K only)
    info.period = NaN;
    if isint
        P = K; info.period = Inf;
        for m = 1:mmax
            if isequal(P, eye(d)), info.period = m; break; end
            if max(abs(P(:))) > 2^40, break; end
            P = P * K;
        end
    end
    % --- fixed coordinate: some e_i is a right or left eigenvector of K
    fixedR = false(1, d); fixedL = false(1, d);
    for i = 1:d
        col = K(:, i); col(i) = 0; fixedR(i) = all(abs(col) < TOL);   % K e_i = k_ii e_i
        row = K(i, :); row(i) = 0; fixedL(i) = all(abs(row) < TOL);   % e_i' K = k_ii e_i'
    end
    info.fixed_coord = any(fixedR | fixedL);
    info.fixed_right = find(fixedR); info.fixed_left = find(fixedL);
    % --- full mixing: smallest n <= 12 with every entry of K^n nonzero
    info.mix_n = NaN; P = eye(d);
    for n = 1:12
        P = P * K;
        if all(abs(P(:)) > TOL), info.mix_n = n; break; end
    end
end
