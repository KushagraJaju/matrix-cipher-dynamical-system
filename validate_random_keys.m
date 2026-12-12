function R = validate_random_keys(nkeys)
%VALIDATE_RANDOM_KEYS  Monte Carlo check of the theory on many random unimodular integer 3x3 keys.
%   Each key is a product of 8 elementary row operations (det = 1 by construction), drawn from the
%   deterministic generator det_ints, so the experiment is identical on MATLAB and Octave.
%   For every key with a real, simple dominant eigenvalue it compares
%     (a) the measured decay rate of sigma_2/sigma_1 of C_n      with theory |lambda_2|/|lambda_1|
%     (b) the measured growth rate of cond(K^n) (slope, n=8..16) with theory |lambda_1|/|lambda_3|
%   and, for every key, checks exact decryption (5 rounds) and known-plaintext key recovery.
    if nargin < 1, nkeys = 300; end
    S = spec_keys(); Mb = S.Mbig; M3 = S.M3; nfit = 12;
    X = det_ints(8 * nkeys, 3, 2024, 100);
    rate_th = []; rate_me = []; cond_th = []; cond_me = [];
    ntot = 0; nskip_big = 0; nskip_cplx = 0; nskip_gap = 0; nskip_fit = 0; nexact = 0; nkp = 0; maxent = 0;
    for t = 1:nkeys
        K = eye(3);
        for k = 1:8
            r = 8 * (t - 1) + k; i = 1 + mod(X(r, 1), 3); j = 1 + mod(X(r, 2), 3);
            if j == i, j = 1 + mod(i, 3); end
            c = mod(X(r, 3), 5) - 2; if c == 0, c = 1; end
            K(i, :) = K(i, :) + c * K(j, :);
        end
        if max(abs(K(:))) > 200, nskip_big = nskip_big + 1; continue; end   % keep integer arithmetic far below 2^53
        ntot = ntot + 1; maxent = max(maxent, max(abs(K(:))));
        % --- exact decryption and key recovery hold for EVERY unimodular key
        C = encrypt_rounds(Mb, K, 5); [~, ok] = decrypt_rounds(C, K, 5, [], Mb); nexact = nexact + ok;
        nkp = nkp + isequal(attack_known_plaintext(M3, encrypt_rounds(M3, K, 1)), K);
        % --- spectral predictions (only meaningful for a real simple dominant eigenvalue)
        lam = eig(K); [~, ix] = sort(abs(lam), 'descend'); lam = lam(ix);
        if abs(imag(lam(1))) >= 1e-9 * abs(lam(1)), nskip_cplx = nskip_cplx + 1; continue; end   % complex dominant pair: no single direction
        if abs(lam(1)) <= 1.05 * abs(lam(2)),        nskip_gap = nskip_gap + 1;  continue; end   % |l1| ~ |l2|: rate not measurable
        A = attack_alignment(Mb, K, nfit); sv = A.sv_ratio;
        stop = find(sv <= 1e-9, 1); if isempty(stop), idx = (1:nfit).'; else idx = (1:stop - 1).'; end
        if numel(idx) < 3, nskip_fit = nskip_fit + 1; continue; end
        p = polyfit(idx, log(sv(idx)), 1);
        rate_me(end + 1) = exp(p(1)); rate_th(end + 1) = abs(lam(2)) / abs(lam(1)); %#ok<AGROW>
        c8 = cond_power(K, 8); c16 = cond_power(K, 16);
        cond_me(end + 1) = exp((log(c16) - log(c8)) / 8); cond_th(end + 1) = abs(lam(1)) / abs(lam(3)); %#ok<AGROW>
    end
    e1 = abs(rate_me - rate_th) ./ rate_th; e2 = abs(cond_me - cond_th) ./ cond_th;
    fprintf('\n=== MONTE CARLO VALIDATION ON RANDOM UNIMODULAR INTEGER KEYS ===\n');
    fprintf('keys generated: %d, skipped (entries > 200): %d, kept: %d (largest entry %d)\n', nkeys, nskip_big, ntot, maxent);
    fprintf('exact decryption after 5 rounds:       %d / %d\n', nexact, ntot);
    fprintf('known-plaintext recovers K exactly:    %d / %d\n', nkp, ntot);
    fprintf('keys used for the rate comparison: %d; skipped: %d complex dominant pair, %d with |l1| ~ |l2|, %d with too few fit points\n', numel(rate_me), nskip_cplx, nskip_gap, nskip_fit);
    s1 = sort(e1); s2 = sort(e2); q = @(s, f) s(max(1, ceil(f * numel(s))));
    fprintf('alignment rate  sigma2/sigma1 vs |l2/l1|: median rel. error %.3f, 90th pct %.3f, within 10%%: %d / %d\n', median(e1), q(s1, 0.9), sum(e1 < 0.10), numel(e1));
    fprintf('conditioning    cond(K^n) slope vs |l1/l3|: median rel. error %.3f, 90th pct %.3f, within 10%%: %d / %d\n', median(e2), q(s2, 0.9), sum(e2 < 0.10), numel(e2));
    R = struct('rate_th', rate_th, 'rate_me', rate_me, 'cond_th', cond_th, 'cond_me', cond_me, 'e1', e1, 'e2', e2);
    f = figure('visible', 'off');
    subplot(1, 2, 1); loglog(rate_th, rate_me, 'o'); hold on; lim = [min(rate_th) max(rate_th)]; loglog(lim, lim, 'k--'); grid on;
    xlabel('theory |\lambda_2|/|\lambda_1|'); ylabel('measured decay rate of \sigma_2/\sigma_1'); title('Alignment rate');
    subplot(1, 2, 2); loglog(cond_th, cond_me, 'o'); hold on; lim = [min(cond_th) max(cond_th)]; loglog(lim, lim, 'k--'); grid on;
    xlabel('theory |\lambda_1|/|\lambda_3|'); ylabel('measured growth rate of cond(K^n)'); title('Conditioning rate');
    save_fig(f, 'fig_validation_rates');
end
