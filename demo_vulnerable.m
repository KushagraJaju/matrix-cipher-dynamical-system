function R = demo_vulnerable()
%DEMO_VULNERABLE  Vulnerable system: integer key, det=1, dominant eigenvalue ~4.49.
%   Shows growth, left-eigendirection alignment (ciphertext-only leak), ill-conditioning,
%   information loss under rounding, and the two full-recovery attacks.
    S = spec_keys(); K = S.Kvul; M = S.M3; Mb = S.Mbig; nmax = 25;
    fprintf('\n=== VULNERABLE SYSTEM ===\nK =\n'); disp(K);
    info = check_key(K, [1 2 5 10 15 20]);
    fprintf('eigenvalues: %s\n', mat2str(info.eigvals.', 5));
    fprintf('det(K)=%d, rho=%.4f, class: %s\n', info.detK, info.rho, info.stability);
    fprintf('cond(K^n)^(1/n) -> max|l|/min|l| = %.3f\n', info.growth_rate);
    fprintf('period: %g (Inf = none found), fixed coordinate: %d\n', info.period, info.fixed_coord);
    % --- exact encryption / decryption (n limited by the 2^53 exactness check)
    nex = 15; C = encrypt_rounds(Mb, K, nex); [Mrec, ok] = decrypt_rounds(C, K, nex, [], Mb);
    fprintf('n=%d: max|C_n| = %.3g (limit 9.0e15), exact decryption: %d\n', nex, max(abs(C(:))), ok);
    % --- ciphertext-only alignment attack
    A = attack_alignment(Mb, K, nmax); n = (1:nmax).';
    fprintf('dominant left eigenvector w1 = %s\n', mat2str(A.w1.', 4));
    fprintf('after n=10 rounds: worst row angle to w1 = %.2e deg, attacker estimate error = %.2e deg\n', A.angle_rows(10), A.angle_est(10));
    fprintf('lambda_1 estimate from ||C_{n+1}||/||C_n|| at n=%d: %.5f (true %.5f)\n', nmax, A.lam_est(nmax), abs(A.lambda(1)));
    % --- information loss: ciphertext stored with relative error 1e-8 (~8 correct digits), then decrypted
    nl = 1:12; err = zeros(size(nl));
    for i = 1:numel(nl)
        Cn = encrypt_rounds(Mb, K, nl(i)); Cq = rel_noise(Cn, 1e-8, 7);
        Mhat = Cq; Ki = round(inv(K)); for r = 1:nl(i), Mhat = Mhat * Ki; end
        err(i) = max(abs(Mhat(:) - Mb(:)));
    end
    fprintf('decryption error, ciphertext stored with relative error 1e-8, n=1..12: %s\n', mat2str(err, 3));
    % --- full-recovery attacks (exact)
    Kkp = attack_known_plaintext(M, encrypt_rounds(M, K, 1));
    Cn5 = encrypt_rounds(M, K, 5); Cn6 = encrypt_rounds(M, K, 6); Kcs = attack_consecutive(Cn5, Cn6);
    fprintf('known-plaintext recovers K exactly: %d;  consecutive-ciphertext recovers K exactly: %d\n', isequal(Kkp, K), isequal(Kcs, K));
    % --- figures
    f = figure('visible', 'off'); semilogy(n, max(A.angle_rows, 1e-16), 'o-', n, max(A.angle_est, 1e-16), 's-', n, A.theory * A.angle_rows(1) / A.theory(1) , 'k--'); grid on;
    xlabel('rounds n'); ylabel('angle to dominant left eigenvector (deg)');
    legend('worst ciphertext row', 'attacker estimate (SVD of C_n)', 'theory ~ (|\lambda_2|/|\lambda_1|)^n', 'Location', 'northeast');
    title('Ciphertext-only leak: rows align with w_1'); save_fig(f, 'fig_alignment');
    nn = 1:15; cn = arrayfun(@(k) cond_power(K, k), nn);
    f = figure('visible', 'off'); semilogy(nn, cn, 'o-', nn, cn(1) * info.growth_rate.^(nn - 1), 'k--'); grid on;
    xlabel('rounds n'); ylabel('cond_2(K^n)'); legend('measured', ['~ (' num2str(info.growth_rate, 4) ')^n'], 'Location', 'northwest');
    title('Conditioning of K^n grows geometrically'); save_fig(f, 'fig_conditioning');
    f = figure('visible', 'off'); semilogy(nl, max(err, 1e-16), 'o-'); grid on; hold on; semilogy(nl, ones(size(nl)), 'r--');
    xlabel('rounds n'); ylabel('max |M_{rec} - M|'); legend('error', 'error = 1 (plaintext destroyed)', 'Location', 'northwest');
    title('Information loss: ciphertext with 1e-8 relative error, then decrypt'); save_fig(f, 'fig_info_loss');
    f = figure('visible', 'off'); subplot(2, 1, 1); semilogy(n, A.sv_ratio, 'o-', n, A.theory, 'k--'); grid on; ylabel('\sigma_2/\sigma_1 of C_n'); legend('measured', '(|\lambda_2|/|\lambda_1|)^n');
    subplot(2, 1, 2); plot(n, A.lam_est, 'o-', n, abs(A.lambda(1)) * ones(size(n)), 'k--'); grid on; xlabel('rounds n'); ylabel('||C_{n+1}||/||C_n||'); legend('estimate', '|\lambda_1|');
    save_fig(f, 'fig_eigest');
    R = struct('info', info, 'align', A, 'err6', err);
end
