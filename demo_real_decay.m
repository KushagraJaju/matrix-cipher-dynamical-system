function R = demo_real_decay()
%DEMO_REAL_DECAY  Real-valued contrast example with all |lambda|<1 (an integer det=+-1 key cannot do this).
%   Ciphertext shrinks toward 0; stored with 6 DECIMALS the plaintext is lost after ~12 rounds.
    S = spec_keys(); K = S.Kdec; M = S.Mdec; nmax = 30;
    info = check_key(K, [1 5 10]);
    fprintf('\n=== REAL-VALUED DECAYING KEY ===\n'); fprintf('eigenvalues: %s -> %s\n', mat2str(info.eigvals.', 4), info.stability);
    nrm = zeros(nmax, 1); err = nrm; Ki = inv(K);
    for n = 1:nmax
        C = M * K^n; nrm(n) = norm(C, 'fro');
        Cq = round(C * 1e6) / 1e6;                       % fixed-point storage, 6 decimals
        Mhat = Cq * Ki^n; err(n) = max(abs(Mhat(:) - M(:)));
    end
    first_lost = find(err > 1, 1);
    fprintf('||C_n||_F: n=1 %.3g, n=10 %.3g, n=30 %.3g;  plaintext lost (error>1) from n=%d\n', nrm(1), nrm(10), nrm(30), first_lost);
    n = 1:nmax;
    f = figure('visible', 'off'); subplot(2, 1, 1); semilogy(n, nrm, 'o-', n, nrm(1) * info.rho.^(n - 1), 'k--'); grid on; ylabel('||C_n||_F'); legend('measured', '\rho^n'); title('Asymptotically stable key: shrinking ciphertext');
    subplot(2, 1, 2); semilogy(n, err, 'o-', n, ones(size(n)), 'r--'); grid on; xlabel('rounds n'); ylabel('decryption error (6-decimal storage)'); legend('error', 'error = 1');
    save_fig(f, 'fig_real_decay');
    R = struct('info', info, 'norms', nrm, 'err', err, 'first_lost', first_lost);
end
