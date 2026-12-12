function R = sim_noise_threshold()
%SIM_NOISE_THRESHOLD  How many rounds survive a given storage precision?
%   The ciphertext C_n of the vulnerable key is stored with relative error eps, then decrypted exactly.
%   Observed: smallest n with max|M_hat - M| > 1 (plaintext destroyed).
%   Predicted from theory: smallest n with eps * cond(K^n) >= 1, using cond(K^n) = ||K^n|| ||K^-n||.
    S = spec_keys(); K = S.Kvul; Mb = S.Mbig; Ki = round(inv(K)); nmax = 16;
    eps_list = [1e-14 1e-12 1e-10 1e-8 1e-6 1e-4];
    obs = NaN(size(eps_list)); pred = NaN(size(eps_list));
    cn = arrayfun(@(k) cond_power(K, k), 1:nmax);
    for e = 1:numel(eps_list)
        for n = 1:nmax
            C = encrypt_rounds(Mb, K, n); Cq = rel_noise(C, eps_list(e), 7);
            Mh = Cq; for r = 1:n, Mh = Mh * Ki; end
            if max(abs(Mh(:) - Mb(:))) > 1, obs(e) = n; break; end
        end
        k = find(eps_list(e) * cn >= 1, 1); if ~isempty(k), pred(e) = k; end
    end
    fprintf('\n=== STORAGE-PRECISION SIMULATION (vulnerable key) ===\n');
    fprintf('  relative error   observed n*   predicted n* (eps*cond(K^n) >= 1)\n');
    for e = 1:numel(eps_list), fprintf('  %9.0e      %6d        %6d\n', eps_list(e), obs(e), pred(e)); end
    fprintf('maximum |observed - predicted| = %d round(s)\n', max(abs(obs - pred)));
    f = figure('visible', 'off'); semilogx(eps_list, obs, 'o-', eps_list, pred, 's--'); grid on;
    xlabel('relative storage error \epsilon'); ylabel('rounds until plaintext is destroyed'); legend('observed', 'predicted from cond(K^n)', 'Location', 'northeast');
    title('Plaintext survival vs storage precision'); save_fig(f, 'fig_noise_threshold');
    R = struct('eps', eps_list, 'obs', obs, 'pred', pred);
end
