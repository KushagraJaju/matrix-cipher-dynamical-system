function T = compare_systems()
%COMPARE_SYSTEMS  Side-by-side metrics for all keys; writes figures/comparison_table.txt and two figures.
    S = spec_keys(); Mb = S.Mbig; M = S.M3; nn = 12;
    names = {'Vulnerable K (int)', 'Route 1: unipotent (int)', 'Route 2: mod 251 (Singer)', 'Route 3: orthogonal (real)'};
    Ks = {S.Kvul, S.Kint, S.Kmod, S.Krot}; res = cell(4, 9);
    for i = 1:4
        K = Ks{i}; d = size(K, 1); modp = (i == 3); p = []; if modp, p = S.p; end
        Mi = Mb(:, 1:min(d, 3)); if d == 4, Mi = [Mb, mod(Mb(:, 1) * 3 + Mb(:, 2) * 5 + Mb(:, 3) * 7 + 1, 26)]; end
        if modp
            ic = check_key_mod(K, p);
            res(i, 1:6) = {'n/a (finite field)', sprintf('order %d', ic.order), sprintf('%d', ic.has_eigval_in_Fp), 'n/a', 'n/a', 'exact'};
            C = encrypt_rounds(Mi, K, nn, p); [~, ok] = decrypt_rounds(C, K, nn, p, Mi);
            res{i, 7} = 'none (no eigenline in GF(p))'; res{i, 8} = 'exact (K^-1 mod p)';
        else
            ic = check_key(K, nn, 200);
            res{i, 1} = sprintf('%.4f', ic.rho); res{i, 2} = periodstr(ic.period); res{i, 3} = sprintf('%d', ic.fixed_coord);
            res{i, 4} = sprintf('%.2e', ic.condKn(1));
            Cn = Mi * K^nn; Cq = rel_noise(Cn, 1e-8, 7); Mh = Cq * inv(K)^nn; res{i, 5} = sprintf('%.2e', max(abs(Mh(:) - Mi(:))));
            res{i, 6} = ic.stability;
            A = attack_alignment(Mi, K, 40); if A.has_dominant, res{i, 7} = sprintf('angle %.1e deg, sv-ratio %.1e @n=40', A.angle_est(40), max(A.sv_ratio(40), 1e-16)); else, res{i, 7} = sprintf('no eigendirection (complex pair); sv-ratio %.2f @n=40', A.sv_ratio(40)); end
            if isequal(K, round(K)), res{i, 8} = 'exact (integer K^-1)'; else res{i, 8} = 'floating-point'; end
        end
        % full-recovery attacks (n = 1 known-plaintext, consecutive at n = 5/6)
        Mk = M(:, 1:min(3, d)); if d == 4, Mk = Mi(1:4, :); end
        Kkp = attack_known_plaintext(Mk, encrypt_rounds(Mk, K, 1, p), p);
        Kcs = attack_consecutive(encrypt_rounds(Mk, K, 5, p), encrypt_rounds(Mk, K, 6, p), p);
        res{i, 9} = sprintf('KPA err %.0e / CT err %.0e', norm(Kkp - mod_or(K, p)), norm(Kcs - mod_or(K, p)));
    end
    hdr = {'system', 'rho', 'period', 'fixed coord / eigval in F_p', 'cond(K^12)', 'err: 1e-8 rel. noise, n=12', 'class', 'alignment leak', 'decryption', 'full recovery'};
    lines = {}; lines{end+1} = strjoin(hdr, ' | ');
    for i = 1:4, lines{end+1} = strjoin([names(i), res(i, 1:3), res(i, 4:6), res(i, 7:9)], ' | '); end %#ok<AGROW>
    if ~exist('figures', 'dir'), mkdir('figures'); end
    fid = fopen(fullfile('figures', 'comparison_table.txt'), 'w'); fprintf(fid, '%s\n', lines{:}); fclose(fid);
    fprintf('\n=== COMPARISON ===\n'); fprintf('%s\n', lines{:});
    T = lines;
    % figure: condition number and alignment of the three real/integer keys
    nv = 1:30; f = figure('visible', 'off'); hold on;
    cols = {'o-', 's-', '^-'}; ids = [1 2 4];
    for k = 1:3, K = Ks{ids(k)}; c = arrayfun(@(m) cond_power(K, m), nv); semilogy(nv, c, cols{k}); end
    set(gca, 'YScale', 'log'); grid on; xlabel('rounds n'); ylabel('cond_2(K^n)'); legend(names(ids), 'Location', 'northwest'); title('Conditioning of K^n'); save_fig(f, 'fig_cond_compare');
    f = figure('visible', 'off'); hold on;
    for k = 1:3
        K = Ks{ids(k)}; d = size(K, 1); Mi = Mb(:, 1:min(d, 3)); if d == 4, Mi = [Mb, mod(Mb(:, 1) * 3 + Mb(:, 2) * 5 + Mb(:, 3) * 7 + 1, 26)]; end
        s = zeros(1, 30); for m = 1:30, sv = svd(Mi * K^m); s(m) = sv(end) / sv(1); end
        semilogy(nv, s, cols{k});
    end
    set(gca, 'YScale', 'log'); grid on; xlabel('rounds n'); ylabel('\sigma_{min}/\sigma_{max} of C_n'); legend(names(ids), 'Location', 'east'); title('Numerical rank of ciphertext (information loss)'); save_fig(f, 'fig_rank_compare');
end

function s = periodstr(p), if isnan(p), s = 'none (real, irrational angles)'; elseif isinf(p), s = 'none (infinite)'; else s = sprintf('%d', p); end, end

function K = mod_or(K, p), if ~isempty(p), K = mod(K, p); end, end
