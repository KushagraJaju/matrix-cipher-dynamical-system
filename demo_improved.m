function R = demo_improved()
%DEMO_IMPROVED  The open decision: what can an integer det=+-1 key with |lambda|=1 look like?
%   Part A: 2x2 brute force (traces, periods).  Part B/C/D: routes 1, 2, 3.
    S = spec_keys(); R = struct(); M = S.M3; Mb = S.Mbig;
    Mf = [Mb, mod(Mb(:, 1) * 3 + Mb(:, 2) * 5 + Mb(:, 3) * 7 + 1, 26)];   % 20 x 4 plaintext for the 4-D keys
    assert(abs(det(Mf(1:4, :))) > 0.5, 'first 4 rows of Mf must be invertible');
    %% ---------- Part A: 2x2 integer matrices, entries -4..4
    fprintf('\n=== PART A: 2x2 integer matrices with |lambda|=1 ===\n');
    rows = [];
    for a = -4:4, for b = -4:4, for c = -4:4, for d = -4:4
        dt = a*d - b*c; if abs(dt) ~= 1, continue; end
        tr = a + d; K = [a b; c d];
        if dt == 1 && abs(tr) > 2, continue; end          % hyperbolic: real eigenvalues off the unit circle
        if dt == -1 && tr ~= 0, continue; end             % det=-1 has lambda1*lambda2=-1; |lambda|=1 needs tr=0
        info = check_key(K, 1, 12);
        rows(end+1, :) = [dt tr info.period]; %#ok<AGROW>
    end, end, end, end
    [u, ~, j] = unique(rows, 'rows'); cn = accumarray(j, 1);
    fprintf('  det  trace  period  #matrices(of entries in -4..4)\n');
    for i = 1:size(u, 1), fprintf('  %+d   %+d    %5g   %d\n', u(i, 1), u(i, 2), u(i, 3), cn(i)); end
    R.tableA = [u cn];
    fprintf('Periods found for det=+1, |tr|<2: %s  (crystallographic restriction: only 1,2,3,4,6 exist)\n', mat2str(unique(rows(rows(:,1)==1 & abs(rows(:,2))<2, 3)).'));
    fprintf('tr=+-2, det=1: K=+-I (period 1/2) or a SHEAR [1 1;0 1] with K^n=[1 n;0 1] (never periodic, linear growth).\n');
    %% ---------- Part B: Route 1, integer. (i) finite order (ii) unipotent
    fprintf('\n=== ROUTE 1: integer key ===\n');
    Phi3 = [0 1; -1 -1]; Phi4 = [0 1; -1 0];                 % companion matrices of x^2+x+1 and x^2+1
    T = [1 1 0 0; 0 1 1 0; 0 0 1 1; 1 0 0 1]; T(4, :) = [1 1 1 2]; assert(round(det(T)) == 1);
    K12 = T * blkdiag(Phi3, Phi4) * round(inv(T)); i12 = check_key(K12, 1, 100);
    C12 = encrypt_rounds(Mf, K12, 12);
    fprintf('Phi3+Phi4 key (4x4): period %d; after 12 rounds C_12 == M ? %d  -> plaintext reappears\n', i12.period, isequal(C12, Mf));
    maxord = [2 6 6 12 12 30 30 60];                          % max finite order in GL(n,Z), n=1..8 (cyclotomic sums, computed offline)
    fprintf('Max possible period of a finite-order integer matrix, n=1..8: %s\n', mat2str(maxord));
    K = S.Kint; ik = check_key(K, [1 10 20], 200);
    fprintf('Unipotent dense key: class "%s", period %g, fixed coord %d, K^n dense from n=%d\n', ik.stability, ik.period, ik.fixed_coord, ik.mix_n);
    nr = zeros(1, 200); P = eye(3); for k = 1:200, P = P * K; nr(k) = norm(P, 'fro'); end
    fprintf('||K^n||_F: n=50 %.0f, n=100 %.0f, n=200 %.0f  -> ratio(2n/n)=%.2f (quadratic growth => 4)\n', nr(50), nr(100), nr(200), nr(200)/nr(100));
    A = attack_alignment(Mb, K, 60);
    fprintf('alignment attack: worst row angle to invariant direction n=10: %.2f deg, n=60: %.2f deg (decays like 1/n, not geometrically)\n', A.angle_rows(10), A.angle_rows(60));
    C = encrypt_rounds(Mb, K, 60); [~, ok] = decrypt_rounds(C, K, 60, [], Mb);
    fprintf('exact decryption at n=60: %d, max|C_60| = %d\n', ok, max(abs(C(:))));
    R.route1 = struct('K12info', i12, 'Kinfo', ik, 'align', A, 'norms', nr);
    %% ---------- Part C: Route 2, mod p
    fprintf('\n=== ROUTE 2: mod p = %d ===\n', S.p); Km = S.Kmod; p = S.p;
    im = check_key_mod(Km, p);
    fprintf('K =\n'); disp(Km);
    fprintf('det mod p = %d, eigenvalue in GF(p)? %d, fixed coord? %d, K^%d dense, order(K) = %d = p^3-1 = %d\n', im.detK, im.has_eigval_in_Fp, im.fixed_coord, im.mix_n, im.order, p^3-1);
    nbig = 1000000; Kn = mod_pow(Km, nbig, p); Cb = mod(Mb * Kn, p);
    Mrec = mod(Cb * mod_pow(mod_inv(Km, p), nbig, p), p);
    fprintf('n = 10^6 rounds: decrypt exact: %d (K^n via square-and-multiply)\n', isequal(Mrec, mod(Mb, p)));
    C1 = encrypt_rounds(M, Km, 1, p); Kkp = attack_known_plaintext(M, C1, p);
    Cn = encrypt_rounds(M, Km, 7, p); Cn1 = encrypt_rounds(M, Km, 8, p); Kcs = attack_consecutive(Cn, Cn1, p);
    fprintf('known-plaintext recovers K: %d; consecutive recovers K: %d  (linear => full recovery still possible)\n', isequal(Kkp, Km), isequal(Kcs, Km));
    R.route2 = struct('info', im);
    %% ---------- Part D: Route 3, real orthogonal
    fprintf('\n=== ROUTE 3: real orthogonal, angles (1, sqrt 2) rad ===\n'); Kr = S.Krot;
    ir = check_key(Kr, [1 10 100], 100);
    fprintf('eigenvalues: %s\n', mat2str(ir.eigvals.', 4));
    fprintf('||K^T K - I|| = %.1e, cond(K^n) = %.4f for all n, class: %s, fixed coord %d, K^n dense from n=%d\n', norm(Kr.'*Kr - eye(4)), ir.condKn(end), ir.stability, ir.fixed_coord, ir.mix_n);
    ns = [1 10 100 1000 5000]; er = zeros(size(ns)); Ki = Kr.';
    for i = 1:numel(ns), C = Mf * Kr^ns(i); Mh = C * Ki^ns(i); er(i) = max(abs(Mh(:) - Mf(:))); end
    fprintf('decryption error (max abs, plaintext entries 0..25), n = %s: %s\n', mat2str(ns), mat2str(er, 3));
    n6 = 1:200; er6 = zeros(size(n6)); Cq = Mf;
    for i = 1:numel(n6), Cn = Mf * Kr^n6(i); Cq6 = rel_noise(Cn, 1e-8, 7); Mh = Cq6 * Ki^n6(i); er6(i) = max(abs(Mh(:) - Mf(:))); end
    fprintf('with 1e-8 relative ciphertext noise the error stays ~%.1e for n up to 200 (cond = 1: no amplification)\n', max(er6));
    sv = zeros(1, 50); for k = 1:50, s = svd(Mf * Kr^k); sv(k) = s(end) / s(1); end
    fprintf('sigma_min/sigma_max of C_n: n=1 %.4f, n=50 %.4f (no collapse -> no alignment leak)\n', sv(1), sv(50));
    Kkp = attack_known_plaintext(Mf(1:4, :), Mf(1:4, :) * Kr);
    fprintf('known-plaintext attack error on K: %.1e (full recovery still works)\n', norm(Kkp - Kr));
    R.route3 = struct('info', ir, 'err', er, 'err6', er6, 'sv', sv);
    f = figure('visible', 'off'); subplot(1, 2, 1); loglog(1:200, nr, 'o-', 1:200, 0.5 * (1:200).^2, 'k--'); grid on; xlabel('n'); ylabel('||K^n||_F'); legend('unipotent key', '\propto n^2', 'Location', 'northwest'); title('Route 1: polynomial growth');
    subplot(1, 2, 2); semilogy(n6, max(er6, 1e-17), 'o-'); grid on; xlabel('n'); ylabel('decryption error'); title('Route 3: 1e-8 relative noise'); save_fig(f, 'fig_routes');
    f = figure('visible', 'off'); loglog(1:60, A.angle_rows, 'o-', 1:60, A.angle_rows(1) ./ (1:60), 'k--'); grid on; xlabel('rounds n'); ylabel('worst row angle (deg)'); legend('unipotent key', '1/n'); title('Route 1: algebraic (not geometric) alignment'); save_fig(f, 'fig_route1_alignment');
end
