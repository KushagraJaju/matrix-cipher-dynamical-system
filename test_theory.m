function test_theory()
%TEST_THEORY  Assertions: MATLAB output vs hand-derived values.
%   Every line says WHICH hand calculation is being verified. Errors out if any check fails.
    S = spec_keys(); K = S.Kvul; M = S.M3; Mb = S.Mbig; n_ok = 0;
    function check(cond, msg), if ~cond, error('FAILED: %s', msg); end, n_ok = n_ok + 1; fprintf('  ok %s\n', msg); end
    % ---- Module I: vulnerable key, hand calculation
    % trace=6, sum of principal 2x2 minors = 1+5+1 = 7, det = 1  =>  p(l) = l^3 - 6 l^2 + 7 l - 1
    check(norm(poly(K) - [1 -6 7 -1]) < 1e-10, 'char poly of K is l^3-6l^2+7l-1 (hand)');
    check(round(det(K)) == 1, 'det(K) = 1, so K^-1 is an integer matrix');
    lam = sort(abs(eig(K)), 'descend');
    check(abs(prod(eig(K)) - 1) < 1e-12 && abs(sum(eig(K)) - 6) < 1e-12, 'prod of eigenvalues = det = 1, sum = trace = 6');
    check(lam(1) > 1 && lam(3) < 1, 'integer det=1 key cannot be contracting: rho>1 and some |l|<1 (product = 1)');
    % Cayley-Hamilton: K^3 = 6K^2 - 7K + I  =>  C_3 = M(6K^2-7K+I)
    check(isequal(encrypt_rounds(M, K, 3), M * (6*K^2 - 7*K + eye(3))), 'Cayley-Hamilton: C_3 = M(6K^2 - 7K + I) exactly');
    check(isequal(encrypt_rounds(M, K, 2), (M*K)*K), 'two rounds = M K^2');
    check(round(det(M)) == 398, 'det(M) = 398 (invertible plaintext, hand value)');
    [~, ok] = decrypt_rounds(encrypt_rounds(Mb, K, 15), K, 15, [], Mb);
    check(ok, 'exact decryption after 15 integer rounds');
    threw = false; try, encrypt_rounds(Mb, K, 60); catch, threw = true; end
    check(threw, 'overflow guard: n=60 exceeds 2^53 and is refused (not silently wrong)');
    % ---- conditioning: cond(K^n)^(1/n) -> |l_max|/|l_min|
    ratio = lam(1) / lam(3); c30 = cond_power(K, 30)^(1/30);
    check(abs(c30 - ratio) / ratio < 0.10, sprintf('cond(K^30)^(1/30) = %.2f -> |l1/l3| = %.2f (within 10%%)', c30, ratio));
    % ---- alignment: sigma2/sigma1 ~ (l2/l1)^n and attacker's direction error ~ same rate
    A = attack_alignment(Mb, K, 25); r = A.sv_ratio(8) / A.sv_ratio(4); th = (lam(2)/lam(1))^4;
    check(abs(log(r) / log(th) - 1) < 0.25, 'sv-ratio of C_n decays at the rate (|l2|/|l1|)^n');
    check(A.angle_est(12) < 1e-2, 'ciphertext-only attacker finds dominant direction to < 0.01 deg after 12 rounds');
    check(abs(A.lam_est(25) - lam(1)) < 1e-6, '||C_{n+1}||/||C_n|| -> |l1| (eigenvalue leak)');
    % ---- attacks (exact)
    check(isequal(attack_known_plaintext(M, encrypt_rounds(M, K, 1)), K), 'known plaintext: K = M^-1 C_1');
    check(isequal(attack_consecutive(encrypt_rounds(M, K, 6), encrypt_rounds(M, K, 7)), K), 'consecutive ciphertexts: K = C_n^-1 C_{n+1}');
    Kn = attack_known_plaintext(M, encrypt_rounds(M, K, 4));
    check(isequal(Kn, K^4), 'known plaintext with unknown n returns the effective key K^n');
    threw = false; try, attack_known_plaintext([1 2 3; 4 5 6; 7 8 9], eye(3)); catch, threw = true; end
    check(threw, 'singular plaintext [1 2 3;4 5 6;7 8 9] (v1 sample) is rejected by the attack');
    % ---- real contrast key: char poly l^2 - 0.9 l + 0.18 = (l-0.6)(l-0.3)
    Kd = S.Kdec; check(norm(sort(eig(Kd)) - [0.3; 0.6]) < 1e-12, 'decaying key has eigenvalues 0.3, 0.6 (hand)');
    check(norm(S.Mdec * Kd^20, 'fro') < norm(S.Mdec, 'fro') * 0.6^19 * 2, 'ciphertext norm decays like 0.6^n');
    % ---- Module II: 2x2 integer, |l|=1  =>  trace in {-1,0,1}  =>  periods 3,4,6
    per = containers_periods();
    check(isequal(per, [3 4 6]), '2x2 det=1, |tr|<2 integer keys: only periods 3, 4, 6 occur (crystallographic restriction)');
    sh = [1 1; 0 1]; check(isequal(sh^50, [1 50; 0 1]), 'shear: K^n = [1 n; 0 1] (linear growth, no period)');
    % trace -> angle: tr = 2 cos(theta)
    check(abs(acos(-1/2) - 2*pi/3) < 1e-12 && abs(acos(0) - pi/2) < 1e-12 && abs(acos(1/2) - pi/3) < 1e-12, 'trace -1, 0, 1 <-> theta = 2pi/3, pi/2, pi/3');
    % ---- Route 1: unipotent integer key
    Ku = S.Kint; check(round(det(Ku)) == 1, 'unipotent key has det 1');
    check(norm((Ku - eye(3))^3, 'fro') == 0 && norm((Ku - eye(3))^2, 'fro') > 0, '(K-I)^3 = 0 but (K-I)^2 ~= 0 : single 3x3 Jordan block');
    P = eye(3); nr = zeros(1, 200); for k = 1:200, P = P * Ku; nr(k) = norm(P, 'fro'); end
    check(abs(nr(200) / nr(100) - 4) < 0.15, '||K^n|| grows like n^2 (ratio 4 at doubling)');
    K200 = Ku^200; check(max(abs(K200(:))) < 2^40, 'no overflow up to n=200 (entries ~ 2e4)');
    % ---- Route 2: mod p
    p = S.p; Km = S.Kmod; im = check_key_mod(Km, p);
    check(~im.has_eigval_in_Fp, 'mod p: char poly has no root in GF(p) -> no invariant line, alignment attack impossible');
    check(im.order == p^3 - 1, sprintf('order of K = p^3 - 1 = %d (Singer cycle)', p^3 - 1));
    check(isequal(mod(Km * mod_inv(Km, p), p), eye(3)), 'K * K^-1 = I mod p');
    Cn = encrypt_rounds(Mb, Km, 50, p); check(isequal(mod(Mb, p), decrypt_rounds(Cn, Km, 50, p)), 'mod p: exact decryption after 50 rounds');
    check(isequal(attack_known_plaintext(M, encrypt_rounds(M, Km, 1, p), p), Km), 'mod p: known plaintext still recovers K');
    check(isequal(mod_pow(Km, p^3 - 1, p), eye(3)), 'K^(p^3-1) = I mod p');
    % ---- Route 3: orthogonal
    Kr = S.Krot; check(norm(Kr.' * Kr - eye(4)) < 1e-13, 'orthogonal key: K^T K = I');
    check(min(abs(eig(Kr) - 1)) > 0.5, 'no eigenvalue 1 -> no invariant direction');
    check(abs(cond_power(Kr, 100) - 1) < 1e-10, 'cond(K^n) = 1 for all n');
    Mf = [Mb, mod(Mb(:, 1) * 3 + Mb(:, 2) * 5 + Mb(:, 3) * 7 + 1, 26)];
    Mh = (Mf * Kr^1000) * (Kr.')^1000; check(max(abs(Mh(:) - Mf(:))) < 1e-9, 'floating-point decryption error after 1000 rounds < 1e-9');
    % ---- continuous analogue: eig(expm(A h)) = exp(h * eig(A))
    A = [-0.2 3; -3 -0.2]; e1 = sort(abs(eig(expm(A)))); e2 = sort(abs(exp(eig(A))));
    check(norm(e1 - e2) < 1e-12, 'continuous: |eig(e^A)| = e^{Re mu}; Re mu<0 <-> |lambda|<1');
    fprintf('\nALL %d CHECKS PASSED\n', n_ok);
end

function per = containers_periods()
    P = [];
    for a = -4:4, for b = -4:4, for c = -4:4, for d = -4:4
        if a*d - b*c == 1 && abs(a + d) < 2
            K = [a b; c d]; Q = K; m = 1; while ~isequal(Q, eye(2)) && m < 20, Q = Q * K; m = m + 1; end
            P(end+1) = m; %#ok<AGROW>
        end
    end, end, end, end
    per = unique(P);
end
