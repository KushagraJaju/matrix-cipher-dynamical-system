function R = demo_text()
%DEMO_TEXT  Encrypt a real English sentence with the mod-251 key, n = 10^6 rounds.
%   Bytes (ASCII codes < 251) are grouped into blocks of 3 = rows of M. Shows (i) exact round trip,
%   (ii) the weakness of a fixed linear key (repeated plaintext blocks give repeated ciphertext blocks),
%   (iii) decryption by an attacker who knows only 3 plaintext blocks and NOT the key or the round count.
    S = spec_keys(); p = S.p; K = S.Kmod; n = 10^6;
    s = 'REPEATED MATRIX ENCRYPTION IS LINEAR.  ';            % 39 characters = 13 blocks of 3
    msg = [s s]; codes = double(msg); M = reshape(codes, 3, []).';
    Kn = mod_pow(K, n, p); C = mod(M * Kn, p);
    Mrec = mod(C * mod_pow(mod_inv(K, p), n, p), p);
    back = char(reshape(Mrec.', 1, []));
    fprintf('\n=== TEXT DEMO (mod p = %d, n = %d rounds) ===\n', p, n);
    fprintf('plaintext : "%s"\n', msg);
    fprintf('first 4 plaintext blocks (ASCII):\n'); disp(M(1:4, :));
    fprintf('first 4 ciphertext blocks:\n'); disp(C(1:4, :));
    fprintf('decrypted text identical to plaintext: %d\n', strcmp(back, msg));
    rep = sum(all(C(1:13, :) == C(14:26, :), 2));
    fprintf('blocks 1..13 vs 14..26 (same plaintext): %d of 13 ciphertext blocks are identical -> pattern leak\n', rep);
    % known-plaintext attacker: find three plaintext blocks that are independent mod p
    found = false;
    for a = 1:11, for b = a+1:12, for c = b+1:13
        if mod_det(M([a b c], :), p) ~= 0, idx = [a b c]; found = true; break; end
    end, if found, break; end, end, if found, break; end, end
    Kest = mod(mod_inv(M(idx, :), p) * C(idx, :), p);        % equals K^n, the effective key
    Mhat = mod(C * mod_inv(Kest, p), p); back2 = char(reshape(Mhat.', 1, []));
    fprintf('attacker uses plaintext blocks %s only: recovers K^n exactly: %d, recovers full text: %d\n', mat2str(idx), isequal(Kest, Kn), strcmp(back2, msg));
    R = struct('msg', msg, 'M', M, 'C', C, 'ok', strcmp(back, msg), 'rep', rep, 'ok_attack', strcmp(back2, msg));
end
