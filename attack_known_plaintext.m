function Kest = attack_known_plaintext(M, C1, p)
%ATTACK_KNOWN_PLAINTEXT  Full key recovery from one invertible plaintext block and its one-round ciphertext.
%   K = M^-1 C1.     For n unknown rounds the same formula returns K^n.
%   attack_known_plaintext(M,C1)    real/integer arithmetic (invertibility checked with a tolerance)
%   attack_known_plaintext(M,C1,p)  over GF(p)
    if nargin >= 3 && ~isempty(p)
        Kest = mod(mod_inv(M, p) * mod(C1, p), p);
    else
        if rcond(M) < 1e-12, error('attack_known_plaintext:singular', 'M is (numerically) singular, attack not applicable.'); end
        Kest = M \ C1;
        if isequal(M, round(M)) && isequal(C1, round(C1)), Kest = round(Kest); end
    end
end
